#!/usr/bin/env python3
"""서버에서 한 번 실행: 실제 데이터 재현용 작은 묶음을 만든다 (asip_repro_bundle.tar.gz).

    conda activate asipmap      # bcftools가 있는 환경 (없으면 파이썬으로 대신 자름, 느림)
    python tools/make_repro_bundle.py

기본 경로(학과 서버):
    --data         ~/asip_data
    --dna-results  ~/asip_data/results_fb_main         (발표에 쓴 최종 DNA 결과)
    --expr-config  ~/hare-asip-local/config_real.json   (발표에 쓴 발현 설정)

묶음에 들어가는 것
- vcf/chr04_repro.vcf.gz : 발표에 쓴 구간(ASIP 주변)과 배경 창만 자른 실제 all-sites VCF.
  계산에 쓰는 칸(QUAL, GT, DP, GQ)만 남긴다. 배경 창 선정은 창마다 자기 자리만으로 계산되므로,
  창 경계에 맞춰 자르면 구간 거리, fd, 계통수, 배경 순위가 전체 VCF와 똑같이 나온다.
  (염색체 전체 fd 스캔과 염색체 수준 D는 전체 VCF가 있어야 같다.)
- rna/ : 발현 분석에 쓰는 표본별 RSEM 결과에서 gene_id, expected_count, TPM 세 열만.
- metadata/, regions/, tree/ : 표본 명세, 깊이 중앙값, 분석 구간, 종 계통수.
- config_dna_repro.json, config_expr_repro.json : 묶음 안 상대경로로 바꾼 설정.
- expected/ : 서버 결과(정답). tools/check_real.py가 재현 결과와 대조한다.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

HOME = Path.home()


def log(msg):
    print(f"[묶음] {msg}", flush=True)


def resolve(base: Path, p):
    if p is None:
        return None
    p = Path(os.path.expanduser(str(p)))
    return p if p.is_absolute() else (base / p)


def read_bed(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(f[1]), int(f[2])))  # 0-based half-open
    return rows


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def build_intervals(bed_rows, bg_tsv, window_bp, margin):
    """1-based 닫힌 구간 목록. ASIP 쪽 블록은 배경 창 격자(1, 1+w, ...)에 맞춘다."""
    chrom = bed_rows[0][0]
    lo = min(r[1] for r in bed_rows) - margin            # 0-based
    hi = max(r[2] for r in bed_rows) + margin
    lo = max(0, (lo // window_bp) * window_bp)            # 격자 경계로 내림
    hi = -(-hi // window_bp) * window_bp                  # 격자 경계로 올림
    iv = [(lo + 1, hi)]
    n_bg = 0
    with open(bg_tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            iv.append((int(float(r["start"])), int(float(r["end"]))))
            n_bg += 1
    return chrom, merge(iv), n_bg


def cut_vcf_bcftools(vcf, regions_tsv, out_vcf):
    have_index = Path(str(vcf) + ".tbi").exists() or Path(str(vcf) + ".csi").exists()
    sel = ["-R" if have_index else "-T", str(regions_tsv)]
    p1 = subprocess.Popen(["bcftools", "view", *sel, "-Ou", str(vcf)], stdout=subprocess.PIPE)
    p2 = subprocess.Popen(["bcftools", "annotate", "-x", "INFO", "-Ou", "-"], stdin=p1.stdout, stdout=subprocess.PIPE)
    p3 = subprocess.run(["bcftools", "annotate", "-x", "^FORMAT/GT,FORMAT/DP,FORMAT/GQ", "-Oz", "-o", str(out_vcf), "-"],
                        stdin=p2.stdout)
    p1.stdout.close()
    p2.stdout.close()
    if p1.wait() or p2.wait() or p3.returncode:
        raise SystemExit("bcftools 실패")


def cut_vcf_python(vcf, chrom, iv, out_vcf):
    """bcftools가 없을 때: 파이썬으로 스트리밍하며 자른다(염색체 전체를 읽으므로 느림)."""
    keep = ("GT", "DP", "GQ")
    k = 0
    n = 0
    with gzip.open(vcf, "rt") as fi, gzip.open(out_vcf, "wt", compresslevel=6) as fo:
        for line in fi:
            if line.startswith("#"):
                fo.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != chrom:
                continue
            pos = int(f[1])
            while k < len(iv) and pos > iv[k][1]:
                k += 1
            if k == len(iv):
                break
            if pos < iv[k][0]:
                continue
            keys = f[8].split(":")
            idx = [keys.index(x) for x in keep if x in keys]
            fmt = ":".join(keys[i] for i in idx)
            samples = []
            for s in f[9:]:
                v = s.split(":")
                samples.append(":".join(v[i] if i < len(v) else "." for i in idx))
            fo.write("\t".join(f[:7] + ["."] + [fmt] + samples) + "\n")
            n += 1
    log(f"파이썬으로 {n:,}자리 저장")


def slim_rsem(analysis, cfg_dir, out, name):
    sheet_path = resolve(cfg_dir, analysis["sample_sheet"])
    tar_path = resolve(cfg_dir, analysis.get("rsem_tar")) if analysis.get("rsem_tar") else None
    with open(sheet_path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        cols = rd.fieldnames
        rows = list(rd)
    tf = tarfile.open(tar_path) if tar_path else None
    members = tf.getnames() if tf else []
    rdir = out / "rna" / "rsem" / name
    rdir.mkdir(parents=True, exist_ok=True)
    for r in rows:
        if tf:
            hit = [m for m in members if m.endswith(r["file"])]
            if len(hit) != 1:
                raise SystemExit(f"tar 안에서 {r['file']}를 하나로 특정할 수 없음: {hit[:3]}")
            raw = tf.extractfile(hit[0]).read()
            if hit[0].endswith(".gz"):
                raw = gzip.decompress(raw)
        else:
            src = resolve(sheet_path.parent, r["file"])
            if not src.exists():
                src = resolve(cfg_dir, r["file"])
            raw = src.read_bytes()
            if str(src).endswith(".gz"):
                raw = gzip.decompress(raw)
        text = io.StringIO(raw.decode())
        rd = csv.reader(text, delimiter="\t")
        head = next(rd)
        ig, ic, it = head.index("gene_id"), head.index("expected_count"), head.index("TPM")
        rel = f"rna/rsem/{name}/{r['sample']}.genes.results.gz"
        with gzip.open(out / rel, "wt") as fo:
            fo.write("gene_id\texpected_count\tTPM\n")
            for f in rd:
                fo.write(f"{f[ig]}\t{f[ic]}\t{f[it]}\n")
        r["file"] = rel
    if tf:
        tf.close()
    new_sheet = f"rna/{name}_sample_sheet.tsv"
    with open(out / new_sheet, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    new_annot = f"rna/{name}_annotation.tsv"
    shutil.copy(resolve(cfg_dir, analysis["annotation"]), out / new_annot)
    a = dict(analysis)
    a.pop("rsem_tar", None)
    a["sample_sheet"] = new_sheet
    a["annotation"] = new_annot
    return a, len(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=str(HOME / "asip_data"))
    ap.add_argument("--dna-results", default=None, help="기본: <data>/results_fb_main")
    ap.add_argument("--expr-config", default=str(HOME / "hare-asip-local" / "config_real.json"))
    ap.add_argument("--expr-results", default=None,
                    help="서버 발현 결과 폴더(정답). 기본: <data>/results_expression_fb, 없으면 설정의 outdir")
    ap.add_argument("--out", default=None, help="기본: <data>/repro_bundle")
    ap.add_argument("--margin", type=int, default=300_000, help="분석 구간 양옆에 더 남길 길이(bp)")
    ap.add_argument("--no-bcftools", action="store_true")
    args = ap.parse_args()

    data = Path(os.path.expanduser(args.data)).resolve()
    dres = Path(args.dna_results).expanduser().resolve() if args.dna_results else data / "results_fb_main"
    out = Path(args.out).expanduser().resolve() if args.out else data / "repro_bundle"
    ecfg_path = Path(os.path.expanduser(args.expr_config)).resolve()

    dcfg = json.load(open(dres / "config_used.json", encoding="utf-8"))
    dsum = json.load(open(dres / "summary.json", encoding="utf-8"))
    dna = dcfg["dna"]
    vcf = resolve(data, dna["vcf"])
    for p in (vcf, dres / "tables" / "background_windows.tsv", resolve(data, dna["regions_bed"]), resolve(data, dcfg["manifest"])):
        if not Path(p).exists():
            raise SystemExit(f"파일 없음: {p}")

    if out.exists():
        shutil.rmtree(out)
    for d in ("vcf", "metadata", "regions", "rna", "tree", "expected"):
        (out / d).mkdir(parents=True)

    # ---------------- DNA
    bed_rows = read_bed(resolve(data, dna["regions_bed"]))
    win = int(dsum["background"]["background_window_bp"])
    chrom, iv, n_bg = build_intervals(bed_rows, dres / "tables" / "background_windows.tsv", win, args.margin)
    total = sum(e - s + 1 for s, e in iv)
    log(f"자를 구간 {len(iv)}개 (배경 창 {n_bg}개 + ASIP 주변), 합계 {total:,} bp, 창 {win:,} bp 격자")
    regions_tsv = out / "regions_cut.tsv"
    with open(regions_tsv, "w") as fh:
        for s, e in iv:
            fh.write(f"{chrom}\t{s}\t{e}\n")
    out_vcf = out / "vcf" / "chr04_repro.vcf.gz"
    if not args.no_bcftools and shutil.which("bcftools"):
        log("bcftools로 자르는 중")
        cut_vcf_bcftools(vcf, regions_tsv, out_vcf)
    else:
        log("bcftools가 없어 파이썬으로 자르는 중 (염색체 전체를 읽으므로 오래 걸림)")
        cut_vcf_python(vcf, chrom, iv, out_vcf)

    new_dcfg = json.loads(json.dumps(dcfg))
    new_dcfg["_comment"] = "재현용 묶음 설정. 경로는 이 파일이 있는 폴더 기준. reproduce_real.sh가 실행한다."
    new_dcfg["outdir"] = "results_repro_dna"
    new_dcfg["dna"]["vcf"] = "vcf/chr04_repro.vcf.gz"
    shutil.copy(resolve(data, dcfg["manifest"]), out / "metadata" / "sample_manifest.tsv")
    new_dcfg["manifest"] = "metadata/sample_manifest.tsv"
    shutil.copy(resolve(data, dna["regions_bed"]), out / "regions" / "asip_regions.bed")
    new_dcfg["dna"]["regions_bed"] = "regions/asip_regions.bed"
    dpm = dna.get("filters", {}).get("dp_median")
    if isinstance(dpm, str):
        shutil.copy(resolve(data, dpm), out / "metadata" / "dp_medians.tsv")
        new_dcfg["dna"]["filters"]["dp_median"] = "metadata/dp_medians.tsv"
    if "species_tree" in new_dcfg:
        new_dcfg.pop("species_tree")
    json.dump(new_dcfg, open(out / "config_dna_repro.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    shutil.copy(dres / "summary.json", out / "expected" / "dna_summary.json")
    shutil.copy(dres / "tables" / "background_windows.tsv", out / "expected" / "background_windows.tsv")

    # ---------------- RNA + 종 계통수
    ecfg = json.load(open(ecfg_path, encoding="utf-8"))
    ecfg_dir = ecfg_path.parent
    new_e = {"_comment": "재현용 묶음 설정. 경로는 이 파일이 있는 폴더 기준.", "synthetic": False,
             "reference_build": ecfg.get("reference_build", ""), "outdir": "results_repro_expr",
             "expression": dict(ecfg["expression"])}
    new_e["expression"]["gene_sets"] = "../../resources/gene_sets.json"   # repro/repro_bundle 기준 저장소 루트
    analyses = []
    for a in ecfg["expression"]["analyses"]:
        na, n = slim_rsem(a, ecfg_dir, out, a["name"])
        analyses.append(na)
        log(f"발현 {a['name']}: 표본 {n}개")
    new_e["expression"]["analyses"] = analyses
    st = ecfg.get("species_tree")
    if st:
        st = dict(st)
        shutil.copy(resolve(ecfg_dir, st["newick"]), out / "tree" / "species_tree.nwk")
        st["newick"] = "tree/species_tree.nwk"
        if st.get("phenotypes"):
            shutil.copy(resolve(ecfg_dir, st["phenotypes"]), out / "tree" / "species_phenotype.tsv")
            st["phenotypes"] = "tree/species_phenotype.tsv"
        new_e["species_tree"] = st
    json.dump(new_e, open(out / "config_expr_repro.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    cands = [Path(args.expr_results).expanduser()] if args.expr_results else [data / "results_expression_fb"]
    cands.append(resolve(ecfg_dir, ecfg.get("outdir")))
    eres = next((c for c in cands if c and (c / "tables").exists()), None)
    log(f"발현 정답 폴더: {eres}")
    rows = []
    for a in ecfg["expression"]["analyses"]:
        t = eres / "tables" / f"expression_contrasts_{a['name']}.tsv" if eres else None
        if t is None or not t.exists():
            log(f"서버 발현 결과 표가 없어 정답에서 뺌: {t}")
            continue
        with open(t) as fh:
            rd = list(csv.DictReader(fh, delimiter="\t"))
        vals = sorted(float(r["mean_log2FC"]) for r in rd if r["mean_log2FC"] not in ("", "nan"))
        for r in rd:
            if r["gene_id"] in a.get("focal_genes", ["ASIP"]):
                x = float(r["mean_log2FC"])
                rank = sum(v <= x for v in vals) / len(vals)
                rows.append([a["name"], r["gene_id"], r["mean_log2FC"], r.get("p", ""), r.get("fdr_BH", ""), str(len(vals)), f"{rank:.6g}"])
    if rows:
        with open(out / "expected" / "expr_focal.tsv", "w") as fh:
            fh.write("analysis\tgene_id\tmean_log2FC\tp\tfdr_BH\tn_genes\trank_frac\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        log(f"발현 정답 {len(rows)}줄 저장")
    drows = []
    for a in ecfg["expression"]["analyses"]:
        t = eres / "tables" / f"deseq2_{a['name']}.tsv" if eres else None
        if t is None or not t.exists():
            log(f"서버 DESeq2 표가 없어 정답에서 뺌: {t}")
            continue
        with open(t) as fh:
            rd = list(csv.DictReader(fh, delimiter="\t"))
        for i, r in enumerate(rd, 1):
            if r["gene"] in a.get("focal_genes", ["ASIP"]):
                drows.append([a["name"], r["gene"], r["log2FoldChange"], r["lfcSE"], r["pvalue"], r["padj"], str(i), str(len(rd))])
    if drows:
        with open(out / "expected" / "deseq2_focal.tsv", "w") as fh:
            fh.write("analysis\tgene\tlog2FoldChange\tlfcSE\tpvalue\tpadj\trank\tn_genes\n")
            for r in drows:
                fh.write("\t".join(r) + "\n")
        log(f"DESeq2 정답 {len(drows)}줄 저장")

    # ---------------- 묶기
    tgz = out.parent / "asip_repro_bundle.tar.gz"
    with tarfile.open(tgz, "w:gz") as t:
        t.add(out, arcname="repro_bundle")
    mb = tgz.stat().st_size / 1e6
    log(f"완료 → {tgz}  ({mb:.1f} MB)")
    if mb > 2000:
        log("2 GB가 넘어 GitHub Release에 올릴 수 없습니다. --margin을 줄여 다시 만드세요.")


if __name__ == "__main__":
    sys.exit(main())
