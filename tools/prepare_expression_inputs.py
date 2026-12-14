#!/usr/bin/env python3
"""Dryad 발현 자료 → run_asip.py 입력(sample sheet, annotation, config) 만들기.

만드는 파일 (--data 폴더 기준 ../rna/ 와 --out-config):
  rna/snowshoe_sample_sheet.tsv   A–E × Brown/Intermediate/White (15)
  rna/snowshoe_annotation.tsv     component(gene_id) → 유전자 기호
  rna/mountain_sample_sheet.tsv   3112/3113/3114/3116 × SKB/SKM/SKW (12)
  rna/mountain_annotation.tsv     TRINITY gene → 유전자 기호 (토끼 단백질과 양방향 최고 점수 쌍)
  config_real.json                발현(+종 계통수) 단계용 설정, 절대경로

ID → 기호 변환
  - 토끼 ENSOCUG/ENSOCUP: Ensembl 토끼 GTF의 gene_name (없으면 ID 그대로, 대문자로 통일: 'asip' → 'ASIP')
  - 생쥐 ENSMUSG(눈덧신토끼 일부 contig): --mouse-gtf를 주면 생쥐 gene_name을 대문자로 사용
사용법:
  python tools/prepare_expression_inputs.py --data ~/asip_data/data \
      --rabbit-gtf ~/asip_data/reference/Oryctolagus_cuniculus.OryCun2.0.104.gtf.gz \
      [--mouse-gtf ~/asip_data/reference/Mus_musculus.GRCm39.104.gtf.gz] \
      --out-config ~/hare-asip-local/config_real.json
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import re
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

STAGE = {"SKB": "Brown", "SKM": "Intermediate", "SKW": "White"}


def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def read_gtf(path):
    """gene_id → gene_name(대문자), protein_id(버전 제거) → gene_id."""
    gname, prot = {}, {}
    rg = re.compile(r'gene_id "([^"]+)"')
    rn = re.compile(r'gene_name "([^"]+)"')
    rp = re.compile(r'protein_id "([^"]+)"')
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9:
                continue
            if f[2] == "gene":
                g = rg.search(f[8]).group(1)
                m = rn.search(f[8])
                gname[g] = m.group(1).upper() if m else ""
            elif f[2] == "CDS":
                m = rp.search(f[8])
                if m:
                    prot[m.group(1).split(".")[0]] = rg.search(f[8]).group(1)
    return gname, prot


def rsem_gene_ids(tar_path, member_pat):
    with tarfile.open(tar_path) as tf:
        names = [n for n in tf.getnames() if re.search(member_pat, n)]
        first = names[0]
        raw = tf.extractfile(first).read()
        df = pd.read_csv(io.BytesIO(raw), sep="\t", usecols=["gene_id"],
                         compression="gzip" if first.endswith(".gz") else None)
    return names, set(df.gene_id)


def snowshoe(data, rabbit, mouse, rna):
    tar = data / "Lep_ame_RSEM.out.genes.results.tar"
    names, rsem_ids = rsem_gene_ids(tar, r"\.genes\.results$")
    rows = []
    for n in sorted(names):
        base = Path(n).name
        m = re.match(r"([A-Z])_(Brown|Intermediate|White)\.", base)
        if not m:
            raise SystemExit(f"눈덧신토끼 파일 이름 형식이 예상과 다름: {base}")
        rows.append({"sample": f"SSH_{m.group(1)}_{m.group(2)}", "file": base,
                     "individual": f"SSH_{m.group(1)}", "stage": m.group(2)})
    pd.DataFrame(rows).to_csv(rna / "snowshoe_sample_sheet.tsv", sep="\t", index=False)

    # FASTA 머리줄: >comp15_c0_seq1 ENSMUSG...|ENSOCUG... contig8 → component별 ID 모으기
    comp_ids = defaultdict(Counter)
    with open(data / "Lep_ame_filtered_skin_transcriptome.fasta") as fh:
        for line in fh:
            if line[0] != ">":
                continue
            parts = line[1:].split()
            iso, ann = parts[0], (parts[1] if len(parts) > 1 else "")
            comp = re.sub(r"_seq\d+$", "", iso)
            for x in ann.split("|"):
                if x:
                    comp_ids[comp][x] += 1
    stats = Counter()
    out = []
    for comp, ids in comp_ids.items():
        rab = [i for i, _ in ids.most_common() if i.startswith("ENSOCUG")]
        mus = [i for i, _ in ids.most_common() if i.startswith("ENSMUSG")]
        sym, src = "", ""
        for g in rab:
            if rabbit[0].get(g):
                sym, src = rabbit[0][g], "rabbit_name"
                break
        if not sym and mouse:
            for g in mus:
                if mouse[0].get(g):
                    sym, src = mouse[0][g], "mouse_name"
                    break
        if not sym and rab:
            sym, src = rab[0], "rabbit_id_only"
        if not sym and mus:
            sym, src = mus[0], "mouse_id_only"
        stats[src or "none"] += 1
        out.append({"gene_id": comp, "symbol": sym, "source": src,
                    "ensembl_ids": "|".join(ids)})
    ann = pd.DataFrame(out)
    ann.to_csv(rna / "snowshoe_annotation.tsv", sep="\t", index=False)
    overlap = len(set(ann.gene_id) & rsem_ids) / max(1, len(rsem_ids))
    return {"samples": len(rows), "components": len(ann), "symbol_source": dict(stats),
            "rsem_gene_ids": len(rsem_ids), "rsem_ids_annotated_fraction": round(overlap, 3),
            "rsem_id_example": sorted(rsem_ids)[:2], "ASIP_components": ann[ann.symbol == "ASIP"].gene_id.tolist()}


def best_hits(path, key):
    """outfmt 6: 질의별 bitscore 최고 hit → (상대, bitscore, evalue)."""
    best = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 12:
                continue
            q, s, ev, bit = f[0], f[1], float(f[10]), float(f[11])
            if key == 1:
                q, s = s, q
            if q not in best or bit > best[q][1]:
                best[q] = (s, bit, ev)
    return best


def mountain(data, rabbit, rna, method="forward", max_evalue=1e-10):
    tar = data / "Lep_tim_RSEM_gene_and_isoform_results.tar"
    names, rsem_ids = rsem_gene_ids(tar, r"genes\.results(\.gz)?$")
    rows = []
    for n in sorted(names):
        base = Path(n).name
        m = re.match(r"(\d+)_(SK[BMW])_", base)
        if not m:
            raise SystemExit(f"고산토끼 파일 이름 형식이 예상과 다름: {base}")
        rows.append({"sample": f"MTH_{m.group(1)}_{STAGE[m.group(2)]}", "file": base,
                     "individual": f"MTH_{m.group(1)}", "stage": STAGE[m.group(2)]})
    pd.DataFrame(rows).to_csv(rna / "mountain_sample_sheet.tsv", sep="\t", index=False)

    fwd_f = data / "good.APT_transcriptome_trinity.Trinity_into_Oryctolagus_cuniculus.OryCun2.0.pep.all.1.blast"
    rev_f = data / "Oryctolagus_cuniculus.OryCun2.0.pep.all_into_good.APT_transcriptome_trinity.Trinity.2.blast"
    fwd = best_hits(fwd_f, 0)              # isoform → (protein, bit, evalue)
    rev = best_hits(rev_f, 0) if method == "rbh" else {}
    gene_votes = defaultdict(Counter)
    n_used = 0
    for iso, (prot, bit, ev) in fwd.items():
        if method == "rbh":
            ok = rev.get(prot, ("",))[0] == iso
        else:  # forward: 조각마다 최고 hit, E-value 기준. 같은 유전자의 여러 조각은 이름별로 합산됨
            ok = ev <= max_evalue
        if ok:
            n_used += 1
            gid = rabbit[1].get(prot.split(".")[0])
            gene = re.sub(r"_i\d+$", "", iso)
            if gid:
                gene_votes[gene][gid] += bit
    stats = Counter()
    out = []
    for gene, votes in gene_votes.items():
        gid = votes.most_common(1)[0][0]
        sym = rabbit[0].get(gid) or gid
        stats["rabbit_name" if rabbit[0].get(gid) else "rabbit_id_only"] += 1
        out.append({"gene_id": gene, "symbol": sym, "rabbit_gene_id": gid,
                    "n_candidate_genes": len(votes)})
    ann = pd.DataFrame(out)
    ann.to_csv(rna / "mountain_annotation.tsv", sep="\t", index=False)
    overlap = len(set(ann.gene_id) & rsem_ids) / max(1, len(rsem_ids))
    return {"samples": len(rows), "method": method, "max_evalue": max_evalue if method == "forward" else None,
            "isoforms_used": n_used, "annotated_genes": len(ann),
            "symbol_source": dict(stats), "rsem_gene_ids": len(rsem_ids),
            "rsem_ids_annotated_fraction": round(overlap, 3), "rsem_id_example": sorted(rsem_ids)[:2],
            "ASIP_genes": ann[ann.symbol == "ASIP"].gene_id.tolist()}


def tree_tips(path):
    txt = re.sub(r"\[[^\]]*\]", "", Path(path).read_text())
    return sorted(set(re.findall(r"[(,]\s*'?([A-Za-z][\w.\-]*)'?\s*(?=[:,)])", txt)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--rabbit-gtf", required=True)
    ap.add_argument("--mouse-gtf")
    ap.add_argument("--out-config", required=True)
    ap.add_argument("--mountain-method", choices=["forward", "rbh"], default="forward",
                    help="forward: 조각별 최고 hit(E-value≤기준, 기본) / rbh: 양방향 최고 점수 쌍(엄격)")
    ap.add_argument("--max-evalue", type=float, default=1e-10)
    a = ap.parse_args()
    data = Path(a.data).expanduser().resolve()
    root = data.parent
    rna = root / "rna"
    rna.mkdir(exist_ok=True)
    code_dir = Path(__file__).resolve().parents[1]
    print("토끼 GTF 읽는 중…")
    rabbit = read_gtf(Path(a.rabbit_gtf).expanduser())
    mouse = read_gtf(Path(a.mouse_gtf).expanduser()) if a.mouse_gtf else None
    rep = {"snowshoe": snowshoe(data, rabbit, mouse, rna), "mountain": mountain(data, rabbit, rna, a.mountain_method, a.max_evalue)}
    tre = data / "astral5.6.3_species_TCs5_gene_trees.tre"
    rep["species_tree_tips"] = tree_tips(tre) if tre.exists() else []

    common = {"focal_genes": ["ASIP"], "min_mean_count": 10, "n_perm": 10000,
              "stage_order": ["White", "Intermediate", "Brown"]}
    cfg = {
        "synthetic": False,
        "reference_build": "lep.i01 (OryCun2.0 coordinates)",
        "outdir": str(root / "results_expression"),
        "expression": {
            "gene_sets": str(code_dir / "resources" / "gene_sets.json"),
            "analyses": [
                dict(common, name="snowshoe_spring", label="눈덧신토끼 (White→Brown)",
                     sample_sheet=str(rna / "snowshoe_sample_sheet.tsv"),
                     rsem_tar=str(data / "Lep_ame_RSEM.out.genes.results.tar"),
                     annotation=str(rna / "snowshoe_annotation.tsv"), contrast=["White", "Brown"]),
                dict(common, name="mountain_autumn_all4", label="고산토끼 4개체 (Brown→White)",
                     sample_sheet=str(rna / "mountain_sample_sheet.tsv"),
                     rsem_tar=str(data / "Lep_tim_RSEM_gene_and_isoform_results.tar"),
                     annotation=str(rna / "mountain_annotation.tsv"), contrast=["Brown", "White"],
                     stage_order=["Brown", "Intermediate", "White"]),
            ]},
    }
    if rep["species_tree_tips"]:
        cfg["species_tree"] = {"newick": str(tre), "keep_taxa": rep["species_tree_tips"],
                               "outgroup": "", "rename": {},
                               "phenotypes": str(root / "metadata" / "species_phenotype.tsv"),
                               "source_note": "기준 종 계통수: Ferreira et al. Dryad bzkh18967 ASTRAL (재추정 아님)"}
    Path(a.out_config).expanduser().write_text(json.dumps(cfg, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(rep, ensure_ascii=False, indent=2))
    print(f"\n→ {rna}/ 에 sample sheet·annotation 4개, 설정: {a.out_config}")


if __name__ == "__main__":
    main()
