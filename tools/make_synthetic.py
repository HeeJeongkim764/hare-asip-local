#!/usr/bin/env python3
"""파이프라인 검증용 합성 데이터 생성기 — 생물학적 데이터가 아님.

심어 둔 정답(파이프라인이 되찾아야 하는 것):
  DNA  : 1,000,001–1,210,000 bp(210 kb) 구간에서 겨울 갈색형 눈덧신토끼 haplotype이
         검은꼬리잭토끼 계통에서 온 것으로 설정(유입 모사). SSH_W3는 갈색형 haplotype 1개를 가진 이형접합.
         → 이 구간에서 dXY(SSH_brown,BTJ) 감소, fd>0, NJ 나무에서 갈색형+BTJ 묶임.
         구간 밖은 종 관계((SSH_white,SSH_brown),BTJ),OUT.
         BTJ2는 평균 깊이 8×(저심도), 반복서열 모사 구간 4곳은 깊이가 3배(최대 깊이 필터 대상).
  RNA  : 5개체×3단계. early→late log2FC 정답: ASIP +2.5, hair_keratin +1.5, cell_cycle +1.2,
         pigmentation +1.0, 나머지 유전자 평균 0.
사용법: python tools/make_synthetic.py --out synthetic
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import tarfile
from pathlib import Path

import numpy as np

SAMPLES = ["SSH_W1", "SSH_W2", "SSH_W3", "SSH_B1", "SSH_B2", "SSH_B3", "BTJ1", "BTJ2", "OCU1"]
CHROM, LENGTH = "chr4_synth", 2_000_000
TRACT = (1_000_001, 1_210_000)
REGIONS = [("flank_left", 880_000, 980_000), ("ASIP_candidate_regulatory", 1_060_000, 1_100_000),
           ("ASIP_coding", 1_140_000, 1_146_000), ("flank_right", 1_250_000, 1_350_000)]  # BED 0-based
REPEATS = [(300_000, 308_000), (1_290_000, 1_298_000), (1_600_000, 1_608_000), (1_820_000, 1_828_000)]
MEAN_DP = np.array([15, 15, 15, 15, 15, 15, 15, 8, 12])


def simulate_haplotypes(rng, pos):
    n = len(pos)
    H = np.zeros((n, 18), np.int8)
    ssh, btj, out = np.arange(0, 12), np.arange(12, 16), np.arange(16, 18)
    brown_haps = np.array([5, 6, 7, 8, 9, 10, 11])  # SSH_W3 한쪽 + SSH_B1–B3 양쪽
    white_haps = np.setdiff1d(ssh, brown_haps)
    lep = np.arange(0, 16)
    in_tract = (pos >= TRACT[0]) & (pos <= TRACT[1])
    coding = (pos > REGIONS[2][1]) & (pos <= REGIONS[2][2])
    rate = np.where(coding, 0.3, 1.0)
    u = rng.random(n) / rate
    probs = [("out", .018), ("lep", .008), ("ssh", .004), ("btj", .004), ("poly_ssh", .004),
             ("poly_btj", .003), ("ils", .0015), ("poly_out", .001), ("brown_priv", .0008)]
    edges = np.cumsum([p for _, p in probs])
    ev = np.searchsorted(edges, u)  # len(probs) → 돌연변이 없음
    freq = rng.uniform(0.1, 0.9, n)
    R = rng.random((n, 18))

    def setm(mask, haps, subset=False):
        idx = np.where(mask)[0]
        if not len(idx):
            return
        sub = H[np.ix_(idx, haps)]
        if subset:
            sub[:] = (R[np.ix_(idx, haps)] < freq[idx, None]).astype(np.int8)
        else:
            sub[:] = 1
        H[np.ix_(idx, haps)] = sub

    name = {k: i for i, (k, _) in enumerate(probs)}
    setm(ev == name["out"], out)
    setm(ev == name["lep"], lep)
    setm((ev == name["ssh"]) & ~in_tract, ssh)
    setm((ev == name["ssh"]) & in_tract, white_haps)
    setm((ev == name["btj"]) & ~in_tract, btj)
    setm((ev == name["btj"]) & in_tract, np.concatenate([btj, brown_haps]))
    setm((ev == name["poly_ssh"]) & ~in_tract, ssh, True)
    setm((ev == name["poly_ssh"]) & in_tract, white_haps, True)
    setm(ev == name["poly_btj"], btj, True)
    setm(ev == name["ils"], lep, True)
    setm(ev == name["poly_out"], out, True)
    setm((ev == name["brown_priv"]) & in_tract, brown_haps)
    return H


def write_vcf(path, rng):
    bases = np.array(list("ACGT"))
    with gzip.open(path, "wt", compresslevel=3) as fh:
        fh.write("##fileformat=VCFv4.2\n##source=make_synthetic.py (SYNTHETIC TEST DATA)\n")
        fh.write(f"##contig=<ID={CHROM},length={LENGTH}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
        fh.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES) + "\n")
        step = 200_000
        gtstr = np.array(["0/0", "0/1", "1/1"])
        for s0 in range(1, LENGTH + 1, step):
            pos = np.arange(s0, min(s0 + step, LENGTH + 1))
            n = len(pos)
            H = simulate_haplotypes(rng, pos)
            G = H[:, 0::2] + H[:, 1::2]
            rep = np.zeros(n, bool)
            for a, b in REPEATS:
                rep |= (pos > a) & (pos <= b)
            lam = MEAN_DP[None, :] * np.where(rep, 3.0, 1.0)[:, None]
            DP = rng.poisson(lam)
            low = DP < 5
            err = low & (G == 1) & (rng.random(G.shape) < 0.4)  # 저심도 이형접합 → 동형 오호출
            G = np.where(err, 0, G)
            miss = rng.random(G.shape) < 0.02
            GQ = np.where(low, 10, 40)
            ref = bases[rng.integers(0, 4, n)]
            alt = bases[(np.searchsorted(bases, ref) + rng.integers(1, 4, n)) % 4]
            var = (G[:, :] > 0).any(1)
            lowq = var & (rng.random(n) < 0.01)
            lines = []
            for i in range(n):
                if var[i]:
                    a, q = alt[i], ("15" if lowq[i] else "60")
                else:
                    a, q = ".", "."
                cells = ["./.:0:0" if miss[i, j] else f"{gtstr[G[i, j]]}:{DP[i, j]}:{GQ[i, j]}"
                         for j in range(9)]
                lines.append(f"{CHROM}\t{pos[i]}\t.\t{ref[i]}\t{a}\t{q}\tPASS\t.\tGT:DP:GQ\t" + "\t".join(cells))
                if i % 5000 == 2500:  # 같은 위치의 인델 레코드(건너뛰어야 함)
                    lines.append(f"{CHROM}\t{pos[i]}\t.\t{ref[i]}T\t{ref[i]}\t50\tPASS\t.\tGT:DP:GQ\t"
                                 + "\t".join(["0/1:15:40"] * 9))
            fh.write("\n".join(lines) + "\n")


def write_rna(outdir, rng):
    sets = json.loads((Path(__file__).resolve().parents[1] / "resources" / "gene_sets.json").read_text())
    effects = {"hair_keratin": 1.5, "cell_cycle_proliferation": 1.2, "pigmentation": 1.0}
    genes, eff = [], []
    for k, v in sets.items():
        if k.startswith("_"):
            continue
        for g in v:
            if g.startswith("prefix:"):
                for j in range(1, 13):
                    genes.append(f"{g.split(':')[1]}{j}-1")
                    eff.append(effects.get(k, 0.0))
            else:
                genes.append(g)
                eff.append(effects.get(k, 0.0))
    filler = [f"GENE{i:04d}" for i in range(4000)]
    fe = np.where(rng.random(4000) < 0.9, rng.normal(0, 0.4, 4000), rng.normal(0, 1.5, 4000))
    genes += filler + ["ASIP"]
    eff = np.array(eff + list(fe) + [2.5])
    G = len(genes)
    base = rng.lognormal(5, 1.8, G)
    base[-1] = 120.0  # ASIP: 중간 발현
    inds = [f"hare{i}" for i in range(1, 6)]
    stages = {"early": 0.0, "mid": 0.5, "late": 1.0}
    contigs, annot = [], []
    for gi, g in enumerate(genes):
        k = 2 if g == "ASIP" else 1
        for c in range(k):
            cid = f"TRINITY_DN{gi}_c{c}_g1"
            contigs.append((cid, gi, 0.7 if (k == 2 and c == 0) else (0.3 if k == 2 else 1.0)))
            annotated = (not g.startswith("GENE")) or rng.random() < 0.75
            annot.append((cid, g if annotated else ""))
    length = rng.integers(500, 4000, len(contigs))
    rows = []
    sheet = ["sample\tfile\tindividual\tstage"]
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tf:
        for ind in inds:
            ind_eff = rng.normal(0, 0.3, G)
            asip_ind = rng.normal(0, 0.5)
            lib = rng.uniform(0.7, 1.3)
            for st, w in stages.items():
                mu = base * lib * 2 ** (ind_eff + w * (eff + np.r_[np.zeros(G - 1), asip_ind]))
                disp = 0.05
                lam = rng.gamma(1 / disp, mu * disp)
                cnt_gene = rng.poisson(lam)
                cnt = np.array([cnt_gene[gi] * fr for _, gi, fr in contigs])
                rpk = cnt / length
                tpm = rpk / rpk.sum() * 1e6
                name = f"{ind}_{st}.genes.results"
                txt = "gene_id\ttranscript_id(s)\tlength\teffective_length\texpected_count\tTPM\tFPKM\n" + "".join(
                    f"{cid}\t{cid}_i1\t{L}\t{L - 150}\t{c:.2f}\t{t:.2f}\t{t * 0.8:.2f}\n"
                    for (cid, _, _), L, c, t in zip(contigs, length, cnt, tpm))
                data = txt.encode()
                ti = tarfile.TarInfo(f"Lep_ame_RSEM.out.genes.results/{name}")
                ti.size = len(data)
                tf.addfile(ti, io.BytesIO(data))
                sheet.append(f"{ind}_{st}\t{name}\t{ind}\t{st}")
    (outdir / "rna").mkdir(parents=True, exist_ok=True)
    (outdir / "rna" / "rsem_synthetic.tar").write_bytes(buf.getvalue())
    (outdir / "rna" / "sample_sheet.tsv").write_text("\n".join(sheet) + "\n")
    (outdir / "rna" / "annotation.tsv").write_text(
        "gene_id\tsymbol\n" + "".join(f"{c}\t{s}\n" for c, s in annot))


def write_metadata(outdir):
    md = outdir / "metadata"
    md.mkdir(parents=True, exist_ok=True)
    head = ["sample_id", "individual_id", "species", "population", "location", "winter_colour",
            "phenotype_evidence", "collection_season", "biosample", "bioproject", "run_accession",
            "library_strategy", "sequencing_depth", "reference_build", "dna_rna_link", "source", "inclusion",
            "exclusion_reason"]
    rows = []
    def add(sid, ind, sp, colour, evid, run, strat="WGS", inc="yes", why="", depth="15"):
        rows.append([sid, ind, sp, "synthetic_pop", "NA", colour, evid, "winter", f"SYN_BS_{ind}", "SYNTH",
                     run, strat, depth, "synthetic_ref_v1", "none", "make_synthetic.py", inc, why])
    for k in (1, 2, 3):
        add(f"SSH_W{k}", f"ind_W{k}", "Lepus americanus", "white", "합성: 겨울 사진 기록 가정", f"SYN_RUN_W{k}a")
    add("SSH_W1", "ind_W1", "Lepus americanus", "white", "합성: 겨울 사진 기록 가정", "SYN_RUN_W1b")  # 같은 개체 2번째 Run
    for k in (1, 2, 3):
        add(f"SSH_B{k}", f"ind_B{k}", "Lepus americanus", "brown", "합성: 겨울 사진 기록 가정", f"SYN_RUN_B{k}")
    add("BTJ1", "ind_J1", "Lepus californicus", "non-white", "종 특성(겨울 털색 변화 없음)", "SYN_RUN_J1")
    add("BTJ2", "ind_J2", "Lepus californicus", "non-white", "종 특성(겨울 털색 변화 없음)", "SYN_RUN_J2", depth="8")
    add("OCU1", "ind_O1", "Oryctolagus cuniculus", "non-white", "외군", "SYN_RUN_O1", depth="12")
    add("SSH_X", "ind_X", "Lepus americanus", "unknown", "", "SYN_RUN_X", inc="no", why="겨울 털색 기록 없음")
    add("SSH_E", "ind_E", "Lepus americanus", "white", "합성", "SYN_RUN_E", strat="WXS", inc="no",
        why="exome: 비코딩 조절 영역 분석 불가")
    (md / "sample_manifest.tsv").write_text("\t".join(head) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    # ASTRAL처럼 뿌리 없이 쓴 나무 + 분석에서 빼는 taxon(LEPX) 포함
    (md / "species_tree.nwk").write_text(
        "(OCU:2.0,IBH:1.1,(LEPX:0.9,(MTH:1.0,(SSH:1.2,BTJ:0.8)0.97:0.4)1:0.3)0.62:0.2);\n")
    (md / "species_phenotype.tsv").write_text(
        "taxon\twinter_colour\nSSH\t다형(흰색/갈색)\nBTJ\t흰색화 없음\nMTH\t다형(흰색/회색)\nIBH\t흰색화 없음\n"
        "OCU\t외군\n")
    rg = outdir / "regions"
    rg.mkdir(parents=True, exist_ok=True)
    (rg / "asip_regions.bed").write_text("# BED: 0-based half-open\n" + "".join(
        f"{CHROM}\t{s}\t{e}\t{n}\n" for n, s, e in REGIONS))


def write_config(outdir):
    cfg = {
        "synthetic": True,
        "reference_build": "synthetic_ref_v1",
        "outdir": "results",
        "manifest": "metadata/sample_manifest.tsv",
        "populations": {
            "SSH_white": {"species": "Lepus americanus", "winter_colour": "white"},
            "SSH_brown": {"species": "Lepus americanus", "winter_colour": "brown"},
            "BTJ": {"species": "Lepus californicus"},
            "OUT": {"species": "Oryctolagus cuniculus"}},
        "core_groups": ["SSH_white", "SSH_brown", "BTJ"],
        "min_individuals": 2,
        "species_tree": {"newick": "metadata/species_tree.nwk", "keep_taxa": ["SSH", "BTJ", "MTH", "IBH", "OCU"],
                         "outgroup": "OCU", "phenotypes": "metadata/species_phenotype.tsv",
                         "source_note": "합성 나무(형식 검증용). 실제 분석에서는 Dryad bzkh18967 ASTRAL 나무를 그대로 사용"},
        "dna": {
            "vcf": "data/synthetic_allsites.vcf.gz", "chrom": CHROM, "start": 1, "end": None,
            "filters": {"min_dp": 5, "max_dp": "auto", "max_dp_factor": 2.0, "min_gq": 20, "min_qual": 30},
            "min_alleles_per_pop": 2,
            "pairs": [["SSH_brown", "BTJ"], ["SSH_white", "BTJ"], ["SSH_white", "SSH_brown"]],
            "abba": {"P1": "SSH_white", "P2": "SSH_brown", "P3": "BTJ", "O": "OUT"},
            "outgroup_pop": "OUT",
            "step": 10000, "window": 20000, "alt_windows": [10000, 50000],
            "regions_bed": "regions/asip_regions.bed",
            "focal_region": "ASIP_candidate_regulatory",
            "min_callable_fraction_focal": 0.5,
            "background": {"numerator": ["SSH_brown", "BTJ"], "denominator": ["SSH_white", "BTJ"],
                           "exclude_buffer": 300000, "callable_tolerance": 0.1, "n_max": 500, "seed": 20261204},
            "jackknife_block": 100000, "min_abba_sites": 20,
            "min_informative_sites_tree": 20, "nj_bootstrap": 200, "bootstrap_block": 1000, "seed": 20261204,
            "iqtree": "iqtree2"},
        "expression": {
            "gene_sets": "../resources/gene_sets.json",
            "analyses": [
                {"name": "synthetic_main", "label": "합성 5개체", "sample_sheet": "rna/sample_sheet.tsv",
                 "rsem_tar": "rna/rsem_synthetic.tar", "annotation": "rna/annotation.tsv",
                 "contrast": ["early", "late"], "stage_order": ["early", "mid", "late"],
                 "focal_genes": ["ASIP"], "min_mean_count": 10, "n_perm": 10000},
                {"name": "synthetic_drop_hare3", "label": "민감도: hare3 제외",
                 "sample_sheet": "rna/sample_sheet.tsv", "rsem_tar": "rna/rsem_synthetic.tar",
                 "annotation": "rna/annotation.tsv", "contrast": ["early", "late"],
                 "stage_order": ["early", "mid", "late"], "exclude_individuals": ["hare3"],
                 "focal_genes": ["ASIP"], "min_mean_count": 10, "n_perm": 10000}]},
    }
    (outdir / "config.json").write_text(json.dumps(cfg, ensure_ascii=False, indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="synthetic")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    out = Path(a.out)
    (out / "data").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    write_metadata(out)
    write_config(out)
    write_rna(out, rng)
    write_vcf(out / "data" / "synthetic_allsites.vcf.gz", rng)
    print(f"합성 데이터 생성 완료 → {out}/ (config.json으로 run_asip.py 실행)")


if __name__ == "__main__":
    main()
