#!/usr/bin/env python3
"""ASIP 국소 진화사 분석 실행기.

사용법:
    python run_asip.py --config config.json                 # 전체 단계
    python run_asip.py --config config.json --steps manifest,dna
단계: manifest(STEP1) · tree(STEP2) · dna(STEP3–5) · expression(STEP6). 마지막에 summary.md를 쓴다.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from asip import expression as E
from asip import manifest as M
from asip import plots as P
from asip import popgen as G
from asip import trees as T
from asip import vcf as V

IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("CG"): "S", frozenset("AT"): "W",
         frozenset("GT"): "K", frozenset("AC"): "M"}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def resolve(base, p):
    return None if p in (None, "") else (Path(p) if Path(p).is_absolute() else base / p)


# ---------------------------------------------------------------- STEP 1
def step_manifest(cfg, base, out, state):
    d = cfg["dna"]
    vcf_path = resolve(base, d["vcf"])
    vcf_samples = V.read_samples(vcf_path)
    df = M.load_manifest(resolve(base, cfg["manifest"]))
    pops, counts, issues, gates = M.validate(
        df, vcf_samples, cfg["populations"], cfg["core_groups"], cfg.get("min_individuals", 2),
        cfg["reference_build"])
    issues.to_csv(out / "tables" / "manifest_issues.tsv", sep="\t", index=False)
    pd.DataFrame([{"population": k, "n_individuals": v, "samples": ",".join(pops[k])}
                  for k, v in counts.items()]).to_csv(out / "tables" / "population_membership.tsv",
                                                      sep="\t", index=False)
    state["pops"] = pops
    state["gates"].update(gates)
    state["manifest"] = {"n_rows": len(df), "n_included_rows": int((df.inclusion == "yes").sum()),
                         "n_individuals_included": int(df[df.inclusion == "yes"].individual_id.nunique()),
                         "issues": issues.level.value_counts().to_dict(), "populations": counts}
    log(f"manifest: 집단 구성 {counts}; 문제 {state['manifest']['issues']}")


# ---------------------------------------------------------------- STEP 2
def step_tree(cfg, base, out, state):
    st = cfg["species_tree"]
    text = resolve(base, st["newick"]).read_text()
    tree = T.parse_newick(text)
    tips_all = tree.tips()
    keep = st.get("keep_taxa") or tips_all
    missing = [k for k in keep if k not in tips_all]
    tree = T.prune(tree, [k for k in keep if k in tips_all])
    if st.get("outgroup"):
        tree = T.reroot(tree, st["outgroup"])
    tree = T.rename(tree, st.get("rename", {}))
    (out / "trees" / "species_tree_pruned.nwk").write_text(T.to_newick(tree))
    phen = pd.read_csv(resolve(base, st["phenotypes"]), sep="\t", dtype=str)
    pmap = dict(zip(phen.taxon, phen.winter_colour))
    tipnames = tree.tips()
    phen_tips = {t: pmap.get(t, "기록 없음") for t in tipnames}
    supports = [n.support for n, _ in T.clades(tree) if n.support is not None]
    P.fig1_species_tree(tree, phen_tips, out / "figures" / "fig1_species_tree.png", state["synthetic"],
                        st.get("source_note", "기준 종 계통수: 기존 공개 연구에서 가져옴(재추정 아님)"))
    state["gates"]["G4_independent_species_tree"] = {
        "pass": len(missing) == 0 and len(tipnames) >= 3,
        "detail": {"taxa_kept": tipnames, "missing_requested": missing},
        "rule": "ASIP과 독립적으로 추정된 다유전자 종 계통수에 필요한 taxon이 모두 있음"}
    state["species_tree"] = {"newick": T.to_newick(tree), "min_support": min(supports) if supports else None,
                             "phenotypes": phen_tips}
    log(f"종 계통수: {T.to_newick(tree)}")


# ---------------------------------------------------------------- STEP 3–5
def read_regions(path, chrom):
    reg = pd.read_csv(path, sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3],
                      names=["chrom", "start0", "end", "name"])
    bad = reg[reg.chrom != chrom]
    if len(bad):
        raise ValueError(f"regions BED의 염색체가 분석 염색체({chrom})와 다름: {bad.name.tolist()}")
    reg["start1"] = reg.start0 + 1  # BED 0-based half-open → 1-based closed
    reg["end1"] = reg.end
    return reg


def contig_length(path, chrom):
    with V.open_text(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            if line.startswith(f"##contig=<ID={chrom},"):
                for kv in line.strip()[10:-1].split(","):
                    if kv.startswith("length="):
                        return int(kv[7:])
    return None


def write_phylip(path, names, gt, ref, alt):
    cols = []
    for j in range(gt.shape[1]):
        g = gt[:, j]
        het = np.array([IUPAC.get(frozenset((r, a)), "N") for r, a in zip(ref, alt)])
        seq = np.where(g == 0, ref, np.where(g == 2, alt, np.where(g == 1, het, "N")))
        cols.append("".join(seq))
    with open(path, "w") as fh:
        fh.write(f"{len(names)} {gt.shape[0]}\n")
        for nm, s in zip(names, cols):
            fh.write(f"{nm}  {s}\n")


def step_dna(cfg, base, out, state):
    d = cfg["dna"]
    vcf_path = resolve(base, d["vcf"])
    samples = V.read_samples(vcf_path)
    pops = state.get("pops") or d["populations"]
    order = list(cfg["populations"].keys()) if "populations" in cfg else list(pops)
    pops = {p: pops[p] for p in order if p in pops and len(pops[p])}
    excl = set(d.get("exclude_samples", []))
    if excl:
        pops = {p: [s for s in v if s not in excl] for p, v in pops.items()}
        pops = {p: v for p, v in pops.items() if v}
        state["excluded_samples"] = sorted(excl)
        log(f"제외 개체: {sorted(excl)} → 집단 구성 { {p: len(v) for p, v in pops.items()} }")
    state["pops_used"] = pops
    pidx = {p: [samples.index(s) for s in v] for p, v in pops.items()}
    pairs = [tuple(x) for x in d["pairs"]]
    abba = d.get("abba")
    if abba and not all(abba[r] in pidx for r in ("P1", "P2", "P3", "O")):
        log("ABBA-BABA 역할 집단 중 비어 있는 것이 있어 D/fd를 건너뜀")
        abba = None
    chrom = d["chrom"]
    start = d.get("start", 1)
    end = d.get("end") or contig_length(vcf_path, chrom)
    if end is None:
        raise ValueError("dna.end를 지정하거나 VCF 헤더에 ##contig 길이가 있어야 합니다")
    step, window = d.get("step", 10000), d.get("window", 20000)
    regions = read_regions(resolve(base, d["regions_bed"]), chrom)
    f = d.get("filters", {})
    acc = G.BinAccumulator(start, end, step)
    collect = {r.name: {"pos": [], "gt": [], "ref": [], "alt": []} for r in regions.itertuples()}
    skipped = Counter()
    max_dp = f.get("max_dp")
    dpm = f.get("dp_median")  # 개체별 깊이 중앙값: dict 또는 TSV(sample, median) 경로 — 염색체 전체에서 뽑은 값
    if max_dp in (None, "auto") and dpm:
        if isinstance(dpm, str):
            t = pd.read_csv(resolve(base, dpm), sep="\t", header=None, names=["s", "m"], dtype={"s": str})
            dpm = dict(zip(t.s, t.m.astype(float)))
        med = np.array([float(dpm.get(s, np.nan)) for s in samples])
        max_dp = np.where(np.isnan(med), np.inf, med * f.get("max_dp_factor", 2.0))
        state["dp_median"] = {s: float(m) for s, m in zip(samples, med)}
        state["max_dp"] = {s: float(m) for s, m in zip(samples, max_dp)}
        state["dp_median_source"] = "염색체 전체 표본 구간"
        log(f"깊이 상한(개체별 중앙값×{f.get('max_dp_factor', 2.0)}): {state['max_dp']}")
    used = sorted({i for v in pidx.values() for i in v})
    n_sites = 0
    for k, ch in enumerate(V.iter_chunks(vcf_path, chrom, start, end, skipped=skipped)):
        if k == 0 and isinstance(max_dp, (type(None), str)):
            dp = np.where((ch["gt"] >= 0) & (ch["dp"] > 0), ch["dp"], np.nan)
            med = np.nanmedian(dp, axis=0)
            max_dp = np.where(np.isnan(med), np.inf, med * f.get("max_dp_factor", 2.0))
            state["dp_median"] = {s: float(m) for s, m in zip(samples, med)}
            state["max_dp"] = {s: float(m) for s, m in zip(samples, max_dp)}
            state["dp_median_source"] = "첫 chunk(경고: 염색체 앞부분만 반영)"
        gtf = V.callable_genotypes(ch, f.get("min_dp", 5), max_dp, f.get("min_gq", 20), f.get("min_qual", 0),
                                   f.get("require_gq", False))
        s = G.site_stats(gtf, pidx, pairs, abba, d.get("min_alleles_per_pop", 2))
        acc.add(ch["pos"], s)
        for r in regions.itertuples():
            msk = (ch["pos"] >= r.start1) & (ch["pos"] <= r.end1)
            if msk.any():
                c = collect[r.name]
                c["pos"].append(ch["pos"][msk])
                c["gt"].append(gtf[msk][:, used])
                c["ref"].append(ch["ref"][msk])
                c["alt"].append(ch["alt"][msk])
        n_sites += len(ch["pos"])
    log(f"VCF {n_sites:,} 위치 처리 (건너뜀: {dict(skipped)})")
    state["vcf"] = {"sites_used": n_sites, "skipped": dict(skipped), "scan": [chrom, start, end]}

    # 창 테이블
    win_tables = {}
    for w in [window] + list(d.get("alt_windows", [])):
        ws = acc.windows(w)
        summ = G.summarize(ws, pidx, pairs, abba, length=w, min_abba_sites=d.get("min_abba_sites", 20))
        df = pd.DataFrame({"chrom": chrom, "start": ws["start"], "end": ws["end"], **summ})
        df.insert(0, "reference_build", cfg["reference_build"])
        df.to_csv(out / "tables" / f"divergence_windows_{w // 1000}kb.tsv", sep="\t", index=False,
                  float_format="%.6g")
        win_tables[w] = df

    # 구간별 통계 + 거리 나무
    used_names = [samples[i] for i in used]
    sample_group = {s: p for p, v in pops.items() for s in v}
    sub_pidx = {p: [used_names.index(s) for s in v] for p, v in pops.items()}
    out_sample = pops[d.get("outgroup_pop", "OUT")][0]
    region_rows, region_trees, sample_callable = [], {}, []
    min_inf = d.get("min_informative_sites_tree", 20)
    for r in regions.itertuples():
        c = collect[r.name]
        L = r.end1 - r.start1 + 1
        if not c["pos"]:
            region_rows.append({"region_id": r.name, "start1": r.start1, "end1": r.end1, "length": L,
                                "exclusion_reason": "VCF에 위치 없음"})
            region_trees[r.name] = {"tree": None, "reason": "위치 없음"}
            continue
        pos = np.concatenate(c["pos"])
        gt = np.vstack(c["gt"])
        ref, alt = np.concatenate(c["ref"]), np.concatenate(c["alt"])
        s = G.site_stats(gt, sub_pidx, pairs, abba, d.get("min_alleles_per_pop", 2))
        sums = {k: v.sum() for k, v in s.items()}
        summ = G.summarize(sums, sub_pidx, pairs, abba, length=L, min_abba_sites=d.get("min_abba_sites", 20))
        row = {"region_id": r.name, "reference_build": cfg["reference_build"], "chrom": chrom,
               "start1": r.start1, "end1": r.end1, "length": L, "taxa": len(used_names),
               **{k: float(v) for k, v in summ.items()}}
        if abba:
            row["fd_status"] = G.fd_status(float(summ["D_raw"]), float(summ["fd_den"]),
                                           float(summ["abba_baba_sites"]), d.get("min_abba_sites", 20))
        # 같은 위치에서 비교: (가) 모든 집단이 호출된 위치, (나) 모든 개체가 호출된 위치
        for tag, msk in (("common", s["callable_all"] > 0), ("allind", (gt >= 0).all(axis=1))):
            row[f"n_sites_{tag}"] = int(msk.sum())
            for a_, b_ in pairs:
                k = G.pair_key(a_, b_)
                dd_, cc_ = s[f"dxy_d_{k}"][msk].sum(), s[f"dxy_c_{k}"][msk].sum()
                row[f"dxy{tag}_{k}"] = float(dd_ / cc_) if cc_ > 0 else np.nan
        called_frac = (gt >= 0).sum(axis=0) / L
        for nm, fr_ in zip(used_names, called_frac):
            sample_callable.append({"region_id": r.name, "sample": nm, "group": sample_group.get(nm, ""),
                                    "called_fraction": float(fr_)})
        phy = out / "trees" / f"{r.name}.phy"
        write_phylip(phy, used_names, gt, ref, alt)
        info = {"informative": int(summ["informative_sites"]), "callable_bp": int(summ["callable_bp"])}
        if summ["informative_sites"] < min_inf:
            info.update(tree=None, reason=f"정보 위치 {int(summ['informative_sites'])} < {min_inf}")
            row["tree_status"] = "unresolved"
        else:
            Dblk, Cblk = G.individual_distance_blocks(gt, pos, d.get("bootstrap_block", 1000))
            tree, dist, nrep = T.nj_tree_with_support(Dblk, Cblk, used_names, out_sample,
                                                     d.get("nj_bootstrap", 200), d.get("seed", 20261204))
            (out / "trees" / f"{r.name}_NJ.nwk").write_text(T.to_newick(tree))
            pd.DataFrame(dist, index=used_names, columns=used_names).to_csv(
                out / "tables" / f"distance_{r.name}.tsv", sep="\t", float_format="%.6g")
            info["tree"] = tree
            row["tree_status"] = "NJ"
            row["nj_newick"] = T.to_newick(tree)
            row["bootstrap_reps"] = nrep
            iq = shutil.which(d.get("iqtree", "iqtree2"))
            if iq:
                cmd = [iq, "-s", str(phy), "-m", "MFP", "-B", "1000", "-alrt", "1000", "-o", out_sample,
                       "-T", "AUTO", "--prefix", str(out / "trees" / f"{r.name}_iqtree"), "-redo", "--quiet"]
                subprocess.run(cmd, check=False)
                row["iqtree_cmd"] = " ".join(cmd)
            else:
                row["iqtree_cmd"] = "IQ-TREE2 없음 → 서버에서: iqtree2 -s " + phy.name + \
                                    f" -m MFP -B 1000 -alrt 1000 -o {out_sample}"
        region_trees[r.name] = info
        region_rows.append(row)
    reg_df = pd.DataFrame(region_rows)
    reg_df.to_csv(out / "tables" / "window_qc_regions.tsv", sep="\t", index=False, float_format="%.6g")
    sc = pd.DataFrame(sample_callable)
    if len(sc):
        sc.to_csv(out / "tables" / "region_sample_callable.tsv", sep="\t", index=False, float_format="%.4g")
        state["region_sample_callable"] = sc.pivot(index="region_id", columns="sample",
                                                   values="called_fraction").round(3).to_dict("index")
        state["region_group_callable"] = sc.groupby(["region_id", "group"]).called_fraction.mean().unstack() \
            .round(3).to_dict("index")
    P.fig2_region_trees(region_trees, sample_group, list(pops), out / "figures" / "fig2_region_trees.png",
                        state["synthetic"])

    # G2 + 배경 비교
    focal = d["focal_region"]
    fr = reg_df.set_index("region_id").loc[focal]
    g2_frac = d.get("min_callable_fraction_focal", 0.5)
    state["gates"]["G2_callable_focal"] = {
        "pass": bool(fr["callable_fraction"] >= g2_frac and fr["informative_sites"] >= min_inf),
        "detail": {"callable_fraction": float(fr["callable_fraction"]),
                   "informative_sites": int(fr["informative_sites"])},
        "rule": f"관심 구간 공통 callable ≥ {g2_frac:.0%}, 정보 위치 ≥ {min_inf}"}
    bgc = d.get("background", {})
    num, den = bgc.get("numerator", list(pairs[0])), bgc.get("denominator", list(pairs[1]))
    kn, kd = G.pair_key(*num), G.pair_key(*den)
    L = int(fr["length"])
    kb = max(1, round(L / step))
    nov = acc.nonoverlap(kb * step)
    ns = G.summarize(nov, pidx, pairs, abba, length=kb * step)
    buf = bgc.get("exclude_buffer", 500000)
    lo, hi = fr["start1"] - buf, fr["end1"] + buf
    far = (nov["end"] < lo) | (nov["start"] > hi)
    tol = bgc.get("callable_tolerance", 0.1)
    near = np.abs(ns["callable_fraction"] - fr["callable_fraction"]) <= tol
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = ns[f"dxy_{kn}"] / ns[f"dxy_{kd}"]
    ok = far & near & np.isfinite(ratio)
    idx = np.where(ok)[0]
    nmax = bgc.get("n_max", 500)
    if len(idx) > nmax:
        idx = np.sort(np.random.default_rng(bgc.get("seed", 20261204)).choice(idx, nmax, replace=False))
    focal_ratio = fr[f"dxy_{kn}"] / fr[f"dxy_{kd}"]
    bg = ratio[idx]
    bg_dxy = ns[f"dxy_{kn}"][idx]
    pd.DataFrame({"start": nov["start"][idx], "end": nov["end"][idx],
                  "callable_fraction": ns["callable_fraction"][idx], f"dxy_{kn}": bg_dxy,
                  f"dxy_{kd}": ns[f"dxy_{kd}"][idx], "ratio": bg}).to_csv(
        out / "tables" / "background_windows.tsv", sep="\t", index=False, float_format="%.6g")
    bginfo = {
        "metric": f"dXY({num[0]},{num[1]}) / dXY({den[0]},{den[1]})",
        "focal_ratio": float(focal_ratio), "n_background": int(len(bg)),
        "background_median": float(np.median(bg)) if len(bg) else None,
        "percentile_ratio": float((bg <= focal_ratio).mean() * 100) if len(bg) else None,
        "focal_dxy_num": float(fr[f"dxy_{kn}"]),
        "percentile_dxy_num": float((bg_dxy <= fr[f"dxy_{kn}"]).mean() * 100) if len(bg) else None,
        "background_window_bp": kb * step, "note": "경험적 백분위이며 p값이 아님",
        "rule": (f"겹치지 않는 고정 {kb * step:,} bp 창, 관심 구간 ±{buf:,} bp 제외, 공통 callable 이 관심 구간"
                 f"({fr['callable_fraction']:.2f}) ±{tol} 안, dXY 비가 유한한 창; 후보 {int(ok.sum())}개"
                 f"{' 중 ' + str(nmax) + '개 무작위(seed ' + str(bgc.get('seed', 20261204)) + ')' if ok.sum() > nmax else ' 전부 사용'}"),
    }
    if len(bg) < 20:
        bginfo["warning"] = f"배경 구간이 {len(bg)}개뿐 — 염색체/유전체 범위를 넓혀야 함"
    state["background"] = bginfo

    # D 잭나이프
    if abba:
        jb = d.get("jackknife_block", 1_000_000)
        bl = acc.blocks_fixed(int(jb))
        allD = G.jackknife_D(bl["abba"], bl["baba"])
        exD = G.jackknife_D(acc.blocks_fixed(int(jb), exclude=(lo, hi))["abba"],
                            acc.blocks_fixed(int(jb), exclude=(lo, hi))["baba"])
        state["D"] = {"roles": abba, "all_blocks": allD, "excluding_focal_buffer": exD, "block_bp": jb}
        byb = {}
        for jb2 in d.get("jackknife_blocks", []):
            # 모든 블록 크기에서 같은 위치 집합 사용 → 합산 D 는 같고 SE·Z 만 달라진다
            ball = acc.blocks_fixed(int(jb2))
            bex = acc.blocks_fixed(int(jb2), exclude=(lo, hi))
            byb[int(jb2)] = {"all_blocks": G.jackknife_D(ball["abba"], ball["baba"]),
                             "excluding_focal_buffer": G.jackknife_D(bex["abba"], bex["baba"]),
                             "excluded_range": [int(lo), int(hi)]}
        if byb:
            state["D_by_block"] = byb
        if allD["n_blocks"] < 20:
            state["D"]["warning"] = "블록 수 < 20: 잭나이프 표준오차를 신뢰하기 어려움"
    win = win_tables[window]
    P.fig3_scan({k: win[k].values for k in win.columns if k not in ("chrom", "reference_build")}, pairs,
                [(r.name, r.start1, r.end1) for r in regions.itertuples()], out / "figures" / "fig3_scan.png",
                state["synthetic"],
                {"background": bg, "focal": focal_ratio, "percentile": bginfo["percentile_ratio"] if bginfo["percentile_ratio"] is not None else np.nan,
                 "label": f"dXY 비  {num[0]}–{num[1]} / {den[0]}–{den[1]}"} if len(bg) else None)
    state["regions"] = reg_df.drop(columns=[c for c in ("nj_newick", "iqtree_cmd") if c in reg_df]).to_dict(
        "records")
    state["region_newick"] = {r["region_id"]: r.get("nj_newick") for r in region_rows}
    log("DNA 단계 완료")


# ---------------------------------------------------------------- STEP 6
def step_expression(cfg, base, out, state):
    state["expression"] = {}
    for a in cfg["expression"]["analyses"]:
        name = a["name"]
        sheet = pd.read_csv(resolve(base, a["sample_sheet"]), sep="\t", dtype=str)
        counts, tpm = E.read_rsem_tables(sheet, base, resolve(base, a.get("rsem_tar")))
        annot = pd.read_csv(resolve(base, a["annotation"]), sep="\t", dtype=str)
        c, t, nc, n_unann = E.collapse_by_symbol(counts, tpm, annot)
        gs = E.load_gene_sets(resolve(base, a.get("gene_sets", cfg["expression"].get("gene_sets"))))
        res, focal, sets_tab, sets_ind, meta = E.run_contrast(c, t, nc, sheet, a, gs)
        res.drop(columns=["expr_bin"]).to_csv(out / "tables" / f"expression_contrasts_{name}.tsv", sep="\t",
                                              float_format="%.6g")
        sets_tab.to_csv(out / "tables" / f"geneset_{name}.tsv", sep="\t", index=False, float_format="%.6g")
        # DESeq2 확인용: 기호로 합친 RSEM expected_count(정규화 전)와 표본 표
        c.round(3).to_csv(out / "tables" / f"counts_symbol_{name}.tsv", sep="\t")
        sheet.to_csv(out / "tables" / f"samples_{name}.tsv", sep="\t", index=False)
        meta.update(n_contigs=int(len(counts)), n_unannotated_contigs=n_unann, n_symbols=int(len(c)))
        stages = a.get("stage_order", a["contrast"])
        P.fig4_expression(res, focal, sets_ind, sets_tab, a.get("focal_genes", ["ASIP"])[0], stages,
                          out / "figures" / f"fig4_expression_{name}.png", state["synthetic"],
                          f" — {a.get('label', name)}")
        state["expression"][name] = {"meta": meta, "focal": focal,
                                     "gene_sets": sets_tab.drop(columns=["genes"], errors="ignore").to_dict(
                                         "records")}
        f0 = focal.get(a.get("focal_genes", ["ASIP"])[0], {})
        log(f"발현 {name}: 개체 {meta['individuals']}, 유전자 {meta['n_genes_tested']:,}, "
            f"ASIP log2FC={f0.get('mean_log2FC', float('nan')):.2f}")


# ---------------------------------------------------------------- summary
def fmt(x, nd=4):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "NA"
    return f"{x:.{nd}g}" if isinstance(x, float) else str(x)


def write_summary(cfg, out, state):
    L = []
    if state["synthetic"]:
        L.append("> ⚠️ **합성 테스트 데이터로 돌린 결과입니다.** 코드가 심어 둔 신호를 되찾는지 확인하는 용도이며 "
                 "토끼에 대한 생물학적 결과가 아닙니다.\n")
    L.append(f"# ASIP 분석 요약 ({time.strftime('%Y-%m-%d %H:%M')})\n")
    L.append("## 진행 기준 (G1–G4)\n")
    for g, v in sorted(state["gates"].items()):
        L.append(f"- **{g}**: {'통과' if v['pass'] else '미통과'} — {v['rule']} · {v['detail']}")
    if "manifest" in state:
        L.append(f"\n## 표본\n- 포함 개체 {state['manifest']['n_individuals_included']} · 집단 {state['manifest']['populations']}"
                 f" · manifest 문제 {state['manifest']['issues']}")
    if "species_tree" in state:
        L.append(f"\n## 종 계통수 (기존 연구에서 가져옴)\n- `{state['species_tree']['newick']}`")
    if "regions" in state:
        L.append("\n## ASIP 구간별 결과\n")
        keys = [k for k in state["regions"][0] if k.startswith("dxy_")]
        L.append("| 구간 | 길이 | 공통 callable | 정보 위치 | 결측률 | " + " | ".join(keys) + " | fd | 나무 |")
        L.append("|" + "---|" * (7 + len(keys)))
        for r in state["regions"]:
            L.append(f"| {r['region_id']} | {r['length']:,} | {fmt(r.get('callable_fraction'), 3)} | "
                     f"{int(r.get('informative_sites', 0))} | {fmt(r.get('missing_fraction'), 3)} | "
                     + " | ".join(fmt(r.get(k)) for k in keys) + f" | {fmt(r.get('fd'), 3)} | {r.get('tree_status')} |")
        if any("fd_status" in r for r in state["regions"]):
            L.append("\n### fd 상태와 같은 위치 비교\n")
            pk = [k[4:] for k in keys]
            L.append("| 구간 | D | ABBA/BABA 자리 | fd 상태 | 모든 집단 호출 위치 수 | "
                     + " | ".join(f"dXY(같은 위치) {k}" for k in pk) + " | 모든 개체 호출 위치 수 | "
                     + " | ".join(f"dXY(전 개체) {k}" for k in pk) + " |")
            L.append("|" + "---|" * (6 + 2 * len(pk)))
            for r in state["regions"]:
                L.append(f"| {r['region_id']} | {fmt(r.get('D_raw'), 3)} | {int(r.get('abba_baba_sites', 0))} | "
                         f"{r.get('fd_status', '')} | {r.get('n_sites_common', '')} | "
                         + " | ".join(fmt(r.get(f'dxycommon_{k}')) for k in pk)
                         + f" | {r.get('n_sites_allind', '')} | " + " | ".join(fmt(r.get(f'dxyallind_{k}')) for k in pk) + " |")
        if state.get("region_group_callable"):
            L.append("\n### 구간별 집단 평균 호출 비율 (구간 길이 대비)\n")
            groups = sorted({g for v in state["region_group_callable"].values() for g in v})
            L.append("| 구간 | " + " | ".join(groups) + " |")
            L.append("|" + "---|" * (1 + len(groups)))
            for rid, v in state["region_group_callable"].items():
                L.append(f"| {rid} | " + " | ".join(fmt(v.get(g), 3) for g in groups) + " |")
            L.append("\n(개체별 값: tables/region_sample_callable.tsv)")
        L.append("\n개체 수준 NJ 나무(블록 부트스트랩 %):")
        for k, v in state["region_newick"].items():
            L.append(f"- {k}: `{v}`")
    if "background" in state:
        b = state["background"]
        L.append(f"\n## 배경 구간 비교\n- 지표: {b['metric']}\n- 관심 구간 {fmt(b['focal_ratio'])} vs 배경 중앙값 "
                 f"{fmt(b['background_median'])} (배경 {b['n_background']}개, {b['background_window_bp']:,} bp 창) → "
                 f"백분위 {fmt(b['percentile_ratio'], 3)} ({b['note']})")
        if b.get("rule"):
            L.append(f"- 배경 선택 규칙: {b['rule']}")
        if b.get("warning"):
            L.append(f"- ⚠️ {b['warning']}")
    if "D" in state:
        dd = state["D"]
        L.append(f"\n## 염색체 수준 D (블록 잭나이프, 블록 {dd['block_bp']:,} bp)\n- 역할 {dd['roles']}")
        for k in ("all_blocks", "excluding_focal_buffer"):
            v = dd[k]
            L.append(f"- {k}: D={fmt(v['D'])}, SE={fmt(v['se'])}, Z={fmt(v['z'], 3)}, 블록 {v['n_blocks']}")
        if dd.get("warning"):
            L.append(f"- ⚠️ {dd['warning']}")
        if state.get("D_by_block"):
            L.append("- 아래 블록별 결과는 모든 블록 크기에서 같은 위치 집합(마지막 짧은 블록 포함, ASIP ±버퍼는 "
                     "bin 단위로 동일하게 제외)을 써서, 합산 D 는 같고 SE·Z 만 블록 크기에 따라 달라진다.")
        for jb2, v2 in state.get("D_by_block", {}).items():
            a_, e_ = v2["all_blocks"], v2["excluding_focal_buffer"]
            L.append(f"- 블록 {int(jb2):,} bp: 전체 D={fmt(a_['D'])} (Z={fmt(a_['z'], 3)}, 블록 {a_['n_blocks']}) · "
                     f"ASIP 제외 D={fmt(e_['D'])} (Z={fmt(e_['z'], 3)}, 블록 {e_['n_blocks']})")
    if state.get("excluded_samples"):
        L.append(f"\n## 제외한 개체\n- {state['excluded_samples']} → 집단 { {p: v for p, v in state['pops_used'].items()} }")
    for name, e in state.get("expression", {}).items():
        L.append(f"\n## 발현: {name}\n- 개체 {e['meta']['individuals']} (제외 {e['meta']['excluded']}), "
                 f"검정 유전자 {e['meta']['n_genes_tested']:,}, 대비 {e['meta']['contrast']}")
        for g, f in e["focal"].items():
            L.append(f"- {g}: 평균 log2FC {f['mean_log2FC']:.2f}, 개체 방향 일치 {f['sign_consistency']:.0%}, "
                     f"짝 t p={f['p']:.3g} (FDR {f['fdr_BH']:.3g}), 전체 백분위 {f['percentile_all_genes']:.1f}, "
                     f"발현맞춤 백분위 {f['percentile_expr_matched']:.1f}, contig {f['n_contigs']}개")
            L.append("  - 한 개체씩 제외: " + ", ".join(
                f"-{x['dropped']}: {x['mean_log2FC']:.2f}" for x in f["leave_one_out"]))
        for s in e["gene_sets"]:
            L.append(f"- 유전자군 {s['gene_set']} (n={s['n_genes']}): 평균 log2FC {fmt(s['mean_log2FC'], 3)} vs "
                     f"귀무 {fmt(s.get('null_mean'), 3)}, 경험적 p={fmt(s.get('empirical_p_two_sided'), 3)}")
    L.append("\n## 해석 경계\n- 계통 불일치·국소 dXY 감소·fd는 유입과 '양립하는' 증거이며 단독으로 방향·시점·적응성을 확정하지 않음."
             "\n- NJ 나무는 phasing 없는 개체 수준 거리 나무 — 대립유전자 계통수가 아님."
             "\n- 배경 백분위·경험적 p는 탐색 지표. 발현 log2FC = log2((후기+1)/(초기+1)), median-of-ratios 정규화 count 기준; DESeq2(~individual+stage) 확인 권장."
             "\n- DNA 표본과 RNA 표본은 다른 개체이므로 유전자형–발현을 개체 수준으로 연결하지 않음.")
    (out / "summary.md").write_text("\n".join(L) + "\n", encoding="utf-8")

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, float)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        return o
    keep = {k: v for k, v in state.items() if k not in ("pops",)}
    (out / "summary.json").write_text(json.dumps(clean(keep), ensure_ascii=False, indent=2), encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--steps", default="manifest,tree,dna,expression")
    args = ap.parse_args(argv)
    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    base = cfg_path.parent
    out = resolve(base, cfg.get("outdir", "results"))
    for sub in ("tables", "figures", "trees"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    P.setup_fonts(cfg.get("font_path"))
    state = {"synthetic": bool(cfg.get("synthetic", False)), "gates": {}, "config": str(cfg_path)}
    steps = [s.strip() for s in args.steps.split(",") if s.strip()]
    fns = {"manifest": step_manifest, "tree": step_tree, "dna": step_dna, "expression": step_expression}
    for s in steps:
        if s not in fns:
            sys.exit(f"알 수 없는 단계: {s}")
        if s == "manifest" and not cfg.get("manifest"):
            continue
        log(f"=== {s} ===")
        fns[s](cfg, base, out, state)
    shutil.copy(cfg_path, out / "config_used.json")
    write_summary(cfg, out, state)
    log(f"완료 → {out / 'summary.md'}")


if __name__ == "__main__":
    main()
