"""STEP 6: RSEM 결과로 ASIP을 전체 유전자·기능 유전자군 맥락에 놓기.

원칙 (계획서 8장)
- 차등 비교에는 expected_count를 쓰고 TPM은 기술용으로만 쓴다(TPM을 count처럼 쓰지 않음).
- 같은 개체의 세 부위이므로 개체 안에서 early→late 로그비를 계산(개체 효과 차단).
- 이 모듈은 '개체 짝지은 로그비 + 짝 t검정'의 탐색 분석이다. 음이항 모형(DESeq2 ~ individual + stage)은
  R에서 같은 입력으로 돌려 확인하는 것을 권장한다.
- 유전자군은 결과를 보기 전에 고정한다(gene_sets.json). 귀무분포는 평균 발현 구간을 맞춘 무작위 유전자군.
"""
from __future__ import annotations

import io
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.minimum(ranked, 1)
    out[ok] = res
    return out


def read_rsem_tables(sheet, base_dir, tar_path=None):
    """sample sheet의 file 열로 RSEM *.genes.results를 읽어 (count, TPM) 행렬을 만든다."""
    tables = {}
    tf = tarfile.open(tar_path) if tar_path else None
    try:
        members = tf.getnames() if tf else []
        for _, r in sheet.iterrows():
            if tf:
                hit = [mname for mname in members if mname.endswith(r["file"])]
                if len(hit) != 1:
                    raise ValueError(f"tar 안에서 {r['file']}를 하나로 특정할 수 없음: {hit[:3]}")
                df = pd.read_csv(io.BytesIO(tf.extractfile(hit[0]).read()), sep="\t",
                                 compression="gzip" if hit[0].endswith(".gz") else None)
            else:
                df = pd.read_csv(Path(base_dir) / r["file"], sep="\t")  # .gz는 확장자로 자동 인식
            need = {"gene_id", "expected_count", "TPM"}
            if not need <= set(df.columns):
                raise ValueError(f"{r['file']}: RSEM gene 결과 열({need})이 없음")
            tables[r["sample"]] = df.set_index("gene_id")[["expected_count", "TPM"]]
    finally:
        if tf:
            tf.close()
    ids = sorted(set.intersection(*[set(t.index) for t in tables.values()]))
    counts = pd.DataFrame({s: t.loc[ids, "expected_count"] for s, t in tables.items()})
    tpm = pd.DataFrame({s: t.loc[ids, "TPM"] for s, t in tables.items()})
    return counts, tpm


def collapse_by_symbol(counts, tpm, annot):
    """contig(Trinity gene)→유전자 기호. 같은 기호의 여러 contig는 합산하고 개수를 기록한다."""
    a = annot.drop_duplicates("gene_id").set_index("gene_id")["symbol"]
    sym = counts.index.to_series().map(a)
    keep = sym.notna() & (sym != "")
    c = counts[keep].groupby(sym[keep]).sum()
    t = tpm[keep].groupby(sym[keep]).sum()
    n = sym[keep].value_counts().rename("n_contigs")
    return c, t, n, int((~keep).sum())


def size_factors(counts):
    """DESeq 방식 median-of-ratios."""
    pos = counts[(counts > 0).all(axis=1)]
    if len(pos) < 100:
        raise ValueError("모든 표본에서 0이 아닌 유전자가 너무 적어 size factor를 못 구함")
    lg = np.log(pos)
    ref = lg.mean(axis=1)
    return np.exp((lg.sub(ref, axis=0)).median(axis=0))


def expand_set(genes, universe):
    out = set()
    for g in genes:
        if g.startswith("prefix:"):
            pre = g.split(":", 1)[1]
            out |= {u for u in universe if u.startswith(pre)}
        elif g in universe:
            out.add(g)
    return sorted(out)


def run_contrast(counts, tpm, ncontig, sheet, cfg, gene_sets, seed=20261204):
    early, late = cfg["contrast"]
    excl = set(cfg.get("exclude_individuals", []))
    sh = sheet[~sheet["individual"].isin(excl)]
    inds = sorted(set(sh.loc[sh.stage == early, "individual"]) & set(sh.loc[sh.stage == late, "individual"]))
    if len(inds) < 2:
        raise ValueError("early와 late를 모두 가진 개체가 2마리 미만")
    sh = sh[sh.individual.isin(inds)]
    c = counts[sh["sample"].tolist()]
    sf = size_factors(c)
    norm = c / sf
    se = [sh[(sh.individual == i) & (sh.stage == early)]["sample"].iloc[0] for i in inds]
    sl = [sh[(sh.individual == i) & (sh.stage == late)]["sample"].iloc[0] for i in inds]
    contrast_cols = se + sl
    expressed = norm[contrast_cols].mean(axis=1) >= cfg.get("min_mean_count", 10)
    logn = np.log2(norm[expressed] + 1)
    lfc = pd.DataFrame(logn[sl].values - logn[se].values, index=logn.index, columns=inds)
    t, p = stats.ttest_1samp(lfc.values, 0.0, axis=1)
    res = pd.DataFrame({
        "mean_log2FC": lfc.mean(axis=1),
        "sd_log2FC": lfc.std(axis=1, ddof=1),
        "sign_consistency": (np.sign(lfc).eq(np.sign(lfc.mean(axis=1)), axis=0)).mean(axis=1),
        "paired_t": t, "p": p,
        "mean_log2_norm": logn[contrast_cols].mean(axis=1),
        "mean_TPM_contrast": tpm.loc[logn.index, contrast_cols].mean(axis=1),
        "n_contigs": ncontig.reindex(logn.index).fillna(1).astype(int),
    })
    res["fdr_BH"] = bh_fdr(res["p"].values)
    for i in inds:
        res[f"log2FC_{i}"] = lfc[i]
    res["expr_bin"] = pd.qcut(res["mean_log2_norm"], 10, labels=False, duplicates="drop")

    focal = {}
    fg = [g for g in cfg.get("focal_genes", ["ASIP"]) if g in res.index]
    for g in fg:
        row = res.loc[g]
        same_bin = res[res.expr_bin == row.expr_bin]
        loo = []
        for drop in inds:
            v = lfc.loc[g].drop(drop)
            tt, pp = stats.ttest_1samp(v.values, 0.0)
            loo.append({"dropped": drop, "mean_log2FC": v.mean(), "p": pp})
        focal[g] = {
            "mean_log2FC": float(row.mean_log2FC),
            "per_individual_log2FC": {i: float(lfc.loc[g, i]) for i in inds},
            "sign_consistency": float(row.sign_consistency),
            "p": float(row.p), "fdr_BH": float(row.fdr_BH),
            "percentile_all_genes": float((res.mean_log2FC < row.mean_log2FC).mean() * 100),
            "percentile_abs_all_genes": float((res.mean_log2FC.abs() < abs(row.mean_log2FC)).mean() * 100),
            "percentile_expr_matched": float((same_bin.mean_log2FC < row.mean_log2FC).mean() * 100),
            "n_expr_matched": int(len(same_bin)),
            "n_contigs": int(row.n_contigs),
            "leave_one_out": loo,
            "log2_norm_by_stage": {
                i: {st: float(np.log2(norm.loc[g, s] + 1))
                    for st, s in zip(sh[sh.individual == i].stage, sh[sh.individual == i]["sample"])}
                for i in inds},
        }

    rng = np.random.default_rng(seed)
    universe = set(res.index)
    bins = res.groupby("expr_bin").groups
    set_rows, set_ind = [], []
    n_perm = cfg.get("n_perm", 10000)
    for name, genes in gene_sets.items():
        members = [g for g in expand_set(genes, universe) if g not in fg]
        if len(members) < 3:
            set_rows.append({"gene_set": name, "n_genes": len(members), "mean_log2FC": np.nan,
                             "null_mean": np.nan, "empirical_p_two_sided": np.nan, "note": "유전자 3개 미만"})
            continue
        obs = res.loc[members, "mean_log2FC"].mean()
        pools = {b: np.array([x for x in bins[b] if x not in members]) for b in bins}
        mb = res.loc[members, "expr_bin"].values
        draws = np.column_stack([rng.choice(pools[b], n_perm) for b in mb])
        null = res["mean_log2FC"].reindex(draws.ravel()).values.reshape(draws.shape).mean(axis=1)
        center = null.mean()
        pemp = (1 + np.sum(np.abs(null - center) >= abs(obs - center))) / (1 + n_perm)
        set_rows.append({"gene_set": name, "n_genes": len(members), "mean_log2FC": obs,
                         "null_mean": center, "null_sd": null.std(),
                         "empirical_p_two_sided": pemp, "genes": ",".join(members), "note": ""})
        for i in inds:
            set_ind.append({"gene_set": name, "individual": i, "mean_log2FC": lfc.loc[members, i].mean()})
    meta = {"individuals": inds, "excluded": sorted(excl), "n_genes_tested": int(len(res)),
            "size_factors": {k: float(v) for k, v in sf.items()}, "contrast": [early, late]}
    return res, focal, pd.DataFrame(set_rows), pd.DataFrame(set_ind), meta


def load_gene_sets(path):
    with open(path, encoding="utf-8") as fh:
        gs = json.load(fh)
    return {k: v for k, v in gs.items() if not k.startswith("_")}
