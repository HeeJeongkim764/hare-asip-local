#!/usr/bin/env python3
"""발현 결과를 '전체 유전자 속 ASIP' 관점으로 정리하는 그림과 표.

run_asip.py --steps expression 이 남긴 표를 읽는다.
  tables/expression_contrasts_<name>.tsv   (유전자별 개체 짝지은 log2FC = log2((후기+1)/(초기+1)))
  tables/geneset_<name>.tsv                (유전자군 평균과 발현 맞춤 귀무분포)

그림 한 장에 세 패널:
  A. 전체 유전자의 평균 log2FC 분포와 ASIP 위치(백분위)
  B. 유전자군별 log2FC 분포(전체 유전자와 나란히)
  C. ASIP 개체별 log2FC (개체마다 점, 방향 일치 여부)

  python tools/expression_report.py --results ~/asip_data/results_expression --name snowshoe_spring
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from asip import plots as P  # noqa: E402  (한글 글꼴 설정 재사용)
from asip import expression as E  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SET_LABEL = {"hair_keratin": "모발 케라틴", "cell_cycle_proliferation": "세포 주기·증식",
             "pigmentation": "색소 생성", "hair_follicle_anagen": "모낭 생장기(사후 추가)"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--gene-sets", default=str(Path(__file__).resolve().parents[1] / "resources" / "gene_sets.json"))
    ap.add_argument("--focal", default="ASIP")
    a = ap.parse_args()
    try:
        P.setup_fonts()
    except TypeError:
        P.setup_fonts(None)

    R = Path(a.results)
    res = pd.read_csv(R / "tables" / f"expression_contrasts_{a.name}.tsv", sep="\t", index_col=0)
    gs = E.load_gene_sets(a.gene_sets)
    universe = set(res.index)
    sets = {k: [g for g in E.expand_set(v, universe) if g != a.focal] for k, v in gs.items()}
    ind_cols = [c for c in res.columns if c.startswith("log2FC_")]

    f = res.loc[a.focal] if a.focal in res.index else None
    if f is None:
        print(f"{a.focal}: 이 발현 표에 없음 (주석되지 않았거나 발현이 낮아 걸러짐)")
    pct = float((res.mean_log2FC < f.mean_log2FC).mean() * 100) if f is not None else np.nan

    rows = []
    for k, genes in sets.items():
        v = res.loc[genes, "mean_log2FC"].dropna()
        if len(v) == 0:
            continue
        rows.append({"gene_set": k, "label": SET_LABEL.get(k, k), "n": len(v), "median_log2FC": v.median(),
                     "frac_down": (v < 0).mean(),
                     "focal_vs_set_percentile": float((v < f.mean_log2FC).mean() * 100) if f is not None else np.nan})
    tab = pd.DataFrame(rows)
    gsum = R / "tables" / f"geneset_{a.name}.tsv"
    if gsum.exists():
        g2 = pd.read_csv(gsum, sep="\t")
        keep = [c for c in ("gene_set", "null_mean", "empirical_p_two_sided") if c in g2]
        tab = tab.merge(g2[keep], on="gene_set", how="left")
    tag = "" if a.focal == "ASIP" else f"_{a.focal}"
    tab.to_csv(R / "tables" / f"expression_context_{a.name}{tag}.tsv", sep="\t", index=False, float_format="%.4g")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1.2, 1.4, 0.9]})
    # A
    x = res.mean_log2FC.clip(-6, 6)
    ax[0].hist(x, bins=80, color="#bdbdbd")
    if f is not None:
        ax[0].axvline(f.mean_log2FC, color="#ec4647", lw=2)
        ax[0].text(f.mean_log2FC, ax[0].get_ylim()[1] * 0.92, f"  {a.focal}\n  {f.mean_log2FC:.2f}\n  " + (f"하위 {pct:.1f}%" if pct < 50 else f"상위 {100 - pct:.1f}%"),
                   color="#ec4647", va="top", fontsize=9)
    ax[0].axvline(0, color="k", lw=0.6, ls=":")
    ax[0].set_xlabel("평균 log2FC = log2(후기/초기)")
    ax[0].set_ylabel("유전자 수")
    ax[0].set_title(f"A. 전체 {len(res):,}개 유전자 속 {a.focal}", loc="left", fontsize=11)
    # B
    data = [res.mean_log2FC.dropna().clip(-6, 6).values] + \
           [res.loc[sets[k], "mean_log2FC"].dropna().clip(-6, 6).values for k in tab.gene_set]
    labels = ["전체 유전자"] + [f"{l}\n(n={n})" for l, n in zip(tab.label, tab.n)]
    ax[1].boxplot(data, widths=0.55, showfliers=False, medianprops={"color": "k"})
    rng = np.random.default_rng(1)
    for i, d in enumerate(data[1:], start=2):
        ax[1].scatter(i + rng.uniform(-0.15, 0.15, len(d)), d, s=10, color="#257de0", alpha=0.6, lw=0)
    if f is not None:
        ax[1].axhline(f.mean_log2FC, color="#ec4647", lw=1.2, ls="--")
        ax[1].text(len(data) + 0.45, f.mean_log2FC, a.focal, color="#ec4647", va="center", fontsize=9)
    ax[1].axhline(0, color="k", lw=0.6, ls=":")
    ax[1].set_xticks(range(1, len(labels) + 1), labels, fontsize=8)
    ax[1].set_ylabel("평균 log2FC")
    ax[1].set_title("B. 유전자군별 변화", loc="left", fontsize=11)
    # C
    if f is not None and ind_cols:
        v = f[ind_cols].astype(float)
        names = [c.replace("log2FC_", "") for c in ind_cols]
        ax[2].scatter(range(len(v)), v.values, s=60, color=["#ec4647" if t < 0 else "#257de0" for t in v.values],
                      zorder=3)
        ax[2].axhline(0, color="k", lw=0.6, ls=":")
        ax[2].axhline(v.mean(), color="#6a4ce2", lw=1.2)
        ax[2].set_xticks(range(len(v)), names, rotation=45, ha="right", fontsize=8)
        ax[2].set_ylabel(f"{a.focal} log2FC")
        ax[2].set_title(f"C. 개체별 {a.focal} (감소 {int((v < 0).sum())}/{len(v)})", loc="left", fontsize=11)
    fig.suptitle(f"발현 맥락: {a.name}  (median-of-ratios 정규화, 개체 짝지은 log2FC)", x=0.01, ha="left")
    fig.tight_layout()
    outp = R / "figures" / f"fig5_expression_context_{a.name}{tag}.png"
    fig.savefig(outp, dpi=160)
    print(tab.to_string(index=False))
    print(json.dumps({"focal": a.focal, "mean_log2FC": None if f is None else float(f.mean_log2FC),
                      "percentile_all_genes": pct, "figure": str(outp)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
