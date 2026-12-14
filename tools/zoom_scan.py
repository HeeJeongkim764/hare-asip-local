#!/usr/bin/env python3
"""ASIP 주변 확대 스캔 (기본 ±1 Mb): dXY 세 쌍, fd, 공통 callable 을 한 그림에.

  python tools/zoom_scan.py --results ~/asip_data/results_fb_main --bed ~/asip_data/regions/asip_regions.bed
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from asip import plots as P  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

PAIRS = [("dxy_SSH_brown__BTJ", "갈색형–잭토끼", "#6a4ce2"), ("dxy_SSH_white__BTJ", "흰색형–잭토끼", "#008a17"),
         ("dxy_SSH_white__SSH_brown", "흰색형–갈색형", "#ee7fac")]
SHADE = {"introgression_tract_Jones2020": "#f2a600", "RND_low_BTJ_brown_Jones2018": "#f47230",
         "ASIP_5prime_candidate_20kb": "#ec4647", "ASIP_gene_body": "#257de0"}
SHORT = {"introgression_tract_Jones2020": "유입 구간", "RND_low_BTJ_brown_Jones2018": "저분화 구간",
         "ASIP_5prime_candidate_20kb": "5′ 후보", "ASIP_gene_body": "유전자"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--center", type=int, default=5_437_000)
    ap.add_argument("--flank", type=int, default=1_000_000)
    ap.add_argument("--window-kb", type=int, default=20)
    a = ap.parse_args()
    try:
        P.setup_fonts()
    except TypeError:
        P.setup_fonts(None)
    R = Path(a.results)
    w = pd.read_csv(R / "tables" / f"divergence_windows_{a.window_kb}kb.tsv", sep="\t")
    lo, hi = a.center - a.flank, a.center + a.flank
    w = w[(w.end >= lo) & (w.start <= hi)].copy()
    w["mid"] = (w.start + w.end) / 2 / 1e6
    bed = pd.read_csv(a.bed, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["c", "s", "e", "n"])

    fig, ax = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True, gridspec_kw={"height_ratios": [2, 1.2, 1]})
    for r in bed.itertuples():
        if r.n in SHADE:
            for k, axx in enumerate(ax):
                axx.axvspan(r.s / 1e6, r.e / 1e6, color=SHADE[r.n], alpha=0.12, lw=0)
    for col, lab, colr in PAIRS:
        if col in w:
            ax[0].plot(w.mid, w[col] * 100, color=colr, lw=1.8, label=lab)
    ax[0].set_ylabel("dXY (%)")
    ax[0].legend(loc="upper right", frameon=False, ncol=3, fontsize=9)
    if "fd" in w:
        ax[1].vlines(w.mid, 0, w.fd.fillna(0), color="#6a4ce2", lw=1.2)
        ax[1].scatter(w.mid, w.fd, s=8, color="#6a4ce2")
    ax[1].set_ylabel("fd\n(D>0 창만)")
    ax[1].set_ylim(0, 1)
    ax[2].plot(w.mid, w.callable_fraction, color="#7f7f7f", lw=1.4)
    ax[2].axhline(0.5, color="k", lw=0.6, ls=":")
    ax[2].set_ylabel("공통 callable")
    ax[2].set_ylim(0, 1)
    ax[2].set_xlabel("chr04 위치 (Mb)")
    ytop = ax[0].get_ylim()[1]
    placed = []
    for r in bed.sort_values("s").itertuples():
        if r.n in SHORT:
            x = (r.s + r.e) / 2 / 1e6
            lvl = sum(abs(x - p) < 0.12 for p in placed)
            ax[0].text(x, ytop * (0.97 - 0.08 * lvl), SHORT[r.n], ha="center", va="top", fontsize=8, color=SHADE[r.n])
            placed.append(x)
    ax[0].set_xlim(lo / 1e6, hi / 1e6)
    fig.suptitle(f"ASIP 주변 확대 (±{a.flank // 1000:,} kb, {a.window_kb} kb 창, 10 kb 간격)", x=0.01, ha="left")
    fig.tight_layout()
    out = R / "figures" / "fig3b_asip_zoom.png"
    fig.savefig(out, dpi=160)
    print(out)


if __name__ == "__main__":
    main()
