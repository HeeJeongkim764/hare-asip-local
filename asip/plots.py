"""그림 1–4 (matplotlib, PNG). 색은 고정 순서 범주색, 기준선·격자는 회색."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402

from . import trees as T  # noqa: E402

SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID, NEUTRAL = "#191919", "#666666", "#e6e6e6", "#9c9c9c"
PAIR_COLORS = ["#6a4ce2", "#008a17", "#ee7fac"]  # 비교쌍 전용(집단 색과 겹치지 않게), 검증 통과


def setup_fonts(font_path=None):
    """한글 글꼴: font_path(또는 환경변수 ASIP_FONT, ~/.fonts/*.ttf)를 먼저 쓰고, 없으면 설치된 글꼴에서 찾는다."""
    import glob
    import os
    import warnings
    warnings.filterwarnings("ignore", message="Glyph .* missing from font")
    cands = [font_path, os.environ.get("ASIP_FONT")] + sorted(glob.glob(os.path.expanduser("~/.fonts/*.tt[fc]")))
    chosen = False
    for fp in [c for c in cands if c]:
        if os.path.exists(fp):
            font_manager.fontManager.addfont(fp)
            plt.rcParams["font.family"] = font_manager.FontProperties(fname=fp).get_name()
            chosen = True
            break
    avail = {f.name for f in font_manager.fontManager.ttflist}
    for cand in [] if chosen else ["Malgun Gothic", "AppleGothic", "NanumGothic", "Noto Sans CJK KR", "Noto Sans CJK JP",
                 "Noto Sans CJK SC"]:
        if cand in avail:
            plt.rcParams["font.family"] = cand
            break
    plt.rcParams.update({
        "axes.unicode_minus": False, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
        "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "font.size": 9, "axes.titlesize": 10, "axes.titlecolor": INK, "legend.frameon": False,
    })


def _stamp(fig, synthetic):
    if synthetic:
        fig.text(0.5, 0.5, "합성 테스트 데이터 · 생물학적 결과 아님", ha="center", va="center",
                 fontsize=26, color="#ec4647", alpha=0.13, rotation=20, zorder=100)
        fig.text(0.995, 0.005, "SYNTHETIC TEST DATA — pipeline check only", ha="right", va="bottom",
                 fontsize=7, color="#ec4647")


def draw_tree(ax, tree, tip_colors=None, tip_labels=None, use_lengths=False, support_min=None):
    coords, tips = T.layout(tree, use_lengths=use_lengths)

    def rec(x):
        x0, y0 = coords[id(x)]
        for c in x.children:
            x1, y1 = coords[id(c)]
            ax.plot([x0, x0], [y0, y1], color=INK2, lw=1.2, solid_capstyle="round")
            ax.plot([x0, x1], [y1, y1], color=INK2, lw=1.2, solid_capstyle="round")
            rec(c)
        if x.children and x is not tree and x.label:
            ax.text(x0, y0 + 0.12, x.label, ha="right", va="bottom", fontsize=7, color=INK2)
    rec(tree)
    maxx = max(c[0] for c in coords.values())
    for t in tips:
        x, y = coords[id(t)]
        col = (tip_colors or {}).get(t.name, INK2)
        ax.plot(x, y, "o", ms=8, color=col, mec="white", mew=2, zorder=3)
        ax.text(x + maxx * 0.03 + 1e-9, y, (tip_labels or {}).get(t.name, t.name), va="center",
                fontsize=8, color=INK)
    ax.set_xlim(-maxx * 0.02, maxx * 1.6 + 1e-9)
    ax.set_ylim(-0.7, len(tips) - 0.3)
    ax.axis("off")


def fig1_species_tree(tree, phen, path, synthetic, source_note):
    cats = sorted(set(phen.values()))
    cmap = {c: SERIES[i] for i, c in enumerate(cats)}
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    draw_tree(ax, tree, {k: cmap[v] for k, v in phen.items()},
              {k: f"{k}  ({v})" for k, v in phen.items()})
    # 털색은 tip 라벨에 글자로 적혀 있으므로 색만으로 구분하지 않음(범례 생략)
    ax.set_title("그림 1. 다유전자 기준 종 관계와 겨울 털색", loc="left")
    fig.text(0.01, 0.0, source_note, fontsize=7, color=INK2)
    _stamp(fig, synthetic)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig2_region_trees(region_trees, sample_group, group_order, path, synthetic):
    n = len(region_trees)
    fig, axes = plt.subplots(1, n, figsize=(3.3 * n, 3.6))
    axes = np.atleast_1d(axes)
    ing = [g for g in group_order if g.upper() not in ("OUT", "OUTGROUP")]
    gcol = {g: SERIES[i] for i, g in enumerate(ing)}
    gcol.update({g: NEUTRAL for g in group_order if g not in gcol})
    tip_colors = {s: gcol.get(g, NEUTRAL) for s, g in sample_group.items()}
    for ax, (name, info) in zip(axes, region_trees.items()):
        if info.get("tree") is None:
            ax.text(0.5, 0.5, f"{name}\n관계 미해결\n({info.get('reason', '')})", ha="center", va="center",
                    transform=ax.transAxes, color=INK2)
            ax.axis("off")
            continue
        draw_tree(ax, info["tree"], tip_colors, use_lengths=False)
        ax.set_title(f"{name}\n정보 위치 {info['informative']:,} · 공통호출 {info['callable_bp']:,} bp",
                     fontsize=8, loc="left")
    for g in group_order:
        axes[0].plot([], [], "o", color=gcol[g], ms=8, label=g)
    fig.legend(loc="lower center", ncol=len(group_order), fontsize=8, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("그림 2. ASIP 구간별 개체 수준 거리 나무 (NJ, 블록 부트스트랩 %, 외군 뿌리)",
                 x=0.01, y=1.08, ha="left", fontsize=10)
    _stamp(fig, synthetic)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig3_scan(win, pairs, regions, path, synthetic, focal_bg=None):
    x = (win["start"] + win["end"]) / 2 / 1e6
    has_fd = "fd" in win
    nrow = 3 if has_fd else 2
    fig = plt.figure(figsize=(9.5, 6.4))
    gs = fig.add_gridspec(nrow, 4, hspace=0.35, wspace=0.75)
    axes = [fig.add_subplot(gs[i, :3]) for i in range(nrow)]
    for ax in axes[1:]:
        ax.sharex(axes[0])
    ends = []
    for i, (a, b) in enumerate(pairs):
        y = win[f"dxy_{a}__{b}"]
        axes[0].plot(x, y, color=PAIR_COLORS[i % 3], lw=2, label=f"{a} – {b}")
        last = np.where(~np.isnan(y))[0]
        if len(last):
            ends.append([y[last[-1]], f"{a}–{b}", x[last[-1]]])
    # 직접 라벨: 끝값이 겹치지 않도록 최소 간격 확보
    if ends:
        lo, hi = np.nanmin([np.nanmin(win[f"dxy_{a}__{b}"]) for a, b in pairs]), \
            np.nanmax([np.nanmax(win[f"dxy_{a}__{b}"]) for a, b in pairs])
        gap = (hi - lo) * 0.09
        ends.sort()
        for k in range(1, len(ends)):
            ends[k][0] = max(ends[k][0], ends[k - 1][0] + gap)
        for yv, lab, xv in ends:
            axes[0].text(xv + (x[-1] - x[0]) * 0.01, yv, lab, fontsize=7, color=INK, va="center")
    axes[0].set_ylabel("dXY")
    axes[0].legend(loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=7, ncol=3)
    r = 1
    if has_fd:
        axes[r].plot(x, win["fd"], color=PAIR_COLORS[0], lw=1.5)
        axes[r].plot(x, win["fd"], "o", color=PAIR_COLORS[0], ms=2.5)
        axes[r].axhline(0, color=INK2, lw=0.8)
        axes[r].set_ylabel("fd (D>0 구간만)")
        r += 1
    axes[r].plot(x, win["callable_fraction"], color=NEUTRAL, lw=2)
    axes[r].set_ylabel("공통 callable 비율")
    axes[r].set_ylim(0, 1.05)
    axes[r].set_xlabel("위치 (Mb)")
    for ax in axes:
        for name, s0, e0 in regions:
            ax.axvspan(s0 / 1e6, e0 / 1e6, color=SERIES[3] if "coding" in name.lower() else "#bcbcbc",
                       alpha=0.3, lw=0)
    for name, s0, e0 in regions:
        axes[r].text((s0 + e0) / 2e6, 0.04, name, rotation=90, fontsize=6.5, ha="center", va="bottom", color=INK)
    fig.suptitle("그림 3. ASIP 주변 창 스캔 (20 kb 창, 10 kb 간격) — 음영: 정의한 구간(노랑=코딩)",
                 x=0.01, y=0.99, ha="left", fontsize=10)
    if focal_bg is not None:
        ax = fig.add_subplot(gs[:, 3])
        bg = np.asarray(focal_bg["background"])
        jit = np.random.default_rng(0).uniform(-0.3, 0.3, len(bg))
        ax.plot(jit, bg, "o", color=NEUTRAL, ms=6, mec="white", mew=1.5, label="배경 구간")
        ax.plot([0], [focal_bg["focal"]], "D", color=PAIR_COLORS[0], ms=9, mec="white", mew=1.5,
                label="관심 구간")
        ax.axhline(1.0, color=INK2, lw=0.8, ls=":")
        ax.set_xlim(-1, 1)
        ax.set_xticks([])
        ax.set_ylim(0, max(1.2, np.nanmax(bg) * 1.1))
        ax.set_ylabel(focal_bg["label"], fontsize=8)
        pct = focal_bg["percentile"]
        ax.set_title(f"배경 대비 (n={len(bg)})\n백분위 {pct:.1f}", fontsize=8, loc="left")
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.12), fontsize=7)
    _stamp(fig, synthetic)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig4_expression(res, focal, sets_ind, sets_tab, focal_gene, stages, path, synthetic, title_suffix=""):
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), gridspec_kw={"width_ratios": [1.2, 1, 1.3]})
    ax = axes[0]
    ax.hist(res["mean_log2FC"].clip(-6, 6), bins=60, color=NEUTRAL, edgecolor="white", lw=0.5)
    if focal_gene in focal:
        f = focal[focal_gene]
        ax.axvline(f["mean_log2FC"], color=SERIES[1], lw=2)
        ax.text(f["mean_log2FC"], ax.get_ylim()[1] * 0.9,
                f" {focal_gene}\n 전체 {f['percentile_all_genes']:.1f}%ile\n 발현맞춤 {f['percentile_expr_matched']:.1f}%ile",
                fontsize=7, color=INK, va="top")
    ax.set_xlabel(f"평균 log2FC ({stages[0]}→{stages[-1]})")
    ax.set_ylabel("유전자 수")
    ax.set_title(f"전체 유전자 중 {focal_gene} 위치", loc="left")
    ax = axes[1]
    if focal_gene in focal:
        byst = focal[focal_gene]["log2_norm_by_stage"]
        order = [s for s in stages if any(s in v for v in byst.values())]
        for k, (ind, v) in enumerate(byst.items()):
            ys = [v.get(s, np.nan) for s in order]
            ax.plot(range(len(order)), ys, "-o", color=SERIES[k % 8], lw=2, ms=6, mec="white", mew=1.5,
                    label=ind)
        ax.set_xticks(range(len(order)), order)
        ax.legend(fontsize=7, loc="best")
    ax.set_ylabel(f"{focal_gene} log2(정규화 count+1)")
    ax.set_title("개체별 변화", loc="left")
    ax = axes[2]
    if len(sets_ind):
        names = list(dict.fromkeys(sets_ind["gene_set"]))
        for k, nm in enumerate(names):
            v = sets_ind[sets_ind.gene_set == nm]["mean_log2FC"].values
            ax.plot(v, np.full(len(v), k) + np.linspace(-0.12, 0.12, len(v)), "o", color=SERIES[0], ms=6,
                    mec="white", mew=1.5)
            row = sets_tab[sets_tab.gene_set == nm].iloc[0]
            ax.plot([row.null_mean], [k], "|", color=INK2, ms=14, mew=2)
            pv = row.empirical_p_two_sided
            ax.text(max(v.max(), row.null_mean) + 0.1, k, "p<0.001" if pv < 0.001 else f"p={pv:.3f}",
                    fontsize=7, va="center", color=INK2)
        if focal_gene in focal:
            fv = list(focal[focal_gene]["per_individual_log2FC"].values())
            ax.plot(fv, np.full(len(fv), len(names)) + np.linspace(-0.12, 0.12, len(fv)), "o",
                    color=SERIES[1], ms=6, mec="white", mew=1.5)
            names = names + [focal_gene]
        ax.set_yticks(range(len(names)), names, fontsize=7)
        ax.axvline(0, color=INK2, lw=0.8)
        ax.set_xlabel("개체별 평균 log2FC")
        ax.set_title("유전자군 비교 (| = 발현맞춤 귀무 평균)", loc="left")
    fig.suptitle(f"그림 4. ASIP과 털갈이 발현 프로그램{title_suffix}", x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    _stamp(fig, synthetic)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
