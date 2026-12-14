"""손으로 계산한 값과 비교하는 단위 테스트: python -m pytest -q"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from asip import expression as E  # noqa: E402
from asip import popgen as G  # noqa: E402
from asip import trees as T  # noqa: E402


def test_dxy_pi_with_invariant_and_missing():
    # 개체 4명: A=[0,1], B=[2,3]. 위치 3개: 불변, 고정 차이, 결측 포함 분리
    gt = np.array([[0, 0, 0, 0],
                   [0, 0, 2, 2],
                   [1, -1, 2, 2]], np.int8)
    pops = {"A": [0, 1], "B": [2, 3]}
    s = G.site_stats(gt, pops, [("A", "B")], min_alleles=2)
    # 위치1: 0/16, 위치2: 16/16, 위치3: A=1개체(n=2, alt=1) B n=4 alt=4 → 차이 1*0+1*4=4, 비교 8
    assert s["dxy_d_A__B"].tolist() == [0, 16, 4]
    assert s["dxy_c_A__B"].tolist() == [16, 16, 8]
    out = G.summarize({k: v.sum() for k, v in s.items()}, pops, [("A", "B")], length=3)
    assert abs(out["dxy_A__B"] - 20 / 40) < 1e-12
    # π_A: 위치3에서 alt=1,n=2 → 1*1/1 = 1 차이 / 1 비교
    assert abs(out["pi_A"] - 1 / (6 + 6 + 1)) < 1e-12


def test_min_alleles_excludes_site():
    gt = np.array([[1, -1, 0, 0]], np.int8)
    s = G.site_stats(gt, {"A": [0, 1], "B": [2, 3]}, [("A", "B")], min_alleles=4)
    assert s["dxy_c_A__B"][0] == 0 and s["callable_all"][0] == 0


def test_abba_baba_fd():
    # P1, P2, P3, O 각 1개체(동형). ABBA 2개, BABA 1개
    gt = np.array([[0, 2, 2, 0], [0, 2, 2, 0], [2, 0, 2, 0], [2, 2, 2, 2]], np.int8)
    pops = {"P1": [0], "P2": [1], "P3": [2], "O": [3]}
    roles = {"P1": "P1", "P2": "P2", "P3": "P3", "O": "O"}
    s = G.site_stats(gt, pops, [], roles, min_alleles=2)
    assert s["abba"].sum() == 2 and s["baba"].sum() == 1  # 마지막 위치는 외군 극성화 후 모두 조상형
    out = G.summarize({k: v.sum() for k, v in s.items()}, pops, [], roles, min_abba_sites=1)
    assert abs(out["D"] - 1 / 3) < 1e-12
    assert abs(out["fd"] - 1 / 2) < 1e-12  # (2-1)/(2-0)


def test_bins_and_windows():
    acc = G.BinAccumulator(1, 100, 10)
    acc.add(np.array([1, 10, 11, 95]), {"x": np.array([1.0, 1.0, 1.0, 1.0])})
    w = acc.windows(20)
    assert w["start"][0] == 1 and w["end"][0] == 20 and w["x"][0] == 3
    assert w["x"][-1] == 1


def test_jackknife_constant_blocks():
    j = G.jackknife_D([3, 3, 3, 3], [1, 1, 1, 1])
    assert abs(j["D"] - 0.5) < 1e-12 and j["se"] < 1e-12


def test_newick_prune_reroot():
    t = T.parse_newick("(OCU:2,IBH:1,(X:1,(A:1,B:1)90:0.5)100:0.3);")
    t = T.prune(t, ["OCU", "IBH", "A", "B"])
    t = T.reroot(t, "OCU")
    cl = {frozenset(s) for _, s in T.clades(t)}
    assert frozenset({"A", "B"}) in cl and frozenset({"A", "B", "IBH"}) in cl
    ab = [n for n, s in T.clades(t) if s == frozenset({"A", "B"})][0]
    assert ab.label == "90"


def test_nj_recovers_additive_tree():
    # ((A,B),(C,D)) 가법 거리
    names = ["A", "B", "C", "D", "O"]
    d = np.array([[0, 2, 5, 5, 7], [2, 0, 5, 5, 7], [5, 5, 0, 2, 7], [5, 5, 2, 0, 7], [7, 7, 7, 7, 0]], float)
    tree = T.root_adjacency(T.neighbor_joining(d, names), names, "O")
    cl = {s for _, s in T.clades(tree)}
    assert frozenset("AB") in cl and frozenset("CD") in cl


def test_bh_fdr_and_size_factors():
    q = E.bh_fdr([0.01, 0.04, 0.03, np.nan])
    assert np.isnan(q[3]) and abs(q[0] - 0.03) < 1e-12 and abs(q[1] - 0.04) < 1e-12
    rng = np.random.default_rng(0)
    base = rng.integers(10, 1000, (500, 1))
    c = pd.DataFrame(np.hstack([base, base * 2, base * 4]), columns=list("abc"))
    sf = E.size_factors(c)
    assert np.allclose(sf.values / sf.values[0], [1, 2, 4])
