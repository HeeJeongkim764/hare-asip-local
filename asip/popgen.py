"""위치별 통계 → 창(window) 합산 → dXY, π, D, fd, 블록 잭나이프.

분모 원칙 (계획서 7.1):
- dXY/π는 pixy 방식: 차이 수 / 비교 수. 불변 위치도 비교 수에 들어가므로
  all-sites VCF(불변 위치 포함)가 필요하다. 변이만 있는 VCF로는 계산하지 않는다.
- 집단별로 최소 대립유전자 수(min_alleles) 미만이면 그 위치는 해당 비교에서 빠진다.
"""
from __future__ import annotations

import numpy as np


def pop_counts(gt, idx):
    sub = gt[:, idx]
    called = sub >= 0
    n = 2 * called.sum(1)
    alt = np.where(called, sub, 0).sum(1)
    return alt.astype(np.int64), n.astype(np.int64)


def pair_key(a, b):
    return f"{a}__{b}"


def site_stats(gt, pops, pairs, abba=None, min_alleles=2):
    """위치별 기여값 dict. 모든 값은 위치 길이의 1차원 배열(합산 가능)."""
    counts = {p: pop_counts(gt, idx) for p, idx in pops.items()}
    ok = {p: counts[p][1] >= min_alleles for p in pops}
    n_sites, m = gt.shape
    s = {"sites": np.ones(n_sites)}
    s["callable_all"] = np.all(np.vstack([ok[p] for p in pops]), axis=0).astype(float)
    for p, (alt, n) in counts.items():
        s[f"callable_{p}"] = ok[p].astype(float)
        s[f"pi_d_{p}"] = np.where(ok[p], alt * (n - alt), 0).astype(float)
        s[f"pi_c_{p}"] = np.where(ok[p], n * (n - 1) / 2, 0).astype(float)
    for a, b in pairs:
        (a1, n1), (a2, n2) = counts[a], counts[b]
        both = ok[a] & ok[b]
        s[f"dxy_d_{pair_key(a, b)}"] = np.where(both, a1 * (n2 - a2) + (n1 - a1) * a2, 0).astype(float)
        s[f"dxy_c_{pair_key(a, b)}"] = np.where(both, n1 * n2, 0).astype(float)
    called = gt >= 0
    carriers_alt = ((gt > 0) & called).sum(1)
    carriers_ref = ((gt < 2) & called).sum(1)
    tot_alt = np.where(called, gt, 0).sum(1)
    tot_n = 2 * called.sum(1)
    s["snp"] = ((tot_alt > 0) & (tot_alt < tot_n)).astype(float)
    s["informative"] = ((carriers_alt >= 2) & (carriers_ref >= 2) & (s["snp"] > 0)).astype(float)
    s["missing_cells"] = (~called).sum(1).astype(float)
    s["cells"] = np.full(n_sites, float(m))
    if abba:
        p = {}
        okall = np.ones(n_sites, bool)
        for role in ("P1", "P2", "P3", "O"):
            alt, n = counts[abba[role]]
            okall &= n > 0
            p[role] = np.divide(alt, n, out=np.zeros(n_sites), where=n > 0)
        flip = p["O"] > 0.5  # 외군에서 흔한 대립유전자를 조상형으로 극성화
        for role in p:
            p[role] = np.where(flip, 1 - p[role], p[role])
        p1, p2, p3, po = p["P1"], p["P2"], p["P3"], p["O"]
        ab = (1 - p1) * p2 * p3 * (1 - po)
        ba = p1 * (1 - p2) * p3 * (1 - po)
        pd = np.maximum(p2, p3)
        ab_d = (1 - p1) * pd * pd * (1 - po)
        ba_d = p1 * (1 - pd) * pd * (1 - po)
        z = ~okall
        for k, v in (("abba", ab), ("baba", ba), ("abba_fd", ab_d), ("baba_fd", ba_d)):
            v = v.copy()
            v[z] = 0
            s[k] = v
        s["abba_sites"] = (((ab + ba) > 0) & okall).astype(float)
    return s


class BinAccumulator:
    """구간을 step 크기 bin으로 나눠 위치별 기여값을 더한다. 창은 bin을 이어 붙여 만든다."""

    def __init__(self, start, end, step):
        self.start, self.end, self.step = start, end, step
        self.nbins = (end - start) // step + 1
        self.sums = {}

    def add(self, pos, stats):
        b = (pos - self.start) // self.step
        for k, v in stats.items():
            acc = self.sums.setdefault(k, np.zeros(self.nbins))
            acc += np.bincount(b, weights=v, minlength=self.nbins)[: self.nbins]

    def windows(self, window):
        """step 간격으로 미끄러지는 길이 window의 창 합계 (window는 step의 배수)."""
        k = window // self.step
        if k < 1 or window % self.step:
            raise ValueError("window는 step의 정수배여야 합니다")
        nwin = self.nbins - k + 1
        starts = self.start + np.arange(nwin) * self.step
        out = {"start": starts, "end": starts + window - 1}
        for key, v in self.sums.items():
            c = np.concatenate([[0], np.cumsum(v)])
            out[key] = c[k:] - c[:-k]
        return out

    def blocks_fixed(self, block, exclude=None):
        """잭나이프용 블록 합계. 같은 bin 집합을 쓰므로 블록 크기가 달라도 합산 D 는 같다.

        - 마지막의 짧은 블록도 버리지 않는다.
        - exclude=(lo, hi): 그 범위와 겹치는 bin 을 블록 크기와 상관없이 똑같이 뺀다.
        """
        bstart = self.start + np.arange(self.nbins) * self.step
        keep = np.ones(self.nbins, bool)
        if exclude is not None:
            lo, hi = exclude
            keep &= ~((bstart + self.step - 1 >= lo) & (bstart <= hi))
        bid = (bstart - self.start) // block
        nb = int(bid.max()) + 1
        out = {"start": self.start + np.arange(nb) * block}
        out["end"] = out["start"] + block - 1
        for key, v in self.sums.items():
            out[key] = np.bincount(bid[keep], weights=v[keep], minlength=nb)
        out["kept_bins"] = int(keep.sum())
        return out

    def nonoverlap(self, window):
        k = window // self.step
        w = self.windows(window)
        idx = np.arange(0, len(w["start"]), k)
        return {key: v[idx] for key, v in w.items()}


def summarize(sums, pops, pairs, abba=None, length=None, min_abba_sites=20):
    """합계 dict(스칼라 또는 배열) → 지표 dict."""
    def div(a, b):
        a, b = np.asarray(a, float), np.asarray(b, float)
        return np.divide(a, b, out=np.full(np.broadcast(a, b).shape, np.nan), where=b > 0)

    out = {
        "sites_in_vcf": sums["sites"],
        "callable_bp": sums["callable_all"],
        "snps": sums["snp"],
        "informative_sites": sums["informative"],
        "missing_fraction": div(sums["missing_cells"], sums["cells"]),
    }
    if length is not None:
        out["callable_fraction"] = div(sums["callable_all"], length)
    for p in pops:
        out[f"pi_{p}"] = div(sums[f"pi_d_{p}"], sums[f"pi_c_{p}"])
        out[f"callable_bp_{p}"] = sums[f"callable_{p}"]
    for a, b in pairs:
        k = pair_key(a, b)
        out[f"dxy_{k}"] = div(sums[f"dxy_d_{k}"], sums[f"dxy_c_{k}"])
    if abba:
        ab, ba = np.asarray(sums["abba"]), np.asarray(sums["baba"])
        d = div(ab - ba, ab + ba)
        den = np.asarray(sums["abba_fd"]) - np.asarray(sums["baba_fd"])
        fd = div(ab - ba, den)
        enough = np.asarray(sums["abba_sites"]) >= min_abba_sites
        # Martin et al. 2015: fd는 D>0인 구간에서만 의미가 있다. 음수/NA를 숨기지 않고 NaN으로 표시.
        fd = np.where((d > 0) & (den > 0) & enough, fd, np.nan)
        out["D"] = np.where(enough, d, np.nan)
        out["D_raw"] = d
        out["fd_den"] = den
        out["fd"] = fd
        out["abba_baba_sites"] = sums["abba_sites"]
    return out


def jackknife_D(block_abba, block_baba):
    """블록별 ABBA/BABA 합으로 delete-one 블록 잭나이프."""
    ab, ba = np.asarray(block_abba, float), np.asarray(block_baba, float)
    keep = (ab + ba) > 0
    ab, ba = ab[keep], ba[keep]
    nb = len(ab)
    if nb < 2:
        return {"D": np.nan, "se": np.nan, "z": np.nan, "n_blocks": nb}
    D = (ab.sum() - ba.sum()) / (ab.sum() + ba.sum())
    loo = ((ab.sum() - ab) - (ba.sum() - ba)) / ((ab.sum() - ab) + (ba.sum() - ba))
    se = np.sqrt((nb - 1) / nb * np.sum((loo - loo.mean()) ** 2))
    return {"D": D, "se": se, "z": D / se if se > 0 else np.nan, "n_blocks": nb}


def individual_distance_blocks(gt, pos, block):
    """개체 간 유전자형 거리(|g_i-g_j|/2)를 블록별 (차이합, 비교수)로 반환. 이형접합=0.5 차이."""
    m = gt.shape[1]
    bidx = (pos - pos.min()) // block
    nb = int(bidx.max()) + 1 if len(pos) else 0
    D = np.zeros((nb, m, m))
    C = np.zeros((nb, m, m))
    called = gt >= 0
    g = gt.astype(float)
    for i in range(m):
        for j in range(i + 1, m):
            both = called[:, i] & called[:, j]
            diff = np.abs(g[:, i] - g[:, j]) / 2.0
            D[:, i, j] = np.bincount(bidx[both], weights=diff[both], minlength=nb)
            C[:, i, j] = np.bincount(bidx[both], minlength=nb)
    D += D.transpose(0, 2, 1)
    C += C.transpose(0, 2, 1)
    return D, C


def fd_status(D_raw, den, abba_sites, min_abba_sites=20):
    """fd 가 비어 있는 이유를 구분한다(구간 하나, 스칼라)."""
    if not np.isfinite(D_raw) or abba_sites < min_abba_sites:
        return f"정보 부족 (ABBA/BABA 자리 {int(abba_sites)} < {min_abba_sites})"
    if D_raw <= 0:
        return "D ≤ 0 → 규칙상 미보고"
    if not np.isfinite(den) or den <= 0:
        return "분모 ≤ 0 → 계산 불가"
    return "계산됨"
