"""All-sites VCF 스트리밍 리더.

- 불변 위치(ALT='.')와 이중대립 SNP만 남긴다. 인델·다중대립·중복 위치는 건너뛰고 사유별로 센다.
- pysam/tabix 없이 동작한다. 염색체 전체가 아니라 필요한 구간만 쓰려면 서버에서 먼저
  `bcftools view -r chr4:1-5000000 in.vcf.gz -Oz -o sub.vcf.gz` 로 잘라 두면 빠르다.
- 좌표: VCF POS는 1-based.
"""
from __future__ import annotations

import gzip
from collections import Counter

import numpy as np

BASES = {"A", "C", "G", "T"}


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


def read_samples(path):
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
    raise ValueError(f"{path}: #CHROM 헤더가 없습니다")


def _int(x):
    try:
        return int(x)
    except ValueError:
        return -1


def iter_chunks(path, chrom, start=1, end=None, chunk_size=200_000, skipped=None):
    """구간 [start, end](1-based, 닫힌 구간)의 위치를 chunk 단위 dict로 돌려준다.

    반환 dict: pos(int64), ref/alt(U1), gt(int8; ALT 대립유전자 수 0/1/2, 결측 -1),
    dp(int32; 결측 -1), gq(int32; GQ 없으면 RGQ, 둘 다 없으면 -1), qual(float; 결측 nan),
    filt_pass(bool), is_snp(bool)
    """
    skipped = skipped if skipped is not None else Counter()
    samples = read_samples(path)
    m = len(samples)
    buf = []
    last_pos = -1

    def flush():
        n = len(buf)
        out = {
            "pos": np.empty(n, np.int64), "ref": np.empty(n, "U1"), "alt": np.empty(n, "U1"),
            "gt": np.full((n, m), -1, np.int8), "dp": np.full((n, m), -1, np.int32),
            "gq": np.full((n, m), -1, np.int32), "qual": np.full(n, np.nan),
            "filt_pass": np.ones(n, bool), "is_snp": np.zeros(n, bool),
        }
        for i, (pos, ref, alt, qual, filt, fmt, sfields) in enumerate(buf):
            out["pos"][i] = pos
            out["ref"][i] = ref
            out["alt"][i] = alt if alt != "." else ref
            out["is_snp"][i] = alt != "."
            if qual != ".":
                out["qual"][i] = float(qual)
            out["filt_pass"][i] = filt in ("PASS", ".")
            keys = fmt.split(":")
            igt = keys.index("GT") if "GT" in keys else -1
            idp = keys.index("DP") if "DP" in keys else -1
            igq = keys.index("GQ") if "GQ" in keys else (keys.index("RGQ") if "RGQ" in keys else -1)
            for j, sf in enumerate(sfields):
                parts = sf.split(":")
                if igt >= 0 and igt < len(parts):
                    g = parts[igt]
                    if len(g) == 3 and g[1] in "/|" and g[0] in "01" and g[2] in "01":
                        out["gt"][i, j] = (g[0] == "1") + (g[2] == "1")
                    elif g not in ("./.", ".|.", "."):
                        skipped["genotype_not_diploid_biallelic"] += 1
                if 0 <= idp < len(parts):
                    out["dp"][i, j] = _int(parts[idp])
                if 0 <= igq < len(parts):
                    out["gq"][i, j] = _int(parts[igq])
        buf.clear()
        return out

    with open_text(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != chrom:
                skipped["other_chrom"] += 1
                continue
            pos = int(f[1])
            if pos < start:
                continue
            if end is not None and pos > end:
                break  # VCF는 정렬돼 있다고 가정
            ref, alt = f[3].upper(), f[4].upper()
            if len(ref) != 1 or ref not in BASES:
                skipped["ref_not_single_base"] += 1
                continue
            if alt in (".", "<NON_REF>"):
                alt = "."
            elif alt not in BASES:
                skipped["indel_or_multiallelic"] += 1
                continue
            if pos == last_pos:
                skipped["duplicate_position"] += 1
                continue
            last_pos = pos
            buf.append((pos, ref, alt, f[5], f[6], f[8], f[9:9 + m]))
            if len(buf) >= chunk_size:
                yield flush()
    if buf:
        yield flush()


def callable_genotypes(ch, min_dp=5, max_dp=None, min_gq=20, min_qual=0.0, require_gq=False):
    """필터를 통과하지 못한 (위치, 개체) 유전자형을 -1(결측)로 바꾼 사본을 돌려준다.

    낮은 깊이 위치를 참조서열(0/0)로 채우지 않고 결측으로 남기는 것이 핵심이다.
    max_dp: None 또는 개체별 배열.
    """
    gt = ch["gt"].copy()
    ok = gt >= 0
    dp = ch["dp"]
    ok &= dp >= min_dp
    if max_dp is not None:
        ok &= dp <= np.asarray(max_dp)[None, :]
    gq = ch["gq"]
    if require_gq:
        ok &= gq >= min_gq
    else:
        ok &= (gq < 0) | (gq >= min_gq)
    site_ok = ch["filt_pass"].copy()
    # QUAL은 변이 위치에만 적용(불변 위치 QUAL은 보통 '.')
    q = ch["qual"]
    site_ok &= ~(ch["is_snp"] & ~np.isnan(q) & (q < min_qual))
    ok &= site_ok[:, None]
    gt[~ok] = -1
    return gt
