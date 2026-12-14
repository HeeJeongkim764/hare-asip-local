#!/usr/bin/env python3
"""all-sites VCF 에서 염색체 전체에 고르게 흩어진 구간을 뽑아 개체별 깊이(DP) 중앙값을 잰다.

run_asip.py 의 깊이 상한(max_dp = 중앙값 × max_dp_factor)을 정할 때 쓴다.
(기본 'auto' 는 VCF 첫 부분만 보고 정해서, 염색체 끝처럼 깊이가 낮은 곳이면 상한이 너무 낮아진다)

  conda activate asipmap
  python tools/dp_medians.py --vcf ~/asip_data/vcf/chr04_allsites_out.vcf.gz --chrom chr04 \
      --out ~/asip_data/metadata/dp_medians.tsv
"""
import argparse
import statistics
import subprocess


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--n-regions", type=int, default=100)
    ap.add_argument("--region-bp", type=int, default=20000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    samples = subprocess.run(["bcftools", "query", "-l", a.vcf], capture_output=True, text=True,
                             check=True).stdout.split()
    hdr = subprocess.run(["bcftools", "view", "-h", a.vcf], capture_output=True, text=True, check=True).stdout
    length = next(int(x.split("length=")[1].split(",")[0].rstrip(">")) for x in hdr.splitlines()
                  if x.startswith(f"##contig=<ID={a.chrom},"))
    step = length // a.n_regions
    regs = ",".join(f"{a.chrom}:{i * step + step // 2 + 1}-{i * step + step // 2 + a.region_bp}"
                    for i in range(a.n_regions))
    out = subprocess.run(["bcftools", "query", "-r", regs, "-f", "[%GT:%DP\t]\n", a.vcf],
                         capture_output=True, text=True, check=True).stdout
    vals = [[] for _ in samples]
    for line in out.splitlines():
        for j, f in enumerate(line.rstrip("\t").split("\t")):
            gt, _, dp = f.partition(":")
            if gt not in ("./.", ".") and dp not in (".", "", "0"):
                vals[j].append(int(dp))
    with open(a.out, "w") as fh:
        for s, v in zip(samples, vals):
            m = statistics.median(v) if v else float("nan")
            fh.write(f"{s}\t{m}\n")
            print(f"{s:15s} 깊이 중앙값 {m:5.1f}  (자리 {len(v):,}개)")
    print(f"→ {a.out}  ({a.n_regions}개 구간 × {a.region_bp:,} bp, 염색체 길이 {length:,})")


if __name__ == "__main__":
    main()
