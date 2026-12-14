#!/usr/bin/env python3
"""합성 데이터 시연 결과가 심어 둔 정답과 맞는지 자동으로 확인한다.

사용법:  python tools/check_synthetic.py [synthetic/results/summary.json]

make_synthetic.py는 1,000,001–1,210,000 bp 구간에 "갈색형이 잭토끼에서 받은 서열"을,
RNA에는 ASIP +2.5 log2 변화를 심는다. 코드가 제대로 작동하면 아래 검사가 모두 통과해야 한다.
하나라도 틀리면 종료 코드 1로 끝난다(GitHub Actions에서 빨간 X).
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from asip import trees as T  # noqa: E402

path = sys.argv[1] if len(sys.argv) > 1 else "synthetic/results/summary.json"
d = json.load(open(path, encoding="utf-8"))
reg = {r["region_id"]: r for r in d["regions"]}
results = []


def check(name, ok, detail):
    results.append(ok)
    print(f"{'통과' if ok else '실패'}  {name}: {detail}")


def ratio(r):
    return r["dxy_SSH_brown__BTJ"] / r["dxy_SSH_white__BTJ"]


# 1. 심어 둔 구간: 갈색형이 잭토끼에 가까워야 함
f = reg["ASIP_candidate_regulatory"]
check("심어 둔 구간의 거리 비율 < 0.5", ratio(f) < 0.5,
      f"갈색형–잭토끼 {f['dxy_SSH_brown__BTJ']:.4f} ÷ 흰색형–잭토끼 {f['dxy_SSH_white__BTJ']:.4f} = {ratio(f):.2f}")
fd = f.get("fd")
check("심어 둔 구간의 fd > 0.3", fd is not None and not math.isnan(fd) and fd > 0.3, f"fd = {fd}")

# 2. 주변 구간: 신호가 없어야 함
for rid in ("flank_left", "flank_right"):
    r = reg[rid]
    check(f"{rid} 거리 비율이 1 근처 (0.8–1.25)", 0.8 < ratio(r) < 1.25, f"{ratio(r):.2f}")
    fd = r.get("fd")
    check(f"{rid} fd가 작거나 미보고", fd is None or (isinstance(fd, float) and (math.isnan(fd) or fd < 0.2)),
          f"fd = {fd} ({r.get('fd_status')})")

# 3. 배경 창 비교: 심어 둔 구간이 가장 극단
bg = d["background"]
check("배경 창 중 최저 (백분위 0)", bg["percentile_ratio"] == 0.0,
      f"관심 {bg['focal_ratio']:.2f}, 배경 {bg['n_background']}개 중앙값 {bg['background_median']:.2f}")

# 4. 계통수: 심어 둔 구간에서 갈색형이 잭토끼와 한 무리
tree = T.parse_newick(d["region_newick"]["ASIP_candidate_regulatory"])
brown = {"SSH_B1", "SSH_B2", "SSH_B3"}
btj = {"BTJ1", "BTJ2"}
white = {"SSH_W1", "SSH_W2", "SSH_W3"}
together = any(brown | btj <= s and not (s & white) for _, s in T.clades(tree))
check("심어 둔 구간 나무에서 갈색형 + 잭토끼가 한 무리 (흰색형 제외)", together, "")

# 5. 발현: ASIP가 크게 변함
expr = os.path.join(os.path.dirname(path), "tables", "expression_contrasts_synthetic_main.tsv")
asip_fc = None
with open(expr, encoding="utf-8") as fh:
    head = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        row = dict(zip(head, line.rstrip("\n").split("\t")))
        if row["gene_id"] == "ASIP":
            asip_fc = float(row["mean_log2FC"])
            break
check("ASIP 발현 변화 > 2 (심은 값 +2.5)", asip_fc is not None and asip_fc > 2, f"mean log2FC = {asip_fc}")

n_ok = sum(results)
print(f"\n{n_ok}/{len(results)} 통과")
sys.exit(0 if all(results) else 1)
