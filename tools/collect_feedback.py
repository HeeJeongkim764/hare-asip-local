#!/usr/bin/env python3
"""피드백 반영 실행(본 분석 + 개체 하나씩 제외 + 저심도 제외)의 결과를 표 하나로 모은다.

  python tools/collect_feedback.py --data ~/asip_data
→ ~/asip_data/results_feedback_summary.tsv  와 화면 출력
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from asip import trees as T  # noqa: E402

FOCAL = "ASIP_5prime_candidate_20kb"
TRACT = "introgression_tract_Jones2020"


def brown_in_btj(newick, pops):
    """갈색형 전원이 잭토끼와 한 무리(흰색형 없이)에 들어가는가."""
    if not newick:
        return None
    tree = T.parse_newick(newick)
    brown, btj, white = set(pops.get("SSH_brown", [])), set(pops.get("BTJ", [])), set(pops.get("SSH_white", []))
    for node, tips in T.clades(tree):
        tips = set(tips)
        if brown <= tips and tips & btj and not tips & white:
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    a = ap.parse_args()
    D = Path(a.data).expanduser()
    runs = [("본 분석", D / "results_fb_main"), ("저심도 5개체 제외", D / "results_highdepth")]
    runs += [(f"제외: {p.name}", p) for p in sorted((D / "results_loo").glob("*"))]
    rows = []
    for label, p in runs:
        f = p / "summary.json"
        if not f.exists():
            rows.append({"실행": label, "상태": "결과 없음"})
            continue
        s = json.loads(f.read_text())
        reg = {r["region_id"]: r for r in s.get("regions", [])}
        fr, tr = reg.get(FOCAL, {}), reg.get(TRACT, {})
        pops = s.get("pops_used", {})
        b = s.get("background", {})
        rows.append({
            "실행": label, "상태": "완료",
            "집단 크기": "/".join(str(len(pops.get(k, []))) for k in ("SSH_white", "SSH_brown", "BTJ")),
            "5′ dXY 갈색–잭(%)": round(100 * fr.get("dxy_SSH_brown__BTJ", float("nan")), 3),
            "5′ dXY 흰색–잭(%)": round(100 * fr.get("dxy_SSH_white__BTJ", float("nan")), 3),
            "5′ 같은위치 dXY 비": round(fr.get("dxycommon_SSH_brown__BTJ", float("nan")) /
                                    fr.get("dxycommon_SSH_white__BTJ", float("nan")), 3)
            if fr.get("dxycommon_SSH_white__BTJ") else None,
            "5′ 비율": round(b.get("focal_ratio", float("nan")), 3),
            "배경 백분위": b.get("percentile_ratio"), "배경 창 수": b.get("n_background"),
            "5′ fd": fr.get("fd"), "유입구간 fd": tr.get("fd"),
            "5′ 나무: 갈색형⊂잭토끼": brown_in_btj(s.get("region_newick", {}).get(FOCAL), pops),
            "유입구간 나무: 갈색형⊂잭토끼": brown_in_btj(s.get("region_newick", {}).get(TRACT), pops),
            "5′ callable": fr.get("callable_fraction"),
        })
    df = pd.DataFrame(rows)
    out = D / "results_feedback_summary.tsv"
    df.to_csv(out, sep="\t", index=False)
    with pd.option_context("display.max_columns", None, "display.width", 250):
        print(df.to_string(index=False))
    print(f"\n→ {out}")


if __name__ == "__main__":
    main()
