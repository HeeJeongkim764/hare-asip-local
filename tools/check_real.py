#!/usr/bin/env python3
"""실제 데이터 재현 결과를 서버 결과(정답)와 대조한다.

    python tools/check_real.py [repro/repro_bundle]

비교하는 것
- DNA: 구간별 dXY 세 쌍, fd, 호출 비율, 정보 위치 수, 구간 계통수(Newick), 배경 창 비교(거리 비율, 창 수, 순위)
- RNA: ASIP의 개체별 평균 log2FC, p, 전체 유전자 중 순위
같은 코드와 같은 자료이므로 값이 사실상 같아야 한다(상대 오차 1e-6). 하나라도 다르면 종료 코드 1.
"""
import csv
import json
import math
import sys
from pathlib import Path

B = Path(sys.argv[1] if len(sys.argv) > 1 else "repro/repro_bundle")
ok_all = []


def same(a, b, tol=1e-6):
    if a is None or b is None or (isinstance(a, float) and math.isnan(a)) or (isinstance(b, float) and math.isnan(b)):
        na = a is None or (isinstance(a, float) and math.isnan(a))
        nb = b is None or (isinstance(b, float) and math.isnan(b))
        return na and nb
    if isinstance(a, str) or isinstance(b, str):
        return str(a) == str(b)
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def check(name, ok, detail=""):
    ok_all.append(ok)
    print(f"{'일치' if ok else '불일치'}  {name}{(': ' + detail) if detail else ''}")


def pct(x):
    return f"{100 * x:.2f}%"


# ---------------- DNA
exp = json.load(open(B / "expected" / "dna_summary.json", encoding="utf-8"))
got = json.load(open(B / "results_repro_dna" / "summary.json", encoding="utf-8"))
ereg = {r["region_id"]: r for r in exp["regions"]}
greg = {r["region_id"]: r for r in got["regions"]}
keys = ["dxy_SSH_brown__BTJ", "dxy_SSH_white__BTJ", "dxy_SSH_white__SSH_brown", "fd", "callable_fraction", "informative_sites"]
print("== DNA: 구간별 값")
for rid, e in ereg.items():
    g = greg.get(rid)
    if g is None:
        check(rid, False, "재현 결과에 구간이 없음")
        continue
    bad = [k for k in keys if k in e and not same(e.get(k), g.get(k))]
    check(rid, not bad, "모든 값 같음" if not bad else "다른 값: " + ", ".join(f"{k} {e.get(k)} vs {g.get(k)}" for k in bad))
print("== DNA: 계통수")
for rid, nwk in exp.get("region_newick", {}).items():
    check(f"{rid} 나무", got.get("region_newick", {}).get(rid) == nwk)
print("== DNA: 배경 창 비교")
eb, gb = exp["background"], got["background"]
for k in ("focal_ratio", "n_background", "background_median", "percentile_ratio"):
    check(f"배경 {k}", same(eb.get(k), gb.get(k)), f"정답 {eb.get(k)} / 재현 {gb.get(k)}")

focal = exp["config"]["dna"]["focal_region"] if "config" in exp and "dna" in exp["config"] else None
f = greg.get(focal) if focal else None
if f:
    print("\n발표 숫자 (재현값)")
    print(f"  갈색형–잭토끼 dXY {pct(f['dxy_SSH_brown__BTJ'])} · 흰색형–잭토끼 {pct(f['dxy_SSH_white__BTJ'])} · "
          f"흰색형–갈색형 {pct(f['dxy_SSH_white__SSH_brown'])}")
    print(f"  거리 비율 {gb['focal_ratio']:.3f} · 배경 {gb['n_background']}개 중 백분위 {gb['percentile_ratio']} · fd {f.get('fd')}")

# ---------------- RNA
ef = B / "expected" / "expr_focal.tsv"
cfg = json.load(open(B / "config_expr_repro.json", encoding="utf-8"))
print("\n== RNA: 관심 유전자")
exp_rows = {}
if ef.exists():
    with open(ef) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            exp_rows[(r["analysis"], r["gene_id"])] = r
for a in cfg["expression"]["analyses"]:
    t = B / "results_repro_expr" / "tables" / f"expression_contrasts_{a['name']}.tsv"
    with open(t) as fh:
        rd = list(csv.DictReader(fh, delimiter="\t"))
    vals = sorted(float(r["mean_log2FC"]) for r in rd if r["mean_log2FC"] not in ("", "nan"))
    for r in rd:
        if r["gene_id"] not in a.get("focal_genes", ["ASIP"]):
            continue
        x = float(r["mean_log2FC"])
        rank = sum(v <= x for v in vals) / len(vals)
        k = sum(v < x for v in vals) + 1
        line = f"{a['name']} {r['gene_id']}: 평균 log2FC {x:.3f}, 전체 {len(vals):,}개 중 {k}번째로 낮음 (하위 {100 * k / len(vals):.3f}%)"
        e = exp_rows.get((a["name"], r["gene_id"]))
        if e:
            ok = same(x, float(e["mean_log2FC"])) and same(float(r["p"]), float(e["p"])) and int(e["n_genes"]) == len(vals)
            check(line, ok, "" if ok else f"정답 log2FC {e['mean_log2FC']}, p {e['p']}, 유전자 {e['n_genes']}")
        else:
            print(f"참고  {line} (서버 정답 표가 없어 값만 표시)")

# ---------------- DESeq2
import os
ed = B / "expected" / "deseq2_focal.tsv"
print("\n== DESeq2: 관심 유전자 (~ 개체 + 단계)")
if not ed.exists():
    print("참고  서버 DESeq2 정답 표가 묶음에 없음")
else:
    with open(ed) as fh:
        erows = list(csv.DictReader(fh, delimiter="\t"))
    for e in erows:
        t = B / "results_repro_expr" / "tables" / f"deseq2_{e['analysis']}.tsv"
        if not t.exists():
            msg = f"{e['analysis']} {e['gene']}: DESeq2를 돌리지 않음 (R과 DESeq2 필요: envs/real.yml)"
            if os.environ.get("REQUIRE_DESEQ2"):
                check(msg, False)
            else:
                print("건너뜀  " + msg)
            continue
        with open(t) as fh:
            rd = list(csv.DictReader(fh, delimiter="\t"))
        g = next(((i, r) for i, r in enumerate(rd, 1) if r["gene"] == e["gene"]), None)
        if g is None:
            check(f"{e['analysis']} {e['gene']}", False, "재현 결과에 유전자가 없음")
            continue
        i, r = g
        lfc, pa = float(r["log2FoldChange"]), float(r["padj"])
        # DESeq2 버전이 다르면 마지막 자리가 조금 다를 수 있어 log2FC ±0.01, 보정 p ±5%로 본다
        ok = abs(lfc - float(e["log2FoldChange"])) <= 0.01 and abs(pa - float(e["padj"])) <= 0.05 * float(e["padj"]) + 1e-12
        check(f"{e['analysis']} {e['gene']}: log2FC {lfc:.2f} (SE {float(r['lfcSE']):.2f}), 보정 p {pa:.2g}, 순위 {i}/{len(rd)}", ok,
              "" if ok else f"정답 log2FC {float(e['log2FoldChange']):.3f}, 보정 p {float(e['padj']):.3g}, 순위 {e['rank']}/{e['n_genes']}")

print(f"\n{sum(ok_all)}/{len(ok_all)} 일치")
sys.exit(0 if ok_all and all(ok_all) else 1)
