#!/usr/bin/env python3
"""ENA Run 목록 + Jones 2018 Table S1 → metadata/sample_manifest.tsv (WGS Run만).

포함 규칙 (계획서 STEP 1)
- WGS이고, 개체 깊이 ≥ --min-depth(기본 8x)이고, 겨울 털색이 논문 표로 확인되고, 풀(pool)이 아닌 개체만 inclusion=yes
- 저심도(~1x) 개체는 털색이 확인돼도 inclusion=no ("저심도: 확장 분석(ANGSD)용")
- 털색은 Table S1 등 논문에 적힌 값만 쓴다. 지역이나 ASIP 유전형으로 추정하지 않는다.
사용법:
  python tools/build_manifest.py --runinfo ~/asip_data/metadata/runinfo_all.tsv \
      --table resources/jones2018_tableS1.tsv --out ~/asip_data/metadata/sample_manifest.tsv
"""
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict

REF = "lep.i01 (OryCun2.0 coordinates)"
# Table S1에 없거나 이름이 다른 표본: 논문 본문 근거와 함께 수동 지정
ALIAS = {"LAM.2013": "LAM.INE.2013", "LTM.2012": "LAM.CAT.2012", "Dolsen1": "DOlsen1"}
EXTRA = {
    # Jones et al. 2020 Am Nat: "whole-genome resequencing of three black-tailed jackrabbits from OR and CA"
    "Burke1": ("Lepus californicus", "brown", "OR/CA", "Jones 2020 Am Nat 본문: 신규 잭토끼 WGS (종 특성상 겨울 흰색화 없음)"),
    "Burke4": ("Lepus californicus", "brown", "OR/CA", "Jones 2020 Am Nat 본문: 신규 잭토끼 WGS (종 특성상 겨울 흰색화 없음)"),
    "Bauer6": ("Lepus californicus", "brown", "OR/CA", "Jones 2020 Am Nat 본문: 신규 잭토끼 WGS (종 특성상 겨울 흰색화 없음)"),
}
MANUAL_EXCLUDE = {
    "SAMN02782769": ("Lepus americanus", "Carneiro et al. 2014(PRJNA242290)의 외군 눈덧신토끼. ENA에는 굴토끼로 잘못 등록. "
                     "Jones 2018의 LAM.INE.2013(몬태나)과 같은 개체일 가능성이 있어 중복 위험으로 제외"),
}
COLS = ["sample_id", "individual_id", "species", "population", "location", "winter_colour", "phenotype_evidence",
        "collection_season", "biosample", "bioproject", "run_accession", "library_strategy", "sequencing_depth",
        "reference_build", "dna_rna_link", "source", "inclusion", "exclusion_reason"]


def clean_id(s):
    return re.sub(r"[^A-Za-z0-9_]", "_", s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runinfo", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-depth", type=float, default=8.0)
    ap.add_argument("--genome-size", type=float, default=2.74e9)
    a = ap.parse_args()

    tab = {}
    for r in csv.DictReader((l for l in open(a.table) if not l.startswith("#")), delimiter="\t"):
        tab[r["sample_id"]] = r
    runs = [r for r in csv.DictReader(open(a.runinfo), delimiter="\t") if r["library_strategy"].upper() == "WGS"]
    depth = defaultdict(float)
    for r in runs:
        depth[r["sample_accession"]] += float(r["base_count"] or 0) / a.genome_size

    out, summary = [], defaultdict(set)
    for r in runs:
        acc, alias = r["sample_accession"], r["sample_alias"].strip()
        key = ALIAS.get(alias, alias)
        d = depth[acc]
        row = dict.fromkeys(COLS, "")
        row.update(biosample=acc, run_accession=r["run_accession"], library_strategy="WGS",
                   sequencing_depth=f"{d:.1f}", reference_build=REF, dna_rna_link="none",
                   bioproject="PRJNA420081" if acc.startswith("SAMN0814") or acc.startswith("SAMN1399") else "",
                   location="")
        if acc in MANUAL_EXCLUDE:
            sp, why = MANUAL_EXCLUDE[acc]
            row.update(sample_id=clean_id(acc), individual_id=acc, species=sp, winter_colour="unknown",
                       source="manual", inclusion="no", exclusion_reason=why)
        elif key in tab:
            t = tab[key]
            row.update(sample_id=clean_id(key), individual_id=key, species=t["species"], population=t["locality"],
                       location=f"{t['latitude']} {t['longitude']}".strip(), winter_colour=t["winter_colour"],
                       phenotype_evidence="Jones et al. 2018 Science Table S1", source="Jones2018_TableS1")
            ok = d >= a.min_depth
            row.update(inclusion="yes" if ok else "no",
                       exclusion_reason="" if ok else f"저심도 {d:.1f}x < {a.min_depth}x: 개체 유전자형 불가, 확장 분석(ANGSD)용")
        elif key in EXTRA:
            sp, col, loc, ev = EXTRA[key]
            ok = d >= a.min_depth
            row.update(sample_id=clean_id(key), individual_id=key, species=sp, population=loc, winter_colour=col,
                       phenotype_evidence=ev, source="Jones2020_text", inclusion="yes" if ok else "no",
                       exclusion_reason="" if ok else f"저심도 {d:.1f}x")
        else:
            why = "여러 개체를 섞은 풀(pool) 자료" if "pool" in alias.lower() else "논문 표에 없음: 겨울 털색 출처 미확인"
            row.update(sample_id=clean_id(alias or acc), individual_id=alias or acc, species=r["scientific_name"],
                       winter_colour="unknown", source="ENA_only", inclusion="no", exclusion_reason=why)
        out.append(row)
        summary[(row["species"], row["winter_colour"], row["inclusion"])].add(row["individual_id"])

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(f"→ {a.out}: Run {len(out)}개, 개체 {len({r['individual_id'] for r in out})}명\n")
    print("종 | 겨울 털색 | 포함 | 개체 수 | 개체")
    for k in sorted(summary):
        ids = sorted(summary[k])
        print(f"{k[0]} | {k[1]} | {k[2]} | {len(ids)} | {', '.join(ids) if k[2] == 'yes' or len(ids) <= 4 else '…'}")
    inc = [r for r in out if r["inclusion"] == "yes"]
    white = {r["individual_id"] for r in inc if r["species"] == "Lepus americanus" and r["winter_colour"] == "white"}
    brown = {r["individual_id"] for r in inc if r["species"] == "Lepus americanus" and r["winter_colour"] == "brown"}
    btj = {r["individual_id"] for r in inc if r["species"] == "Lepus californicus"}
    g1 = len(white) >= 2 and len(brown) >= 2 and len(btj) >= 2
    print(f"\nG1 예비 판정: 흰색형 {len(white)} · 갈색형 {len(brown)} · 잭토끼 {len(btj)} → {'통과' if g1 else '미통과'} "
          f"(최종 판정은 VCF 표본 이름과 대조하는 run_asip.py --steps manifest에서)")


if __name__ == "__main__":
    main()
