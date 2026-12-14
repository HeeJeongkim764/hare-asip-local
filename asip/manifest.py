"""STEP 1: sample_manifest.tsv 검증과 집단 구성, 진행 기준 G1/G3 판정.

한 행 = 한 SRA Run. 같은 individual_id의 여러 Run은 한 개체(VCF 표본 하나)로 합쳐 센다.
겨울 털색이 unknown인 개체는 털색 기준 집단에 자동으로 들어가지 않는다.
"""
from __future__ import annotations

import re

import pandas as pd

REQUIRED = [
    "sample_id", "individual_id", "species", "population", "winter_colour", "phenotype_evidence",
    "biosample", "run_accession", "library_strategy", "reference_build", "source", "inclusion",
]
COLOURS = {"white", "brown", "gray", "non-white", "unknown"}


def load_manifest(path):
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"manifest 필수 열 누락: {missing}")
    return df


def validate(df, vcf_samples, populations, core_groups, min_individuals, reference_build):
    issues = []

    def add(level, row, msg):
        issues.append({"level": level, "run_accession": row, "message": msg})

    for _, r in df.iterrows():
        run = r["run_accession"]
        if r["winter_colour"] not in COLOURS:
            add("ERROR", run, f"winter_colour 값 '{r['winter_colour']}'는 {sorted(COLOURS)} 중 하나여야 함")
        if not re.fullmatch(r"SAM[NED][A-Z]?\d+", r["biosample"]):
            add("WARN", run, f"BioSample 형식이 아님: {r['biosample']}")
        if not re.fullmatch(r"[SED]RR\d+", r["run_accession"]):
            add("WARN", run, f"Run 접근번호 형식이 아님: {run}")
        if r["inclusion"] == "yes" and r["library_strategy"].upper() != "WGS":
            add("ERROR", run, f"포함 표본인데 library_strategy={r['library_strategy']} (비코딩 분석은 WGS 필요)")
        if r["inclusion"] == "yes" and r["winter_colour"] != "unknown" and not r["phenotype_evidence"].strip():
            add("ERROR", run, "겨울 털색 근거(phenotype_evidence)가 비어 있음")
        if r["inclusion"] != "yes" and not r.get("exclusion_reason", "").strip():
            add("WARN", run, "제외 표본인데 exclusion_reason이 비어 있음")
    dup = df[df.duplicated("run_accession", keep=False)]
    for run in sorted(set(dup["run_accession"])):
        add("ERROR", run, "같은 run_accession이 여러 행에 있음")
    for ind, g in df.groupby("individual_id"):
        if g["sample_id"].nunique() > 1:
            add("ERROR", ind, f"한 개체에 sample_id가 여러 개: {sorted(g['sample_id'].unique())}")
        if g["winter_colour"].nunique() > 1:
            add("ERROR", ind, "한 개체의 Run들 사이에 겨울 털색 기록이 다름")

    inc = df[df["inclusion"] == "yes"]
    builds = sorted(set(inc["reference_build"]))
    g3 = builds == [reference_build]

    pops, counts = {}, {}
    for name, crit in populations.items():
        sel = inc.copy()
        for col, val in crit.items():
            sel = sel[sel[col] == val]
        inds = sel.drop_duplicates("individual_id")
        samples = list(inds["sample_id"])
        absent = [s for s in samples if s not in vcf_samples]
        for s in absent:
            add("ERROR", s, f"manifest 표본 {s}이(가) VCF 헤더에 없음")
        pops[name] = [s for s in samples if s in vcf_samples]
        counts[name] = len(pops[name])
    g1 = all(counts.get(g, 0) >= min_individuals for g in core_groups)
    errors = sum(i["level"] == "ERROR" for i in issues)
    gates = {
        "G1_phenotype_linked_WGS": {
            "pass": bool(g1 and errors == 0),
            "detail": {g: counts.get(g, 0) for g in core_groups},
            "rule": f"핵심 집단마다 표현형 확인 WGS 개체 ≥ {min_individuals}, manifest ERROR 0개",
            "n_errors": errors,
        },
        "G3_same_reference": {"pass": bool(g3), "detail": builds, "rule": f"모두 {reference_build}"},
    }
    return pops, counts, pd.DataFrame(issues, columns=["level", "run_accession", "message"]), gates
