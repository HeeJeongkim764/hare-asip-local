#!/usr/bin/env python3
"""토끼(Oryctolagus) 참조 서열을 외집단 '가상 개체'로 all-sites VCF에 붙인다.

lep.i01 은 OryCun2.0 좌표를 그대로 쓰므로, 같은 위치의 토끼 염기를 바로 대응시킬 수 있다.
  토끼 염기 == REF → 0/0,  == ALT → 1/1,  그 밖(N, 다른 염기, indel) → ./.
DP=20, GQ=99 로 채워 run_asip.py 의 깊이·품질 필터를 통과하게 한다(관측값이 아니라 참조 서열임).

매핑 단계가 남긴 조각 VCF(mapping/call/part_*.vcf.gz)를 병렬로 처리한 뒤 하나로 합친다.
실행 환경: bcftools 가 있는 환경(conda activate asipmap)

  python tools/add_outgroup.py \
     --parts ~/asip_data/mapping/call/regions.tsv \
     --fasta ~/asip_data/reference/Oryctolagus_cuniculus.OryCun2.0.dna.chromosome.4.fa.gz \
     --out ~/asip_data/vcf/chr04_allsites_out.vcf.gz \
     --manifest ~/asip_data/metadata/sample_manifest.tsv
"""
import argparse
import csv
import gzip
import os
import subprocess
import sys
from collections import Counter
from multiprocessing import Pool

SEQ = None


def read_fasta(path, want=None):
    op = gzip.open if path.endswith(".gz") else open
    name, chunks, seqs = None, [], {}
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        seqs[name] = "".join(chunks)
    if want:
        if want not in seqs:
            sys.exit(f"FASTA 에 {want} 서열이 없음 (있는 것: {list(seqs)[:5]})")
        return seqs[want]
    if len(seqs) != 1:
        sys.exit(f"FASTA 서열이 {len(seqs)}개 → --fasta-chrom 으로 하나를 고르세요")
    return next(iter(seqs.values()))


def init(seq):
    global SEQ
    SEQ = seq


def sample_field(fmt, gt):
    vals = {"GT": gt, "DP": "20", "GQ": "99"}
    return ":".join(vals.get(k, ".") for k in fmt.split(":"))


def process(job):
    src, dst, name = job
    st = Counter()
    p = subprocess.Popen(["bcftools", "view", "-Oz", "-o", dst], stdin=subprocess.PIPE, text=True)
    out = p.stdin
    with gzip.open(src, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                out.write(line)
                continue
            if line.startswith("#CHROM"):
                out.write('##source=add_outgroup.py (OryCun2.0 reference base as pseudo-sample)\n')
                out.write(line.rstrip("\n") + "\t" + name + "\n")
                continue
            f = line.rstrip("\n").split("\t")
            pos, ref, alt, fmt = int(f[1]), f[3].upper(), f[4].upper(), f[8]
            b = SEQ[pos - 1] if pos <= len(SEQ) else "N"
            gt = "./."
            if len(ref) == 1 and b in "ACGT":
                alts = [] if alt in (".", "<*>") else alt.split(",")
                if b == ref:
                    gt = "0/0"
                    st["same_as_REF"] += 1
                elif b in alts and len(alts[alts.index(b)]) == 1:
                    k = alts.index(b) + 1
                    gt = f"{k}/{k}"
                    st["same_as_ALT"] += 1
                else:
                    st["other_base"] += 1
            else:
                st["N_or_indel"] += 1
            out.write(line.rstrip("\n") + "\t" + sample_field(fmt, gt) + "\n")
    out.close()
    if p.wait() != 0:
        raise RuntimeError(f"bcftools view 실패: {src}")
    return st


def add_manifest_row(path, name, ref_build):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    cols = list(rows[0].keys())
    if any(r["sample_id"] == name for r in rows):
        print(f"manifest 에 {name} 이미 있음 → 그대로 둠")
        return
    if not ref_build:
        ref_build = next((r["reference_build"] for r in rows if r.get("inclusion") == "yes"), "")
    new = {c: "" for c in cols}
    new.update(sample_id=name, individual_id=name, species="Oryctolagus cuniculus", population="reference",
               winter_colour="unknown", phenotype_evidence="", biosample="-", run_accession="OryCun2.0_chr4",
               library_strategy="WGS", reference_build=ref_build, source="Ensembl104 OryCun2.0 chromosome 4 FASTA",
               inclusion="yes", exclusion_reason="")
    with open(path, "a", newline="") as fh:
        csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n").writerow(new)
    print(f"manifest 에 외집단 행 추가: {name} (reference_build = {ref_build})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", required=True, help="map_and_call.sh 가 만든 call/regions.tsv")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--fasta-chrom", default=None, help="FASTA 안 서열 이름(하나뿐이면 생략)")
    ap.add_argument("--name", default="OryCun2_ref")
    ap.add_argument("--out", required=True)
    ap.add_argument("--manifest", default=None)
    ap.add_argument("--reference-build", default=None)
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 20)))
    a = ap.parse_args()

    seq = read_fasta(a.fasta, a.fasta_chrom)
    print(f"토끼 서열 {len(seq):,} bp 읽음")
    parts = [line.rstrip("\n").split("\t")[1] for line in open(a.parts) if line.strip()]
    tmpdir = os.path.join(os.path.dirname(os.path.abspath(a.out)), "out_parts")
    os.makedirs(tmpdir, exist_ok=True)
    jobs = [(p, os.path.join(tmpdir, os.path.basename(p)), a.name) for p in parts]
    with Pool(min(a.threads, len(jobs)), initializer=init, initargs=(seq,)) as pool:
        stats = pool.map(process, jobs)
    total = sum(stats, Counter())
    subprocess.run(["bcftools", "concat", "-Oz", "-o", a.out] + [j[1] for j in jobs], check=True)
    subprocess.run(["bcftools", "index", "-t", "-f", a.out], check=True)
    for j in jobs:
        os.remove(j[1])
    os.rmdir(tmpdir)

    n = sum(total.values())
    called = total["same_as_REF"] + total["same_as_ALT"] + total["other_base"]
    print(f"\n→ {a.out}")
    for k in ("same_as_REF", "same_as_ALT", "other_base", "N_or_indel"):
        print(f"  {k:12s} {total[k]:>12,}  ({total[k] / n:6.1%})")
    if called:
        print(f"  토끼 염기가 있는 자리 중 REF 와 같은 비율: {total['same_as_REF'] / called:.1%} "
              f"(좌표가 맞으면 90% 이상이어야 함)")
    if a.manifest:
        add_manifest_row(a.manifest, a.name, a.reference_build)


if __name__ == "__main__":
    main()
