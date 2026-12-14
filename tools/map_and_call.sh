#!/usr/bin/env bash
# =====================================================================
# 매핑 → 개체별 BAM → chr04 all-sites VCF
#   sample_manifest.tsv 에서 inclusion=yes 인 Run만 사용
#   VCF 샘플 이름 = manifest 의 sample_id (run_asip.py 가 이 이름으로 찾음)
#
# 실행 (둘 중 하나)
#   sbatch tools/map_and_call.sh                        # SLURM 이 있을 때
#   nohup setsid bash tools/map_and_call.sh > ~/asip_map.log 2>&1 < /dev/null &
#
# 단계만 골라 돌리기:  STEPS="index map call" (기본 셋 다)
# 이미 끝난 개체·조각은 건너뛰므로, 중간에 끊겨도 같은 명령으로 다시 돌리면 이어서 함
# =====================================================================
#SBATCH -J asip_map
#SBATCH -p cpu
#SBATCH -t 7-00:00:00
#SBATCH -c 20
#SBATCH --mem=96G
#SBATCH -o asip_map_%j.log
set -euo pipefail

DATA=${ASIP_DATA:-$HOME/asip_data}
THREADS=${THREADS:-${SLURM_CPUS_PER_TASK:-20}}
REF=${REF:-$DATA/reference/lep.i01.fasta}
MAN=${MANIFEST:-$DATA/metadata/sample_manifest.tsv}
CHROM=${CHROM:-chr04}
STEPS=${STEPS:-"index map call"}
ALIGNER=${ALIGNER:-auto}          # auto | bwa-mem2 | bwa
MINMQ=${MINMQ:-20}; MINBQ=${MINBQ:-20}
OUT=$DATA/mapping
VCF=$DATA/vcf/${CHROM}_allsites.vcf.gz
mkdir -p "$OUT"/{bam,tmp,logs} "$DATA/vcf"
log(){ echo "[$(date '+%F %T')] $*"; }
has(){ [[ " $STEPS " == *" $1 "* ]]; }

for t in samtools bcftools python3; do command -v $t >/dev/null || { echo "$t 없음: conda activate asipmap 하세요"; exit 1; }; done
[ -s "$MAN" ] || { echo "manifest 없음: $MAN"; exit 1; }
# bcftools 1.6 미만에는 mpileup 이 없음 → 버전 확인
bv=$(bcftools --version | head -1 | awk '{print $2}')
python3 -c "import sys; v=tuple(int(x) for x in '$bv'.split('.')[:2]); sys.exit(0 if v>=(1,15) else 1)" \
  || { echo "bcftools $bv 는 너무 오래됨 (1.15 이상 필요): conda activate asipmap 하세요"; exit 1; }
[ -s "$REF.fai" ] || samtools faidx "$REF"

# ---- 정렬 프로그램 고르기: bwa-mem2 색인은 메모리 ~76 GB 필요 -------------
if [ "$ALIGNER" = auto ]; then
  memgb=$(awk '/MemAvailable/{print int($2/1024/1024)}' /proc/meminfo)
  if command -v bwa-mem2 >/dev/null && { [ -s "$REF.bwt.2bit.64" ] || [ "$memgb" -ge 85 ]; }; then ALIGNER=bwa-mem2
  elif command -v bwa >/dev/null; then ALIGNER=bwa
  else echo "bwa-mem2/bwa 둘 다 없음"; exit 1; fi
fi
log "정렬: $ALIGNER · 스레드 $THREADS · 참조 $REF · 염색체 $CHROM"

# ---- 0. Run 목록 (sample_id, run) ----------------------------------------
python3 - "$MAN" > "$OUT/runs.tsv" <<'PY'
import csv, sys
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r.get("inclusion", "").strip().lower() != "yes":
        continue
    for run in r["run_accession"].replace(",", ";").split(";"):
        if run.strip():
            print(r["sample_id"], run.strip(), sep="\t")
PY
cut -f1 "$OUT/runs.tsv" | sort -u > "$OUT/samples.txt"
log "포함 개체 $(wc -l < "$OUT/samples.txt")명 · Run $(wc -l < "$OUT/runs.tsv")개"

# ---- 1. 색인 ---------------------------------------------------------------
if has index; then
  if [ "$ALIGNER" = bwa-mem2 ] && [ ! -s "$REF.bwt.2bit.64" ]; then log "bwa-mem2 색인 (1–2시간)"; bwa-mem2 index "$REF"; fi
  if [ "$ALIGNER" = bwa ] && [ ! -s "$REF.bwt" ]; then log "bwa 색인 (1–2시간)"; bwa index "$REF"; fi
fi

# ---- 2. 매핑: Run별 정렬 → 개체별 병합 → 중복 표시 --------------------------
if has map; then
  while read -r S; do
    final="$OUT/bam/$S.bam"
    if [ -s "$final.bai" ]; then log "[건너뜀] $S (이미 있음)"; continue; fi
    parts=()
    while IFS=$'\t' read -r s run; do
      [ "$s" = "$S" ] || continue
      d="$DATA/fastq/$run"; part="$OUT/tmp/$run.sorted.bam"
      if [ -s "$d/${run}_1.fastq.gz" ] && [ -s "$d/${run}_2.fastq.gz" ]; then reads=("$d/${run}_1.fastq.gz" "$d/${run}_2.fastq.gz")
      elif [ -s "$d/$run.fastq.gz" ]; then reads=("$d/$run.fastq.gz")
      else log "[경고] $run FASTQ 불완전 → 제외"; continue; fi
      if [ ! -s "$part" ]; then
        log "  $S / $run 정렬 (${#reads[@]}개 파일)"
        $ALIGNER mem -t "$THREADS" -R "@RG\tID:$run\tSM:$S\tLB:$S\tPL:ILLUMINA" "$REF" "${reads[@]}" 2> "$OUT/logs/$run.bwa.log" \
          | samtools fixmate -m -@ 2 - - \
          | samtools sort -@ 4 -m 2G -T "$OUT/tmp/$run" -o "$part.tmp" -
        mv "$part.tmp" "$part"
      fi
      parts+=("$part")
    done < "$OUT/runs.tsv"
    [ ${#parts[@]} -gt 0 ] || { log "[경고] $S 쓸 Run 없음"; continue; }
    log "  $S 병합 ${#parts[@]}개 → 중복 표시"
    samtools merge -f -@ "$THREADS" "$OUT/tmp/$S.merged.bam" "${parts[@]}"
    samtools markdup -@ "$THREADS" -s -f "$OUT/logs/$S.markdup.txt" -T "$OUT/tmp/$S" "$OUT/tmp/$S.merged.bam" "$final"
    samtools index -@ "$THREADS" "$final"
    samtools idxstats "$final" | awk -v c="$CHROM" '$1==c' > "$OUT/logs/$S.$CHROM.idxstats"
    rm -f "$OUT/tmp/$S.merged.bam" "${parts[@]}"
    log "  $S 완료"
  done < "$OUT/samples.txt"
fi

# ---- 3. chr04 all-sites VCF (변이 없는 자리도 모두 남김) ---------------------
if has call; then
  ls "$OUT"/bam/*.bam > "$OUT/bamlist.txt"
  len=$(awk -v c="$CHROM" '$1==c{print $2}' "$REF.fai")
  step=$(( (len + THREADS - 1) / THREADS ))
  log "호출: BAM $(wc -l < "$OUT/bamlist.txt")개 · $CHROM ${len} bp 를 $THREADS 조각으로"
  # 염색체마다 조각 폴더를 따로 (chr04 는 예전 이름 call 그대로)
  if [ "$CHROM" = chr04 ]; then CALLDIR=$OUT/call; else CALLDIR=$OUT/call_$CHROM; fi
  mkdir -p "$CALLDIR"
  for i in $(seq 0 $((THREADS-1))); do
    s=$(( i*step + 1 )); e=$(( (i+1)*step )); [ $e -gt $len ] && e=$len; [ $s -le $len ] || continue
    printf "%s:%d-%d\t%s/part_%03d.vcf.gz\n" "$CHROM" $s $e "$CALLDIR" $i
  done > "$CALLDIR/regions.tsv"
  export REF MINMQ MINBQ OUT
  awk -F'\t' '{print $1, $2}' "$CALLDIR/regions.tsv" | xargs -P "$THREADS" -n 2 bash -c '
    r=$0; o=$1; [ -s "$o.csi" ] && exit 0
    bcftools mpileup -f "$REF" -r "$r" -b "$OUT/bamlist.txt" -q $MINMQ -Q $MINBQ -C 50 -B \
        -a FORMAT/AD,FORMAT/DP -d 1000 -Ou 2>/dev/null \
      | bcftools call -m -a GQ -Oz -o "$o.tmp" && mv "$o.tmp" "$o" && bcftools index "$o"'
  bcftools concat -Oz -o "$VCF" $(cut -f2 "$CALLDIR/regions.tsv")
  bcftools index -t "$VCF"
  log "VCF: $VCF"
  log "샘플: $(bcftools query -l "$VCF" | tr '\n' ' ')"
  log "자리 수: $(bcftools index -n "$VCF")"
fi
log "끝"
