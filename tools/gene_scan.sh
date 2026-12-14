#!/usr/bin/env bash
# =====================================================================
# 유전자 이름 하나로 ASIP 와 같은 분석을 다른 유전자에 돌린다.
#   bash tools/gene_scan.sh MC1R            # 준비(로그인 노드) + 무거운 계산은 sbatch 로 제출
#
# 하는 일
#   [준비, 바로 끝남]
#     1) Ensembl 104 토끼 GTF 에서 유전자 위치 찾기 → 염색체 이름을 lep.i01 형식(chr06, chrXX)으로
#     2) 분석 구간 BED: 유전자 본체, 중심 20 kb, 넓은 ±100 kb, 양옆 200 kb
#     3) 토끼 해당 염색체 FASTA 내려받기 (외집단)
#     4) 분석 설정 파일 (ASIP 본 분석 fb_main.json 과 같은 필터, 구간만 바꿈)
#     5) 발현: 같은 유전자의 전체 유전자 속 위치 그림 + DESeq2 표에서 해당 줄
#   [sbatch, 몇 시간]
#     6) 그 염색체 all-sites VCF 만들기 (이미 있으면 건너뜀)
#     7) 토끼 외집단 붙이기 → 개체별 깊이 중앙값 → run_asip.py dna
# =====================================================================
set -euo pipefail
GENE=$(echo "${1:?사용법: bash tools/gene_scan.sh 유전자이름 (예: MC1R)}" | tr a-z A-Z)
DATA=${ASIP_DATA:-$HOME/asip_data}
REPO=$(cd "$(dirname "$0")/.." && pwd)
PYA=${PYA:-$HOME/miniconda3/envs/asip/bin/python}        # 분석용 (pandas, matplotlib)
MAPENV=${MAPENV:-$HOME/miniconda3/envs/asipmap}           # bcftools, samtools, bwa-mem2
NODE=${NODE:-cpu02}
FLANK=${FLANK:-200000}
GTF=$DATA/reference/Oryctolagus_cuniculus.OryCun2.0.104.gtf.gz
FAI=$DATA/reference/lep.i01.fasta.fai
log(){ echo "[$(date '+%T')] $*"; }

# ---- 1. 유전자 위치 -------------------------------------------------------
hit=$(zcat "$GTF" | awk -F'\t' -v g="$GENE" '$3=="gene" && (tolower($9) ~ ("gene_name \"" tolower(g) "\"") || $9 ~ ("gene_id \"" g "\""))' | head -1)
[ -n "$hit" ] || { echo "GTF 에서 $GENE 을 찾지 못함 (gene_name 기준). 이름을 확인하세요."; exit 1; }
ens_chr=$(echo "$hit" | cut -f1); gs=$(echo "$hit" | cut -f4); ge=$(echo "$hit" | cut -f5); strand=$(echo "$hit" | cut -f7)
case "$ens_chr" in
  [0-9]|[0-9][0-9]) CHROM=$(printf "chr%02d" "$ens_chr");;
  X) CHROM=chrXX;;
  *) echo "$GENE 은 염색체에 놓이지 않은 조각($ens_chr)에 있어 이 방식으로는 분석할 수 없음"; exit 1;;
esac
clen=$(awk -v c="$CHROM" '$1==c{print $2}' "$FAI")
[ -n "$clen" ] || { echo "lep.i01 에 $CHROM 이 없음"; exit 1; }
log "$GENE: Ensembl chr$ens_chr:$gs-$ge ($strand) → lep.i01 $CHROM (길이 $clen)"

# ---- 2. 구간 BED (0-based) ------------------------------------------------
mid=$(( (gs + ge) / 2 ))
BED=$DATA/regions/${GENE}_regions.bed
mkdir -p "$DATA/regions"
{
  printf "%s\t%d\t%d\t%s\n" "$CHROM" $(( mid - 100000 - FLANK > 0 ? mid - 100000 - FLANK : 0 )) $(( mid - 100000 )) "flank_left_200kb"
  printf "%s\t%d\t%d\t%s\n" "$CHROM" $(( mid - 100000 )) $(( mid + 100000 )) "${GENE}_wide_200kb"
  printf "%s\t%d\t%d\t%s\n" "$CHROM" $(( gs - 1 )) "$ge" "${GENE}_gene_body"
  printf "%s\t%d\t%d\t%s\n" "$CHROM" $(( mid - 10000 )) $(( mid + 10000 )) "${GENE}_core_20kb"
  printf "%s\t%d\t%d\t%s\n" "$CHROM" $(( mid + 100000 )) $(( mid + 100000 + FLANK < clen ? mid + 100000 + FLANK : clen )) "flank_right_200kb"
} > "$BED"
log "구간: $BED"; cat "$BED"

# ---- 3. 토끼 염색체 FASTA -------------------------------------------------
RFA=$DATA/reference/Oryctolagus_cuniculus.OryCun2.0.dna.chromosome.$ens_chr.fa.gz
if ! gzip -t "$RFA" 2>/dev/null; then
  log "토끼 chr$ens_chr FASTA 내려받기"
  wget -q -O "$RFA" "https://ftp.ensembl.org/pub/release-104/fasta/oryctolagus_cuniculus/dna/Oryctolagus_cuniculus.OryCun2.0.dna.chromosome.$ens_chr.fa.gz"
  gzip -t "$RFA"
fi

# ---- 4. 설정 파일 ---------------------------------------------------------
CFG=$DATA/fb_${GENE}.json
"$PYA" - "$DATA/fb_main.json" "$CFG" "$GENE" "$CHROM" "$BED" <<'EOF'
import json, sys, os
src, dst, gene, chrom, bed = sys.argv[1:]
c = json.load(open(src))
c["outdir"] = f"results_{gene}"
d = c["dna"]
d.update(vcf=f"vcf/{chrom}_allsites_out.vcf.gz", chrom=chrom, start=1, end=None,
         regions_bed=os.path.relpath(bed, os.path.dirname(dst)), focal_region=f"{gene}_core_20kb")
d["filters"]["dp_median"] = f"metadata/dp_medians_{chrom}.tsv"
d.pop("exclude_samples", None)
json.dump(c, open(dst, "w"), ensure_ascii=False, indent=2)
print("설정:", dst)
EOF

# ---- 5. 발현 (이미 있는 결과에서 바로) --------------------------------------
EXP=$DATA/results_expression_fb
if [ -d "$EXP/tables" ]; then
  log "발현: 전체 유전자 속 $GENE"
  for n in snowshoe_spring mountain_autumn_all4; do
    echo "  == $n"
    "$PYA" "$REPO/tools/expression_report.py" --results "$EXP" --name "$n" --focal "$GENE" 2>/dev/null | tail -2 || true
    f=$EXP/tables/deseq2_$n.tsv
    [ -s "$f" ] && { echo "  DESeq2:"; head -1 "$f"; grep -w "$GENE" "$f" || echo "  (DESeq2 표에 $GENE 없음)"; }
  done
fi

# ---- 6–7. 무거운 계산은 sbatch ---------------------------------------------
mkdir -p "$HOME/fb_logs"
VCFO=$DATA/vcf/${CHROM}_allsites_out.vcf.gz
CALLDIR=$DATA/mapping/call_$CHROM
cat > "$DATA/gene_scan_${GENE}.sh" <<EOS
#!/usr/bin/env bash
set -euo pipefail
export PATH=$MAPENV/bin:\$PATH
cd $REPO
if [ ! -s $VCFO.tbi ]; then
  if [ ! -s $DATA/vcf/${CHROM}_allsites.vcf.gz.tbi ]; then
    echo "[\$(date +%T)] $CHROM all-sites VCF 만들기"
    CHROM=$CHROM STEPS=call THREADS=20 bash tools/map_and_call.sh
  fi
  echo "[\$(date +%T)] 외집단 붙이기"
  python tools/add_outgroup.py --parts $CALLDIR/regions.tsv --fasta $RFA --out $VCFO --threads 20
fi
python tools/dp_medians.py --vcf $VCFO --chrom $CHROM --out $DATA/metadata/dp_medians_${CHROM}.tsv
echo "[\$(date +%T)] 분석"
$PYA run_asip.py --config $CFG --steps manifest,dna
echo "[\$(date +%T)] 끝 → $DATA/results_${GENE}/summary.md"
EOS
j=$(sbatch --parsable -w "$NODE" -c 20 --mem=40G -J "scan_$GENE" -o "$HOME/fb_logs/scan_${GENE}_%j.log" "$DATA/gene_scan_${GENE}.sh")
log "제출: scan_$GENE → 작업 $j  (로그: ~/fb_logs/scan_${GENE}_$j.log)"
