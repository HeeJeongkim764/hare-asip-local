#!/usr/bin/env bash
# =============================================================================
# ASIP 연구 데이터 일괄 다운로드 (학과 리눅스 서버용)
#
#   bash tools/download_all.sh            # dryad + ensembl + runinfo (기본)
#   bash tools/download_all.sh dryad      # 단계 하나만
#   bash tools/download_all.sh fastq      # 고른 WGS Run만 (metadata/wgs_runs_selected.txt 필요)
#   bash tools/download_all.sh all        # 전부: Dryad + GTF + Run 목록 + 필요한 종 WGS 자동 선택(fastq-auto)
#   bash tools/download_all.sh status     # 받은 것/남은 것 확인
#
# 백그라운드(내 컴퓨터를 꺼도 서버에서 계속):
#   nohup setsid bash tools/download_all.sh all > download.log 2>&1 < /dev/null &
#
# - 동시 연결 수 합계 ≤ MAX_THREADS(기본 20)
# - 다시 실행하면 이미 받은 파일은 md5 확인 후 건너뛰고, 끊긴 파일은 이어받는다
# - 브라우저로만 받을 수 있는 것(Science 보충자료, 논문 PDF)은 마지막에 안내만 한다
# =============================================================================
set -uo pipefail

OUT="${ASIP_DATA:-$HOME/asip_data}"     # 저장 위치 (ASIP_DATA=/경로 로 바꿀 수 있음)
MAX_THREADS="${MAX_THREADS:-20}"        # 동시 연결 수 상한
DRYAD="${DRYAD_BASE:-https://datadryad.org}"
ENA="${ENA_API:-https://www.ebi.ac.uk/ena/portal/api/filereport}"
PROJECT="PRJNA420081"
EXTRA_SAMPLES="SAMN02782769 SAMN07526959 SAMN07526960"   # Jones 2018이 함께 쓴 이전 WGS
AUTO_SPECIES="${AUTO_SPECIES:-Lepus americanus;Lepus californicus}"   # fastq-auto가 고르는 종
MAX_FASTQ_GB="${MAX_FASTQ_GB:-800}"     # fastq-auto 총량 상한(공용 서버 보호). 넘으면 받지 않고 멈춤

[[ "$OUT" == *" "* ]] && { echo "저장 경로에 공백이 있으면 안 됩니다: $OUT"; exit 1; }
mkdir -p "$OUT"/{data,reference,metadata,fastq,logs,.tasks}
LOG="$OUT/logs/download_$(date +%Y%m%d_%H%M%S).log"
log() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

# ---------------------------------------------------------------- 도구 확인
need() { command -v "$1" >/dev/null 2>&1; }
for t in curl python3 md5sum; do
  need "$t" || { echo "필수 도구 없음: $t"; exit 1; }
done
if need aria2c; then
  DL=aria2c; CONN=5; PAR=$(( MAX_THREADS / CONN ))     # 파일 4개 × 연결 5개 = 20
else
  DL=wget;   CONN=1; PAR=$MAX_THREADS                 # 파일 20개 × 연결 1개 = 20
  need wget || { echo "aria2c나 wget이 필요합니다"; exit 1; }
fi
(( PAR < 1 )) && PAR=1
export DL CONN LOG

# ---------------------------------------------------------------- 파일 하나 받기
# 인자: URL  저장경로  md5(없으면 -)
dl_one() {
  local url="$1" out="$2" md5="${3:--}" try
  mkdir -p "$(dirname "$out")"
  if [[ -s "$out" && ! -e "$out.aria2" && "$md5" != "-" ]]; then
    if [[ "$(md5sum "$out" | cut -d' ' -f1)" == "$md5" ]]; then
      echo "[건너뜀] $(basename "$out") (이미 받음, md5 일치)" >> "$LOG"; return 0
    fi
  fi
  for try in 1 2 3; do
    if [[ "$DL" == aria2c ]]; then
      aria2c -c -x "$CONN" -s "$CONN" --max-tries=5 --retry-wait=30 --timeout=120 \
             --auto-file-renaming=false --allow-overwrite=true --console-log-level=warn \
             --summary-interval=0 -d "$(dirname "$out")" -o "$(basename "$out")" "$url" >> "$LOG" 2>&1
    else
      wget -c -q --tries=5 --waitretry=30 --timeout=120 -O "$out" "$url" >> "$LOG" 2>&1
    fi
    if [[ $? -eq 0 && -s "$out" ]]; then
      if [[ "$md5" == "-" || "$(md5sum "$out" | cut -d' ' -f1)" == "$md5" ]]; then
        echo "[완료] $(basename "$out")" >> "$LOG"; return 0
      fi
      echo "[md5 불일치] $(basename "$out") → 다시 받기 ($try/3)" >> "$LOG"
      rm -f "$out" "$out.aria2"
    else
      [[ -s "$out" ]] || rm -f "$out"   # wget이 남긴 빈 파일 정리
      echo "[실패] $(basename "$out") 재시도 $try/3" >> "$LOG"; sleep 60
    fi
  done
  echo "[최종 실패] $url" >> "$LOG"; echo "$url" >> "$(dirname "$LOG")/failed.txt"; return 1
}
export -f dl_one

# 작업 목록(TSV: url, out, md5)을 PAR개씩 동시에 처리
run_tasks() {
  local tasks="$1" n
  n=$(grep -c . "$tasks" || true)
  log "다운로드 $n개 시작 (동시 파일 $PAR × 연결 $CONN = 최대 $((PAR*CONN)))"
  # 경로에 공백이 없어야 함(OUT 경로 포함)
  tr '\t' ' ' < "$tasks" | xargs -P "$PAR" -n 3 bash -c 'dl_one "$1" "$2" "$3"' _
  log "다운로드 묶음 끝 (실패 목록: $OUT/logs/failed.txt, 없으면 모두 성공)"
}

# 디스크 여유 확인: 필요 바이트 × 1.2 (fasterq 등 임시 공간 없음)
check_space() {
  local need_bytes="$1" avail
  avail=$(df -PB1 "$OUT" | awk 'NR==2{print $4}')
  log "필요 약 $((need_bytes/1024/1024/1024)) GB · 남은 공간 $((avail/1024/1024/1024)) GB"
  if (( need_bytes * 12 / 10 > avail )); then
    log "디스크 공간 부족 — 중단합니다"; exit 1
  fi
}

# ---------------------------------------------------------------- 1단계: Dryad
step_dryad() {
  log "=== Dryad 파일 목록 조회 ==="
  python3 - "$DRYAD" "$OUT" > "$OUT/.tasks/dryad.tsv" <<'PY' || { log "Dryad 목록 조회 실패"; return 1; }
import json, sys, time, urllib.parse, urllib.request
base, out = sys.argv[1], sys.argv[2]
WANT = {
    "10.5061/dryad.bzkh18967": ["astral5.6.3_species_TCs5_gene_trees.tre",
                                "Ferreira_et_al-Supplementary_Tables.xlsx"],
    "10.5061/dryad.7v1m1": ["Lep_ame_RSEM.out.genes.results.tar",
                            "README_for_Lep_ame_RSEM.out.genes.results.rtf",
                            "README_for_Lep_ame_filtered_skin_transcriptome.rtf",
                            "Lep_ame_filtered_skin_transcriptome.fasta"],
    "10.5061/dryad.x0k6djhfh": ["Lep_tim_RSEM_gene_and_isoform_results.tar",
                                "good.APT_transcriptome_trinity.Trinity_into_Oryctolagus_cuniculus.OryCun2.0.pep.all.1.blast",
                                "Oryctolagus_cuniculus.OryCun2.0.pep.all_into_good.APT_transcriptome_trinity.Trinity.2.blast"],
    "10.5061/dryad.x95x69pd8": ["lep.i01.fasta"],
}
def get(path):
    url = path if path.startswith("http") else base + path
    req = urllib.request.Request(url, headers={"User-Agent": "asip-download/1.0", "Accept": "application/json"})
    for i in range(5):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except Exception as e:  # 요청 제한(429) 등 → 기다렸다 재시도
            sys.stderr.write(f"  재시도 {i+1}/5: {url} ({e})\n"); time.sleep(20 * (i + 1))
    raise SystemExit(f"조회 실패: {url}")
total = 0
for doi, names in WANT.items():
    ds = get("/api/v2/datasets/" + urllib.parse.quote("doi:" + doi, safe=""))
    page = get(ds["_links"]["stash:version"]["href"] + "/files")
    found = {}
    while True:
        for f in page.get("_embedded", {}).get("stash:files", []):
            found[f["path"]] = f
        nxt = page.get("_links", {}).get("next")
        if not nxt:
            break
        time.sleep(2)
        page = get(nxt["href"])
    for n in names:
        if n not in found:
            sys.stderr.write(f"  [경고] {doi}에서 {n}을 찾지 못함\n"); continue
        f = found[n]
        dest = f"{out}/reference/{n}" if n == "lep.i01.fasta" else f"{out}/data/{n}"
        md5 = f.get("digest") if f.get("digestType") == "md5" else "-"
        print(f"{base}{f['_links']['stash:download']['href']}\t{dest}\t{md5 or '-'}")
        total += f.get("size", 0)
    time.sleep(2)
sys.stderr.write(f"TOTAL_BYTES {total}\n")
PY
  log "Dryad 파일 $(grep -c . "$OUT/.tasks/dryad.tsv")개 확인"
  check_space $((4 * 1024 * 1024 * 1024))
  local save=$PAR; PAR=$(( PAR > 3 ? 3 : PAR ))   # Dryad 요청 제한 때문에 동시 3개까지만
  run_tasks "$OUT/.tasks/dryad.tsv"; PAR=$save
  if need samtools && [[ -s "$OUT/reference/lep.i01.fasta" ]]; then
    log "samtools faidx lep.i01.fasta"; samtools faidx "$OUT/reference/lep.i01.fasta"
  fi
}

# ---------------------------------------------------------------- 3단계 일부: Ensembl 토끼 GTF
step_ensembl() {
  log "=== Ensembl 토끼(OryCun2.0) GTF ==="
  local dir="https://ftp.ensembl.org/pub/current_gtf/oryctolagus_cuniculus/" f
  f=$(curl -fsSL "$dir" | grep -oE 'Oryctolagus_cuniculus\.OryCun2\.0\.[0-9]+\.gtf\.gz' | head -1)
  if [[ -z "$f" ]]; then
    log "현재 릴리스에 OryCun2.0 GTF가 없음 → release-104에서 찾기"
    dir="https://ftp.ensembl.org/pub/release-104/gtf/oryctolagus_cuniculus/"
    f=$(curl -fsSL "$dir" | grep -oE 'Oryctolagus_cuniculus\.OryCun2\.0\.[0-9]+\.gtf\.gz' | head -1)
  fi
  [[ -z "$f" ]] && { log "OryCun2.0 GTF를 찾지 못함 — Ensembl 사이트에서 직접 확인"; return 1; }
  printf '%s\t%s\t-\n' "$dir$f" "$OUT/reference/$f" > "$OUT/.tasks/ensembl.tsv"
  run_tasks "$OUT/.tasks/ensembl.tsv"
  gzip -t "$OUT/reference/$f" && log "GTF 무결성 확인: $f"
  zgrep -w 'gene_name "ASIP"' "$OUT/reference/$f" | awk '$3=="gene"' \
    > "$OUT/reference/ASIP_gene_OryCun2.txt" && log "ASIP 위치 → reference/ASIP_gene_OryCun2.txt"
}

# ---------------------------------------------------------------- 2단계: Run 목록(SraRunTable 대신 ENA)
FIELDS="run_accession,sample_accession,secondary_sample_accession,experiment_accession,scientific_name,library_strategy,library_layout,instrument_model,base_count,read_count,fastq_bytes,fastq_md5,fastq_ftp,sample_alias,sample_title"
step_runinfo() {
  log "=== Run 목록 (ENA) ==="
  local f="$OUT/metadata/runinfo_all.tsv" acc
  curl -fsSL "$ENA?accession=$PROJECT&result=read_run&fields=$FIELDS&format=tsv&limit=0" > "$f.tmp" \
    || { log "ENA 조회 실패 — SRA Run Selector에서 SraRunTable.csv를 브라우저로 받으세요"; return 1; }
  for acc in $EXTRA_SAMPLES; do
    curl -fsSL "$ENA?accession=$acc&result=read_run&fields=$FIELDS&format=tsv&limit=0" | tail -n +2 >> "$f.tmp"
    sleep 1
  done
  mv "$f.tmp" "$f"
  python3 - "$f" "$OUT/metadata/wgs_candidates.tsv" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
wgs = [r for r in rows if r["library_strategy"].upper() == "WGS"]
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(wgs)
def gb(rs): return sum(sum(int(x) for x in r["fastq_bytes"].split(";") if x) for r in rs) / 1e9
by = {}
for r in wgs: by.setdefault(r["scientific_name"], []).append(r)
print(f"전체 Run {len(rows)}개 · WGS Run {len(wgs)}개 (FASTQ 합계 {gb(wgs):.0f} GB)")
for sp, rs in sorted(by.items()):
    print(f"  {sp}: Run {len(rs)}개, BioSample {len({r['sample_accession'] for r in rs})}개, {gb(rs):.0f} GB")
PY
  log "→ metadata/runinfo_all.tsv, metadata/wgs_candidates.tsv"
  log "다음: 보충표와 대조해 받을 Run만 metadata/wgs_runs_selected.txt에 한 줄씩 적고 'fastq' 단계 실행"
}

# ---------------------------------------------------------------- 3단계: 고른 WGS FASTQ
step_fastq() {
  local sel="$OUT/metadata/wgs_runs_selected.txt" info="$OUT/metadata/runinfo_all.tsv"
  [[ -s "$sel" ]] || { log "$sel 이 없음 — 받을 Run(SRR…)을 한 줄에 하나씩 적어 주세요"; return 1; }
  [[ -s "$info" ]] || step_runinfo
  log "=== WGS FASTQ ==="
  python3 - "$info" "$sel" "$OUT/fastq" "${FASTQ_SCHEME:-https}" > "$OUT/.tasks/fastq.tsv" <<'PY'
import csv, sys
info = {r["run_accession"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
want = [l.split()[0] for l in open(sys.argv[2]) if l.strip() and not l.startswith("#")]
total = 0
for run in want:
    r = info.get(run)
    if not r or not r["fastq_ftp"]:
        sys.stderr.write(f"  [경고] {run}: ENA에 FASTQ 링크 없음 → prefetch/fasterq-dump로 받기\n"); continue
    for url, md5, b in zip(r["fastq_ftp"].split(";"), r["fastq_md5"].split(";"), r["fastq_bytes"].split(";")):
        print(f"{sys.argv[4]}://{url}\t{sys.argv[3]}/{run}/{url.rsplit('/', 1)[1]}\t{md5 or '-'}")
        total += int(b or 0)
sys.stderr.write(f"TOTAL_BYTES {total}\n")
PY
  local bytes
  bytes=$(python3 -c "import csv,sys
rows={r['run_accession']:r for r in csv.DictReader(open('$info'),delimiter='\t')}
s=0
for l in open('$sel'):
    k=l.split()[0] if l.strip() and not l.startswith('#') else None
    if k and k in rows: s+=sum(int(x) for x in rows[k]['fastq_bytes'].split(';') if x)
print(s)")
  check_space "$bytes"
  run_tasks "$OUT/.tasks/fastq.tsv"
}

# ---------------------------------------------------------------- 자동 선택: 필요한 종의 WGS 전부
step_fastq_auto() {
  local info="$OUT/metadata/runinfo_all.tsv" sel="$OUT/metadata/wgs_runs_selected.txt"
  [[ -s "$info" ]] || step_runinfo || return 1
  if [[ -s "$sel" ]]; then
    log "이미 고른 목록이 있어 그대로 사용: $sel"
  else
    python3 - "$info" "$sel" "$AUTO_SPECIES" "$EXTRA_SAMPLES" "$MAX_FASTQ_GB" <<'PY' || { log "자동 선택 중단(위 메시지 참고)"; return 1; }
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
species = {x.strip() for x in sys.argv[3].split(";") if x.strip()}
extra = set(sys.argv[4].split())
cap = float(sys.argv[5])
pick = [r for r in rows if r["library_strategy"].upper() == "WGS"
        and (r["scientific_name"] in species or r["sample_accession"] in extra
             or r.get("secondary_sample_accession") in extra)]
gb = sum(sum(int(x) for x in r["fastq_bytes"].split(";") if x) for r in pick) / 1e9
print(f"자동 선택: WGS Run {len(pick)}개, 약 {gb:.0f} GB ({', '.join(sorted(species))} + 이전 연구 표본)")
if gb > cap:
    print(f"상한 {cap:.0f} GB 초과 → 받지 않음. 서버 관리자와 용량 확인 후 MAX_FASTQ_GB=숫자 로 다시 실행하거나 목록을 직접 고르세요")
    sys.exit(1)
with open(sys.argv[2], "w") as fh:
    fh.write("# fastq-auto가 자동으로 고른 목록 (보충표 대조 전)\n")
    for r in pick:
        fh.write(f"{r['run_accession']}\t{r['scientific_name']}\t{r['sample_accession']}\n")
PY
    log "→ $sel"
  fi
  step_fastq
}

# ---------------------------------------------------------------- 상태 보기
step_status() {
  echo "저장 위치: $OUT"
  for t in dryad ensembl fastq; do
    [[ -s "$OUT/.tasks/$t.tsv" ]] || continue
    local ok=0 miss=0
    while IFS=$'\t' read -r u o m; do
      if [[ -s "$o" && ! -e "$o.aria2" ]]; then ok=$((ok+1)); else miss=$((miss+1)); echo "  남음: $o"; fi
    done < "$OUT/.tasks/$t.tsv"
    echo "[$t] 완료 $ok · 남음 $miss"
  done
  [[ -s "$OUT/logs/failed.txt" ]] && echo "실패 기록: $OUT/logs/failed.txt"
  du -sh "$OUT"/{data,reference,fastq} 2>/dev/null
}

manual_notes() {
  log "=== 브라우저로 직접 받아 서버에 올릴 것 (스크립트로 받을 수 없음) ==="
  log "  1) Jones et al. 2018 보충자료: https://www.science.org/doi/10.1126/science.aar5273"
  log "     → aar5273_jones_sm.pdf, aar5273_datas1.xlsx  →  scp 파일 서버:$OUT/metadata/"
  log "  2) Ferreira 2017 (doi:10.1111/mec.14177) 본문 PDF — 학교 도서관 접속"
  log "  3) Ferreira 2020: https://pmc.ncbi.nlm.nih.gov/articles/PMC7029059/ (무료)"
}

# ---------------------------------------------------------------- 실행
steps=("$@"); [[ ${#steps[@]} -eq 0 ]] && steps=(dryad ensembl runinfo)
[[ "${steps[0]}" == all ]] && steps=(dryad ensembl runinfo fastq-auto)
log "저장 위치 $OUT · 도구 $DL · 단계 ${steps[*]}"
rm -f "$OUT/logs/failed.txt"
for s in "${steps[@]}"; do
  case "$s" in
    dryad) step_dryad ;; ensembl) step_ensembl ;; runinfo) step_runinfo ;;
    fastq) step_fastq ;; fastq-auto) step_fastq_auto ;; status) step_status; exit 0 ;;
    *) echo "알 수 없는 단계: $s (dryad|ensembl|runinfo|fastq|fastq-auto|status|all)"; exit 1 ;;
  esac
done
manual_notes
log "끝. 확인: bash tools/download_all.sh status"
