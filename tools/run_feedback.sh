#!/usr/bin/env bash
# =====================================================================
# 검토 의견 반영 재분석을 SLURM 으로 한꺼번에 제출한다.
#   bash tools/run_feedback.sh
#
# 제출하는 작업
#   1) fb_main        : 본 분석(v2 필터) 재계산 — 모든 구간 같은 버전, D 블록 1/2/5 Mb,
#                       fd 상태, 같은 위치 dXY, 구간별 개체 호출 비율, 배경 선택 규칙 기록
#   2) highdepth      : VCF 깊이 중앙값 < 8× 인 5개체 제외
#   3) loo_<개체>     : 핵심 집단 11개체를 하나씩 제외 (11개)
#   4) fb_post        : 1–3 이 끝나면 ASIP ±1 Mb 확대 그림 + 결과 모음표
#   5) fb_expression  : 발현 재실행 + 전체 유전자 속 ASIP 그림 (+ DESeq2, 설치돼 있으면)
# =====================================================================
set -euo pipefail
DATA=${ASIP_DATA:-$HOME/asip_data}
REPO=$(cd "$(dirname "$0")/.." && pwd)
PY=${PY:-$HOME/miniconda3/envs/asip/bin/python}
RS=${RS:-$HOME/miniconda3/envs/asipr/bin/Rscript}
NODE=${NODE:-cpu02}
MEM=${MEM:-8G}
BASE=$DATA/config_dna_v2.json
LOG=$HOME/fb_logs
mkdir -p "$LOG" "$DATA/results_loo"
[ -s "$BASE" ] || { echo "없음: $BASE"; exit 1; }
[ -x "$PY" ] || { echo "파이썬 없음: $PY (PY=... 로 지정)"; exit 1; }

# ---- 설정 파일 만들기 (상대경로가 맞도록 ~/asip_data 에 둔다) ------------------
"$PY" - "$BASE" "$DATA" <<'EOF'
import json, sys, copy
base, D = sys.argv[1], sys.argv[2]
c = json.load(open(base))
c["dna"]["jackknife_blocks"] = [1_000_000, 2_000_000, 5_000_000]
def dump(name, cfg):
    json.dump(cfg, open(f"{D}/fb_{name}.json", "w"), ensure_ascii=False, indent=2)
m = copy.deepcopy(c); m["outdir"] = "results_fb_main"; dump("main", m)
h = copy.deepcopy(c); h["outdir"] = "results_highdepth"; h["min_individuals"] = 1
h["dna"]["exclude_samples"] = ["06_0627", "Allab3", "DOlsen1", "MacKay2", "MacKay3"]; dump("highdepth", h)
for s in ["06_0627", "8897", "A0961", "Allab3", "DOlsen1", "LAM_INE_2013",
          "Bauer6", "Burke1", "Burke4", "MacKay2", "MacKay3"]:
    l = copy.deepcopy(c); l["outdir"] = f"results_loo/{s}"; l["dna"]["exclude_samples"] = [s]; dump(f"loo_{s}", l)
print("설정 파일 13개 작성")
EOF

# ---- DNA 작업 제출 ------------------------------------------------------------
ids=()
for f in "$DATA"/fb_main.json "$DATA"/fb_highdepth.json "$DATA"/fb_loo_*.json; do
  n=$(basename "$f" .json)
  j=$(sbatch --parsable -w "$NODE" -c 2 --mem="$MEM" -J "$n" -o "$LOG/${n}_%j.log" \
      --wrap "cd $REPO && $PY run_asip.py --config $f --steps manifest,dna")
  ids+=("$j"); echo "제출 $n → $j"
done
dep=$(IFS=:; echo "${ids[*]}")
j=$(sbatch --parsable -w "$NODE" -c 1 --mem=4G -J fb_post -o "$LOG/fb_post_%j.log" --dependency=afterany:$dep \
    --wrap "cd $REPO && $PY tools/zoom_scan.py --results $DATA/results_fb_main --bed $DATA/regions/asip_regions.bed && \
            $PY tools/collect_feedback.py --data $DATA")
echo "제출 fb_post (DNA 13개 끝난 뒤) → $j"

# ---- 발현 ---------------------------------------------------------------------
EXP=${EXP:-$DATA/config_real.json}
[ -s "$EXP" ] || EXP=$REPO/config_real.json   # prepare_expression_inputs.py 기본 위치
if [ -s "$EXP" ]; then
  cmds=$("$PY" - "$EXP" "$DATA" "$REPO" "$PY" "$RS" <<'EOF'
import json, sys, copy, os
exp, D, repo, py, rs = sys.argv[1:]
c = json.load(open(exp)); c["outdir"] = "results_expression_fb"
json.dump(c, open(f"{D}/fb_expression.json", "w"), ensure_ascii=False, indent=2)
out = [f"cd {repo} && {py} run_asip.py --config {D}/fb_expression.json --steps expression"]
for a in c["expression"]["analyses"]:
    out.append(f"{py} tools/expression_report.py --results {D}/results_expression_fb --name {a['name']}")
    if os.path.exists(rs):
        e, l = a["contrast"]
        ex = ",".join(a.get("exclude_individuals", []))
        out.append(f"{rs} tools/deseq2_check.R {D}/results_expression_fb {a['name']} {e} {l} {ex}".rstrip())
print(" && ".join(out))
EOF
)
  j=$(sbatch --parsable -w "$NODE" -c 2 --mem=16G -J fb_expression -o "$LOG/fb_expression_%j.log" --wrap "$cmds")
  echo "제출 fb_expression → $j"
  [ -x "$RS" ] || echo "  (DESeq2 환경 없음: 설치 후 다시 돌리면 DESeq2 확인까지 함)"
else
  echo "발현 설정 없음($EXP) → 발현 재실행 건너뜀"
fi
echo
echo "확인:  squeue -u \$USER     |  로그: ls $LOG"
echo "모음표: cat $DATA/results_feedback_summary.tsv   (fb_post 끝난 뒤)"
