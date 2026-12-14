#!/usr/bin/env bash
# 실제 데이터로 발표 숫자 재현: 묶음 받기 → DNA 분석 → 발현 분석 → DESeq2 → 서버 결과(정답)와 대조
# 사용법: bash reproduce_real.sh   (먼저 pip install -r requirements.txt)
#   DESeq2까지 하려면 R과 DESeq2가 필요: conda env create -f envs/real.yml && conda activate asip-real
# 묶음: 서버에서 tools/make_repro_bundle.py로 만들어 GitHub Release에 올린 실제 데이터 일부
set -e
cd "$(dirname "$0")"
URL="${BUNDLE_URL:-https://github.com/HeeJeongkim764/hare-asip-local/releases/download/repro-data-v1/asip_repro_bundle.tar.gz}"
B=repro/repro_bundle
mkdir -p repro
if [ ! -f "$B/config_dna_repro.json" ]; then
  echo "== 0/5 실제 데이터 묶음 받기"
  if [ -f "${BUNDLE_FILE:-}" ]; then
    cp "$BUNDLE_FILE" repro/bundle.tar.gz
  else
    python -c "import sys,urllib.request; urllib.request.urlretrieve(sys.argv[1], 'repro/bundle.tar.gz')" "$URL"
  fi
  tar -xzf repro/bundle.tar.gz -C repro
fi
echo "== 1/5 DNA 분석 (실제 VCF 일부)";   python run_asip.py --config "$B/config_dna_repro.json" --steps manifest,dna
echo "== 2/5 종 계통수 + 발현 분석";      python run_asip.py --config "$B/config_expr_repro.json" --steps tree,expression

echo "== 3/5 DESeq2 (~ 개체 + 단계)"
RS="${RSCRIPT:-$(command -v Rscript || true)}"
if [ -n "$RS" ] && "$RS" -e 'suppressPackageStartupMessages(library(DESeq2))' >/dev/null 2>&1; then
  "$RS" -e 'cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")'
  python - "$B/config_expr_repro.json" <<'PY' | while read -r nm e l ex; do "$RS" tools/deseq2_check.R "$B/results_repro_expr" "$nm" "$e" "$l" $ex; done
import json, sys
for a in json.load(open(sys.argv[1]))["expression"]["analyses"]:
    e, l = a["contrast"]
    print(a["name"], e, l, ",".join(a.get("exclude_individuals", [])))
PY
else
  echo "R 또는 DESeq2가 없어 건너뜀 (설치: conda env create -f envs/real.yml)"
  if [ -n "${REQUIRE_DESEQ2:-}" ]; then echo "REQUIRE_DESEQ2가 켜져 있어 중단"; exit 1; fi
fi

echo "== 4/5 서버 결과(정답)와 대조";      python tools/check_real.py "$B"
echo "== 5/5 끝: 결과는 $B/results_repro_dna, $B/results_repro_expr"
