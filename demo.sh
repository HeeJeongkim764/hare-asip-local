#!/usr/bin/env bash
# 합성 데이터 시연을 한 번에: 테스트 → 데이터 생성 → 분석 → 정답 확인
# 사용법: bash demo.sh   (먼저 pip install -r requirements.txt)
set -e
cd "$(dirname "$0")"
echo "== 1/4 단위 테스트";            python -m pytest -q
echo "== 2/4 합성 데이터 만들기";      python tools/make_synthetic.py --out synthetic
echo "== 3/4 전체 분석";              python run_asip.py --config synthetic/config.json
echo "== 4/4 심어 둔 정답과 비교";      python tools/check_synthetic.py synthetic/results/summary.json
