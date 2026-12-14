# hare-asip-local: 겨울 털색 유전자 ASIP는 어디서 와서 언제 일할까

[![demo](https://github.com/HeeJeongkim764/hare-asip-local/actions/workflows/demo.yml/badge.svg)](https://github.com/HeeJeongkim764/hare-asip-local/actions/workflows/demo.yml) [![real-data](https://github.com/HeeJeongkim764/hare-asip-local/actions/workflows/real.yml/badge.svg)](https://github.com/HeeJeongkim764/hare-asip-local/actions/workflows/real.yml)

공개 유전체·전사체로 눈덧신토끼(*Lepus americanus*)의 겨울 털색 유전자 ASIP를 세 층위에서 다시 분석한 코드와 결과입니다.

김희정 · 충남대학교 생명정보융합학과 · 2026

| 층위 | 질문 | 데이터 | 핵심 결과 |
|---|---|---|---|
| DNA | 겨울 갈색형의 ASIP는 검은꼬리잭토끼에서 왔나? | 공개 WGS 12개체 (67 Run, 528 GB 중 선별) + 토끼 외집단 | 분석한 주변 구간과 달리 ASIP 인접 구간에서만 갈색형이 잭토끼와 가까움 (거리 비율 0.18, 배경 158개 창 중 최저) |
| RNA | ASIP는 털갈이 중 언제 발현되나? | 눈덧신토끼 봄 5마리, 고산토끼 가을 4마리 RSEM | 눈덧신토끼에서 털갈이 초기 고발현 검출 (DESeq2 보정 p = 0.0009), 고산토끼는 같은 방향 (보정 p = 0.06) |
| 경로 | ASIP만의 일인가? | 같은 분석을 ATRN, KITLG에 적용 | 선택한 두 대조 유전자에서는 같은 패턴을 관찰하지 못함 |

Jones et al. 2018이 쓴 같은 공개 데이터를 별도 파이프라인으로 재분석해, 유입 해석과 일치하는 패턴을 확인한 연구입니다(독립 표본 재현은 아님). 새 원인 변이를 찾은 것은 아니며, 관심 구간의 호출 비율이 31%로 낮아 참조 편향 가능성이 한계로 남습니다.

- **결과 보고서:** [`report/REPORT.md`](report/REPORT.md)
- **코드가 어떻게 돌아가는지:** https://heejeongkim764.github.io/hare-asip-local/ (원본: [`docs/index.html`](docs/index.html))
- **바이브 코딩 기록 (AI 제안 · 채택 · 거절 · 직접 수정 · 테스트):** [`docs/AI_사용기록.md`](docs/AI_사용기록.md)
- **발표 자료:** [`presentation/ASIP_final_talk.pptx`](presentation/ASIP_final_talk.pptx) · [PDF](presentation/ASIP_final_talk.pdf)

---

## 돌려 보기 (합성 데이터, 설치 없이도 가능)

실제 데이터는 528 GB라 저장소에 넣지 않았습니다. 대신 **정답을 심어 둔 합성 데이터**를 만들어 전체 분석을 돌리고, 코드가 그 정답을 되찾는지 `tools/check_synthetic.py`가 9개 항목으로 자동 확인합니다.

**방법 1. 아무것도 설치하지 않고 확인 (GitHub Actions)**
저장소에 파일이 올라갈 때마다 GitHub가 빈 컴퓨터를 새로 켜서 설치 → 테스트 → 합성 데이터 → 분석 → 정답 확인을 돌립니다. 위의 `demo` 배지가 초록색(passing)이면 통과입니다. **Actions** 탭 → 최근 실행을 누르면 실행 기록과 결과 요약을 볼 수 있고, `synthetic-results`에서 결과 파일과 그림을 내려받을 수 있습니다. **Run workflow** 버튼으로 그 자리에서 다시 돌릴 수도 있습니다.

**방법 2. 브라우저에서 직접 실행 (GitHub Codespaces)**
**Code → Codespaces → Create codespace on main**을 누르면 설치가 끝난 터미널이 브라우저에 열립니다(첫 실행 2–3분). 터미널에서:

```bash
bash demo.sh
```

**방법 3. 내 컴퓨터에서 실행**

```bash
git clone https://github.com/HeeJeongkim764/hare-asip-local.git
cd hare-asip-local
pip install -r requirements.txt                      # numpy, pandas, scipy, matplotlib, pytest
bash demo.sh                                         # 테스트 8개 → 합성 데이터 → 분석(약 30초) → 정답 확인 9/9
cat synthetic/results/summary.md                     # 결과 요약
```

합성 데이터에는 210 kb 구간에 "갈색형이 잭토끼에서 받은 haplotype"을 심어 두었습니다. 제대로 작동하면 그 구간에서만 다음이 나옵니다.

| 구간 | 갈색형–잭토끼 dXY | 흰색형–잭토끼 dXY | fd |
|---|---|---|---|
| 왼쪽 주변 (정답: 유입 없음) | 0.0114 | 0.0114 | 0.00 |
| 심어 둔 구간 안 (정답: 유입) | **0.0027** | 0.0101 | **0.65** |
| 오른쪽 주변 (정답: 유입 없음) | 0.0121 | 0.0121 | 미보고 (D ≤ 0) |

그림에는 "합성 테스트 데이터" 표시가 찍힙니다. 이 값은 코드 확인용이며 토끼에 대한 결과가 아닙니다.

---

## 실제 데이터로 발표 숫자 재현하기

```bash
conda env create -f envs/real.yml && conda activate asip-real   # 파이썬 + R + DESeq2 (DESeq2가 필요 없으면 pip install -r requirements.txt)
bash reproduce_real.sh        # 실제 데이터 묶음(GitHub Release) 받기 → DNA·발현 분석 → DESeq2 → 서버 결과와 자동 대조
```

- **무엇을 받나:** 서버의 4번 염색체 all-sites VCF(4.5 GB)에서 발표에 쓴 구간(ASIP 주변)과 배경 창 158개만 잘라 계산에 쓰는 칸(QUAL·GT·DP·GQ)만 남긴 실제 VCF, 발현 분석에 쓰는 표본별 RSEM 값(gene_id·expected_count·TPM), 설정 파일, 서버 결과(정답). 묶음은 서버에서 `tools/make_repro_bundle.py`로 만들었습니다.
- **무엇이 재현되나:** 구간별 dXY·fd·호출 비율·정보 위치, 구간 계통수, 배경 창 비교(거리 비율 0.18, 158개 중 최저), ASIP 발현 변화와 순위, DESeq2 결과(log2FC, 보정 p, 순위). `tools/check_real.py`가 서버 결과와 값을 하나씩 대조합니다. 배경 창 선정은 창마다 자기 자리만으로 계산되므로, 창 경계에 맞춰 자르면 전체 VCF와 같은 값이 나옵니다.
- **재현되지 않는 것:** 염색체 전체 fd 스캔과 염색체 수준 D는 전체 VCF(4.5 GB)가 있어야 같습니다. FASTQ 528 GB 내려받기·매핑·변이 호출은 학과 서버에서 며칠 걸리는 단계라 스크립트(`tools/download_all.sh`, `tools/map_and_call.sh`)와 아래 "실제 데이터 전체 흐름"으로 남겼습니다.
- R이나 DESeq2가 없으면 DESeq2 단계만 건너뛰고 나머지는 그대로 대조합니다. DESeq2 버전이 다르면 끝자리가 조금 다를 수 있어 log2FC ±0.01, 보정 p ±5% 안이면 일치로 봅니다(서버: DESeq2 1.50.2).
- `real-data` 배지는 GitHub가 새 컴퓨터에서 R과 DESeq2까지 설치해 이 재현을 돌린 결과입니다.

## 저장소 구성

```
demo.sh                합성 데이터 시연을 한 번에 (테스트 → 생성 → 분석 → 정답 확인)
reproduce_real.sh      실제 데이터 묶음으로 발표 숫자 재현 + 서버 결과와 대조
run_asip.py            분석 본체: manifest → tree → dna → expression 단계를 config 하나로 실행
asip/
  vcf.py               all-sites VCF 읽기, 깊이·GQ·QUAL 필터 (실패한 유전자형은 0/0이 아니라 결측)
  popgen.py            위치별 통계 → 10 kb bin → 창 합산, dXY·π·D·fd, 블록 잭나이프
  trees.py             Newick 읽기·가지치기, NJ 나무, 블록 부트스트랩
  expression.py        RSEM 읽기, median-of-ratios 정규화, 개체 짝지은 log2FC, 유전자군 순열 비교
  manifest.py          표본 명세 검사 (진행 기준 G1·G3)
  plots.py             그림
tools/                 서버에서 실제 데이터를 처리한 스크립트 (아래 표)
configs/               서버에서 실제로 쓴 설정 사본 (v2 = 본 분석)
resources/             유전자군 목록, Jones 2018 표 S1
synthetic/             합성 데이터 설정 (데이터는 make_synthetic.py가 만듦)
tests/test_core.py     단위 테스트 8개
.github/workflows/     GitHub Actions: demo(합성), real-data(실제 데이터 재현)
.devcontainer/         Codespaces 실행 환경
envs/                  conda 환경 (분석 / 매핑 / DESeq2)
report/                최종 보고서와 그림
docs/index.html        코드 설명 페이지
docs/AI_사용기록.md    바이브 코딩 기록과 생명과학 학습 기록
presentation/          최종 발표 슬라이드
```

## 실제 데이터 전체 흐름 (학과 리눅스 서버, SLURM)

데이터는 `~/asip_data`(환경변수 `ASIP_DATA`로 변경 가능), 코드는 이 저장소에 둡니다.

| 순서 | 명령 | 하는 일 | 환경 |
|---|---|---|---|
| 1 | `bash tools/download_all.sh all` | Dryad 발현 자료, Ensembl 참조·주석, ENA Run 목록, 선택한 WGS FASTQ 내려받기 (이어받기, md5 확인) | 기본 |
| 2 | `python tools/build_manifest.py --runinfo … --table resources/jones2018_tableS1.tsv --out …` | 깊이 8× 이상이고 털색이 논문 표로 확인된 개체만 고르기 | asip |
| 3 | `sbatch tools/map_and_call.sh` | bwa-mem2 매핑 → BAM → chr04 all-sites VCF (불변 위치 포함) | asipmap |
| 4 | `python tools/add_outgroup.py …` | 토끼 참조 염기를 외집단 가상 개체로 붙이기 | asipmap |
| 5 | `python tools/dp_medians.py …` | 개체별 깊이 중앙값 (깊이 상한 필터용) | asipmap |
| 6 | `python run_asip.py --config ~/asip_data/config_dna_v2.json --steps manifest,dna` | DNA 본 분석 | asip |
| 7 | `python tools/prepare_expression_inputs.py …` 후 `python run_asip.py --config config_real.json --steps tree,expression` | 발현 분석 | asip |
| 8 | `bash tools/run_feedback.sh` | 본 분석 + 저심도 제외 + 개체 1마리씩 제외(11회) + 발현·DESeq2를 한 번에 제출 | asip, asipr |
| 9 | `bash tools/gene_scan.sh ATRN` | 유전자 이름 하나로 같은 분석을 다른 유전자에 적용 | asip, asipmap |

결과 그림 보조: `tools/zoom_scan.py`(ASIP ±1 Mb 확대), `tools/expression_report.py`(전체 유전자 속 ASIP), `tools/collect_feedback.py`(재실행 결과 모음표).

## 재현 정보

- 난수 seed 20261204 (배경 창 추출, 부트스트랩, 유전자군 순열)
- bwa-mem2 2.3, samtools 1.25, bcftools 1.25, Python 3.11, DESeq2 1.50.2
- 참조: lep.i01 의사참조(OryCun2.0 좌표), Ensembl 104 토끼 GTF
- 표본 접근번호와 분석 구간 좌표: `report/REPORT.md` 부록

## 이 코드가 하지 않는 것

phasing, 저심도 개체의 genotype-likelihood 분석(ANGSD), 유입 방향·시점·선택 강도 추정, 잭토끼 참조로의 재매핑. 그래서 결과는 유입과 "양립하는" 증거이며 유입을 단독으로 확정하지 않습니다.

## 참고문헌

- Jones MR et al. (2018) Adaptive introgression underlies polymorphic seasonal camouflage in snowshoe hares. *Science* 360:1355–1358.
- Jones MR et al. (2020) The origin and spread of locally adaptive seasonal camouflage in snowshoe hares. *American Naturalist* 196(3):316–332.
- Ferreira MS et al. (2017) *Molecular Ecology* 26(16):4173–4185; (2020) *Ecology and Evolution* 10(3):1180–1192.
- Martin SH, Davey JW, Jiggins CD (2015) *Molecular Biology and Evolution* 32:244–257.
- Korunes KL, Samuk K (2021) pixy. *Molecular Ecology Resources* 21:1359–1368.
