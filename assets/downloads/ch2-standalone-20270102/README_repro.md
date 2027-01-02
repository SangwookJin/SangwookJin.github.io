# 챌린지 2 최종 검증 — 완전 자립 재현 번들 (2027-01-02)

이 폴더 하나만 다른 컴퓨터(뮤우)에 복사해도 **외부 파일 없이** 별도 장 ⑤의 모든 숫자가 재현됩니다.
(p21-ch23 까지의 스크립트가 `/workspace/tmp-ch2-fix/...` 경로에 의존해 실행되지 않던 문제를 닫은 번들입니다.)

## 실행

```bash
cd ch2-standalone-20270102
python3 run_verify.py       # 표준 라이브러리만 사용 (numpy·matplotlib 불필요) · 약 100~110 s
```

- 결과: `results.json` (전체 수치) · `report.md` (표 20여 개 보고서) 이 두 파일을 **다시 씁니다**.
- 선택(그림): `python3 make_chart.py` → `ch2-final-closed-20270102.png` (matplotlib 필요 · 한글 폰트 `/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf` 또는 NanumGothic/Noto Sans CJK)
- Python 3.8+ (검증 환경 3.x · 표준 라이브러리 `json, math, os, sys, time, hashlib, platform, csv` 만 사용)

## 파일 목록

| 파일 | 역할 |
|---|---|
| `run_verify.py` | **메인 검증 스크립트** (사다리 L0~L3 · B0 · 최종 해 F/G · 설계 창 F2~F4 · 8종 민감도 · D 대조 · kS 격자 27회 · 수렴 · report.md) |
| `traj3_mod.py` | 원 3-DOF 라이브러리 (USSA1976 · 공력 v0.2 · 엔진 1-D · 유도 상수) — p21-ch11 이래 계승 |
| `takeoff_calc.py` | 지상 활주 RK4 (μ_roll 0.025 · C_L,roll 0.15 · C_L,max 이륙값 · 로테이션 1.5 s) |
| `wing_scale_tradeoff.py` | `cd0_scaled(kS)` · 활주 상수 (p21-ch17 계승) |
| `challenge2_baseline.json` | 차량·엔진·통로·질량 기준값 (v0.2) |
| `aero_db_v0.1.csv` | 공력표 (M 0.30~5.0 × α −2~12° · 112행) |
| `make_chart.py` | 그림 생성 (선택 · matplotlib) |
| `results.json` | 전체 결과 (자동 생성 · 결정론적) |
| `report.md` | 한국어 보고서 (자동 생성 · 결정론적) |
| `ch2-final-closed-20270102.png` | 그림 (자동 생성) |
| `README_repro.md` | 이 파일 |

## 기대 결과 (직접 확인용 숫자)

- 결과 다이제스트 `results.json → digest`:
  **`1063e04bff7e28be0479a3993f4a11be678a074c859b58b377ccb59e8d645fb4`**
- 파일 SHA-256 (python3 3.x · 같은 코드로 재실행 시):
  - `results.json`  `b5a5be4435406ee5ee429c3dee4013317db218f1ef1cb879e685ecdc52d7c882`
  - `report.md`     `6f1757b20767ec3c2756e4aaabd0a19176c5441ff99c8c8b7ed748a33676344c`
  - `run_verify.py` `a4f4bed1efcbf7877e43bb35c2973a310ec08f868fb66227adfda6f05cf7eee5`
  - (실수 연산은 IEEE-754 배정도로 같지만, matplotlib·Python 소수 버전이 다르면 report.md 의 반올림 한 글자가 달라질 수 있으니 **digest 값**을 1차 기준으로 삼으세요.)

### 핵심 수치 (results.json)

| 항목 | 값 |
|---|---|
| 사다리 L0 (ch23 게재 ③) | M_max 10.772 · h_max 74.19 km · 이륙 383.9 km/h |
| L1 +예비 10.515 kg | 10.458 · 71.99 km · 386.9 km/h |
| L2 +D=0 | 9.972 · 68.97 km · 391.0 km/h |
| L3 = **B0 엄격 기준선** (+0 km 연속) | **9.123 · 66.04 km · 385.3 km/h → FAIL** |
| B0 초기 상승 0→2 km | **31.00 s · 4.627 km · JP-7 27.50 kg** (활주 18.49 s·1.009 km·13.73 kg 별도, 총 41.24 kg) |
| **F 최종 해 (360 km/h)** | kS 1.75 · CLmax 0.94 플랩 · ×1.45 · JP-7 +95 · 로켓 +190 → **M 10.452 · h 65.56 km · 357.4 km/h · 중단 2.74 km · T/W 0.574** |
| F 최악 민감도 (복합 보수) | **10.155 · 64.50 km · 359.2 km/h · T/W 0.568 · 중단 2.78 km → PASS** |
| F 초기 상승 0→2 km | 33.50 s · 4.720 km · JP-7 38.61 kg |
| **G (400급 대차 타이어)** | kS 1.95 · 플랩 없음 · ×1.45 · JP-7 +100 · 로켓 +195 → **M 10.446 · h 65.81 km · 396.0 km/h · 중단 3.37 km · T/W 0.563** (최악 10.081, 최대 이륙 398.2 km/h) |
| kS만 확대(1.85/2.00/2.20 × 9 = 27회) | 360 km/h 통과 후보 6개, 최고 M_max **9.489** → 360 해 없음 |
| D 대조 (③ 파라미터, 연속·예비) | D −15 9.627 · −10 9.456 · 0 9.123 (모두 FAIL) |
| 수렴 (F, dt 0.25→0.125) | ΔM −0.0060 · Δh −0.010 km |

## 모델 요지 (감사 시 확인할 것)

- 4모드: stage 0 AB 터보젯 (M<2.5) → 1 TRJ (2.5→3.2) → 2 로켓 킥 (3.2→3.5) → 3 DMRJ (3.5→M_hand 5.0) → 4 로켓 상단 (→M 10.15 컷오프) → 5 정점 → 6 활공 → 7 드로그 → 8 메인.
- 초기 조건: 활주 종료 **h = 0 m, V = v_lof, γ = 0** (2 km·M 0.30 시작 없음). 활주 시작 질량 M_br = M0 (JP-7 만재)이고 활주 연료만큼 이륙 질량이 줄어든다.
- 질량: `건조 = 233.013 + D + dm_w + dEng + dR + dFr + extra + St + 10.515(예비 9.6 + 미기재 0.915)`. D=0 이 기본.
- F 플랩: `CLmax_takeoff 0.94`, stage 0 & M<0.35 에서 `CL ×(0.94/0.70)`, `CD += K_IND·(r²−1)·CL_clean² + 0.015`, 이후 철회 (Raymer Table 12.2 단일 슬롯 플랩·플랩 면적 20 % 가정).
- 이륙 판정: 타이어 360(표준)/400(대차 고속)/427(ch23 자체) km/h · 보수 중단(μ 0.30, 반응 1 s) ≤ 3.5 km · T/W ≥ 0.55.
- 목표 판정: 정점 **M_max ≥ 10.0 이고 h_max ≥ 60.0 km**.

## 단독 실행 검증 이력

- 이 폴더를 `/tmp/repro_test` 로 복사해 외부 경로 없이 `python3 run_verify.py` 실행 → digest·results.json·report.md SHA-256 일치 확인 (아래 최종 보고 참조).
