# 챌린지 2 열 관리 통합 검증 — 완전 자립 재현 번들 (2027-01-02)

이 폴더 하나만 다른 컴퓨터에 복사해도 **외부 파일 없이** 별도 장 ⑥(p21-ch25)의 모든 숫자가 재현됩니다.

## 실행

```bash
cd ch2-thermal-20270102
python3 run_verify_thermal.py   # 표준 라이브러리만 사용 (numpy·matplotlib 불필요) · 약 80~110 s
```

- 결과: `results.json` (전체 수치) · `profiles.json` (그림용 시간 이력) · `report.md` (표 9개 보고서) — 이 세 파일을 **다시 씁니다**.
- 선택(그림): `python3 make_chart.py` → `ch2-thermal-20270102.png` (matplotlib 필요 · 한글 폰트 `/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf` 또는 시스템 Noto Sans CJK)
- Python 3.8+ · 표준 라이브러리 `json, math, os, sys, time, hashlib, platform` 만 사용

## 파일 목록

| 파일 | 역할 |
|---|---|
| `run_verify_thermal.py` | **메인 검증 스크립트** — 별도 장 ⑤ 재현 · R_n 스윕 · qcap · TPS 1-D · 재생냉각 3-DOF · F-TH/G-TH · 8종+열 민감도 · 수렴 · report.md |
| `thermal.py` | 열 모듈 — Sutton–Graves · 복사 평형 · 수정 뉴턴 둔두 항력 · Bartz 대류 · 1-D 층상 TPS(후진 오일러 + Thomas) |
| `traj3_mod.py` | 원 3-DOF 라이브러리 (USSA1976 · 공력 v0.2 · 엔진 1-D · 유도 상수) — p21-ch11 이래 계승 |
| `takeoff_calc.py` | 지상 활주 RK4 (μ_roll 0.025 · C_L,roll 0.15 · CL_max 이륙값 · 로테이션 1.5 s) |
| `wing_scale_tradeoff.py` | `cd0_scaled(kS)` · 활주 상수 (p21-ch17 계승) |
| `challenge2_baseline.json` | 차량·엔진·통로·질량 기준값 (v0.2) |
| `aero_db_v0.1.csv` | 공력표 (M 0.30~5.0 × α −2~12° · 112행) |
| `make_chart.py` | 그림 생성 (선택 · matplotlib) |
| `results.json` · `profiles.json` · `report.md` | 자동 생성 (결정론적) |
| `ch2-thermal-20270102.png` | 그림 (자동 생성) |
| `README_repro.md` | 이 파일 |

## 기대 결과 (직접 확인용 숫자)

- 결과 다이제스트 `results.json → digest`:
  **`8430a28bdc11a2b5353ce792d70ffc48324d77bef8cbc7e622c848b9211d481b`**
- 파일 SHA-256 (같은 코드로 재실행 시 바이트 동일):
  - `results.json`  `93ddca821fde988642cb78a1b95ec8029ae0c32a3b49aab58efd522e73b79242`
  - `report.md`     `a49a5ed57d44e16fbeb86f3982b1d59814127794b59389cb7f20e42058e55032`
  - `profiles.json` `f8148d7c00b762054f97ad2fcdc95adae77aa030687d3743a166471dfbc57b02`
  - `run_verify_thermal.py` `fe8ca34565470b5961a7bc257aee6533fc351e064ce428b954b8aba9429b3092`
  - `thermal.py` `ff4ebd23d33d4443e76500943659503abe0cf0257c7ba4cb1fb164aae643cbd9`
  - `ch2-thermal-20270102.png` `6635ae3e4a78be2118f48c5ff004aa406086794b3cd935fa2bbd3be8f46dfa39`
  - (실수 연산은 IEEE-754 배정도로 같지만, matplotlib·Python 소수 버전이 다르면 report.md 의 반올림 한 글자가 달라질 수 있으니 **digest 값**을 1차 기준으로 삼으세요.)

### 핵심 수치 (results.json)

| 항목 | 값 |
|---|---|
| 별도 장 ⑤ 재현 (열 관리 끔) | F 10.452 · 65.56 km · 357.4 km/h / G 10.446 · 65.81 km · 396.0 km/h (p21-ch24 와 동일) |
| R_n 스윕 (⑤ F 궤적) | 2 mm 16.080 MW/m² · 4,274 K · Q 1,802.5 → 10 mm 7.190 · 25 mm 4.544 · 3,116 K · 509.5 → 35 mm 3.839 · 2,987 K · 430.5 MJ/m² |
| 둔두 항력 ΔC_D (R_n 25 mm) | 수정 뉴턴 3.84×10⁻⁵ (무시 가능) · 상한(정면 원판) 0.00204 → M_max 변화 −0.002 |
| qcap (R_n 25 mm · F-TH 궤적) | 무제어 4.433 MW/m² · 3,097 K · Qre 333.1 → qcap 1.230 MW/m² · 2,248 K · Qre 496.9 MJ/m² · 착지 1,664 km |
| **F + 열 관리 (무조정)** | 에어로겔 Δm +12.86 kg → M 9.581 · h 63.57 km · 360.0 km/h **FAIL** (냉각 과잉 18.6 kg) |
| **F-TH (채택 · 360 km/h)** | kS 2.16 · ×1.76 · JP-7 +165 · 로켓 +265 · 플랩 0.94 · Δm_TPS +9.85 kg → **M 10.183 · h 60.48 km · 358.2 km/h · 중단 2.77 km · T/W 0.562** (M0 1,089.4 kg · TPS 65.76 kg · 냉각 과잉 28.84 kg) |
| **G-TH (대차 400 km/h급)** | kS 2.10 · ×1.76 · JP-7 +160 · 로켓 +262 · Δm_TPS +10.60 kg → **M 10.195 · h 60.37 km · 361.5 km/h · 중단 2.81 km · T/W 0.567** |
| TPS 1-D (F-TH · 에어로겔) | 총 65.76 kg — 부위 59.68 + 내부 1.21 + 실 4.87 (배면 450 K · 면적 ×1.348) · 배정 55.91 → **Δm_TPS +9.85 kg** |
| 재생냉각 (F-TH) | q_wall 최대 0.998 MW/m² · Q̇ 최대 3.85 MW · 내벽 3.86 m²(DMRJ) · 냉각 과잉 28.84 kg (102.5 s: TRJ 1.63 + DMRJ 27.1) |
| 8종 보수 민감도 (F-TH) | 명목·dmrj_m10·kick_355 PASS, cd_p10 9.938 · ab_18 9.985 · rk_4 10.019 · tps_35 9.953 · combined 9.856 FAIL — 3/9 PASS (박빙) |
| 수렴 (F-TH, dt 0.25→0.125) | ΔM −0.0010 · Δh −0.020 km · Q 682.5 → 682.6 |

## 모델 요지 (감사 시 확인할 것)

- 단계: stage 0 AB 터보젯 (M<2.5) → 1 TRJ (2.5→3.2) → 2 로켓 킥 (3.2→3.5) → 3 DMRJ (3.5→M_hand 5.0) → 4 로켓 상단 (→M 10.15 컷오프) → 5 정점 → 6 재진입 활공 → 7 드로그 → 8 메인. (별도 장 ⑤와 동일)
- 열 관리 추가 (모두 `sc` 스위치):
  - **R_n 25 mm 통일** — q_w = 1.83×10⁻⁴ √(ρ/R_n) V³ (Sutton–Graves)
  - **둔두 항력** — 수정 뉴턴 구형 캡 (θ 8°, Cp_max 1.9) ΔC_D (M 1.5→3 완만 적용); `blunt='upper'` 는 정면 원판 상한
  - **qcap** — stage 6 에서 γ_cmd = −8° + 40°·(q_w/(0.8·1.30 MW/m²) − 1), γ ∈ [−8°, +6°]; α ≤ 40° (α>12° 는 수정 뉴턴 CL=CL(12)·sin2α/sin24°, CD=CD(12)+1.8(sin³α−sin³12°)); n ≤ 3 g
  - **재생냉각** — stage 1·3 에서 Bartz h_g(유로 D_h, p_t7, c* = p_t7 A_lip/ṁ, T_t7, T_wg 800 K) → q_wall → Q̇ = q_wall·A_cool → ṁ_cool = Q̇/Δh_sink(3.0 MJ/kg) → **ṁ_fuel = max(ṁ_thrust, ṁ_cool)**
  - **TPS 1-D** — q_w(t)·k_zone 별 1-D 후진 오일러 + 복사 경계 (외피 C/C 10 mm · C-SiC 4 mm + 에어로겔 k 0.022 / LI-900 타일) 배면 450 K → thickness → 질량 (내부 0.8 kg/m² + 실 8 %)
  - **Δm_TPS** = m_TPS − (기준차량 TPS 24.95 + TPS_delta 0.87 + dm_w 25·S_ref0·(kS−1)) → `extra_dry` (수렴: 궤적→TPS→질량→궤적 반복)
- 기존 ⑤ 와 같은 점: 질량식 (`건조 = 233.013 + D + dm_w + dEng + dR + dFr + extra + St + dR_extra + 예비 10.515 + extra_dry`), 활주 연속 상승, 8종 민감도 정의, 타이어 360/400 km/h.

## 단독 실행 검증 이력

- 이 폴더를 `/tmp/repro_thermal` 로 복사해 외부 경로 없이 `python3 run_verify_thermal.py` 실행 → digest · results.json · report.md · profiles.json SHA-256 일치 확인 (아래 최종 보고 참조).
