#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
x51a_jp7_1d_model.py — X-51A(SJX61-2) 추정 준1차원 연소기 해석: JP-7 액체연료·벽면 열전달·유한 혼합
=====================================================================================================

4편 · 11장 「X-51A(SJX61-2) 추정 1D 연소기 해석 — JP-7 액체연료·벽면 열전달·혼합 모델」의 계산 스크립트.
표준 라이브러리(math, csv)만으로 동작한다 (NumPy·SciPy 불필요).

무엇을 푸나
-----------
  공개 자료 기반으로 형상·조건을 추정한 X-51A(SJX61-2) 스크램제트 유로를
  준1차원(quasi-1D)으로 전진 적분한다.

    (1) 흡입구: 자유류 마하 M∞, 고도 h(표준대기 ISA) → 격리부 입구 마하 M1=2.2,
        전압력 회복률 π_d = 1 − 0.075 (M∞ − 1)^1.35 (10장과 같은 경험식)로
        격리부 입구 정압 p1·정온 T1을 정한다.
    (2) 격리부(constant area) → 연소기(등단면 0.10 m + 발산 0.55 m, 면적비 1.8)
        → 노즐(발산, 면적비 3.0): 질량·운동량·에너지 보존(준1차원)을 RK4로 적분.
    (3) JP-7 액체연료: 가열·기화(현열+잠열) → 흡열 열분해 → 연소 발열의
        3단계 열역학을 열침전 H_SINK와 유효 발열량 Q_EFF로 정리한다.
    (4) 벽면 열전달: 회복 온도 T_aw = T + r(T0 − T), 난류 평판 마찰계수
        Cf(x) = 0.0592 Re_x^(−1/5), 콜번 상사 St = (Cf/2) Pr^(−2/3)로
        국부 벽면 열유속 q_w(x) = St ρ u cp (T_aw − T_w)를 구해
        에너지 방정식에 벽면 열손실 dq_wall = q_w P dx / ṁ_air 로 직접 넣는다.
    (5) 유한 혼합 모델: η_m(x) = 0 (x < x_inj + x_ign), 1 − exp(−(x − x_inj − x_ign)/L_mix)
        (그 뒤). 연소 열방출은 dq_chem/dx = φ F_ST η_c LHV · dη_m/dx.
        즉각 연소는 L_mix = 0.01 m, x_ign = 0(1 cm 규모의 급힌 계단)로 근사한다.

지배방정식 (정상 준1차원, 이상기체, 가변 비열비 γ(T))
----------------------------------------------------
  연속:  dρ/ρ + du/u + dA/A = 0
  운동량: dp + ρu du = −(2 Cf / Dh) ρu² dx        (Cf: Fanning 마찰계수, Dh: 수력직경)
  에너지: cp dT + u du = dq,   dq = dq_chem − dq_wall   (단위 질량당 열, J/kg)
  상태:   p = ρ R T,  M² = u²/(γ(T) R T)
  가변 비열비 근사: γ(T) = 1.40 − 4.0×10⁻⁵ (T − 300),  1.28 ≤ γ ≤ 1.40
                    cp(T) = γ(T) R / (γ(T) − 1)
  등엔트로피 관계(국부 γ): T0 = T [1 + (γ−1)/2 · M²],
                           p0 = p [1 + (γ−1)/2 · M²]^(γ/(γ−1))

  a = dp/p, b = dT/T, c = du/u 로 두면 (국부 γ, cp)
     (1) a − b + c         = −dA/A
     (2) a + γM² c         = −γM² (2Cf/Dh) dx
     (3) b + (γ−1)M² c     = dq / (cp T)
  이를 풀면
     N  = dA/A − γM² (2Cf/Dh) dx − dq/(cp T)
     c  = N / (M² − 1)              ← M→1 특이점(열적 폐색)
     b  = dq/(cp T) − (γ−1)M² c
     a  = −dA/A + b − c
  y = 1 − M², z = y² 를 변수로 쓰면 (가변 γ 항 포함)
     dz/dx = −2 y M² [ 2c − b − (dγ/dT)/γ · T b ]
  M=1 특이점이 사라져 열적 폐색을 부드럽게 감지한다.

JP-7 액체연료 3단계 열역학 (J/kg_fuel, 기준: 298.15 K 액체 JP-7)
-----------------------------------------------------------------
  ① 액체 가열·기화:   H_LIQ   = cp_liq (T_boil − T_ref)
                      H_VAP   = 기화 잠열
                      H_VSENS = cp_vap (T_crack − T_boil)
                      H_PHYS  = H_LIQ + H_VAP + H_VSENS
  ② 흡열 열분해:      H_ENDOTH = 0.99 MJ/kg (700 °C, 23 bar 부근 공개 문헌값)
  ③ 연소 발열:        LHV = 43.9 MJ/kg
  열침전(냉각 용량)   H_SINK = H_PHYS + H_ENDOTH          ≈ 3.21 MJ/kg
  닫힌 열수지 유효 발열량 Q_EFF = LHV + H_SINK            ≈ 47.1 MJ/kg
      (벽이 뺏은 열을 JP-7이 받아 700 °C 열분해 가스로 분사하면 그 엔탈피가
       연소실에서 되돌아온다. 1D 연소 계산은 보수적으로 벽면 열손실만 넣고
       LHV로 태우며, Q_EFF는 닫힌 재생냉각 열수지의 비교값으로 출력한다.)
  화학양론: AFR_st = 14.9 (공기/연료 질량비) → F_ST = 1/14.9,  연소효율 η_c = 0.90

격리부 충격파열 (월트럽–빌리그 상관식)
------------------------------------
  r = p_peak / p1  (연소기 최대 정압을 배압으로 본 압력비)
  L_ST = [50(r−1) + 170(r−1)²] · sqrt(θ H) / [(M1² − 1) Re_θ^(1/4)]
  Re_θ = ρ1 u1 θ / μ(T1),  θ = 1 mm,  H = 0.060 m
  L_ST ≤ L_iso(0.45 m)이면 충격파열이 격리부 안에 들어와 스크램이 유지된다고 본다.

벽면 열전달
-----------
  T_aw = T + r (T0 − T),  r = Pr^(1/3) (난류 회복 계수, Pr = 0.72)
  Re_x = ρ u (x + x_lead) / μ(T),  μ(T) = 서덜랜드 식
  Cf(x) = 0.0592 Re_x^(−1/5)       (난류 평판 국부 마찰계수, ½ρu² 기준)
  St = (Cf/2) Pr^(−2/3)            (콜번–레이놀즈 상사)
  q_w(x) = St ρ u cp (T_aw − T_w)  [W/m²],  T_w = 1,000 K (재생냉각 금속 벽 추정)
  dq_wall/dx = q_w P(x) / ṁ_air    [J/(kg_air·m)],  P = 2(H + W) (직사각형 둘레)
  Q_w = ∫ q_w P dx                 [W],  냉각비 = Q_w / (ṁ_f H_SINK)

형상·조건 (공개 자료 기반 추정 — 본문 2절 표 11-1)
--------------------------------------------------
  X-51A 순항체 길이 4.3 m(14 ft), 전체 스택 7.6 m(25 ft) — 공개 사실.
  SJX61-2 내부 유로: 공개 단면 자료가 없으므로 AFRL 계열 직사각형
  격리부/연소기(25.4 × 101.6 mm, 월트럽–빌리그 상관식 조건)와
  차체 지름(16 in)을 참고해 확대한 추정값:
    H0 = 0.060 m, W0 = 0.200 m (A0 = 0.0120 m², Dh0 = 0.092 m)
    격리부 0.45 m → 연소기 0.65 m(등단면 0.10 + 발산 0.55, 면적비 2.6)
    → 노즐 0.40 m(면적비 4.0),  전체 1.50 m (≈ 5 ft, 열팽창 추정치와 같은 자릿수)
    격리부 입구 마하 M1 = 2.8 (문헌의 연소기 입구 마하 2~4 범위 안)
  비행점: 2013-05-01 4차 비행 — 부스터 분리 M 4.8(고도 약 18.3 km, 60,000 ft),
          순항 M 5.1(60,000 ft), 210초 추진, JP-7 약 120 kg(270 lb) 소진.
          대표점 M 5.1 · h 18.288 km · φ 0.70 (연료유량 0.37 kg/s 추정 — 본문 2절 참고).
  스윕: M 4.5~6.0 (0.1 간격) × φ 0.2~1.0 (0.1 간격), 고도 18.288 km 고정.

가정과 한계 (본문 2절·8절 참고)
-------------------------------
  1. 공기와 같은 R = 287.05 J/(kg·K), 비열비만 γ(T)로 낮춘다(연료 질량 추가·생성물 조성 변화 무시).
  2. 1차원 단면 평균 — 3차원 SBLI, 캐비티, 미립화·액적 궤적, 상세 열분해 화학반응은 모형화하지 않음.
  3. 형상·입구 마하(M1=2.2)·회복률·벽온·혼합 길이는 공개 자료 기반 추정값이다.
  4. 충격파열 길이는 월트럽–빌리그 상관식(직사각형 덕트)으로 계산한다.
  5. 벽면 열손실은 보수적으로 가스에서 빼기만 한다(재생냉각 회수는 Q_EFF 비교값으로만 제시).
  6. 벽면 온도 T_w = 1,000 K 고정, Pr = 0.72, 난류 경계층(천이점 무시), 가상 선단 거리 x_lead = 0.05 m.

출처(공개)
----------
  · Boeing / U.S. Air Force (2013-05-03) X-51A 4차 비행 보도: 부스터 M 4.8, M 5.1 · 60,000 ft, 210초 추진.
  · U.S. Air Force Fact Sheet, X-51A Waverider: 전체 스택 25 ft, 순항체 14 ft, JP-7 냉각 SJY61(SJX61) 엔진.
  · Hank, J. M. et al., X-51A Scramjet Engine Flight Demonstration Program (AIAA 2008-2540) 계열 공개 자료.
  · AFRL/HIFiRE 계열 직사각형 격리부·연소기 치수(1 in × 4 in, 8 in 격리부, 28 in 전체) — 형상 추정의 근거.
  · Huang et al. (2002) / Dinda et al. (2021) 리뷰 표: JP-7 700 °C·23.4 bar 총 열침전 3,233 kJ/kg, 흡열 988 kJ/kg.
  · JP-7 물성: 밀도 779~806 kg/m³(15 °C), 순연소열 최소 43.5 MJ/kg, 끓는점 282~288 °C (Wikipedia/CRC).
  · Waltrup & Billig (1973), AIAA Journal 11(10) — 격리부 충격파열 길이 상관식.

실행
----
    python3 x51a_jp7_1d_model.py
  → x51a_1d_axial_profile.csv   (대표점 M 5.1 · φ 0.80, 4케이스 축방향 분포)
    x51a_1d_mach_sweep.csv       (M 4.5~6.0 × φ 0.2~1.0 스윕)
  를 현재 폴더에 쓰고 요약을 표준출력으로 보여 준다.
  축방향 분포 CSV에는 대표점 M 5.1 · φ 0.70의 다섯 케이스가 들어 있다 —
  A 단열+즉각연소, B 벽면열전달+즉각연소(둘 다 연소기 입구에서 열적 폐색),
  C 벽면열전달+기준혼합, D 벽면열전달+느린혼합, E 단열+기준혼합(벽면 열전달 대조).
  수정할 값은 아래 "1. 상수와 형상" 절에 모아 두었다.
"""
import csv
import math

# ============================================================================
# 1. 상수와 형상 (여기 값만 바꾸면 다른 엔진도 계산할 수 있다)
# ============================================================================
G0 = 9.80665            # 중력가속도 [m/s²]
R = 287.05287           # 공기 기체상수 [J/(kg·K)]
GAMMA_COLD = 1.40       # 차가운 공기 비열비
GAMMA_SLOPE = 4.0e-5    # 가변 비열비 근사 기울기 [1/K]
GAMMA_MIN = 1.28        # 가변 비열비 하한
PR = 0.72               # 프란틀 수(공기)
R_REC = PR ** (1.0 / 3.0)   # 난류 회복 계수 r = Pr^(1/3) = 0.896

# --- JP-7 액체연료 (3단계 열역학) ---
AFR_ST = 14.9           # 화학양론 공기/연료 질량비
F_ST = 1.0 / AFR_ST     # 화학양론 연료/공기 질량비 = 0.06711
LHV_JP7 = 43.9e6        # JP-7 저위발열량 [J/kg]
RHO_JP7 = 790.0         # 액체 JP-7 밀도 [kg/m³] (15 °C, 779~806)
ETA_C = 0.90            # 연소효율
T_REF = 298.15          # 기준 온도 [K]
T_BOIL = 560.0          # 끓는 범위 282~288 °C의 평균 [K]
T_CRACK = 973.0         # 흡열 열분해 출구 온도 700 °C [K]
CP_LIQ = 2300.0         # 액체 비열 [J/(kg·K)]
H_VAP = 0.30e6          # 기화 잠열 [J/kg]
CP_VAP = 3200.0         # 증기 비열 [J/(kg·K)]
H_ENDOTH = 0.99e6       # 흡열 열분해 열침전 [J/kg] (700 °C, 23 bar 공개 문헌값)
H_LIQ = CP_LIQ * (T_BOIL - T_REF)          # 액체 가열 = 0.602 MJ/kg
H_VSENS = CP_VAP * (T_CRACK - T_BOIL)      # 증기 과열 = 1.322 MJ/kg
H_PHYS = H_LIQ + H_VAP + H_VSENS           # 물리 열침전 = 2.224 MJ/kg
H_SINK = H_PHYS + H_ENDOTH                 # 총 열침전 = 3.214 MJ/kg
Q_EFF = LHV_JP7 + H_SINK                   # 닫힌 열수지 유효 발열량 = 47.1 MJ/kg

# --- X-51A(SJX61-2) 추정 형상 (직사각형 등가 유로) ---
H0 = 0.060              # 격리부 입구 높이 [m]
W0 = 0.200              # 격리부 폭 [m]
A0 = H0 * W0            # 격리부 단면적 [m²] = 0.0120
DH0 = 2.0 * H0 * W0 / (H0 + W0)   # 수력직경 [m] = 0.092
L_ISO = 0.45            # 격리부 길이 [m]
L_C1 = 0.10             # 연소기 등단면 구간 [m]
L_C2 = 0.55             # 연소기 발산 구간 [m]
AR = 2.6                # 연소기 출구 면적비 A/A0
L_NOZ = 0.40            # 노즐(발산) 길이 [m]
ARN = 4.0               # 노즐 출구 면적비 A/A0
X_INJ = L_ISO           # 연료 분사 위치 [m] (연소기 입구)
X_LEAD = 0.05           # 경계층 발달 이력 보정용 가상 선단 거리 [m]

# --- 비행·흡입구 조건 (공개 자료 기반 추정) ---
ALT_M = 18288.0         # 대표 고도 60,000 ft [m]
M_INLET_EXIT = 2.8      # 흡입구 출구(격리부 입구) 마하 추정
TW_K = 1000.0           # 벽면 온도 [K] (재생냉각 금속 벽 대표값 900~1,100 K 가운데)
PI_D_A, PI_D_N, PI_D_B = 0.075, 1.35, 0.05   # π_d = 1 − 0.075 (M∞−1)^1.35 (하한 0.05)

# --- 격리부 충격파열 (월트럽–빌리그 상관식) ---
THETA_BL = 0.001        # 격리부 입구 경계층 운동량 두께 θ [m] (1 mm 가정)
WB_A = 50.0             # 상관식 1차 계수
WB_B = 170.0            # 상관식 2차 계수

# --- 벽면 열전달 상수 ---
CF_COEF = 0.0592        # 난류 평판 국부 마찰계수 상수
CF_EXP = 0.2            # Re_x 지수 (−1/5)
SUTH_C1 = 1.458e-6      # 서덜랜드 상수 [kg/(m·s·K^1/2)]
SUTH_C2 = 110.4         # 서덜랜드 상수 [K]

# --- 유한 혼합 모델 ---
L_MIX_BASE = 0.25       # 기준 혼합 길이 [m]
X_IGN_BASE = 0.05       # 기준 점화(미립화·기화) 지연 거리 [m]
L_MIX_FAST = 0.12       # 빠른 혼합 [m]
X_IGN_FAST = 0.02
L_MIX_SLOW = 0.50       # 느린 혼합 [m]
X_IGN_SLOW = 0.08
L_MIX_INSTANT = 0.01    # 즉각 연소(1 cm 계단) [m]
X_IGN_INSTANT = 0.0

# --- 대표점과 스윕 격자 ---
M_REP = 5.1             # 대표 비행 마하
PHI_REP = 0.70          # 대표 당량비
MACH_GRID = [round(4.5 + 0.1 * i, 2) for i in range(16)]   # 4.5 ~ 6.0
PHI_GRID = [round(0.2 + 0.1 * i, 2) for i in range(9)]     # 0.2 ~ 1.0

# 대표점 케이스 — (라벨, 벽면 열전달, L_mix, x_ign)
#   A·B: 즉각 연소(1 cm 계단) — φ 0.70에서는 연소기 입구에서 열적 폐색에 걸린다
#   C:   벽면 열전달 + 기준 혼합   D: 벽면 열전달 + 느린 혼합
#   E:   단열 + 기준 혼합 — 벽면 열전달의 효과만 떼어 보기 위한 대조 케이스
REP_CASES = [
    ("A_adiabatic_instant", False, L_MIX_INSTANT, X_IGN_INSTANT),
    ("B_wall_instant", True, L_MIX_INSTANT, X_IGN_INSTANT),
    ("C_wall_mix_base", True, L_MIX_BASE, X_IGN_BASE),
    ("D_wall_mix_slow", True, L_MIX_SLOW, X_IGN_SLOW),
    ("E_adiabatic_mix_base", False, L_MIX_BASE, X_IGN_BASE),
]


# ============================================================================
# 2. 표준대기 ISA (0~47 km) 과 비행·흡입구 조건
# ============================================================================
def isa(h):
    """고도 h [m] → (압력 [Pa], 온도 [K]). 1976 미국 표준대기."""
    if h < 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** (G0 / (R * 0.0065))
    elif h < 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (R * T))
    elif h < 32000.0:
        T = 216.65 + 0.001 * (h - 20000.0)
        p = 5474.89 * (T / 216.65) ** (-G0 / (R * 0.001))
    elif h < 47000.0:
        T = 228.65 + 0.0028 * (h - 32000.0)
        p = 868.02 * (T / 228.65) ** (-G0 / (R * 0.0028))
    else:
        raise ValueError("ISA 범위 밖 고도: %.0f m" % h)
    return p, T


def gamma_of_T(T):
    """가변 비열비 근사 γ(T) = 1.40 − 4.0×10⁻⁵ (T − 300),  1.28 ≤ γ ≤ 1.40."""
    return min(max(GAMMA_COLD - GAMMA_SLOPE * (T - 300.0), GAMMA_MIN), GAMMA_COLD)


def dgamma_dT(T):
    """dγ/dT [1/K] — 잘린 구간에서는 0."""
    g = GAMMA_COLD - GAMMA_SLOPE * (T - 300.0)
    if g > GAMMA_COLD or g < GAMMA_MIN:
        return 0.0
    return -GAMMA_SLOPE


def cp_of_T(T):
    """정압비열 cp(T) = γ(T) R / (γ(T) − 1) [J/(kg·K)]."""
    g = gamma_of_T(T)
    return g * R / (g - 1.0)


def sutherland(T):
    """공기 점성계수 [Pa·s] 서덜랜드 식."""
    return SUTH_C1 * T ** 1.5 / (T + SUTH_C2)


def inlet_state(M_inf, alt=ALT_M):
    """자유류 M∞, 고도 alt → 흡입구 출구(격리부 입구) 상태.

    전압력 회복률 π_d = max(1 − 0.075 (M∞ − 1)^1.35, 0.05) (10장과 같은 경험식).
    자유류 전온도·전압은 γ=1.40, 격리부 입구는 국부 γ(T1) 등엔트로피 관계로 푼다.
    """
    p_inf, T_inf = isa(alt)
    M = M_inf
    T0 = T_inf * (1.0 + 0.5 * (GAMMA_COLD - 1.0) * M * M)
    p0 = p_inf * (1.0 + 0.5 * (GAMMA_COLD - 1.0) * M * M) ** (GAMMA_COLD / (GAMMA_COLD - 1.0))
    pi_d = max(1.0 - PI_D_A * (M - 1.0) ** PI_D_N, PI_D_B)
    p01 = p0 * pi_d
    a_inf = math.sqrt(GAMMA_COLD * R * T_inf)
    u_inf = M * a_inf
    rho_inf = p_inf / (R * T_inf)
    q_inf = 0.5 * rho_inf * u_inf * u_inf

    # 격리부 입구: T0 = T1 [1 + (γ(T1)−1)/2 · M1²] 를 T1에 대해 반복
    M1 = M_INLET_EXIT
    T1 = T0 / (1.0 + 0.5 * (GAMMA_COLD - 1.0) * M1 * M1)
    for _ in range(30):
        g = gamma_of_T(T1)
        T1 = T0 / (1.0 + 0.5 * (g - 1.0) * M1 * M1)
    g1 = gamma_of_T(T1)
    p1 = p01 / (1.0 + 0.5 * (g1 - 1.0) * M1 * M1) ** (g1 / (g1 - 1.0))
    a1 = math.sqrt(g1 * R * T1)
    u1 = M1 * a1
    rho1 = p1 / (R * T1)
    return dict(M=M, alt=alt, p_inf=p_inf, T_inf=T_inf, u_inf=u_inf, rho_inf=rho_inf,
                q_inf=q_inf, T0=T0, p0=p0, pi_d=pi_d, p01=p01, M1=M1, T1=T1,
                p1=p1, u1=u1, rho1=rho1, mdot=rho1 * u1 * A0)


# ============================================================================
# 3. 유로 형상
# ============================================================================
class Duct:
    """축방향 형상 (면적비 A/A0 를 선형 구간들로 정의)."""

    def __init__(self, L_iso=L_ISO, L_c1=L_C1, L_c2=L_C2, ar=AR, L_noz=L_NOZ,
                 arn=ARN, a0=A0, h0=H0, w0=W0):
        self.segs = [
            (0.0, L_iso, 1.0, 1.0),                       # 격리부 (등단면)
            (L_iso, L_c1, 1.0, 1.0),                      # 연소기 등단면
            (L_iso + L_c1, L_c2, 1.0, ar),                # 연소기 발산
            (L_iso + L_c1 + L_c2, L_noz, ar, arn),        # 노즐 발산
        ]
        self.a0 = a0
        self.p0 = 2.0 * (h0 + w0)        # 격리부 둘레 [m] = 0.32
        self.dh0 = 4.0 * a0 / self.p0    # 수력직경 [m] = 0.060
        self.x_inj = L_iso               # 연료 분사(연소기 입구)
        self.x_c0 = L_iso
        self.x_div = L_iso + L_c1        # 연소기 발산 시작
        self.x_c1 = L_iso + L_c1 + L_c2  # 연소기 출구 (= 노즐 입구)
        self.total = self.segs[-1][0] + self.segs[-1][1]

    def area_ratio(self, x):
        for (x0, L, a0, a1) in self.segs:
            if x <= x0 + L:
                return a0 + (a1 - a0) * max(0.0, (x - x0)) / L
        return self.segs[-1][3]

    def dAdx_over_A(self, x):
        for (x0, L, a0, a1) in self.segs:
            if x0 <= x < x0 + L:
                A = a0 + (a1 - a0) * (x - x0) / L
                return (a1 - a0) / L / A
        return 0.0

    def perimeter(self, x):
        """직사각형 둘레 P(x) = P0·sqrt(A/A0) [m] (높이·폭이 함께 sqrt(AR)로 커진다고 본다)."""
        return self.p0 * math.sqrt(self.area_ratio(x))

    def dh(self, x):
        """수력직경 Dh(x) = 4A/P = Dh0·sqrt(A/A0) [m]."""
        return self.dh0 * math.sqrt(self.area_ratio(x))

    def zone(self, x):
        if x < self.x_c0:
            return "isolator"
        if x < self.x_c1:
            return "combustor"
        return "nozzle"


GEO = Duct()


# ============================================================================
# 4. JP-7 열역학·혼합 모델·벽면 열전달
# ============================================================================
def fuel_heat_sink():
    """JP-7 3단계 열침전 [J/kg_fuel] 요약 dict."""
    return dict(H_LIQ=H_LIQ, H_VAP=H_VAP, H_VSENS=H_VSENS, H_PHYS=H_PHYS,
                H_ENDOTH=H_ENDOTH, H_SINK=H_SINK, LHV=LHV_JP7, Q_EFF=Q_EFF)


def eta_m_of_x(x, geo=GEO, L_mix=L_MIX_BASE, x_ign=X_IGN_BASE):
    """유한 혼합 효율 η_m(x) = 0 (x < x_inj + x_ign), 1 − exp(−(x − x_inj − x_ign)/L_mix).
    연소기 출구(x_c1)를 지나면 더 타지 않으므로 그 값으로 고정한다."""
    x0 = geo.x_inj + x_ign
    x = min(x, geo.x_c1)
    if x < x0:
        return 0.0
    return 1.0 - math.exp(-(x - x0) / L_mix)


def deta_m_dx(x, geo=GEO, L_mix=L_MIX_BASE, x_ign=X_IGN_BASE):
    """dη_m/dx = exp(−(x − x_inj − x_ign)/L_mix) / L_mix."""
    x0 = geo.x_inj + x_ign
    if x < x0:
        return 0.0
    return math.exp(-(x - x0) / L_mix) / L_mix


def dq_chem_dx_of_x(x, phi, geo=GEO, L_mix=L_MIX_BASE, x_ign=X_IGN_BASE):
    """축방향 연소 열방출률 dq_chem/dx [J/(kg_air·m)].
    q_chem,tot = φ F_ST η_c LHV (J/kg_air),  dq_chem/dx = q_chem,tot · dη_m/dx (연소기 구간)."""
    if x < geo.x_inj or x >= geo.x_c1:
        return 0.0
    return phi * F_ST * ETA_C * LHV_JP7 * deta_m_dx(x, geo, L_mix, x_ign)


def shock_train_length(r, M1, Re_theta, theta=THETA_BL, H=H0):
    """월트럽–빌리그(1973) 격리부 충격파열 길이 상관식 (직사각형 덕트).
    L_ST = [50(r−1) + 170(r−1)²] · sqrt(θ H) / [(M1² − 1) Re_θ^(1/4)]  [m]
    r = p2/p1 (충격파열 앞뒤 정압비), θ = 운동량 두께, H = 덕트 높이."""
    return (WB_A * (r - 1.0) + WB_B * (r - 1.0) ** 2) * math.sqrt(theta * H) / \
        ((M1 * M1 - 1.0) * Re_theta ** 0.25)


def wall_state(x, T, p, M, geo=GEO, Tw=TW_K):
    """국부 벽면 열전달 진단치.
    returns dict(Cf, St, Taw, qw [W/m²], P [m], Re_x, h [W/(m²·K)])."""
    g = gamma_of_T(T)
    cp = g * R / (g - 1.0)
    u = M * math.sqrt(g * R * T)
    rho = p / (R * T)
    mu = sutherland(T)
    Re_x = rho * u * (x + X_LEAD) / mu
    Cf = CF_COEF * Re_x ** (-CF_EXP)
    St = 0.5 * Cf * PR ** (-2.0 / 3.0)
    T0 = T * (1.0 + 0.5 * (g - 1.0) * M * M)
    Taw = T + R_REC * (T0 - T)
    h = St * rho * u * cp
    qw = h * (Taw - Tw)
    return dict(Cf=Cf, St=St, Taw=Taw, qw=qw, P=geo.perimeter(x), h=h, Re_x=Re_x)


# ============================================================================
# 5. 준1차원 전진 적분 (가변 비열비 포함)
# ============================================================================
def march(M0, T0, p0, mdot, phi, wall_heat, L_mix, x_ign, geo=GEO, Tw=TW_K,
          dx=0.005, x_start=0.0):
    """격리부 입구(x=0, M0=2.2)에서 노즐 출구까지 준1차원 적분.

    입력: M0, T0 [K], p0 [Pa] (정체), mdot [kg/s], phi, wall_heat, L_mix, x_ign
    반환: (stations, status, x_event, Q_w, Q_chem)
      stations: list of dict — x, M, p, T, T0, Taw, qw, eta_m, phi_eff, u, rho, gamma, Cf, St
      status: 'end' 또는 'choke'; x_event: 폐색 위치 [m]
      Q_w: 총 벽면 열부하 [W], Q_chem: 적분된 화학 열 [W] (= mdot · q_chem)
    """
    g0 = gamma_of_T(T0)
    T = T0 / (1.0 + 0.5 * (g0 - 1.0) * M0 * M0)
    for _ in range(10):
        g0 = gamma_of_T(T)
        T = T0 / (1.0 + 0.5 * (g0 - 1.0) * M0 * M0)
    p = p0 / (1.0 + 0.5 * (g0 - 1.0) * M0 * M0) ** (g0 / (g0 - 1.0))
    g0 = gamma_of_T(T)
    u = M0 * math.sqrt(g0 * R * T)
    rho = p / (R * T)
    sgn = 1.0 if M0 < 1.0 else -1.0      # y = 1 − M² 의 부호 (초음속 −1)

    out = []
    x = x_start
    xend = geo.total
    Q_w = 0.0
    Q_chem = 0.0

    def derivs(x, lnp, lnT, z):
        sq = math.sqrt(max(z, 0.0))
        y = sgn * sq
        M2 = 1.0 - y
        Tloc = math.exp(lnT)
        ploc = math.exp(lnp)
        g = gamma_of_T(Tloc)
        cp = g * R / (g - 1.0)
        dgdT = dgamma_dT(Tloc)
        Mloc = math.sqrt(max(M2, 1e-12))
        dq = dq_chem_dx_of_x(x, phi, geo, L_mix, x_ign)
        if wall_heat:
            ws = wall_state(x, Tloc, ploc, Mloc, geo, Tw)
            dq -= ws['qw'] * ws['P'] / mdot
        A_over = geo.area_ratio(x)
        dAdx_A = geo.dAdx_over_A(x)
        Dh = geo.dh(x)
        N = dAdx_A - g * M2 * (2.0 * ws_Cf(x, Tloc, ploc, Mloc, geo)) / Dh - dq / (cp * Tloc)
        if abs(y) < 1e-14:
            return None
        c = -N / y
        b = dq / (cp * Tloc) - (g - 1.0) * M2 * c
        a = -dAdx_A + b - c
        gterm = (dgdT / g) * Tloc * b
        dz = -2.0 * y * M2 * (2.0 * c - b - gterm)
        return a, b, dz

    def ws_Cf(x, Tloc, ploc, Mloc, geo):
        return wall_state(x, Tloc, ploc, Mloc, geo, Tw)['Cf'] if wall_heat else 0.0025

    def record(x, T, p, M, Q_w, Q_chem):
        g = gamma_of_T(T)
        cp = g * R / (g - 1.0)
        T0loc = T * (1.0 + 0.5 * (g - 1.0) * M * M)
        ws = wall_state(x, T, p, M, geo, Tw)
        qw_app = ws['qw'] if wall_heat else 0.0
        uloc = M * math.sqrt(g * R * T)
        rholoc = p / (R * T)
        eta = eta_m_of_x(x, geo, L_mix, x_ign)
        out.append(dict(
            x=x, zone=geo.zone(x), A_over_A0=geo.area_ratio(x), A_m2=geo.area_ratio(x) * A0,
            M=M, p_kPa=p / 1000.0, T_K=T, T0_K=T0loc, Taw_K=ws['Taw'],
            qw_kW_m2=qw_app / 1000.0, qw_wall_kW_per_m=qw_app * ws['P'] / 1000.0,
            eta_m=eta, phi_eff=phi * eta, u_m_s=uloc, rho_kg_m3=rholoc, gamma=g,
            Cf=ws['Cf'], St=ws['St']))

    def add_heat(x, step, dq_w, dq_c):
        nonlocal Q_w, Q_chem
        Q_w += dq_w * step * mdot
        Q_chem += dq_c * step * mdot

    # 구간 경계(분사·점화·발산 시작·연소기 출구·끝)에 스텝을 맞춘다
    knots = sorted(set(k for k in (geo.x_inj, geo.x_inj + x_ign, geo.x_div, geo.x_c1, xend)
                       if x_start < k <= xend))

    while x < xend - 1e-12:
        M2 = u * u / (gamma_of_T(T) * R * T)
        y0 = 1.0 - M2
        z0 = y0 * y0
        step = min(dx, xend - x)
        for k in knots:
            if x < k - 1e-12 and k - x < step:
                step = k - x
        if z0 < 0.02:
            step = min(step, max(0.05 * math.sqrt(z0), 1e-7))
        dq_now = dq_chem_dx_of_x(x, phi, geo, L_mix, x_ign)
        if dq_now > 0.0:                       # 한 스텝의 가열이 cp·T의 2 %를 넘지 않게
            step = min(step, max(0.02 * cp_of_T(T) * T / dq_now, 1e-5))
        if abs(M2 - 1.0) < 1e-7:
            record(x, T, p, 1.0, Q_w, Q_chem)
            return out, 'choke', x, Q_w, Q_chem
        record(x, T, p, math.sqrt(M2), Q_w, Q_chem)

        # 벽면 열·화학 열(한 스텝 평균)
        ws0 = wall_state(x, T, p, math.sqrt(M2), geo, Tw)
        dq_w_step = (ws0['qw'] * ws0['P'] / mdot) if wall_heat else 0.0
        dq_c_step = dq_chem_dx_of_x(x, phi, geo, L_mix, x_ign)

        try:
            k1 = derivs(x, math.log(p), math.log(T), z0)
            if k1 is None:
                record(x, T, p, 1.0, Q_w, Q_chem)
                return out, 'choke', x, Q_w, Q_chem
            k2 = derivs(x + 0.5 * step, math.log(p) + 0.5 * step * k1[0],
                        math.log(T) + 0.5 * step * k1[1], z0 + 0.5 * step * k1[2])
            if k2 is None:
                record(x, T, p, 1.0, Q_w, Q_chem)
                return out, 'choke', x, Q_w, Q_chem
            k3 = derivs(x + 0.5 * step, math.log(p) + 0.5 * step * k2[0],
                        math.log(T) + 0.5 * step * k2[1], z0 + 0.5 * step * k2[2])
            if k3 is None:
                record(x, T, p, 1.0, Q_w, Q_chem)
                return out, 'choke', x, Q_w, Q_chem
            xk4 = x + step * (1.0 - 1e-9)     # 오른쪽 끝은 왼쪽 구간의 값을 쓴다
            k4 = derivs(xk4, math.log(p) + step * k3[0],
                        math.log(T) + step * k3[1], z0 + step * k3[2])
            if k4 is None:
                record(x, T, p, 1.0, Q_w, Q_chem)
                return out, 'choke', x, Q_w, Q_chem
        except (OverflowError, ValueError, ZeroDivisionError):
            record(x, T, p, 1.0, Q_w, Q_chem)
            return out, 'choke', x, Q_w, Q_chem

        lnp = math.log(p) + step * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.0
        lnT = math.log(T) + step * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.0
        znew = z0 + step * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]) / 6.0
        if znew <= 1e-6:
            frac = min(max(z0 / (z0 - znew), 0.0), 1.0) if znew != z0 else 0.5
            xe = x + step * frac
            Te = math.exp(math.log(T) + frac * step * k1[1])
            pe = math.exp(math.log(p) + frac * step * k1[0])
            Q_w += mdot * dq_w_step * (xe - x)
            Q_chem += mdot * dq_c_step * (xe - x)
            record(xe, Te, pe, 1.0, Q_w, Q_chem)
            return out, 'choke', xe, Q_w, Q_chem
        try:
            p = math.exp(lnp)
            T = math.exp(lnT)
        except OverflowError:
            return out, 'choke', x, Q_w, Q_chem
        if not (1e-3 < T < 1e6) or not (1e-3 < p < 1e10):
            return out, 'choke', x, Q_w, Q_chem
        M2n = 1.0 - sgn * math.sqrt(max(znew, 0.0))
        if M2n <= 0 or M2n > 1e4 or math.isnan(M2n):
            return out, 'choke', x, Q_w, Q_chem
        g = gamma_of_T(T)
        u = math.sqrt(M2n * g * R * T)
        rho = p / (R * T)
        add_heat(x, step, dq_w_step, dq_c_step)
        x += step

    g = gamma_of_T(T)
    M_end = u / math.sqrt(g * R * T)
    record(xend, T, p, M_end, Q_w, Q_chem)
    return out, 'end', xend, Q_w, Q_chem


# ============================================================================
# 6. 한 운용점 해석 (스윕용)
# ============================================================================
def analyze_point(M_inf, phi, wall_heat=True, L_mix=L_MIX_BASE, x_ign=X_IGN_BASE,
                  alt=ALT_M, geo=GEO, Tw=TW_K):
    """한 운용점 (M∞, φ) → 결과 dict."""
    inl = inlet_state(M_inf, alt)
    # 격리부 입구 정체 상태 (p01, T0) 로 적분 시작
    st, status, xev, Q_w, Q_chem = march(inl['M1'], inl['T0'], inl['p01'], inl['mdot'],
                                         phi, wall_heat, L_mix, x_ign, geo, Tw)
    res = dict(flight_mach=M_inf, altitude_km=alt / 1000.0,
               p_inf_kPa=inl['p_inf'] / 1000.0, T_inf_K=inl['T_inf'],
               u_inf_m_s=inl['u_inf'], q_inf_kPa=inl['q_inf'] / 1000.0,
               T0_inflow_K=inl['T0'], inlet_recovery=inl['pi_d'],
               p_isolator_in_kPa=inl['p1'] / 1000.0, T_isolator_in_K=inl['T1'],
               M_isolator_in=inl['M1'], phi=phi,
               mdot_air_kg_s=inl['mdot'],
               mdot_fuel_kg_s=phi * F_ST * inl['mdot'],
               fuel_cooling_kW=phi * F_ST * inl['mdot'] * H_SINK / 1000.0,
               H_sink_MJ_kg=H_SINK / 1e6,
               Q_w_kW=Q_w / 1000.0,
               cooling_ratio=Q_w / (phi * F_ST * inl['mdot'] * H_SINK) if phi > 0 else float('inf'),
               eta_m_exit=eta_m_of_x(geo.x_c1, geo, L_mix, x_ign),
               phi_eff_exit=phi * eta_m_of_x(geo.x_c1, geo, L_mix, x_ign))

    # 노즐 출구(끝 스테이션) 상태와 최대 정압
    if status == 'end':
        last = st[-1]
        # 최대 정압과 위치(연소기 구간)
        pk = max(st, key=lambda d: d['p_kPa'])
        g_e = gamma_of_T(last['T_K'])
        cp_e = g_e * R / (g_e - 1.0)
        T0_e = last['T_K'] * (1.0 + 0.5 * (g_e - 1.0) * last['M'] ** 2)
        p0_e = last['p_kPa'] * 1000.0 * (1.0 + 0.5 * (g_e - 1.0) * last['M'] ** 2) ** (g_e / (g_e - 1.0))
        pr = inl['p_inf'] / p0_e
        if pr < 1.0:
            u_e_ideal = math.sqrt(2.0 * cp_e * T0_e * (1.0 - pr ** ((g_e - 1.0) / g_e)))
        else:
            u_e_ideal = 0.0
        f = phi * F_ST
        F = inl['mdot'] * ((1.0 + f) * u_e_ideal - inl['u_inf'])
        res.update(regime='scram', thermal_choke='no', choke_x_m='',
                   M_nozzle_exit=last['M'], p_nozzle_exit_kPa=last['p_kPa'],
                   T0_exit_K=T0_e,
                   p_peak_kPa=pk['p_kPa'], x_peak_m=pk['x'],
                   q_w_peak_kW_m2=max(s['qw_kW_m2'] for s in st),
                   u_exit_ideal_m_s=u_e_ideal, thrust_N=F,
                   Isp_s=F / (f * inl['mdot'] * G0) if f > 0 else 0.0,
                   specific_thrust_N_s_kg=F / inl['mdot'])
    else:
        res.update(regime='thermal_choke', thermal_choke='yes', choke_x_m=xev,
                   M_nozzle_exit='', p_nozzle_exit_kPa='', T0_exit_K='',
                   p_peak_kPa=max(s['p_kPa'] for s in st), x_peak_m=xev,
                   q_w_peak_kW_m2=max(s['qw_kW_m2'] for s in st),
                   u_exit_ideal_m_s='', thrust_N='', Isp_s='', specific_thrust_N_s_kg='')
    # 격리부 충격파열 여유 — 연소기 최대 정압을 배압으로 본 압력비
    Re_theta = inl['rho1'] * inl['u1'] * THETA_BL / sutherland(inl['T1'])
    r_st = res['p_peak_kPa'] / (inl['p1'] / 1000.0)
    L_st = shock_train_length(r_st, inl['M1'], Re_theta)
    res.update(Re_theta=Re_theta, shock_train_ratio=r_st,
               shock_train_length_m=L_st,
               shock_train_length_over_H=L_st / H0,
               shock_train_fits='yes' if L_st <= L_ISO else 'no')
    res['_stations'] = st
    return res


def phi_choke_max(M_inf, wall_heat=True, L_mix=L_MIX_BASE, x_ign=X_IGN_BASE,
                  alt=ALT_M, lo=0.0, hi=2.0):
    """열적 폐색(연소기·노즐에서 M=1)을 일으키지 않는 최대 당량비 φ_choke,max (이분법)."""
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        _, status, _, _, _ = march_from_inlet(M_inf, mid, wall_heat, L_mix, x_ign, alt)
        if status == 'end':
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def march_from_inlet(M_inf, phi, wall_heat, L_mix, x_ign, alt=ALT_M, geo=GEO, Tw=TW_K):
    inl = inlet_state(M_inf, alt)
    return march(inl['M1'], inl['T0'], inl['p01'], inl['mdot'], phi, wall_heat, L_mix, x_ign, geo, Tw)


# ============================================================================
# 7. CSV 출력
# ============================================================================
PROFILE_COLS = ['case', 'zone', 'x_m', 'A_over_A0', 'A_m2', 'M', 'p_kPa', 'T_K', 'T0_K',
                'Taw_K', 'qw_kW_m2', 'qw_wall_kW_per_m', 'eta_m', 'phi_eff', 'u_m_s',
                'rho_kg_m3', 'gamma', 'Cf', 'St']

SWEEP_COLS = ['flight_mach', 'altitude_km', 'p_inf_kPa', 'T_inf_K', 'u_inf_m_s', 'q_inf_kPa',
              'T0_inflow_K', 'inlet_recovery', 'M_isolator_in', 'p_isolator_in_kPa',
              'T_isolator_in_K', 'phi', 'mdot_air_kg_s', 'mdot_fuel_kg_s',
              'fuel_cooling_kW', 'H_sink_MJ_kg', 'eta_m_exit', 'phi_eff_exit',
              'regime', 'thermal_choke', 'choke_x_m', 'p_peak_kPa', 'x_peak_m',
              'q_w_peak_kW_m2', 'Q_w_kW', 'cooling_ratio', 'Re_theta',
              'shock_train_ratio', 'shock_train_length_m', 'shock_train_length_over_H',
              'shock_train_fits', 'M_nozzle_exit',
              'T0_exit_K', 'u_exit_ideal_m_s', 'thrust_N', 'Isp_s', 'specific_thrust_N_s_kg']


def write_profiles(path, geo=GEO):
    n = 0
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=PROFILE_COLS)
        w.writeheader()
        for label, wall_heat, L_mix, x_ign in REP_CASES:
            res = analyze_point(M_REP, PHI_REP, wall_heat, L_mix, x_ign, ALT_M, geo)
            for s in res['_stations']:
                w.writerow(dict(
                    case=label, zone=s['zone'], x_m=round(s['x'], 5),
                    A_over_A0=round(s['A_over_A0'], 4), A_m2=round(s['A_m2'], 6),
                    M=round(s['M'], 5), p_kPa=round(s['p_kPa'], 4),
                    T_K=round(s['T_K'], 2), T0_K=round(s['T0_K'], 2),
                    Taw_K=round(s['Taw_K'], 2), qw_kW_m2=round(s['qw_kW_m2'], 2),
                    qw_wall_kW_per_m=round(s['qw_wall_kW_per_m'], 2),
                    eta_m=round(s['eta_m'], 5), phi_eff=round(s['phi_eff'], 5),
                    u_m_s=round(s['u_m_s'], 2), rho_kg_m3=round(s['rho_kg_m3'], 5),
                    gamma=round(s['gamma'], 4), Cf=round(s['Cf'], 6), St=round(s['St'], 6)))
                n += 1
    return n


def write_sweep(path, geo=GEO):
    rows = []
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=SWEEP_COLS)
        w.writeheader()
        for M in MACH_GRID:
            for phi in PHI_GRID:
                r = analyze_point(M, phi, True, L_MIX_BASE, X_IGN_BASE, ALT_M, geo)
                rows.append(r)
                out = {}
                for k in SWEEP_COLS:
                    v = r.get(k, '')
                    if isinstance(v, float):
                        out[k] = round(v, 5)
                    else:
                        out[k] = v
                w.writerow(out)
    return rows


def main():
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    prof_path = os.path.join(here, 'x51a_1d_axial_profile.csv')
    sweep_path = os.path.join(here, 'x51a_1d_mach_sweep.csv')
    n_prof = write_profiles(prof_path)
    rows = write_sweep(sweep_path)

    fs = fuel_heat_sink()
    print("== x51a_jp7_1d_model: X-51A(SJX61-2) 추정 1D, JP-7, M 4.5~6.0, h 18.288 km ==")
    print("JP-7 열침전: H_LIQ %.3f + H_VAP %.3f + H_VSENS %.3f + H_ENDOTH %.3f = H_SINK %.3f MJ/kg (Q_EFF %.2f MJ/kg)" % (
        fs['H_LIQ'] / 1e6, fs['H_VAP'] / 1e6, fs['H_VSENS'] / 1e6,
        fs['H_ENDOTH'] / 1e6, fs['H_SINK'] / 1e6, fs['Q_EFF'] / 1e6))
    print()
    print("열적 폐색 한계 φ_choke,max (벽면 열전달 + 기준 혼합 L_mix 0.25 m):")
    print("%-6s %-12s %-12s %-12s %-12s" % ("M∞", "φ_choke", "φ_choke(단열·즉각)", "φ_choke(벽·즉각)", "φ_choke(느린혼합)"))
    for M in MACH_GRID:
        c1 = phi_choke_max(M, True, L_MIX_BASE, X_IGN_BASE)
        c2 = phi_choke_max(M, False, L_MIX_INSTANT, X_IGN_INSTANT)
        c3 = phi_choke_max(M, True, L_MIX_INSTANT, X_IGN_INSTANT)
        c4 = phi_choke_max(M, True, L_MIX_SLOW, X_IGN_SLOW)
        print("%-6.2f %-12.3f %-12.3f %-12.3f %-12.3f" % (M, c1, c2, c3, c4))
    print()
    print("대표점 M %.1f, φ %.2f, h %.3f km, T_w %.0f K:" % (M_REP, PHI_REP, ALT_M / 1000, TW_K))
    for label, wall_heat, L_mix, x_ign in REP_CASES:
        r = analyze_point(M_REP, PHI_REP, wall_heat, L_mix, x_ign)
        print("  %-22s %-6s M_noz=%s T0_exit=%s K Q_w=%.1f kW (냉각비 %.2f), F=%s N, Isp=%s s, x_peak=%s m, L_ST=%.2f m (%.1f H, 여유 %s)" % (
            label, r['regime'],
            ("%.3f" % r['M_nozzle_exit']) if r['M_nozzle_exit'] != '' else '-',
            ("%.0f" % r['T0_exit_K']) if r['T0_exit_K'] != '' else '-',
            r['Q_w_kW'], r['cooling_ratio'],
            ("%.0f" % r['thrust_N']) if r['thrust_N'] != '' else '-',
            ("%.0f" % r['Isp_s']) if r['Isp_s'] != '' else '-',
            ("%.3f" % r['x_peak_m']) if r['x_peak_m'] != '' else '-',
            r['shock_train_length_m'], r['shock_train_length_over_H'], r['shock_train_fits']))
    print()
    print("저장: %s (%d행)" % (prof_path, n_prof))
    print("      %s (%d행)" % (sweep_path, len(rows)))
    return rows


if __name__ == '__main__':
    main()
