#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
dmrj_1d_model.py — 이중모드 램제트(DMRJ) 연소기 준1차원(quasi-1D) 해석 실전 예제
===============================================================================

4편 · 10장 「이중모드 램제트(DMRJ) 연소기 1D 해석 실전 예제」의 계산 스크립트.
표준 라이브러리(math, csv)만으로 동작한다 (NumPy·SciPy 불필요).

무엇을 푸나
-----------
  비행 마하수 M∞ = 4.0 ~ 7.5, 일정 동압 q = 50 kPa (표준대기 ISA)에서
    (1) 흡입구: 전온도 보존 + 전압력 회복률 π_d 로 격리부 입구 상태를 정하고
    (2) 격리부(constant area): 월트럽–빌리그(Waltrup–Billig) 충격파열 상관식으로
        충격파열의 정압상승비와 길이를 구하고
    (3) 연소기(면적 발산, H2 연소): 준1차원 지배방정식(면적·마찰·열추가)을
        RK4 로 전진 적분해 열적 폐색(thermal choking, M→1) 여부와
        램 모드 ↔ 스크램 모드 ↔ 언스타트를 판정한다.

지배방정식 (정상 준1차원, 이상기체, γ = 1.4 일정)
-------------------------------------------------
  연속:  dρ/ρ + du/u + dA/A = 0
  운동량: dp + ρu du = -(2 Cf / Dh) ρu² dx        (Cf: Fanning 마찰계수, Dh: 수력직경)
  에너지: cp dT + u du = dq                        (단위 질량당 열추가)
  상태:   p = ρ R T,   M² = u²/(γRT),   T0 = T(1 + (γ-1)/2 M²)

  로그 미분을 a = dp/p, b = dT/T, c = du/u 라 두면
     (1) a - b + c            = -dA/A
     (2) a + γM² c            = -γM² (2Cf/Dh) dx
     (3) b + (γ-1)M² c        = dq/(cp T)
  이를 풀면
     N  = dA/A - γM²(2Cf/Dh)dx - dq/(cpT)
     c  = N / (M² - 1)                  ← M→1 에서 특이점(열적 폐색)
     b  = dq/(cpT) - (γ-1)M² c
     a  = -dA/A + b - c
  수치 적분은 y = 1 - M², z = y² 를 변수로 쓰면 (dz/dx = -2 y M² (2c - b))
  M=1 특이점이 사라져 열적 폐색을 부드럽게 감지할 수 있다.

열추가
------
  수소 연소:  q = φ · f_st · η_c · LHV
    f_st = 0.0293 (H2 완전연소 당량비), LHV = 120 MJ/kg, η_c = 0.90
  연소기 길이 Lc = 0.60 m (앞 0.10 m 등단면 + 뒤 0.50 m 발산, 면적비 AR = 1.8)에
  균일 분포로 더한다.

충격파열 (격리부)
-----------------
  · 정압상승비 r = p2/p1 은 질량·전온도 보존으로 M3(충격파열 출구 마하)에 연결):
        r = (M1/M3) · sqrt((1+0.2 M1²)/(1+0.2 M3²))
    (M3 = 0.513 이면 정상충격파 r = 7.12, M3 → 1 이면 r → 3.42)
  · 길이는 월트럽–빌리그(Waltrup & Billig, 1973) 상관식 (직사각형 덕트,
    Billig 1993 형태; H = 덕트 높이, θ = 입구 운동량 두께):
        L_ST = [50(r-1) + 170(r-1)²] · sqrt(θ H) / [ (M1² - 1) Re_θ^(1/4) ]
        Re_θ = ρ1 u1 θ / μ(T1),  μ(T) 는 서덜랜드 식
  · 램 모드 작동점은 "열적 목이 연소기 출구(=노즐 입구)에 놓이는" 조건으로
    M3 를 이분법으로 푼다. 연료를 늘리면 M3 가 내려가고(충격파열 강해짐)
    L_ST 가 길어지며, L_ST > L_iso(격리부 길이 0.85 m)가 되면 언스타트로 본다.
  · 스크램 모드는 초음속 유동이 연소기를 통과하는 해이며, 이 해가 연소기
    출구 이전에 M=1 에 닿으면(열적 폐색) 스크램이 불가능해진다.
    φ_scram,max 는 그 경계(초음속 연소의 열적 폐색 한계)다.

추력·비추력
-----------
  연소기 출구(램 모드는 열적 목)의 정체 상태에서 주위 압력 p∞ 까지 등엔트로피
  완전팽창시킨 이상 추력으로 경향을 본다(고정 면적비 노즐·외부 항력·첨가질량 제외).
      u_e = M_e sqrt(γ R T_e),  F = ṁ (u_e - u∞),  Isp = F / (ṁ_f g0)
      ṁ = ρ1 u1 A0,  ṁ_f = φ f_st ṁ

가정과 한계 (본문 2절·6절 참고)
-------------------------------
  1. 완전기체 γ = 1.4 일정, 비열 일정 — 해리·고온 실제기체 효과 무시.
  2. 1차원 단면 평균 — 경계층 박리, 3차원 SBLI, 연소 불안정, 연료 분사·혼합은 모형화하지 않음.
  3. 충격파열은 상관식(정압상승비 + 길이)으로만 다룸, 내부 구조는 벽면 압력 분포 근사.
  4. 흡입구 전압력 회복률은 경험 상관식 π_d = 1 − 0.075 (M∞−1)^1.35.
  5. 마찰계수 Cf = 0.0025 일정, 운동량 두께 θ = 1 mm 가정 (Re_θ 는 비행조건마다 계산).
  6. 연료 질량 추가·혼합 손실·벽면 열손실은 무시(η_c 에 일부 반영).

실행
----
    python3 dmrj_1d_model.py
  → dmrj_1d_results_mach_sweep.csv   (M∞ 4.0~7.5 × φ 0.1~1.0 스윕)
    dmrj_1d_axial_profile.csv        (대표 3조건 축방향 분포)
  를 현재 폴더에 쓰고 요약을 표준출력으로 보여 준다.
  수정할 값은 아래 "1. 상수와 형상" 절에 모아 두었다.
"""
import csv
import math

# ============================================================================
# 1. 상수와 형상 (여기 값만 바꾸면 다른 엔진도 계산할 수 있다)
# ============================================================================
G0 = 9.80665            # 중력가속도 [m/s²]
R = 287.05287           # 공기 기체상수 [J/(kg·K)]
GAM = 1.4               # 비열비
CP = GAM * R / (GAM - 1.0)   # 정압비열 [J/(kg·K)] ≈ 1004.5

# 대표 수소 연료
H2_FST = 0.0293         # 화학양론 연료-공기비 (H2 + 0.5 O2 → H2O, 공기 기준)
H2_LHV = 120.0e6        # 수소 저위발열량 [J/kg]
ETA_C = 0.90            # 연소효율
Q_PER_PHI = H2_FST * H2_LHV * ETA_C     # φ=1 일 때 공기 1 kg당 열 [J/kg_air]

# 엔진 유로 형상 (직사각형 덕트)
A0 = 0.0024             # 격리부·연소기 입구 단면적 [m²] (높이 0.04 m × 폭 0.06 m)
H_DUCT = 0.04           # 덕트 높이 [m]
W_DUCT = 0.06           # 덕트 폭 [m]
DH = 2.0 * H_DUCT * W_DUCT / (H_DUCT + W_DUCT)   # 수력직경 [m] = 0.048
CF = 0.0025             # Fanning 마찰계수
THETA_BL = 0.001        # 격리부 입구 경계층 운동량 두께 [m] (1 mm 가정)

L_ISO = 0.85            # 격리부 길이 [m] (≈ 21 H)
L_C1 = 0.10             # 연소기 등단면 구간 [m]
L_C2 = 0.50             # 연소기 발산 구간 [m]
AR = 1.8                # 연소기 출구 면적비 A/A0
L_NOZ = 0.50            # 노즐(발산) 길이 [m]
ARN = 3.6               # 노즐 출구 면적비 A/A0 (1차원 적분용; 추력은 완전팽창 이상값)

M_INLET_EXIT = 2.5      # 흡입구 출구(격리부 입구) 설계 마하수
Q_FLIGHT = 50.0e3       # 일정 동압 궤적 [Pa] = 50 kPa

# 스윕 격자
MACH_GRID = [4.0 + 0.25 * i for i in range(15)]      # 4.0, 4.25, ..., 7.5
PHI_GRID = [0.1 * i for i in range(1, 11)]           # 0.1 ~ 1.0

# 대표 3조건 (축방향 분포) — (라벨, M∞, φ)
REP_CASES = [
    ("ram_M4.5_phi0.50", 4.5, 0.50),
    ("transition_M5.5_phi_scram_max", 5.5, None),
    ("scram_M6.5_phi0.25", 6.5, 0.25),
]


# ============================================================================
# 2. 표준대기 ISA (0~47 km) 과 비행 조건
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


def isa_altitude(p_target):
    """압력 [Pa] → 고도 [m] (이분법)."""
    lo, hi = 0.0, 47000.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if isa(mid)[0] > p_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def flight_condition(M_inf, q=Q_FLIGHT):
    """일정 동압 q 에서 비행 마하 M∞ → 고도·자유류 상태."""
    p_inf = 2.0 * q / (GAM * M_inf * M_inf)       # q = ½ γ p M²
    h = isa_altitude(p_inf)
    _, T_inf = isa(h)
    a_inf = math.sqrt(GAM * R * T_inf)
    return dict(M=M_inf, h=h, p=p_inf, T=T_inf, a=a_inf, u=M_inf * a_inf, q=q)


def inlet_state(M_inf):
    """흡입구 출구(격리부 입구) 상태.
    전압력 회복률 경험식 π_d = 1 - 0.075 (M∞ - 1)^1.35 (비행 1<M<7.5 근사).
    등엔트로피 압축을 가정해 전압력 p01 = π_d p0∞ 에서 M1 = 2.5 정압·정온도를 구한다."""
    fl = flight_condition(M_inf)
    pi_d = max(1.0 - 0.075 * (M_inf - 1.0) ** 1.35, 0.05)
    T0 = fl['T'] * (1.0 + 0.2 * M_inf ** 2)
    p0 = fl['p'] * (1.0 + 0.2 * M_inf ** 2) ** 3.5
    p01 = p0 * pi_d
    M1 = M_INLET_EXIT
    p1 = p01 / (1.0 + 0.2 * M1 * M1) ** 3.5
    T1 = T0 / (1.0 + 0.2 * M1 * M1)
    return dict(flight=fl, pi_d=pi_d, T0=T0, p0=p0, p01=p01, M1=M1, p1=p1, T1=T1)


def sutherland(T):
    """공기 점성계수 [Pa·s] 서덜랜드 식."""
    return 1.458e-6 * T ** 1.5 / (T + 110.4)


# ============================================================================
# 3. 유로 형상
# ============================================================================
class Duct:
    """축방향 형상 (면적비 A/A0 를 선형 구간들로 정의)."""

    def __init__(self, L_iso=L_ISO, L_c1=L_C1, L_c2=L_C2, ar=AR, L_noz=L_NOZ,
                 arn=ARN, cf=CF, dh=DH, a0=A0):
        self.segs = [
            (0.0, L_iso, 1.0, 1.0),                       # 격리부 (등단면)
            (L_iso, L_c1, 1.0, 1.0),                      # 연소기 등단면
            (L_iso + L_c1, L_c2, 1.0, ar),                # 연소기 발산
            (L_iso + L_c1 + L_c2, L_noz, ar, arn),        # 노즐 발산
        ]
        self.cf = cf
        self.dh = dh
        self.a0 = a0
        self.x_c0 = L_iso                    # 연소기 입구
        self.x_c1 = L_iso + L_c1 + L_c2      # 연소기 출구 (= 노즐 입구)
        self.x_div = L_iso + L_c1            # 발산 시작
        self.x_iso = L_iso                   # 격리부 출구
        self.total = self.segs[-1][0] + self.segs[-1][1]

    def dAdx_over_A(self, x):
        for (x0, L, a0, a1) in self.segs:
            if x0 <= x < x0 + L:
                A = a0 + (a1 - a0) * (x - x0) / L
                return (a1 - a0) / L / A
        return 0.0

    def area_ratio(self, x):
        for (x0, L, a0, a1) in self.segs:
            if x <= x0 + L:
                return a0 + (a1 - a0) * (x - x0) / L
        return self.segs[-1][3]


GEO = Duct()


def heat_profile(phi, geo=GEO):
    """연소기(x_c0 ~ x_c1)에 균일 분포로 φ 에 비례하는 열을 더한다."""
    q_tot = phi * Q_PER_PHI
    L = geo.x_c1 - geo.x_c0
    return (lambda x: q_tot / L if geo.x_c0 <= x < geo.x_c1 else 0.0), q_tot


# ============================================================================
# 4. 준1차원 전진 적분 (Shapiro influence coefficients)
# ============================================================================
def march(M0, T0, p0, duct, dqdx_fun, dx=0.002, x_start=0.0):
    """격리부 입구에서 출구까지 준1차원 적분.

    입력: M0 (초기 마하), T0 (정체온도 [K]), p0 (정체압 [Pa]), duct, dqdx_fun(x) [J/(kg·m)]
    반환: (stations, status, x_event)
      stations: dict(x, M, p, T, u, rho) 리스트
      status:  'end' (출구까지 도달) 또는 'choke' (M = 1 도달, x_event 위치)
    """
    p = p0 / (1.0 + 0.2 * M0 * M0) ** 3.5
    T = T0 / (1.0 + 0.2 * M0 * M0)
    u = M0 * math.sqrt(GAM * R * T)
    rho = p / (R * T)
    sgn = 1.0 if M0 < 1.0 else -1.0      # y = 1 - M² 의 부호 (아음속 +, 초음속 -)
    out = []
    x = x_start
    xend = duct.total

    def derivs(x, lnT, z):
        sq = math.sqrt(max(z, 0.0))
        y = sgn * sq                        # 1 - M²
        M2 = 1.0 - y
        dq = dqdx_fun(x)
        Tloc = math.exp(lnT)
        N = duct.dAdx_over_A(x) - GAM * M2 * (2.0 * duct.cf / duct.dh) - dq / (CP * Tloc)
        if abs(y) < 1e-14:
            return None
        c = -N / y                          # d ln u / dx
        b = dq / (CP * Tloc) - (GAM - 1.0) * M2 * c   # d ln T / dx
        a = -duct.dAdx_over_A(x) + b - c    # d ln p / dx
        dz = -2.0 * y * M2 * (2.0 * c - b)  # d(1-M²)² / dx
        return a, b, dz

    while x < xend - 1e-12:
        M2 = u * u / (GAM * R * T)
        y0 = 1.0 - M2
        z0 = y0 * y0
        step = min(dx, xend - x)
        if z0 < 0.02:                       # 음속점에 가까워지면 걸음을 줄인다
            step = min(step, max(0.05 * math.sqrt(z0), 1e-7))
        if abs(M2 - 1.0) < 1e-7:
            return out, 'choke', x
        out.append(dict(x=x, M=math.sqrt(M2), p=p, T=T, u=u, rho=rho))

        try:
            k1 = derivs(x, math.log(T), z0)
            if k1 is None:
                return out, 'choke', x
            k2 = derivs(x + 0.5 * step, math.log(T) + 0.5 * step * k1[1], z0 + 0.5 * step * k1[2])
            if k2 is None:
                return out, 'choke', x
            k3 = derivs(x + 0.5 * step, math.log(T) + 0.5 * step * k2[1], z0 + 0.5 * step * k2[2])
            if k3 is None:
                return out, 'choke', x
            k4 = derivs(x + step, math.log(T) + step * k3[1], z0 + step * k3[2])
            if k4 is None:
                return out, 'choke', x
        except (OverflowError, ValueError, ZeroDivisionError):
            return out, 'choke', x

        lnp = math.log(p) + step * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.0
        lnT = math.log(T) + step * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.0
        znew = z0 + step * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]) / 6.0
        if znew <= 1e-6:
            frac = z0 / (z0 - znew) if znew != z0 else 0.5
            return out, 'choke', x + step * min(max(frac, 0.0), 1.0)
        try:
            p = math.exp(lnp)
            T = math.exp(lnT)
        except OverflowError:
            return out, 'choke', x
        if not (1e-3 < T < 1e6) or not (1e-3 < p < 1e10):
            return out, 'choke', x
        M2n = 1.0 - sgn * math.sqrt(max(znew, 0.0))
        if M2n <= 0 or M2n > 1e4 or math.isnan(M2n):
            return out, 'choke', x
        u = math.sqrt(M2n * GAM * R * T)
        rho = p / (R * T)
        x += step

    out.append(dict(x=xend, M=math.sqrt(u * u / (GAM * R * T)), p=p, T=T, u=u, rho=rho))
    return out, 'end', xend


# ============================================================================
# 5. 충격파열 (격리부) 상관식
# ============================================================================
def shock_train_ratio(M1, M3):
    """충격파열 정압상승비 r = p2/p1 (질량·전온도 보존, M3 = 충격파열 출구 마하)."""
    return (M1 / M3) * math.sqrt((1.0 + 0.2 * M1 * M1) / (1.0 + 0.2 * M3 * M3))


def waltrup_billig(r, M1, Re_theta, theta=THETA_BL, H=H_DUCT):
    """월트럽–빌리그(1973) 충격파열 길이 상관식 (직사각형 덕트, Billig 1993 형태).
    L_ST = [50(r-1) + 170(r-1)²] · sqrt(θH) / [(M1²-1) Re_θ^(1/4)]"""
    return (50.0 * (r - 1.0) + 170.0 * (r - 1.0) ** 2) * math.sqrt(theta * H) / \
        ((M1 * M1 - 1.0) * Re_theta ** 0.25)


# ============================================================================
# 6. 두 유동 해 (초음속 스크램 가지 / 아음속 램 가지)
# ============================================================================
def run_supersonic(M_inf, phi, geo=GEO):
    """초음속 가지: 격리부 입구 M1=2.5 에서 출구까지 전진 적분."""
    inlet = inlet_state(M_inf)
    dq, _ = heat_profile(phi, geo)
    st, status, xev = march(M_INLET_EXIT, inlet['T0'], inlet['p01'], geo, dq)
    return st, status, xev, inlet


def run_subsonic(M_inf, phi, M3, geo=GEO):
    """아음속 가지: 충격파열 출구 마하 M3 에서 출구까지 전진 적분.
    p2 = r p1 (r 은 shock_train_ratio), 정체온도 T0 보존."""
    inlet = inlet_state(M_inf)
    r = shock_train_ratio(M_INLET_EXIT, M3)
    p2 = inlet['p1'] * r
    dq, _ = heat_profile(phi, geo)
    st, status, xev = march(M3, inlet['T0'], p2 * (1.0 + 0.2 * M3 * M3) ** 3.5, geo, dq,
                            x_start=geo.x_iso)
    return st, status, xev, inlet, r


def solve_ram_M3(M_inf, phi, geo=GEO, lo=0.25, hi=0.80):
    """램 모드 폐합: 열적 목이 연소기 출구(x_c1)에 놓이도록 M3 를 이분법으로 푼다.
    M3 가 낮을수록(충격파열이 강할수록) 아음속 연소기가 흡수할 수 있는 열이 크다."""
    best = None
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        st, status, xev, inlet, r = run_subsonic(M_inf, phi, mid, geo)
        if status == 'choke' and xev <= geo.x_c1 + 1e-6:
            best = (mid, st, xev, inlet, r)
            hi = mid          # 너무 일찍 폐색 → M3 를 낮춰 열수용력을 키운다
        else:
            lo = mid          # 폐색 못 함 → M3 를 높인다
    if best is None:
        st, status, xev, inlet, r = run_subsonic(M_inf, phi, hi, geo)
        best = (hi, st, xev, inlet, r)
    return best


def phi_scram_max(M_inf, geo=GEO):
    """초음속 연소의 열적 폐색 한계 φ_scram,max (연소기 출구에서 M=1 에 닿는 값)."""
    def ok(phi):
        _, status, xev, _ = run_supersonic(M_inf, phi, geo)
        return not (status == 'choke' and xev <= geo.x_c1 + 1e-6)
    lo, hi = 0.0, 2.0
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        if ok(mid):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def full_expansion(p0, T0, p_inf):
    """정체 상태 (p0, T0) 에서 주위 압력 p_inf 까지 등엔트로피 완전팽창.
    반환: (M_e, T_e, u_e)"""
    ratio = p0 / p_inf
    M = math.sqrt(max((ratio ** (1.0 / 3.5) - 1.0) / 0.2, 0.0))
    T = T0 / (1.0 + 0.2 * M * M)
    u = M * math.sqrt(GAM * R * T)
    return M, T, u


def analyze_point(M_inf, phi, geo=GEO):
    """한 운용점 (M∞, φ) 해석 → 결과 dict."""
    inlet = inlet_state(M_inf)
    fl = inlet['flight']
    T0 = inlet['T0']
    p1, T1 = inlet['p1'], inlet['T1']
    u1 = M_INLET_EXIT * math.sqrt(GAM * R * T1)
    rho1 = p1 / (R * T1)
    mdot = rho1 * u1 * geo.a0
    Re_theta = rho1 * u1 * THETA_BL / sutherland(T1)

    res = dict(flight_mach=M_inf, altitude_km=fl['h'] / 1000.0,
               p_inf_Pa=fl['p'], T_inf_K=fl['T'], q_inf_kPa=fl['q'] / 1000.0,
               T0_inflow_K=T0, p0_inflow_kPa=inlet['p0'] / 1000.0,
               inlet_recovery=inlet['pi_d'], M_isolator_in=M_INLET_EXIT,
               p_isolator_in_kPa=p1 / 1000.0, T_isolator_in_K=T1,
               phi=phi, Re_theta=Re_theta, mdot_air_kg_s=mdot)

    # --- 초음속(스크램) 가지 ---
    st_sup, status_sup, xev_sup, _ = run_supersonic(M_inf, phi, geo)
    sup_choked = (status_sup == 'choke' and xev_sup <= geo.x_c1 + 1e-6)

    if sup_choked and xev_sup >= geo.x_c1 - 0.01:
        # 천이 경계: 초음속 가지가 연소기 출구에서 정확히 열적 폐색(M=1)에 닿는 조건
        c_in = min(st_sup, key=lambda d: abs(d['x'] - geo.x_c0))
        last = st_sup[-1]
        T0_out = T0 + phi * Q_PER_PHI / CP
        p0_out = last['p'] * (1.0 + 0.2 * last['M'] ** 2) ** 3.5
        Me, Te, ue = full_expansion(p0_out, T0_out, fl['p'])
        F = mdot * (ue - fl['u'])
        mfuel = phi * H2_FST * mdot
        res.update(regime='transition', shock_train_ratio='', shock_train_M3='',
                   shock_train_length_m=0.0, shock_train_length_over_H=0.0,
                   M_combustor_in=c_in['M'], M_combustor_out=1.0,
                   thermal_choke='boundary (combustor exit)', choke_x_m=xev_sup,
                   margin_to_choke=0.0, M_exit_ideal=Me, u_exit_ideal_m_s=ue,
                   thrust_N=F, Isp_s=F / (mfuel * G0))
        return res

    if not sup_choked:
        # 스크램 모드: 초음속 유지
        last = st_sup[-1]
        # 연소기 입구/출구 상태
        c_in = min(st_sup, key=lambda d: abs(d['x'] - geo.x_c0))
        c_out = min(st_sup, key=lambda d: abs(d['x'] - geo.x_c1))
        T0_out = c_out['T'] * (1.0 + 0.2 * c_out['M'] ** 2)
        p0_out = c_out['p'] * (1.0 + 0.2 * c_out['M'] ** 2) ** 3.5
        Me, Te, ue = full_expansion(p0_out, T0_out, fl['p'])
        F = mdot * (ue - fl['u']) + (last['p'] - fl['p']) * geo.a0 * ARN * 0.0  # 완전팽창: 압력항 0
        mfuel = phi * H2_FST * mdot
        res.update(regime='scram', shock_train_ratio='', shock_train_M3='',
                   shock_train_length_m=0.0, shock_train_length_over_H=0.0,
                   M_combustor_in=c_in['M'], M_combustor_out=c_out['M'],
                   thermal_choke='no', choke_x_m='', margin_to_choke=1.0 - 1.0 / max(c_out['M'], 1e-9),
                   M_exit_ideal=Me, u_exit_ideal_m_s=ue, thrust_N=F,
                   Isp_s=F / (mfuel * G0) if mfuel > 0 else 0.0)
        return res

    # --- 아음속(램) 가지: M3 를 풀어 열적 목을 연소기 출구에 둔다 ---
    M3, st_sub, xev_sub, inlet2, r = solve_ram_M3(M_inf, phi, geo)
    Lst = waltrup_billig(r, M_INLET_EXIT, Re_theta)
    if Lst <= L_ISO:
        # 연소기 출구 = 열적 목. 정체 상태로부터 완전팽창 이상 추력
        # 출구 전 정체 상태: 연소기 출구 열추가 완료 후의 T0, p0 를 마지막 station 에서
        last = st_sub[-1]
        # 연소기 출구(또는 폐색 직전) 상태에서 T0_out, p0_out
        T0_out = T0 + phi * Q_PER_PHI / CP
        # 정압은 폐색 직전 station 의 p 와 M 로부터 p0 = p(1+0.2M²)^3.5
        p0_out = last['p'] * (1.0 + 0.2 * last['M'] ** 2) ** 3.5
        Me, Te, ue = full_expansion(p0_out, T0_out, fl['p'])
        F = mdot * (ue - fl['u'])
        mfuel = phi * H2_FST * mdot
        res.update(regime='ram', shock_train_ratio=r, shock_train_M3=M3,
                   shock_train_length_m=Lst, shock_train_length_over_H=Lst / H_DUCT,
                   M_combustor_in=M3, M_combustor_out=1.0,
                   thermal_choke='yes (combustor exit)', choke_x_m=geo.x_c1,
                   margin_to_choke=0.0,
                   M_exit_ideal=Me, u_exit_ideal_m_s=ue, thrust_N=F,
                   Isp_s=F / (mfuel * G0))
        return res

    # --- 언스타트: 충격파열이 격리부 밖으로 밀려남 ---
    res.update(regime='unstart', shock_train_ratio=r, shock_train_M3=M3,
               shock_train_length_m=Lst, shock_train_length_over_H=Lst / H_DUCT,
               M_combustor_in=M3, M_combustor_out='',
               thermal_choke='unstarted', choke_x_m='', margin_to_choke='',
               M_exit_ideal='', u_exit_ideal_m_s='', thrust_N='', Isp_s='')
    return res


# ============================================================================
# 7. 축방향 분포 (대표 3조건). 램 모드는 충격파열 구간을 상관식으로 펼쳐 담는다
# ============================================================================
def axial_profile(M_inf, phi, geo=GEO):
    """대표 조건의 축방향 분포 리스트.
    반환: list of dict(station, x_m, A_over_A0, M, p_kPa, T_K, T0_K, u_m_s, note)"""
    inlet = inlet_state(M_inf)
    fl = inlet['flight']
    T0, p1, T1 = inlet['T0'], inlet['p1'], inlet['T1']
    rho1 = p1 / (R * T1)
    u1 = M_INLET_EXIT * math.sqrt(GAM * R * T1)
    Re_theta = rho1 * u1 * THETA_BL / sutherland(T1)
    rows = []

    st_sup, status_sup, xev_sup, _ = run_supersonic(M_inf, phi, geo)
    sup_choked = (status_sup == 'choke' and xev_sup <= geo.x_c1 + 1e-6)

    if not sup_choked:
        # 스크램: march 결과 그대로 (격리부 입구부터 출구까지)
        for s in st_sup:
            if s['x'] < geo.x_c0:
                zone = 'isolator'
            elif s['x'] < geo.x_c1:
                zone = 'combustor'
            else:
                zone = 'nozzle'
            rows.append(dict(station=zone, x_m=s['x'], A_over_A0=geo.area_ratio(s['x']),
                             M=s['M'], p_kPa=s['p'] / 1000.0, T_K=s['T'],
                             T0_K=s['T'] * (1.0 + 0.2 * s['M'] ** 2), u_m_s=s['u']))
        return rows, 'scram'

    if status_sup == 'choke' and xev_sup >= geo.x_c1 - 0.01:
        # 천이 경계: 초음속 가지가 연소기 출구에서 정확히 M=1 에 닿는 경우.
        # 연소기 출구 이후는 음속 목에서 등엔트로피 노즐 팽창으로 잇는다.
        for s in st_sup:
            if s['x'] < geo.x_c0:
                zone = 'isolator'
            elif s['x'] < geo.x_c1:
                zone = 'combustor'
            else:
                zone = 'choked-at-exit'
            rows.append(dict(station=zone, x_m=s['x'], A_over_A0=geo.area_ratio(s['x']),
                             M=s['M'], p_kPa=s['p'] / 1000.0, T_K=s['T'],
                             T0_K=s['T'] * (1.0 + 0.2 * s['M'] ** 2), u_m_s=s['u']))
        last = st_sup[-1]
        T0_out = T0 + phi * Q_PER_PHI / CP
        p0_out = last['p'] * (1.0 + 0.2 * last['M'] ** 2) ** 3.5
        A_th = geo.a0 * geo.area_ratio(geo.x_c1)
        for i in range(1, 61):
            x = geo.x_c1 + (geo.total - geo.x_c1) * i / 60.0
            Aratio = (geo.a0 * geo.area_ratio(x)) / A_th
            lo, hi = 1.0, 10.0
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                if (1.0 / mid) * ((2.0 / (GAM + 1.0)) * (1.0 + 0.2 * mid * mid)) ** 3 < Aratio:
                    lo = mid
                else:
                    hi = mid
            Me = 0.5 * (lo + hi)
            Te = T0_out / (1.0 + 0.2 * Me * Me)
            pe = p0_out / (1.0 + 0.2 * Me * Me) ** 3.5
            rows.append(dict(station='nozzle', x_m=x, A_over_A0=geo.area_ratio(x), M=Me,
                             p_kPa=pe / 1000.0, T_K=Te, T0_K=T0_out,
                             u_m_s=Me * math.sqrt(GAM * R * Te)))
        return rows, 'transition'

    # 램 모드: 충격파열 구간(격리부 뒤쪽 L_ST) 을 월트럽–빌리그 분포로 펼친다
    M3, st_sub, xev_sub, _, r = solve_ram_M3(M_inf, phi, geo)
    Lst = waltrup_billig(r, M_INLET_EXIT, Re_theta)
    x_lead = geo.x_iso - Lst
    # 충격파열 안: s = 0..Lst, 압력비는 50u + 170u² = s (M1²-1) Re_θ^(1/4) / sqrt(θH)
    n_sh = 120
    for i in range(n_sh + 1):
        s = Lst * i / n_sh
        A_loc = s * (M_INLET_EXIT ** 2 - 1.0) * Re_theta ** 0.25 / math.sqrt(THETA_BL * H_DUCT)
        u = (-50.0 + math.sqrt(2500.0 + 4.0 * 170.0 * A_loc)) / (2.0 * 170.0)
        pr = 1.0 + u                                   # p/p1
        # 같은 압력비 pr 에서 질량보존(ṁ ~ p M sqrt(1+0.2M²))을 만족하는 아음속 마하
        target = M_INLET_EXIT * math.sqrt(1.0 + 0.2 * M_INLET_EXIT ** 2) / pr
        lo_m, hi_m = 0.01, 3.5
        for _ in range(40):
            mid_m = 0.5 * (lo_m + hi_m)
            if mid_m * math.sqrt(1.0 + 0.2 * mid_m * mid_m) < target:
                lo_m = mid_m
            else:
                hi_m = mid_m
        Mloc = 0.5 * (lo_m + hi_m)
        Tloc = T0 / (1.0 + 0.2 * Mloc * Mloc)
        rows.append(dict(station='shock_train', x_m=x_lead + s, A_over_A0=1.0,
                         M=Mloc, p_kPa=p1 * pr / 1000.0, T_K=Tloc, T0_K=T0,
                         u_m_s=Mloc * math.sqrt(GAM * R * Tloc)))
    # 충격파열 앞: 격리부 앞쪽 등엔트로피 초음속 구간 (x=0 ~ x_lead)
    for i in range(0, 41):
        x = x_lead * i / 40.0
        rows.append(dict(station='isolator', x_m=x, A_over_A0=1.0, M=M_INLET_EXIT,
                         p_kPa=p1 / 1000.0, T_K=T1, T0_K=T0,
                         u_m_s=M_INLET_EXIT * math.sqrt(GAM * R * T1)))
    # 아음속 연소기 (격리부 출구 x_iso 의 M3 에서 연소기 출구 x_c1 까지)
    for s in st_sub:
        if geo.x_iso - 1e-9 <= s['x'] <= geo.x_c1 + 1e-6:
            rows.append(dict(station='combustor', x_m=s['x'], A_over_A0=geo.area_ratio(s['x']),
                             M=s['M'], p_kPa=s['p'] / 1000.0, T_K=s['T'],
                             T0_K=s['T'] * (1.0 + 0.2 * s['M'] ** 2), u_m_s=s['u']))
    # 열적 목 이후 노즐 발산 (등엔트로피)
    last = st_sub[-1]
    T0_out = T0 + phi * Q_PER_PHI / CP
    p0_out = last['p'] * (1.0 + 0.2 * last['M'] ** 2) ** 3.5
    A_th = geo.a0 * geo.area_ratio(geo.x_c1)
    for i in range(1, 61):
        x = geo.x_c1 + (geo.total - geo.x_c1) * i / 60.0
        Aratio = (geo.a0 * geo.area_ratio(x)) / A_th     # A/A*
        # 면적-마하 관계: A/A* = (1/M)[(2/(γ+1))(1+0.2M²)]³
        lo, hi = 1.0, 10.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if (1.0 / mid) * ((2.0 / (GAM + 1.0)) * (1.0 + 0.2 * mid * mid)) ** 3 < Aratio:
                lo = mid
            else:
                hi = mid
        Me = 0.5 * (lo + hi)
        Te = T0_out / (1.0 + 0.2 * Me * Me)
        pe = p0_out / (1.0 + 0.2 * Me * Me) ** 3.5
        rows.append(dict(station='nozzle', x_m=x, A_over_A0=geo.area_ratio(x), M=Me,
                         p_kPa=pe / 1000.0, T_K=Te, T0_K=T0_out,
                         u_m_s=Me * math.sqrt(GAM * R * Te)))
    rows.sort(key=lambda d: (d['x_m'], d['station'] != 'shock_train'))
    return rows, 'ram'


# ============================================================================
# 8. CSV 출력과 실행
# ============================================================================
SWEEP_COLS = ['flight_mach', 'altitude_km', 'p_inf_Pa', 'T_inf_K', 'q_inf_kPa',
              'T0_inflow_K', 'p0_inflow_kPa', 'inlet_recovery', 'M_isolator_in',
              'p_isolator_in_kPa', 'T_isolator_in_K', 'phi', 'regime',
              'shock_train_ratio', 'shock_train_M3', 'shock_train_length_m',
              'shock_train_length_over_H', 'M_combustor_in', 'M_combustor_out',
              'thermal_choke', 'choke_x_m', 'margin_to_choke', 'M_exit_ideal',
              'u_exit_ideal_m_s', 'thrust_N', 'Isp_s', 'Re_theta', 'mdot_air_kg_s']


def write_sweep(path, geo=GEO):
    rows = []
    for M in MACH_GRID:
        for phi in PHI_GRID:
            rows.append(analyze_point(M, phi, geo))
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=SWEEP_COLS)
        w.writeheader()
        for r in rows:
            out = {}
            for k in SWEEP_COLS:
                v = r.get(k, '')
                if isinstance(v, float):
                    out[k] = round(v, 5)
                else:
                    out[k] = v
            w.writerow(out)
    return rows


def write_profiles(path, geo=GEO):
    cols = ['case', 'station', 'x_m', 'A_over_A0', 'M', 'p_kPa', 'T_K', 'T0_K', 'u_m_s']
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for label, M, phi in REP_CASES:
            if phi is None:                    # 천이 경계: 그 마하수의 스크램 열적 폐색 한계
                phi = round(phi_scram_max(M, geo), 3)
            rows, kind = axial_profile(M, phi, geo)
            for r in rows:
                w.writerow(dict(case=label, station=r['station'], x_m=round(r['x_m'], 5),
                                A_over_A0=round(r['A_over_A0'], 4), M=round(r['M'], 5),
                                p_kPa=round(r['p_kPa'], 4), T_K=round(r['T_K'], 2),
                                T0_K=round(r['T0_K'], 2), u_m_s=round(r['u_m_s'], 2)))


def main():
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    sweep_path = os.path.join(here, 'dmrj_1d_results_mach_sweep.csv')
    prof_path = os.path.join(here, 'dmrj_1d_axial_profile.csv')
    rows = write_sweep(sweep_path)
    write_profiles(prof_path)

    print("== dmrj_1d_model: M∞ 4.0~7.5, q=50 kPa, H2 ==")
    print("%-6s %-12s %-12s %-8s %-10s" % ("M∞", "phi_scram", "phi_unstart", "h[km]", "p1[kPa]"))
    for M in MACH_GRID:
        inlet = inlet_state(M)
        ps = phi_scram_max(M)
        # phi_unstart: L_ST = L_ISO 되는 연료량 (M3* 를 먼저 풀고 phi 를 이분법)
        Re = rho1u1theta_re(M)
        lo, hi = 0.2, 0.85
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            r = shock_train_ratio(M_INLET_EXIT, mid)
            if waltrup_billig(r, M_INLET_EXIT, Re) > L_ISO:
                lo = mid
            else:
                hi = mid
        M3star = 0.5 * (lo + hi)
        lo, hi = ps, 2.0
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            M3m, _, _, _, _ = solve_ram_M3(M, mid)
            if M3m > M3star:
                lo = mid
            else:
                hi = mid
        phi_un = 0.5 * (lo + hi)
        print("%-6.2f %-12.3f %-12.3f %-8.1f %-10.2f" % (
            M, ps, phi_un, inlet['flight']['h'] / 1000.0, inlet['p1'] / 1000.0))

    print("\n대표 3조건:")
    for label, M, phi in REP_CASES:
        if phi is None:
            phi = round(phi_scram_max(M), 3)
        r = analyze_point(M, phi)
        print("  %-26s M=%.2f φ=%.2f → %-8s M_comb %.3f→%s, L_ST=%.3f m (%.1f H), "
              "M_e=%.2f, F=%.0f N, Isp=%.0f s" % (
                  label, M, phi, r['regime'], r['M_combustor_in'],
                  ("%.3f" % r['M_combustor_out']) if isinstance(r['M_combustor_out'], float) else r['M_combustor_out'],
                  r['shock_train_length_m'], r['shock_train_length_over_H'],
                  r['M_exit_ideal'] if r['M_exit_ideal'] != '' else float('nan'),
                  r['thrust_N'] if r['thrust_N'] != '' else float('nan'),
                  r['Isp_s'] if r['Isp_s'] != '' else float('nan')))
    print("\n저장: %s\n      %s" % (sweep_path, prof_path))
    return rows


def rho1u1theta_re(M_inf):
    """격리부 입구 Re_θ (도움 함수)."""
    inlet = inlet_state(M_inf)
    T1 = inlet['T1']
    u1 = M_INLET_EXIT * math.sqrt(GAM * R * T1)
    rho1 = inlet['p1'] / (R * T1)
    return rho1 * u1 * THETA_BL / sutherland(T1)


if __name__ == '__main__':
    main()
