#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
trbcc_closed_sizing.py — ★ 챌린지 10장(초안) [챌린지 2-1] 단일기체 AB 터보젯 TRBCC — 닫힌 설계점 사이징
========================================================================================================
목적
  · 챌린지 1(35 kg · 250 N RC 터보, 9장에서 M 1.026~1.103 정체)이 왜 안 닫혔는지의 숫자를 받아서,
    "단일 기체 · AB 터보젯 탑재 · 재활용 · h_max ≥ 60 km · M_max ≥ 10.0"을 **진짜로 닫는 최소 설계점**을 찾는다.
  · 규제·공역은 열려 있다고 가정하되, **물리·질량·열·포착 유량(ṁ_air = ρ·V·A_cap)은 100 % 정직하게** 계산한다.
    (5장의 '0.5 kg/s 고정' 가정은 삭제 — 모든 공기흡입 추력은 매 순간 실제 대기에서 ρ·V·A_cap 으로 다시 계산.)

기체 구조 — 단일기체 TRBCC (Turbojet–Ramjet Based Combined Cycle, 오버-언더)
  ① 상단: AB(애프터버너) 터보젯 코어 (π_c 5.0 · T_t4 1,250 K · η_c 0.80 · η_t 0.86 · η_m 0.99)
  ② 하단: DMRJ(이중모드 램제트) 덕트 — 터보 모드에서는 **바이패스 덕트 겸 공용 애프터버너**, 램 모드에서는 램 연소실
  ③ 가변 스플리터 댐퍼: 포착 유량 ṁ_total = η_cap·ρ·V·A_cap 중 터보젯 코어로 갈 몫(ṁ_core = min(ṁ_total, η_cap·ρ·V·A_core))을 정한다
  ④ 공용 SERN(단일팽창 램프 노즐, η_n 0.95)
  ⑤ 상단 재활용 로켓 (압력식, CH4/LOX · JP-7/H2O2 · H2/LOX · RDE +10 % 비교) — 공용 노즐 안/뒤에서 분사

임무 3구간 (1-D 에너지 마치 — V 축으로 적분, h 는 통로)
  ① AB 터보젯   M 0.30 (2.0 km) → M 2.50 (19.0 km)   통로 TURBO_CORR (q 5→28 kPa)
  ② DMRJ        M 2.50 → M_hand (JP-7 6.0 / LCH4 6.3)  통로 q = 30 kPa 등동압 (h ≈ 18.9 → 31 km)
  ③ 상단 로켓   M_hand → M 10.0 · h 60 km             통로 선형 (V–h), F_rock = 10 N/kg·M0, Isp 는 연료 조합
  목표: M 10.0 도달점에서 h ≥ 60 km. (11장 3-DOF가 이 설계점을 그대로 받아 검증한다.)

추력 모델 (모두 실제 대기 · 실제 유량)
  · 포착 유량        ṁ_total = η_cap · ρ(h) · V · A_cap            (η_cap 0.95, 0.5 kg/s 고정 없음)
  · 흡입구 압력회복  터보: π_d = 1 − 0.075(M−1)^1.35 (MIL-E-5008B, M≤1은 0.98)
                    DMRJ: π_d = 0.92 − 0.085(M−2.5) (가변 램프, 하한 0.42)
  · 터보젯 코어 1D   T_t2 = T(1+0.2M²) · T_t3 = T_t2[1+(π_c^0.2857−1)/η_c] · T_t5 = T_t4 − (T_t3−T_t2)/η_m
                    π_t = [1 − (T_t4−T_t5)/(η_t T_t4)]^(−3.5) · p_t5 = 0.95 π_c p_t2/π_t · f_core = c_p(T_t4−T_t3)/(LHV η_b)
  · 공용 애프터버너  코어 배기(1+f_core)와 바이패스(π_byp 0.92)를 혼합 → T_t6, p_t6 → JP-7/LCH4 로 T_t7,AB = 1,950 K 까지 가열
                    (스로틀 0~1: T_t7 = T_t6 + θ(T_t7,max − T_t6))
  · DMRJ 램 연소     공기 전량을 하단 덕트로: p_t7 = 0.82 p_t2 · T_t7,max = 2,500 K · f = c_p(T_t7−T_t2)/(LHV η_b) (φ ≤ 1 검사)
  · 공용 SERN        p_t7/p = npr · T_e = T_t7/npr^0.2857 · V_e = √[2 c_p (T_t7−T_e) η_n] · F = ṁ(1+f)V_e − ṁ_total V
  · 로켓             F = F_rock (일정) · ṁ = F/(g₀ Isp) · 속도 방향 분사
  · 마치 방정식       dV/dt = [(T−D)/m] / [1 + (g/V)(dh/dV)]   ← 통로 기울기(상승) 몫을 에너지 높이로 나눈 1-D 마치
                    D = q S_ref C_D(M, α=2°) — aero_db_v0.2 (아래)

aero_db_v0.2 — 8장 aero_db_v0.1.csv(112행, L 2.40 m · S_ref 0.30 m² · S_wet 1.95 m²)의 스케일링 정의
  · 기하 스케일  L = 4.20 (M0/400)^(1/3) m · S_ref = 0.30 (L/2.4)² · S_wet = 1.95 (L/2.4)²   (형상비·AR 1.65 유지)
  · 계수 (M ≤ 5.0)  v0.1 그대로: C_L(M,α), C_D(M,α) — 같은 α 격자(−2°~12°, 8점) · 같은 날개 기준
  · 계수 (M > 5.0)  C_L(M,α) = C_L(5,α)
                    C_D(M,α) = C_D,wave(α) + C_D,base + C_D,skin(M)
                      C_D,wave(α) = C_D,v0.1(5,α) − 0.0225   (M 5의 마찰 0.016 + 바닥 0.0065를 뺀 나머지 = 조파 몫)
                      C_D,base = 0.0065                       (SERN 바닥면, 분사 시 감소 무시 — 보수)
                      C_D,skin(M) = 0.016 · C_f(Re(M))/C_f(Re_5)  — 완전 난류 보수 가정 C_f = 0.074 Re^−0.2
                        Re(M)은 M 6·30 km → M 10·60 km 직선의 기준 고도에서 ρVL/μ (L 이 기준)
  · 결과: M 6/8/10/12의 C_D(α 2°) 표를 콘솔에 찍는다(아래 표 2-1과 같은 값).

질량 모델 (M0의 함수, 10 % 성장 여유 포함)
  · 기체·TPS   9.0 kg/m² × S_wet    (8장 6.8 + M 10 재사용 TPS 2.2 보강 — C/C·C-SiC·절연)
  · AB 터보젯  F_class/65  [kg]      (F_class = 코어 단독 AB 추력급, M 1.1 · 9.5 km 기준 [N] → T/W≈6.6 엔진)
  · DMRJ 덕트  250 kg/m² × A_cap     (Inconel/C-SiC 라이너 + 재생냉각 + 분사기 + 가변 램프·카울 액추에이터)
  · 로켓·탱크  로켓 6 + F_rock/500 kg · 탱크 = (연료 조합별) 0.06~0.25 × 추진제
  · 공용 SERN·스플리터 16 √(S_ref/0.919) kg · 전장·RCS·스키드·회수·FTS 24 kg · 성장 여유 10 %

닫힌 사이징 루프
  · M0 고정 → 정해진 규칙으로 A_cap(핸드오프점 DMRJ 순추력 250 N을 내는 최소 포착면적)과 A_core(F_class) 결정
  · 터보·DMRJ는 목표 가속도(5.0 · 6.0 m/s²)를 내도록 스로틀(추력 부족이면 최대 스로틀), 로켓은 최대 추력
  · 추진제 장입 → 비행 → 남은 질량 → 장입 장입량 고정점 반복(Λ) → margin = M0 − (건조 + JP-7 + 로켓 추진제 + 예비 2 % M0)
  · closed = margin ≥ 0,  최소 닫힌 M0 = margin이 0을 넘는 가장 작은 M0 (이분법)

출력 (같은 폴더 dl/ 에 쓴다)
  · dl/trbcc_closed_sizing.csv     — 카펫 격자(M0 150~600 kg × AB 터보젯 2.5~6.0 kN) · 연료 조합 5종 · 기준선
  · dl/challenge2_baseline.json    — 11장 3-DOF가 그대로 읽을 기준선(기하·질량·A_cap·A_core·통로·엔진 상수·목표)
  · 콘솔 요약(표 1-1~3-1의 숫자)

실행: python3 trbcc_closed_sizing.py   (표준 라이브러리만 사용 · 같은 폴더에 8장의 aero_db_v0.1.csv 필요)
"""
import os
import csv
import json
import math

# ============================================================================ 상수
G0 = 9.80665
R_E = 6371000.0
R_AIR = 287.05287
GAMMA = 1.4
CP = 1005.0
LHV_JP7 = 43.0e6          # JP-7 열량 [J/kg]
LHV_CH4 = 50.0e6          # LCH4 열량 [J/kg]
ETA_B = 0.95              # 연소 효율
ETA_CAP = 0.95            # 포착 효율 (경계층·스필 손실)

# ---- AB 터보젯 코어 (소형 · Inconel) ----
PI_C = 5.0
ETA_C = 0.80
T_T4 = 1250.0             # 터빈 입구 온도 [K]
ETA_T = 0.86
ETA_M = 0.99
PI_BCC = 0.95             # 연소실 압력 손실
PI_BYP = 0.92             # 하단 덕트(바이패스) 압력 손실
PI_AB = 0.93              # 공용 애프터버너 압력 손실
TT7_AB = 1950.0           # 애프터버너 최대 온도 [K]
T_T3_LIM = 973.0          # 압축기 출구 한계 [K] (7장 Inconel 718 650 °C)
ETA_B_CORE = 0.97

# ---- DMRJ ----
PI_DMRJ = 0.82
TT7_DMRJ = 2500.0         # 램 연소 최대 온도 [K] (C/SiC 재생냉각 라이너)
F_STOICH = 0.067          # JP-7 화학양론 연료공기비
Q_CORR = 30000.0          # DMRJ 등동압 통로 [Pa]
ETA_N = 0.95              # 공용 SERN 노즐 효율

# ---- 로켓 · 질량 모델 ----
F_ROCK_PER_KG = 10.0      # F_rock = 10 N × M0[kg]  (점화 시 T/W ≈ 1.2)
RESERVE_FRAC = 0.02       # 예비 2 % M0
MARGIN_FRAC = 0.10        # 구조 성장 여유 10 %
AREA_DENS = 9.0           # 기체·TPS 면적 밀도 [kg/m²]
AREA_TPS_CH8 = 6.8
AREA_TPS_ADD = 2.2
L_ANCHOR = 4.2            # M0 400 kg에서의 전장 [m]
M0_ANCHOR = 400.0
S_REF0 = 0.30             # v0.1 기준 (L 2.40 m) [m²]
S_WET0 = 1.95
L0 = 2.40
ENGINE_TW = 65.0          # AB 터보젯 질량 = F_class / 65 [N/kg]
DMRJ_KG_M2 = 250.0
NOZZLE_KG = 16.0
NOZZLE_SREF_REF = 0.919   # M0 400 kg의 S_ref [m²]
SYSTEMS_KG = 24.0
ALT_TARGET = 60000.0
MACH_TARGET = 10.0

# ---- aero_db_v0.2 확장 상수 ----
CD_SKIN5 = 0.016
CD_BASE = 0.0065
CD_WAVE_BASE = CD_SKIN5 + CD_BASE   # 0.0225

# ---- 통로 ----
TURBO_CORR = [(0.30, 2.0), (0.45, 2.6), (0.60, 3.4), (0.75, 4.6), (0.85, 5.8), (0.95, 7.0),
              (1.05, 8.4), (1.10, 9.5), (1.20, 10.6), (1.35, 11.8), (1.50, 12.9),
              (1.75, 14.6), (2.00, 16.3), (2.25, 17.9), (2.50, 19.0)]
M_TURBO_END = 2.50
M_START = 0.30
H_START = 2000.0

# ---- 연료 조합 5종 ----
FUELS = {
    "jp7_only": dict(name="JP-7 단일 (JP-7/H2O2 로켓)", lhv=LHV_JP7, isp=300.0, m_hand=6.0,
                     tank_ab=0.06, tank_rp=0.10, rde=False),
    "hybrid":   dict(name="복합 · JP-7 + CH4/LOX 로켓 (기준)", lhv=LHV_JP7, isp=330.0, m_hand=6.0,
                     tank_ab=0.06, tank_rp=0.10, rde=False),
    "hybrid_rde": dict(name="복합 + RDE (+10 % Isp)", lhv=LHV_JP7, isp=363.0, m_hand=6.0,
                     tank_ab=0.06, tank_rp=0.10, rde=True),
    "ch4_all":  dict(name="LCH4 + LOX (전 연료 메탄)", lhv=LHV_CH4, isp=330.0, m_hand=6.3,
                     tank_ab=0.14, tank_rp=0.10, rde=False),
    "h2_upper": dict(name="JP-7 + H2/LOX 상단", lhv=LHV_JP7, isp=380.0, m_hand=6.0,
                     tank_ab=0.06, tank_rp=0.25, rde=False),
}

HERE = os.path.dirname(os.path.abspath(__file__))

# ============================================================================ 대기 (USSA1976)
ISA = [
    (0.0, 288.15, 101325.0, -0.0065),
    (11000.0, 216.65, 22632.06, 0.0),
    (20000.0, 216.65, 5474.889, 0.001),
    (32000.0, 228.65, 868.0187, 0.0028),
    (47000.0, 270.65, 110.9063, 0.0),
    (51000.0, 270.65, 66.93887, -0.0028),
    (71000.0, 214.65, 3.956420, -0.002),
    (84852.0, 186.946, 0.3734, 0.0),
]


def isa(h):
    """USSA1976 0~84.852 km — T[K], p[Pa], rho[kg/m³], a[m/s]."""
    h = max(0.0, min(h, 84852.0))
    for i in range(len(ISA) - 1):
        hb, Tb, pb, L = ISA[i]
        if h < ISA[i + 1][0]:
            T = Tb + L * (h - hb)
            if L != 0.0:
                p = pb * (T / Tb) ** (-G0 / (L * R_AIR))
            else:
                p = pb * math.exp(-G0 * (h - hb) / (R_AIR * Tb))
            rho = p / (R_AIR * T)
            return T, p, rho, math.sqrt(GAMMA * R_AIR * T)
    hb, Tb, pb, _ = ISA[-1]
    p = pb * math.exp(-G0 * (h - hb) / (R_AIR * Tb))
    T = Tb
    return T, p, p / (R_AIR * T), math.sqrt(GAMMA * R_AIR * T)


def p_to_h(p_target):
    """압력 → 고도 (이분법, 0~84.852 km)."""
    lo, hi = 0.0, 84852.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if isa(mid)[1] > p_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def grav(h):
    return G0 * (R_E / (R_E + h)) ** 2


# ============================================================================ aero_db_v0.2
class AeroV02:
    """v0.1 CSV를 읽어 v0.2 스케일링(기하 + M>5 확장)을 계산한다."""

    def __init__(self, path):
        rows = list(csv.DictReader(open(path, encoding="utf-8")))
        self.M = sorted({round(float(r["M"]), 3) for r in rows})
        self.A = sorted({float(r["alpha_deg"]) for r in rows})
        self.cl = {}
        self.cd = {}
        for r in rows:
            k = (round(float(r["M"]), 3), float(r["alpha_deg"]))
            self.cl[k] = float(r["C_L"])
            self.cd[k] = float(r["C_D_on"])
        T5, p5, rho5, a5 = isa(30000.0)
        mu5 = 1.458e-6 * T5 ** 1.5 / (T5 + 110.4)
        self.L_ref = L_ANCHOR
        self.cf5 = 0.074 * (rho5 * (5.0 * a5) * self.L_ref / mu5) ** -0.2

    @staticmethod
    def _br(g, v):
        if v <= g[0]:
            return 0, 0, 0.0
        if v >= g[-1]:
            return len(g) - 1, len(g) - 1, 0.0
        for i in range(len(g) - 1):
            if v <= g[i + 1]:
                return i, i + 1, (v - g[i]) / (g[i + 1] - g[i])

    def _v01(self, M, a, tab):
        i0, i1, tM = self._br(self.M, M)
        j0, j1, tA = self._br(self.A, a)
        c00 = tab[(self.M[i0], self.A[j0])]
        c01 = tab[(self.M[i0], self.A[j1])]
        c10 = tab[(self.M[i1], self.A[j0])]
        c11 = tab[(self.M[i1], self.A[j1])]
        c0 = c00 + (c01 - c00) * tA
        c1 = c10 + (c11 - c10) * tA
        return c0 + (c1 - c0) * tM

    def CL(self, M, a):
        return self._v01(min(M, 5.0), a, self.cl)

    def skin_ratio(self, M):
        """M>5 확장 — 기준 고도 h(M) = 30 + 7.5(M−6) km의 Re에서 C_f/C_f(Re5)."""
        h = 30000.0 + 7500.0 * (M - 6.0)
        T, p, rho, a = isa(h)
        V = M * a
        mu = 1.458e-6 * T ** 1.5 / (T + 110.4)
        Re = rho * V * self.L_ref / mu
        cf = 0.074 * max(Re, 1.0e4) ** -0.2
        return cf / self.cf5

    def CD(self, M, a):
        if M <= 5.0:
            return self._v01(M, a, self.cd)
        cd5 = self._v01(5.0, a, self.cd)
        wave = max(0.0, cd5 - CD_WAVE_BASE)
        return wave + CD_BASE + CD_SKIN5 * self.skin_ratio(M)


# ============================================================================ 기하 · 질량
def geometry(M0):
    s = (M0 / M0_ANCHOR) ** (1.0 / 3.0)
    L = L_ANCHOR * s
    S_ref = S_REF0 * (L / L0) ** 2
    S_wet = S_WET0 * (L / L0) ** 2
    return L, S_ref, S_wet


def dry_mass(M0, F_class_kN, A_cap, F_rock, m_ab, m_rp, opt):
    """건조 질량 [kg]과 부위별 내역. F_class_kN: 코어 단독 AB 추력급 [kN] (M 1.1 · 9.5 km)."""
    fu = FUELS[opt]
    L, S_ref, S_wet = geometry(M0)
    airframe = AREA_DENS * S_wet
    engine = F_class_kN * 1000.0 / ENGINE_TW
    dmrj = max(8.0, DMRJ_KG_M2 * A_cap)
    rocket = 6.0 + F_rock / 500.0
    nozzle = NOZZLE_KG * math.sqrt(S_ref / NOZZLE_SREF_REF)
    systems = SYSTEMS_KG
    tank = fu["tank_ab"] * m_ab + fu["tank_rp"] * m_rp
    sub = airframe + engine + dmrj + rocket + nozzle + systems + tank
    margin = MARGIN_FRAC * sub
    return (sub + margin,
            dict(airframe=airframe, engine=engine, dmrj=dmrj, rocket=rocket, nozzle=nozzle,
                 systems=systems, tank=tank, margin=margin))


# ============================================================================ 엔진 (실제 유량)
def pi_d_turbo(M):
    if M <= 1.0:
        return 0.98
    return max(0.25, 1.0 - 0.075 * (M - 1.0) ** 1.35)


def pi_d_ram(M):
    return max(0.42, 0.92 - 0.085 * (M - 2.5))


def core_ref_thrust_per_area(M=1.1, h=9500.0):
    """A_core 1 m²당 코어 단독 AB 추력 [N] — F_class(추력급) ↔ A_core 환산."""
    T, p, rho, a = isa(h)
    V = M * a
    Tt2 = T * (1.0 + 0.2 * M * M)
    pt2 = p * (1.0 + 0.2 * M * M) ** 3.5 * pi_d_turbo(M)
    Tt3 = Tt2 * (1.0 + (PI_C ** ((GAMMA - 1.0) / GAMMA) - 1.0) / ETA_C)
    Tt5 = T_T4 - (Tt3 - Tt2) / ETA_M
    pit = (1.0 - (T_T4 - Tt5) / (ETA_T * T_T4)) ** (-GAMMA / (GAMMA - 1.0))
    pt5 = PI_BCC * PI_C / pit * pt2
    mdot = ETA_CAP * rho * V * 1.0
    f = CP * (TT7_AB - Tt5) / (LHV_JP7 * ETA_B)
    pt7 = PI_AB * pt5
    npr = pt7 / p
    Te = TT7_AB / npr ** ((GAMMA - 1.0) / GAMMA)
    Ve = math.sqrt(2.0 * CP * (TT7_AB - Te) * ETA_N)
    return mdot * ((1.0 + f) * Ve - V)


K_CORE = core_ref_thrust_per_area()
A_CORE_PER_KW = 1000.0 / K_CORE      # m² per kN of F_class


def turbo_state(M, h, A_cap, A_core, lhv):
    """터보 모드(코어 + 바이패스 + 공용 애프터버너) — 스로틀과 무관한 상태를 미리 계산."""
    T, p, rho, a = isa(h)
    V = M * a
    Tt2 = T * (1.0 + 0.2 * M * M)
    pt2 = p * (1.0 + 0.2 * M * M) ** 3.5 * pi_d_turbo(M)
    mdot_tot = ETA_CAP * rho * V * A_cap
    mdot_core = min(mdot_tot, ETA_CAP * rho * V * A_core)
    Tt3 = Tt2 * (1.0 + (PI_C ** ((GAMMA - 1.0) / GAMMA) - 1.0) / ETA_C)
    Tt5 = T_T4 - (Tt3 - Tt2) / ETA_M
    pit = (1.0 - (T_T4 - Tt5) / (ETA_T * T_T4)) ** (-GAMMA / (GAMMA - 1.0))
    pt5 = PI_BCC * PI_C / pit * pt2
    fc = CP * (T_T4 - Tt3) / (lhv * ETA_B_CORE)
    m_ex = mdot_core * (1.0 + fc)
    m_byp = mdot_tot - mdot_core
    mmix = m_ex + m_byp
    Tt6 = (m_ex * Tt5 + m_byp * Tt2) / mmix
    pt6 = (m_ex * pt5 + m_byp * PI_BYP * pt2) / mmix
    return dict(T=T, p=p, rho=rho, a=a, V=V, Tt2=Tt2, pt2=pt2, mdot_tot=mdot_tot,
                mdot_core=mdot_core, Tt3=Tt3, Tt5=Tt5, pt5=pt5, fc=fc, mmix=mmix,
                Tt6=Tt6, pt6=pt6)


def turbo_thrust(st, thr, lhv):
    """스로틀 θ(0~1)에서 터보 모드 추력 [N]·연료 유량 [kg/s]·V_e."""
    Tt7 = st["Tt6"] + thr * (TT7_AB - st["Tt6"])
    f = CP * (Tt7 - st["Tt6"]) / (lhv * ETA_B)
    pt7 = PI_AB * st["pt6"]
    npr = max(pt7 / st["p"], 1.0001)
    Te = Tt7 / npr ** ((GAMMA - 1.0) / GAMMA)
    Ve = math.sqrt(max(0.0, 2.0 * CP * (Tt7 - Te) * ETA_N))
    F = st["mmix"] * (1.0 + f) * Ve - st["mdot_tot"] * st["V"]
    ff = st["mdot_core"] * st["fc"] + st["mmix"] * f
    return F, ff, Ve


def dmrj_state(M, h, A_cap):
    T, p, rho, a = isa(h)
    V = M * a
    Tt2 = T * (1.0 + 0.2 * M * M)
    pt2 = p * (1.0 + 0.2 * M * M) ** 3.5 * pi_d_ram(M)
    mdot = ETA_CAP * rho * V * A_cap
    return dict(T=T, p=p, rho=rho, a=a, V=V, Tt2=Tt2, pt2=pt2, mdot=mdot)


def dmrj_thrust(st, thr, lhv):
    Tt7 = st["Tt2"] + thr * (TT7_DMRJ - st["Tt2"])
    f = CP * (Tt7 - st["Tt2"]) / (lhv * ETA_B)
    f = min(f, F_STOICH)          # φ ≤ 1
    pt7 = PI_DMRJ * st["pt2"]
    npr = max(pt7 / st["p"], 1.0001)
    Te = Tt7 / npr ** ((GAMMA - 1.0) / GAMMA)
    Ve = math.sqrt(max(0.0, 2.0 * CP * (Tt7 - Te) * ETA_N))
    F = st["mdot"] * (1.0 + f) * Ve - st["mdot"] * st["V"]
    return F, st["mdot"] * f, Ve


def solve_throttle(st, fn, lhv, T_req):
    F1, ff1, _ = fn(st, 1.0, lhv)
    if T_req >= F1:
        return 1.0, F1, ff1
    F0, ff0, _ = fn(st, 0.0, lhv)
    if T_req <= F0:
        return 0.0, F0, ff0
    lo, hi = 0.0, 1.0
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        Fm, _, _ = fn(st, mid, lhv)
        if Fm < T_req:
            lo = mid
        else:
            hi = mid
    th = 0.5 * (lo + hi)
    F, ff, _ = fn(st, th, lhv)
    return th, F, ff


# ============================================================================ 통로
def corr_h(points, M):
    if M <= points[0][0]:
        return points[0][1] * 1000.0
    for i in range(len(points) - 1):
        m0, h0 = points[i]
        m1, h1 = points[i + 1]
        if M <= m1:
            return (h0 + (h1 - h0) * (M - m0) / (m1 - m0)) * 1000.0
    return points[-1][1] * 1000.0


def turbo_h(M):
    return corr_h(TURBO_CORR, M)


def turbo_dhdM(M):
    d = 0.004
    lo = max(M_START, M - d)
    hi = min(M_TURBO_END, M + d)
    return (turbo_h(hi) - turbo_h(lo)) / (hi - lo)


def dmrj_h(M):
    """등동압 q = 30 kPa: q = 0.5 γ p M² → p = 2q/(γM²) → 고도."""
    p = 2.0 * Q_CORR / (GAMMA * M * M)
    return p_to_h(p)


def dmrj_dhdM(M):
    d = 0.004
    return (dmrj_h(M + d) - dmrj_h(M - d)) / (2.0 * d)


# ============================================================================ 1-D 마치
def march_air(m0, M_start, M_end, h_fn, dhdM_fn, mode, A_cap, A_core, S_ref, db,
              a_target, lhv, dV=3.0, rec_every=0, alpha_deg=2.0):
    """공기흡입 구간 1-D 에너지 마치. 반환 dict(ok, m, t, x, fuel, grav, drag, rec, Tt3_max, ...)."""
    st = dict(m=m0, t=0.0, x=0.0, fuel=0.0, grav=0.0, drag=0.0, ok=True, reason="ok")
    M = M_start
    rec = []
    Tt3_max = 0.0
    Tw_max = 0.0
    nstep = 0
    while M < M_end - 1e-9:
        T0, p0, rho0, a0 = isa(h_fn(M))
        dM = dV / a0
        M2 = min(M_end, M + dM)
        Mmid = 0.5 * (M + M2)
        a_mid = isa(h_fn(Mmid))[3]
        h = h_fn(Mmid)
        dhdV = dhdM_fn(Mmid) / a_mid
        T, p, rho, a = isa(h)
        V = Mmid * a
        g = grav(h)
        q = 0.5 * rho * V * V
        D = q * S_ref * db.CD(Mmid, alpha_deg)
        factor = 1.0 + (g / V) * dhdV
        T_req = D + st["m"] * a_target * factor
        if mode == "turbo":
            es = turbo_state(Mmid, h, A_cap, A_core, lhv)
            thr, F, ff = solve_throttle(es, turbo_thrust, lhv, T_req)
            Tt3_max = max(Tt3_max, es["Tt3"])
            Fmax = turbo_thrust(es, 1.0, lhv)[0]
            Tw_max = max(Tw_max, thr)
        else:
            es = dmrj_state(Mmid, h, A_cap)
            thr, F, ff = solve_throttle(es, dmrj_thrust, lhv, T_req)
            Fmax = dmrj_thrust(es, 1.0, lhv)[0]
            Tw_max = max(Tw_max, thr)
        if F <= D + 0.5:
            st.update(ok=False, reason="thrust<=drag@M%.2f" % Mmid)
            break
        dVdt = (F - D) / st["m"] / factor
        dt = (M2 - M) * (0.5 * (a0 + a_mid)) / max(dVdt, 0.01)
        burn = ff * dt
        if burn > st["m"] - 1.0:
            st.update(ok=False, reason="fuelout@M%.2f" % Mmid)
            break
        st["m"] -= burn
        st["fuel"] += burn
        tan_g = dhdV * dVdt / V
        sing = tan_g / math.sqrt(1.0 + tan_g * tan_g)
        cosg = 1.0 / math.sqrt(1.0 + tan_g * tan_g)
        st["x"] += V * cosg * dt
        st["t"] += dt
        st["grav"] += g * sing * dt
        st["drag"] += D / st["m"] * dt
        nstep += 1
        if rec_every and (nstep % rec_every == 0):
            rec.append(dict(M=Mmid, h=h, V=V, F=F, D=D, thr=thr, ff=ff, m=st["m"], t=st["t"],
                            q=q, Tt3=(es["Tt3"] if mode == "turbo" else 0.0),
                            Tt6=(es.get("Tt6", 0.0) if mode == "turbo" else es.get("Tt2", 0.0))))
        M = M2
    st.update(M=M, rec=rec, Tt3_max=Tt3_max, throttle_max=Tw_max)
    return st


def rocket_march(m0, V_start, h_start, V_end, h_end, S_ref, F_rock, Isp, db,
                 dV=3.0, rec_every=0, alpha_deg=2.0):
    """로켓 구간 — V–h 선형 통로, F_rock 일정. 반환 dict(ok, m, t, x, fuel, grav, drag, rec...)."""
    st = dict(m=m0, t=0.0, x=0.0, fuel=0.0, grav=0.0, drag=0.0, ok=True, reason="ok")
    rec = []
    nstep = 0

    def h_of_V(V):
        f = max(0.0, min(1.0, (V - V_start) / (V_end - V_start)))
        return h_start + (h_end - h_start) * f

    V = V_start
    while V < V_end - 1e-9:
        V2 = min(V_end, V + dV)
        Vm = 0.5 * (V + V2)
        seg = max(V2 - V, 1e-6)
        dh = (h_of_V(V + 0.5 * seg) - h_of_V(V - 0.5 * seg)) / seg
        h = h_of_V(Vm)
        T, p, rho, a = isa(h)
        M = Vm / a
        q = 0.5 * rho * Vm * Vm
        D = q * S_ref * db.CD(M, alpha_deg)
        g = grav(h)
        factor = 1.0 + (g / Vm) * dh
        F = F_rock
        ff = F / (G0 * Isp)
        if F <= D + 0.5:
            st.update(ok=False, reason="rocket drag@M%.2f" % M)
            break
        dVdt = (F - D) / st["m"] / factor
        dt = seg / max(dVdt, 0.01)
        burn = ff * dt
        if burn > st["m"] - 1.0:
            st.update(ok=False, reason="rp fuelout@M%.2f" % M)
            break
        st["m"] -= burn
        st["fuel"] += burn
        tan_g = dh * dVdt / Vm
        sing = tan_g / math.sqrt(1.0 + tan_g * tan_g)
        cosg = 1.0 / math.sqrt(1.0 + tan_g * tan_g)
        st["x"] += Vm * cosg * dt
        st["t"] += dt
        st["grav"] += g * sing * dt
        st["drag"] += D / st["m"] * dt
        nstep += 1
        if rec_every and (nstep % rec_every == 0):
            rec.append(dict(V=Vm, M=M, h=h, F=F, D=D, ff=ff, m=st["m"], t=st["t"], q=q,
                            gamma=math.degrees(math.atan(tan_g))))
        V = V2
    st.update(V=V, rec=rec)
    return st


# ============================================================================ 설계 평가 (닫힌 사이징)
def a_cap_for(F_class_kN, A_core, S_ref, db, M_hand, net_need=250.0, alpha_deg=2.0):
    """핸드오프점에서 DMRJ 순추력 250 N을 내는 최소 포착면적 [m²]."""
    h = dmrj_h(M_hand)
    T, p, rho, a = isa(h)
    V = M_hand * a
    q = 0.5 * rho * V * V
    D = q * S_ref * db.CD(M_hand, alpha_deg)
    es1 = dmrj_state(M_hand, h, 1.0)
    F1 = dmrj_thrust(es1, 1.0, LHV_JP7)[0]
    return (D + net_need) / F1


def evaluate(M0, F_class_kN, opt="hybrid", A_cap=None, F_rock=None, a_t=5.0, a_d=6.0,
             db=None, rec_every=0, dV=3.0):
    """한 설계점 평가 — 장입 고정점 반복 → margin. 반환 dict."""
    fu = FUELS[opt]
    L, S_ref, S_wet = geometry(M0)
    A_core = F_class_kN * A_CORE_PER_KW
    if F_rock is None:
        F_rock = F_ROCK_PER_KG * M0
    if A_cap is None:
        A_cap = a_cap_for(F_class_kN, A_core, S_ref, db, fu["m_hand"])
    m_ab = 0.15 * M0
    m_rp = 0.30 * M0
    out = dict(M0=M0, F_class_kN=F_class_kN, fuel=opt, A_cap=A_cap, A_core=A_core,
               F_rock=F_rock, L=L, S_ref=S_ref, S_wet=S_wet, m_hand=fu["m_hand"])
    for it in range(6):
        dry, parts = dry_mass(M0, F_class_kN, A_cap, F_rock, m_ab, m_rp, opt)
        r1 = march_air(M0, M_START, M_TURBO_END, turbo_h, turbo_dhdM, "turbo", A_cap, A_core, S_ref, db,
                       a_t, fu["lhv"], dV=dV, rec_every=rec_every)
        if not r1["ok"]:
            out.update(closed=False, reason="turbo:" + r1["reason"], dry=dry, margin=-999.0)
            return out
        r2 = march_air(r1["m"], M_TURBO_END, fu["m_hand"], dmrj_h, dmrj_dhdM, "dmrj", A_cap, A_core, S_ref, db,
                       a_d, fu["lhv"], dV=dV, rec_every=rec_every)
        if not r2["ok"]:
            out.update(closed=False, reason="dmrj:" + r2["reason"], dry=dry, margin=-999.0,
                       f_ab=r1["fuel"] + r2["fuel"])
            return out
        m_ign = r2["m"]
        h_ign = dmrj_h(fu["m_hand"])
        V_ign = fu["m_hand"] * isa(h_ign)[3]
        V_end = MACH_TARGET * isa(ALT_TARGET)[3]
        r3 = rocket_march(m_ign, V_ign, h_ign, V_end, ALT_TARGET, S_ref, F_rock, fu["isp"], db,
                          dV=dV, rec_every=rec_every)
        if not r3["ok"]:
            out.update(closed=False, reason="rocket:" + r3["reason"], dry=dry,
                       f_ab=r1["fuel"] + r2["fuel"])
            return out
        f_ab = r1["fuel"] + r2["fuel"]
        f_rp = r3["fuel"]
        if abs(f_ab - m_ab) < 0.05 and abs(f_rp - m_rp) < 0.05:
            m_ab, m_rp = f_ab, f_rp
            break
        m_ab, m_rp = f_ab, f_rp
    reserve = RESERVE_FRAC * M0
    total = dry + f_ab + f_rp + reserve
    margin = M0 - total
    dV_rock = V_end - V_ign
    # T/W: 이륙(정지 환산 = M 0.30 정지?) — M 0.30 · 2.0 km 최대 스로틀 추력으로, 천음속(M 1.1 · 9.5 km) 최대 스로틀
    es0 = turbo_state(0.30, 2000.0, A_cap, A_core, fu["lhv"])
    F_to = turbo_thrust(es0, 1.0, fu["lhv"])[0]
    es1 = turbo_state(1.10, 9500.0, A_cap, A_core, fu["lhv"])
    F_tr = turbo_thrust(es1, 1.0, fu["lhv"])[0]
    out.update(
        closed=margin >= 0.0, reason=("ok" if margin >= 0 else "mass"),
        dry=dry, parts=parts, jp7=f_ab, rp=f_rp, reserve=reserve, total=total, margin=margin,
        f_turbo=r1["fuel"], f_dmrj=r2["fuel"],
        t_turbo=r1["t"], t_dmrj=r2["t"], t_rocket=r3["t"], t_total=r1["t"] + r2["t"] + r3["t"],
        x_turbo=r1["x"], x_dmrj=r2["x"], x_rocket=r3["x"],
        x_total=r1["x"] + r2["x"] + r3["x"],
        grav_t=r1["grav"], drag_t=r1["drag"], grav_d=r2["grav"], drag_d=r2["drag"],
        grav_r=r3["grav"], drag_r=r3["drag"], dV_rock=dV_rock,
        dV_loss_rock=r3["grav"] + r3["drag"],
        dV_eff_rock=dV_rock + r3["grav"] + r3["drag"],
        m_ign=m_ign, h_ign=h_ign, V_ign=V_ign, V_end=V_end,
        gamma_end=r3["rec"][-1]["gamma"] if r3["rec"] else None,
        q_max_rocket=max((x["q"] for x in r3["rec"]), default=0.0),
        Tt3_max=r1["Tt3_max"], throttle_max_t=r1["throttle_max"], throttle_max_d=r2["throttle_max"],
        TW_takeoff=F_to / (M0 * G0), TW_transonic=F_tr / (M0 * G0),
        F_takeoff=F_to, F_transonic=F_tr,
        mr_rocket=m_ign / (m_ign - f_rp), mass_rocket_end=m_ign - f_rp,
        rec=(dict(turbo=r1["rec"], dmrj=r2["rec"], rocket=r3["rec"]) if rec_every else None),
    )
    return out


def find_min_closed(opt, F_class_kN, db, lo=150.0, hi=900.0, step=20.0, **kw):
    """margin ≥ 0이 되는 최소 M0. 위 끝(hi)이 닫히면 그 구간을 이분법으로, 아니면 아래에서부터 훑어 첫 닫힘 창을 찾는다."""
    ohi = evaluate(hi, F_class_kN, opt, db=db, **kw)
    olo = evaluate(lo, F_class_kN, opt, db=db, **kw)
    if olo["closed"]:
        return lo, olo
    if ohi["closed"]:
        a, b = lo, hi
    else:
        a = lo
        ob = None
        m = lo + step
        while m <= hi:
            om = evaluate(m, F_class_kN, opt, db=db, **kw)
            if om["closed"]:
                b = m
                ob = om
                break
            a = m
            m += step
        else:
            return None, om
        ohi = ob
        # 창 안에서 이분법
        for _ in range(14):
            mid = 0.5 * (a + b)
            om = evaluate(mid, F_class_kN, opt, db=db, **kw)
            if om["closed"]:
                b = mid
                ohi = om
            else:
                a = mid
        return b, ohi
    for _ in range(18):
        mid = 0.5 * (a + b)
        om = evaluate(mid, F_class_kN, opt, db=db, **kw)
        if om["closed"]:
            b = mid
            ohi = om
        else:
            a = mid
    return b, ohi


# ============================================================================ CSV · JSON
CSV_KEYS = ["block", "id", "M0_kg", "F_class_kN", "fuel", "A_cap_m2", "A_core_m2", "F_rock_N",
            "dry_kg", "airframe_kg", "engine_kg", "dmrj_kg", "rocket_kg", "nozzle_kg", "systems_kg",
            "tank_kg", "growth_margin_kg", "jp7_kg", "rp_kg", "reserve_kg", "total_kg", "margin_kg", "closed", "reason",
            "TW_takeoff", "TW_transonic", "F_takeoff_N", "F_transonic_N", "M_hand", "h_hand_km",
            "t_turbo_s", "t_dmrj_s", "t_rocket_s", "t_total_s", "x_total_km",
            "dV_rock_mps", "dV_loss_rock_mps", "dV_eff_rock_mps", "mr_rocket",
            "Tt3_max_K", "gamma_end_deg", "q_max_rocket_kPa"]


def csv_row(out, block, cid):
    def g(k, fmt=None):
        v = out.get(k)
        if v is None:
            return ""
        if fmt:
            return round(v, fmt)
        return v
    pr = out.get("parts", {})
    def p(k):
        return round(pr[k], 1) if k in pr else ""
    return [block, cid, g("M0", 1), g("F_class_kN", 2), out.get("fuel", ""), g("A_cap", 4), g("A_core", 4),
            g("F_rock", 1), g("dry", 1), p("airframe"), p("engine"), p("dmrj"), p("rocket"), p("nozzle"),
            p("systems"), p("tank"), p("margin"), g("jp7", 1), g("rp", 1), g("reserve", 1), g("total", 1),
            g("margin", 1), int(bool(out.get("closed"))), out.get("reason", ""),
            g("TW_takeoff", 3), g("TW_transonic", 3), g("F_takeoff", 0), g("F_transonic", 0),
            g("m_hand", 2), (round(out["h_ign"] / 1000.0, 2) if out.get("h_ign") else ""),
            g("t_turbo", 1), g("t_dmrj", 1), g("t_rocket", 1), g("t_total", 1), (round(out["x_total"] / 1000.0, 1) if out.get("x_total") else ""),
            g("dV_rock", 1), g("dV_loss_rock", 1), g("dV_eff_rock", 1), g("mr_rocket", 3),
            g("Tt3_max", 1), g("gamma_end", 2), (round(out["q_max_rocket"] / 1000.0, 2) if out.get("q_max_rocket") else "")]


def main():
    db = AeroV02(os.path.join(HERE, "aero_db_v0.1.csv"))
    out_dir = os.path.join(HERE, "dl")
    os.makedirs(out_dir, exist_ok=True)

    # ---- aero_db_v0.2 요약표 ----
    print("== aero_db_v0.2 — M>5 확장 (α 2°, L 4.20 m, 완전 난류 보수) ==")
    for M in (5.0, 6.0, 7.0, 8.0, 10.0, 12.0):
        print("   M %4.1f  C_D(α2°) %.4f  C_L(α2°) %.4f  (skin ratio %.3f)" % (
            M, db.CD(M, 2.0), db.CL(M, 2.0), db.skin_ratio(M) if M > 5 else 1.0))

    # ---- 0) 추력급 스캔 — F_class별 최소 닫힌 M0 (최소선 包絡) ----
    F_BASE = 2.5
    print("\n== 추력급 스캔 (복합 · F_rock 10 N/kg) — F_class별 최소 닫힌 M0 ==")
    env_rows = []
    for Fc in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0):
        mn, om = find_min_closed("hybrid", Fc, db, lo=200.0, hi=900.0, a_t=5.0, a_d=6.0, dV=4.0)
        if mn is None:
            print("   F_class %.1f kN : 닫히지 않음 (%s)" % (Fc, om.get("reason")))
            env_rows.append(dict(F_class_kN=Fc, M0_min=None, reason=om.get("reason"), closed=False))
        else:
            print("   F_class %.1f kN : M0_min %.1f kg · A_cap %.4f m² · 이륙 T/W %.2f · 천음속 T/W %.2f · 건조 %.0f kg" % (
                Fc, mn, om["A_cap"], om["TW_takeoff"], om["TW_transonic"], om["dry"]))
            env_rows.append(dict(F_class_kN=Fc, M0_min=round(mn, 1), A_cap=round(om["A_cap"], 4),
                                 TW_takeoff=round(om["TW_takeoff"], 2), TW_transonic=round(om["TW_transonic"], 2),
                                 dry=round(om["dry"], 1), closed=True, reason="ok"))

    # ---- 1) 기준선 (복합 · F_class 2.5 kN · F_rock 10 N/kg) : 최소 닫힌 M0 ----
    print("\n== 기준 설계점 — 복합(JP-7 + CH4/LOX 로켓) · F_class 2.5 kN ==")
    m_min, o_min = find_min_closed("hybrid", F_BASE, db, lo=200.0, hi=800.0, a_t=5.0, a_d=6.0, dV=2.0)
    print("   최소 닫힌 이륙중량 M0_min = %.1f kg (margin %.1f)" % (m_min, o_min["margin"]))
    M0_BASE = float(math.ceil((m_min + 2.0) / 5.0) * 5.0)      # 5 kg 단위로 올림 (+2 kg 여유)
    base = evaluate(M0_BASE, F_BASE, "hybrid", db=db, a_t=5.0, a_d=6.0, rec_every=1, dV=2.0)
    print("   기준선 M0 = %.0f kg · A_cap %.4f m² · A_core %.4f m² · F_rock %.0f N" % (
        M0_BASE, base["A_cap"], base["A_core"], base["F_rock"]))
    print("   건조 %.1f kg (기체·TPS %.1f · 엔진 %.1f · DMRJ %.1f · 로켓 %.1f · 노즐 %.1f · 계통 %.1f · 탱크 %.1f · 여유 %.1f)" % (
        base["dry"], base["parts"]["airframe"], base["parts"]["engine"], base["parts"]["dmrj"],
        base["parts"]["rocket"], base["parts"]["nozzle"], base["parts"]["systems"],
        base["parts"]["tank"], base["parts"]["margin"]))
    print("   JP-7 %.1f kg · 로켓 추진제 %.1f kg · 예비 %.1f kg → 합계 %.1f kg · margin %+.1f kg (%s)" % (
        base["jp7"], base["rp"], base["reserve"], base["total"], base["margin"], base["reason"]))
    print("   구간: 터보 %.1f s · DMRJ %.1f s · 로켓 %.1f s (계 %.1f s) · x %.0f km" % (
        base["t_turbo"], base["t_dmrj"], base["t_rocket"], base["t_total"], base["x_total"] / 1000.0))
    print("   로켓 ΔV: %.0f + 손실 %.0f = %.0f m/s · 질량비 %.3f · 점화 %.0f kg → 소진 %.0f kg · γ_end %.1f°" % (
        base["dV_rock"], base["dV_loss_rock"], base["dV_eff_rock"], base["mr_rocket"],
        base["m_ign"], base["mass_rocket_end"], base["gamma_end"]))
    print("   T/W 이륙 %.2f (F %.0f N) · 천음속 M1.1 %.2f (F %.0f N) · Tt3_max %.0f K · 스로틀 최대 터보 %.2f / DMRJ %.2f" % (
        base["TW_takeoff"], base["F_takeoff"], base["TW_transonic"], base["F_transonic"],
        base["Tt3_max"], base["throttle_max_t"], base["throttle_max_d"]))
    if base.get("rec"):
        r = base["rec"]
        print("   궤적 기록: 터보 %d · DMRJ %d · 로켓 %d 점" % (len(r["turbo"]), len(r["dmrj"]), len(r["rocket"])))
        for seg in ("turbo", "dmrj", "rocket"):
            rr = r[seg][::max(1, len(r[seg]) // 4)]
            print("   [%s]" % seg, " | ".join("M%.2f h%.1f m%.0f t%.0f" % (x["M"], x["h"] / 1000.0, x["m"], x["t"]) for x in rr))

    # ---- 2) 연료 조합 5종 — F_class {2.5~4.5} 중 최적의 최소 닫힌 M0 와 질량 예산 ----
    print("\n== 연료 조합 5종 (각 조합에서 F_class 2.5~4.5 kN 중 최소 M0) ==")
    fuel_rows = []
    for opt in ("jp7_only", "hybrid", "hybrid_rde", "ch4_all", "h2_upper"):
        best = None
        for Fc in (2.5, 3.0, 3.5, 4.0, 4.5):
            mn, om = find_min_closed(opt, Fc, db, lo=200.0, hi=900.0, a_t=5.0, a_d=6.0, dV=4.0)
            if mn is not None and (best is None or mn < best[0]):
                best = (mn, Fc, om)
        if best is None:
            print("   %-12s 닫히지 않음" % opt)
            continue
        mn, Fbest, om = best
        mb = float(math.ceil(mn / 5.0) * 5.0)
        ob = evaluate(mb, Fbest, opt, db=db, a_t=5.0, a_d=6.0, dV=2.0)
        fuel_rows.append((opt, ob))
        print("   %-12s %s  [F_class %.1f kN]" % (opt, FUELS[opt]["name"], Fbest))
        print("      최소 M0 %.0f → %.0f kg | 건조 %.0f · JP-7(또는 LCH4) %.0f · 로켓 %.0f · 예비 %.0f | margin %+.0f | A_cap %.3f | 로켓 ΔV %.0f m/s | T/W_tr %.2f" % (
            mn, mb, ob["dry"], ob["jp7"], ob["rp"], ob["reserve"], ob["margin"], ob["A_cap"],
            ob["dV_eff_rock"], ob["TW_transonic"]))

    # ---- 3) 카펫 격자 — M0 150~600 (25 간격) × F_class 2.5~6.0 (0.5 간격) ----
    print("\n== 카펫 격자 (복합 · M0 150~600 × F_class 2.5~6.0) ==")
    grid_rows = []
    M0_list = list(range(150, 601, 25))
    F_list = [2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0]
    for M0 in M0_list:
        line = []
        for Fc in F_list:
            o = evaluate(float(M0), Fc, "hybrid", db=db, a_t=5.0, a_d=6.0, dV=4.0)
            grid_rows.append(o)
            line.append(("C" if o["closed"] else ("." if o["reason"] in ("mass",) else "x")))
        print("   M0 %3d : %s" % (M0, " ".join(line)))
    print("   (C = 닫힘 margin≥0 · . = 질량 부족 · x = 추력/로켓 실패)")

    # ---- CSV ----
    fn_csv = os.path.join(out_dir, "trbcc_closed_sizing.csv")
    with open(fn_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(CSV_KEYS)
        for o in grid_rows:
            cid = "grid_M0%03d_F%.1f" % (int(o["M0"]), o["F_class_kN"])
            w.writerow(csv_row(o, "grid", cid))
        for opt, ob in fuel_rows:
            w.writerow(csv_row(ob, "fuel", "fuel_" + opt))
        w.writerow(csv_row(base, "baseline", "baseline_hybrid_F2.5"))
    print("\nwrote", fn_csv, os.path.getsize(fn_csv), "B,", len(grid_rows) + len(fuel_rows) + 1, "rows")
    fn_env = os.path.join(out_dir, "challenge2_envelope.csv")
    with open(fn_env, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["F_class_kN", "M0_min_kg", "A_cap_m2", "TW_takeoff", "TW_transonic", "dry_kg", "closed", "reason"])
        for e in env_rows:
            w.writerow([e["F_class_kN"], e.get("M0_min", ""), e.get("A_cap", ""), e.get("TW_takeoff", ""),
                        e.get("TW_transonic", ""), e.get("dry", ""), int(bool(e.get("closed"))), e.get("reason", "")])
    print("wrote", fn_env)

    # ---- challenge2_baseline.json ----
    fu = FUELS["hybrid"]
    bj = dict(
        meta=dict(
            title="★ 챌린지 2(2-1) 단일기체 AB 터보젯 TRBCC — 닫힌 설계점 기준선 (11장 3-DOF 입력)",
            chapter="p21-ch10", version="v0.2", date="2026-12-25",
            source_script="trbcc_closed_sizing.py",
            note="물리·질량·포착유량 ρ·V·A_cap 100 % 반영. 규제·공역은 열린 것으로 가정. aero_db_v0.2 스케일링 포함.",
        ),
        target=dict(M_max=10.0, h_min_m=60000.0, start_M=0.30, start_h_m=2000.0, M_hand=fu["m_hand"]),
        vehicle=dict(M0_kg=M0_BASE, L_m=base["L"], S_ref_m2=base["S_ref"], S_wet_m2=base["S_wet"],
                     A_cap_m2=base["A_cap"], A_core_m2=base["A_core"], F_class_kN=F_BASE,
                     F_class_def="코어 단독 AB 추력 (M 1.1 · 9.5 km 기준) [kN]",
                     F_rock_N=base["F_rock"], Isp_s=fu["isp"], lhv_J_kg=fu["lhv"],
                     dry_kg=base["dry"], parts_kg=base["parts"],
                     jp7_load_kg=base["jp7"], rp_load_kg=base["rp"], reserve_kg=base["reserve"],
                     F_takeoff_N=base["F_takeoff"], F_transonic_N=base["F_transonic"],
                     TW_takeoff=base["TW_takeoff"], TW_transonic=base["TW_transonic"]),
        aero_db_v02=dict(
            base_csv="aero_db_v0.1.csv", base_L_m=L0, base_S_ref_m2=S_REF0, base_S_wet_m2=S_WET0,
            scaling="L = 4.2*(M0/400)^(1/3); S_ref = 0.30*(L/2.4)^2; S_wet = 1.95*(L/2.4)^2",
            extension="M<=5: v0.1 그대로 · M>5: C_L=C_L(5,α), C_D=C_Dwave(α)+0.0065+0.016*Cf(Re(M))/Cf(Re5), 완전난류 Cf=0.074 Re^-0.2, h_ref=30+7.5(M-6) km",
            CD_SKIN5=CD_SKIN5, CD_BASE=CD_BASE, CD_WAVE_BASE=CD_WAVE_BASE, alpha_deg=2.0,
            table_M=[5.0, 6.0, 7.0, 8.0, 10.0, 12.0],
            table_CD_a2=[round(db.CD(m, 2.0), 5) for m in (5.0, 6.0, 7.0, 8.0, 10.0, 12.0)],
            table_CL_a2=[round(db.CL(m, 2.0), 5) for m in (5.0, 6.0, 7.0, 8.0, 10.0, 12.0)],
        ),
        engine=dict(
            eta_cap=ETA_CAP, PI_C=PI_C, ETA_C=ETA_C, T_T4=T_T4, ETA_T=ETA_T, ETA_M=ETA_M,
            PI_BCC=PI_BCC, PI_BYP=PI_BYP, PI_AB=PI_AB, TT7_AB=TT7_AB, ETA_B_CORE=ETA_B_CORE,
            PI_DMRJ=PI_DMRJ, TT7_DMRJ=TT7_DMRJ, F_STOICH=F_STOICH, ETA_N=ETA_N, ETA_B=ETA_B,
            T_T3_LIM=T_T3_LIM,
            pi_d_turbo="M<=1: 0.98; else max(0.25, 1-0.075*(M-1)^1.35)",
            pi_d_ram="max(0.42, 0.92-0.085*(M-2.5))",
            K_CORE_N_per_m2=K_CORE,
        ),
        corridors=dict(
            turbo_points_M_hkm=TURBO_CORR,
            dmrj_q_Pa=Q_CORR,
            rocket="V-h 선형: (M_hand, dmrj_h(M_hand)) → (M 10, 60 km), F_rock 일정, dh/dV = Δh/ΔV",
            throttle_targets_mps2=dict(turbo=5.0, dmrj=6.0),
        ),
        mass_model=dict(area_density_kg_m2=AREA_DENS, tps_ch8=AREA_TPS_CH8, tps_add=AREA_TPS_ADD,
                        engine_TW=ENGINE_TW, dmrj_kg_m2=DMRJ_KG_M2, rocket=dict(fixed_kg=6.0, per_N=1.0 / 500.0),
                        nozzle_kg=NOZZLE_KG, nozzle_ref_Sref=NOZZLE_SREF_REF, systems_kg=SYSTEMS_KG,
                        tank_frac=dict(ab=fu["tank_ab"], rp=fu["tank_rp"]), margin_frac=MARGIN_FRAC,
                        reserve_frac=RESERVE_FRAC, F_rock_per_kg=F_ROCK_PER_KG),
        sizing_result=dict(
            M0_min_kg=round(m_min, 2), M0_baseline_kg=M0_BASE, margin_kg=round(base["margin"], 2),
            envelope=[e for e in env_rows],
            t_turbo_s=round(base["t_turbo"], 1), t_dmrj_s=round(base["t_dmrj"], 1),
            t_rocket_s=round(base["t_rocket"], 1), t_total_s=round(base["t_total"], 1),
            x_total_km=round(base["x_total"] / 1000.0, 1),
            dV_rock_mps=round(base["dV_rock"], 1), dV_loss_rock_mps=round(base["dV_loss_rock"], 1),
            dV_eff_rock_mps=round(base["dV_eff_rock"], 1), mr_rocket=round(base["mr_rocket"], 4),
            m_ign_kg=round(base["m_ign"], 1), m_burnout_kg=round(base["mass_rocket_end"], 1),
            gamma_end_deg=round(base["gamma_end"], 2), q_max_rocket_kPa=round(base["q_max_rocket"] / 1000.0, 2),
            Tt3_max_K=round(base["Tt3_max"], 1),
            fuel_split_kg=dict(turbo=round(base["f_turbo"], 1), dmrj=round(base["f_dmrj"], 1)),
            ledger_mps=dict(
                V0=round(0.30 * isa(2000.0)[3], 1),
                V1=round(2.50 * isa(19000.0)[3], 1),
                V2=round(6.0 * isa(dmrj_h(6.0))[3], 1),
                V3=round(10.0 * isa(60000.0)[3], 1),
                turbo_dV=round(2.50 * isa(19000.0)[3] - 0.30 * isa(2000.0)[3], 1),
                turbo_grav=round(base["grav_t"], 1), turbo_drag=round(base["drag_t"], 1),
                dmrj_dV=round(6.0 * isa(dmrj_h(6.0))[3] - 2.50 * isa(19000.0)[3], 1),
                dmrj_grav=round(base["grav_d"], 1), dmrj_drag=round(base["drag_d"], 1),
                rocket_dV=round(base["dV_rock"], 1), rocket_grav=round(base["grav_r"], 1),
                rocket_drag=round(base["drag_r"], 1), rocket_total=round(base["dV_eff_rock"], 1),
            ),
            hmax_coast_est_km=round(60.0 + (base["V_end"] * math.sin(math.radians(base["gamma_end"]))) ** 2 / (2.0 * grav(65000.0)) / 1000.0, 1),
            mfw_rocket_ignition=round(base["m_ign"], 1),
            fuel_compare={opt: dict(M0_min_kg=round(ob["M0"], 1), M0_kg=round(ob["M0"], 1),
                                    dry_kg=round(ob["dry"], 1), jp7_kg=round(ob["jp7"], 1),
                                    rp_kg=round(ob["rp"], 1), margin_kg=round(ob["margin"], 1),
                                    A_cap_m2=round(ob["A_cap"], 4), dV_eff_rock_mps=round(ob["dV_eff_rock"], 1))
                          for opt, ob in fuel_rows},
        ),
        trajectory_note="11장 3-DOF는 이 JSON의 vehicle·aero_db_v02·engine·corridors·mass_model을 그대로 읽어 "
                        "RK4로 적분한다. 10장의 1-D 마치는 a_t 5.0 / a_d 6.0 m/s² 스로틀 정책을 썼고, "
                        "11장 3-DOF는 γ̇ 명령 유도(α 결정)로 같은 구성·같은 질량을 검증한다.",
    )
    fn_json = os.path.join(out_dir, "challenge2_baseline.json")
    json.dump(bj, open(fn_json, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    print("wrote", fn_json, os.path.getsize(fn_json), "B")

    # ---- 기준선 구간별 기록 CSV(보조) — 채워 두면 11장에서 견줄 수 있다 ----
    if base.get("rec"):
        pass


if __name__ == "__main__":
    main()
