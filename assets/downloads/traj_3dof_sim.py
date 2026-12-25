#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
traj_3dof_sim.py — ★ 챌린지 9장(초안) 3-DOF(점질량) 궤적 적분 시뮬레이션 (aero_db_v0.1.csv 직접 연동)
================================================================================================
목적
  · 8장의 공력 테이블 aero_db_v0.1.csv(M 14점 × α 8점)를 csv.DictReader로 읽어
    M·α 격자 이중선형 보간으로 C_L · C_D_on · C_D_off · C_m을 꺼내 쓴다(격자 밖은 외삽하지 않고 끝값 고정).
  · 5장의 미니 J58(코어 RC 터보 + 바이패스 · DMRJ) 1D 추력 모델을 같은 상수로 옮겨
    실제 고도·마하의 대기로 매 순간 추력·연료 유량을 다시 계산한다(기준 유량 0.5 kg/s 고정 — 5장 A1).
  · RK4로 3-DOF(점질량 · 수직면) 운동방정식을 적분한다 — 상태 (x, h, V, γ, m_JP7, m_pulse).
  · 비교 시나리오 3가지 + 참고 1개:
      A  기준 6.5 km 통로 + 400 N CH4/GOX 로켓 × 25 s(정통, Isp 300 s)
      B  고도 상향 8~10 km 통로 + 440 N RDE 펄스 × 25 s(압력이득연소 PGC +10 %, Isp 330 s)
      C  상향 통로 + 최적 풀업(19 km) + 580 N 보조 펄스(19 s) → DMRJ M 2.5→4.5
      C′ (참고) C와 같으나 흡입구 포착 유량 한계 ṁ = min(0.5 kg/s, ρ V A_capture) 를 넣은 민감도
  · 둔두 열유속 q_w는 Sutton–Graves(Sutton & Graves 1971) 상관식 K·√(ρ/R_n)·V³ (K 1.83×10⁻⁴, R_n 2 mm — 8장과 같은 값).

3-DOF 운동방정식 (점질량, 수직면)
  dx/dt = V cosγ
  dh/dt = V sinγ
  dV/dt = (T cosα − D)/m − g(h) sinγ
  dγ/dt = (T sinα + L)/(m V) − (g(h)/V) cosγ
  dm/dt = −ṁ (JP-7: 공기흡입 1D 모델의 연료 유량, CH4/GOX: F_rock/(g0·Isp))
  L = q S C_L(M, α),  D = q S C_D(M, α)   (동력 ON: C_D_on, 동력 OFF: C_D_off)

가정 (1차 계산 — 초안)
  A1) 기준 기체 35.0 kg = 건조 25.0 + JP-7 6.6 + CH4/GOX 펄스 3.4 kg · S_ref 0.30 m² · L_ref 2.40 m (3~8장과 같은 약속)
  A2) 대기 USSA1976 0~84.852 km(8개 층) · g(h) = g0 (R_E/(R_E+h))², R_E 6,371 km
  A3) 공기흡입 추력·연료: 5장 mini_j58_dmrj_integration.py 와 같은 상수·모드 스케줄(β, 코어, 바이패스 램, DMRJ 인계).
      T_t2 한계(435 K 연속 · 540 K 일시)는 5장과 같이 모드 스케줄(M ≤ 2.5 코어, 2.5→3.0 DMRJ 인계)로 지킨다.
  A4) 보조 로켓은 지정 마하(ign)에서 점화해 추진제 3.4 kg을 소모할 때까지 연속 분사(펄스 버스트를 1차 연속으로 평균).
      A 400 N · Isp 300 s → 0.1360 kg/s · 25.0 s / B 440 N · Isp 330 s → 0.1360 kg/s · 25.0 s / C 580 N · Isp 330 s → 0.1792 kg/s · 19.0 s
  A5) 유도: 고도 통로 h*(M) 추종(γ_cmd = atan((h*−h)/T_TRACK), γ̇ 명령 추종) → C_L,req → α.
      α는 [−2°, +12°](DB 끝값)로 제한, 하중배수 n ≤ 3(8장 3g 기동)으로 제한. 추력 방향은 기체 축(속도에서 α만큼 위).
  A6) 연료 소진 뒤에는 활공(γ_cmd −8° 추종)으로 h = 0까지 내려가 착지점까지 적분한다(낙하산 감속은 제외).
  A7) 열유속은 둔두 정체점 1점(Sutton–Graves), 정체온도 T_0 = T∞(1 + 0.2 M²). 복사 평형 온도 T_rad = (q_w/(εσ))^(1/4).

출력
  · traj_3dof_scenario_a.csv / _b.csv / _c.csv (1 s 간격) / _c_capture.csv (5 s 간격) — 시간 이력 23열
  · traj_3dof_summary.csv — 시나리오 A·B·C·C′ 핵심 숫자 비교
  · 콘솔 요약표

실행: python3 traj_3dof_sim.py   (표준 라이브러리만 사용 — numpy 불필요)
"""
import os
import csv
import math

# ============================================================================ 상수
G0 = 9.80665
R_E = 6371000.0
R_AIR = 287.05287
GAMMA = 1.4
CP = 1005.0

# ---- 기준 기체 (3~8장과 같은 약속) ----
S_REF = 0.30          # 기준 날개 면적 [m²]
L_REF = 2.40          # 전장 [m]
M_DRY = 25.0          # 건조 질량 [kg]
M_JP7 = 6.6           # 등유(JP-7) [kg]
M_PULSE = 3.4         # CH4/GOX 펄스 추진제 [kg]
M0 = M_DRY + M_JP7 + M_PULSE   # 35.0 kg
N_MAX = 3.0           # 하중배수 상한 (8장 3g 기동)
ALPHA_MIN, ALPHA_MAX = -2.0, 12.0   # aero_db_v0.1 격자 끝 [deg]
A_CAPTURE = 34.8e-4   # 흡입구 포착 면적 34.8 cm² (1~5장) — C′ 민감도 전용

# ---- 5장 미니 J58 · DMRJ 1D 모델 상수 ----
LHV = 43.0e6
ETA_B = 0.95
MDOT_REF = 0.5        # 기준 공기 유량 [kg/s] (5장 A1)
PI_C = 2.9
ETA_C = 0.78
TT4_MAX = 1140.0
ETA_T = 0.86
ETA_M = 0.99
PI_BCC = 0.95
ETA_N_CORE = 0.95
ETA_N_BYP = 0.95
PI_BYP = 0.94
TT7_AB = 1900.0
TT7_RAM = 2100.0
ETA_N_DMRJ = 0.96
PI_DMRJ = 0.80
TT7_DMRJ = 2150.0
T_LIM_CONT = 435.0
T_LIM_INT = 540.0
R_CSV = 0.002         # 둔두 반경 2 mm (8장 립 정점과 같은 값)
K_SUTTON = 1.83e-4    # Sutton–Graves 상수 (8장과 같은 값)
EPS_RAD = 0.85
SIGMA = 5.670374419e-8

HERE = os.path.dirname(os.path.abspath(__file__))

# ---- USSA1976 8개 층: (밑면 고도 [m], 밑면 T [K], 밑면 p [Pa], 온도 구배 [K/m]) ----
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


# ============================================================================ 대기 · 중력
def isa(h_m):
    """USSA1976 0~84.852 km — T[K], p[Pa], rho[kg/m³], a[m/s] (지오포텐셜 고도)."""
    h = max(0.0, min(h_m, 84852.0))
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
    hb, Tb, pb, L = ISA[-1]
    p = pb * math.exp(-G0 * (h - hb) / (R_AIR * Tb))
    T = Tb
    rho = p / (R_AIR * T)
    return T, p, rho, math.sqrt(GAMMA * R_AIR * T)


def grav(h_m):
    return G0 * (R_E / (R_E + h_m)) ** 2


# ============================================================================ 공력 DB (이중선형 보간)
class AeroDB:
    """aero_db_v0.1.csv — M·α 격자 이중선형 보간. 격자 밖은 외삽하지 않고 끝값 고정."""

    def __init__(self, path):
        rows = list(csv.DictReader(open(path, encoding="utf-8")))
        self.M = sorted({round(float(r["M"]), 3) for r in rows})
        self.A = sorted({float(r["alpha_deg"]) for r in rows})
        self.tab = {}
        for r in rows:
            k = (round(float(r["M"]), 3), float(r["alpha_deg"]))
            self.tab[k] = {f: float(r[f]) for f in ("C_L", "C_D_on", "C_D_off", "C_m", "L_over_D_on", "L_over_D_off")}
        self.rows = rows

    @staticmethod
    def _bracket(grid, v):
        if v <= grid[0]:
            return 0, 0, 0.0
        if v >= grid[-1]:
            return len(grid) - 1, len(grid) - 1, 0.0
        for i in range(len(grid) - 1):
            if v <= grid[i + 1]:
                t = (v - grid[i]) / (grid[i + 1] - grid[i])
                return i, i + 1, t

    def interp(self, M, alpha_deg, field):
        i0, i1, tM = self._bracket(self.M, M)
        j0, j1, tA = self._bracket(self.A, alpha_deg)

        def g(i, j):
            return self.tab[(self.M[i], self.A[j])][field]
        c00, c01, c10, c11 = g(i0, j0), g(i0, j1), g(i1, j0), g(i1, j1)
        c0 = c00 + (c01 - c00) * tA
        c1 = c10 + (c11 - c10) * tA
        return c0 + (c1 - c0) * tM

    def cl_alpha_per_rad(self, M):
        """M에서 받음각 기울기 dC_L/dα [1/rad] — DB의 α 0°→2° 구간에서."""
        dcl = self.interp(M, 2.0, "C_L") - self.interp(M, 0.0, "C_L")
        return dcl / math.radians(2.0)


# ============================================================================ 공기흡입 1D (5장과 같은 모델)
def beta_schedule(m):
    if m <= 0.8:
        return 0.0
    if m <= 2.0:
        return 0.45 * (m - 0.8) / 1.2
    if m <= 2.5:
        return 0.45 + (0.85 - 0.45) * (m - 2.0) / 0.5
    if m <= 3.0:
        return 0.85 * (3.0 - m) / 0.5
    return 0.0


def mode_of(m):
    if m < 0.8:
        return "1 RC 단독"
    if m <= 2.0:
        return "2 천이(터보+AB)"
    if m <= 2.5:
        return "3 고속(바이패스 램)"
    if m <= 3.0:
        return "3D DMRJ 인계"
    return "4 DMRJ 단독"


def airbreathing(m, h_m, capture_limit=False):
    """미니 J58 + DMRJ — 실제 (M, h) 대기에서 추력 [N]과 연료 유량 [kg/s]. 5장 1D 모델 그대로.
    capture_limit=True면 기준 유량을 min(0.5, ρ V A_capture)로 제한한다(C′ 민감도 전용)."""
    T, p, rho, a = isa(h_m)
    V = m * a
    T_t2 = T * (1.0 + 0.2 * m * m)
    p_t2 = p * (1.0 + 0.2 * m * m) ** (GAMMA / (GAMMA - 1.0))
    mdot_ref = MDOT_REF if not capture_limit else min(MDOT_REF, rho * V * A_CAPTURE)

    beta = beta_schedule(m)
    core_frac = (1.0 - beta) if m <= 2.5 else 0.0
    byp_frac = beta if m <= 3.0 else 0.0
    dmrj_frac = 0.0
    if 2.5 < m <= 3.0:
        dmrj_frac = (m - 2.5) / 0.5
    elif m > 3.0:
        dmrj_frac = 1.0

    F = 0.0
    ff = 0.0
    if core_frac > 0.0:
        T_t3 = T_t2 * (1.0 + (PI_C ** ((GAMMA - 1.0) / GAMMA) - 1.0) / ETA_C)
        T_t4 = TT4_MAX
        T_t5 = T_t4 - (T_t3 - T_t2) / ETA_M
        dT_isen = (T_t4 - T_t5) / ETA_T
        pi_t = (1.0 - dT_isen / T_t4) ** (-GAMMA / (GAMMA - 1.0))
        p_t5 = PI_BCC * PI_C / pi_t * p_t2
        npr = p_t5 / p
        T_e = T_t5 * (1.0 / npr) ** ((GAMMA - 1.0) / GAMMA)
        V_e = math.sqrt(max(0.0, 2.0 * CP * (T_t5 - T_e) * ETA_N_CORE))
        mc = mdot_ref * core_frac
        F += mc * (V_e - V)
        ff += mc * CP * (T_t4 - T_t3) / (LHV * ETA_B)
    if byp_frac > 0.0:
        T_t7 = TT7_AB if m <= 2.0 else TT7_RAM
        p_t7 = p_t2 * PI_BYP
        npr = p_t7 / p
        T_e = T_t7 * (1.0 / npr) ** ((GAMMA - 1.0) / GAMMA)
        V_e = math.sqrt(max(0.0, 2.0 * CP * (T_t7 - T_e) * ETA_N_BYP))
        mb = mdot_ref * byp_frac
        F += mb * (V_e - V)
        ff += mb * CP * (T_t7 - T_t2) / (LHV * ETA_B)
    if dmrj_frac > 0.0:
        p_t7 = p_t2 * PI_DMRJ
        npr = p_t7 / p
        T_e = TT7_DMRJ * (1.0 / npr) ** ((GAMMA - 1.0) / GAMMA)
        V_e = math.sqrt(max(0.0, 2.0 * CP * (TT7_DMRJ - T_e) * ETA_N_DMRJ))
        md = mdot_ref * dmrj_frac
        F += md * (V_e - V)
        ff += md * CP * (TT7_DMRJ - T_t2) / (LHV * ETA_B)
    return F, ff, T_t2


# ============================================================================ 시나리오 정의
# (M, h[km]) 고도 통로 — 구간 선형 보간
CORRIDOR_A = [(0.3, 1.8), (0.5, 3.0), (0.8, 5.0), (1.1, 6.5), (1.5, 10.0), (2.0, 14.0),
              (2.5, 18.0), (3.0, 21.0), (3.5, 22.5), (4.0, 24.0), (4.5, 25.5), (5.0, 26.5)]
CORRIDOR_B = [(0.3, 1.8), (0.5, 4.0), (0.8, 7.0), (1.0, 8.5), (1.1, 9.0), (1.2, 10.0),
              (1.5, 11.5), (2.0, 14.5), (2.5, 18.0), (3.0, 21.0), (3.5, 22.5), (4.0, 24.0),
              (4.5, 25.5), (5.0, 26.5)]
CORRIDOR_C = [(0.3, 1.8), (0.5, 4.0), (0.8, 12.0), (0.9, 18.0), (1.0, 19.0), (1.5, 20.5),
              (2.0, 21.5), (2.5, 22.5), (3.0, 24.5), (3.5, 26.5), (4.0, 28.5), (4.5, 30.5), (5.0, 32.5)]

SCENARIOS = [
    dict(key="a", name="A. 기준 6.5 km 통로 + 400 N CH4/GOX × 25 s", corridor=CORRIDOR_A,
         F_rock=400.0, Isp=300.0, m_pulse=M_PULSE, rocket_m_ign=0.80, gmax_deg=12.0, capture_limit=False, out_every=1.0),
    dict(key="b", name="B. 상향 8~10 km 통로 + 440 N RDE × 25 s", corridor=CORRIDOR_B,
         F_rock=440.0, Isp=330.0, m_pulse=M_PULSE, rocket_m_ign=0.80, gmax_deg=12.0, capture_limit=False, out_every=1.0),
    dict(key="c", name="C. 상향 통로 + 최적 풀업(19 km) + 580 N 펄스(19 s) → DMRJ 2.5→4.5", corridor=CORRIDOR_C,
         F_rock=580.0, Isp=330.0, m_pulse=M_PULSE, rocket_m_ign=1.00, gmax_deg=20.0, capture_limit=False, out_every=1.0),
    dict(key="c_capture", name="C′. C와 같되 포착 유량 한계(ṁ = min(0.5, ρVA)) — 민감도", corridor=CORRIDOR_C,
         F_rock=580.0, Isp=330.0, m_pulse=M_PULSE, rocket_m_ign=1.00, gmax_deg=20.0, capture_limit=True, out_every=5.0),
]

# 시작점: aero_db_v0.1 격자의 첫 머리 M 0.3 · 이륙 뒤 상승 출발점 1.8 km (이륙 활주·M<0.3은 이 장의 범위 밖)
X0, H0, V0_MACH, GAMMA0 = 0.0, 1800.0, 0.30, 0.0
DT = 0.25             # RK4 스텝 [s]
OUT_EVERY = 1.0       # CSV 기록 간격 기본값 [s] (시나리오별 out_every)
T_MAX = 4000.0
T_TRACK = 2500.0      # 통로 추종 거리 [m] — γ_cmd = atan((h*−h)/T_TRACK)
K_GAMMA = 0.20        # 1/s — γ̇ 명령 추종 이득
GDOT_MAX = math.radians(4.0)   # rad/s
GLIDE_GAMMA = math.radians(-8.0)   # 활공 비행경로각 명령


def corridor_h(corr, m):
    if m <= corr[0][0]:
        return corr[0][1] * 1000.0
    for i in range(len(corr) - 1):
        m0, h0 = corr[i]
        m1, h1 = corr[i + 1]
        if m <= m1:
            return (h0 + (h1 - h0) * (m - m0) / (m1 - m0)) * 1000.0
    return corr[-1][1] * 1000.0


def alpha_control(m, h, V, gam, T, q, M, g, gamma_cmd, db):
    """γ̇_cmd 추종 → C_L,req → α (α [−2°,12°] · n ≤ 3 제한)."""
    gdot_cmd = K_GAMMA * (gamma_cmd - gam)
    gdot_cmd = max(-GDOT_MAX, min(GDOT_MAX, gdot_cmd))
    L_req = m * V * (gdot_cmd + g * math.cos(gam) / V)
    cl_req = L_req / max(q * S_REF, 1e-6)
    cla = db.cl_alpha_per_rad(M)
    a_deg = math.degrees(cl_req / cla) if cla > 1e-6 else 0.0
    alpha = math.radians(max(ALPHA_MIN, min(ALPHA_MAX, a_deg)))
    L_req2 = L_req - T * math.sin(alpha)
    cl_req2 = L_req2 / max(q * S_REF, 1e-6)
    a_deg = math.degrees(cl_req2 / cla) if cla > 1e-6 else 0.0
    a_deg = max(ALPHA_MIN, min(ALPHA_MAX, a_deg))
    cl_nmax = N_MAX * m * g / max(q * S_REF, 1e-6)
    if cl_req2 > cl_nmax:
        a_deg = min(a_deg, math.degrees(cl_nmax / cla))
    return math.radians(a_deg)


def deriv(y, scn, db, flags):
    """RK4 미분 — y = [x, h, V, gamma, m_jp7, m_pulse]."""
    x, h, V, gam, m_jp7, m_pulse = y
    m = M_DRY + m_jp7 + m_pulse
    T_atm, p_atm, rho, a = isa(h)
    M = V / a
    q = 0.5 * rho * V * V

    T_air = 0.0
    ff_air = 0.0
    if m_jp7 > 1e-9 and V > 1.0:
        T_air, ff_air, _ = airbreathing(M, h, scn["capture_limit"])

    rocket_on = (m_pulse > 1e-9) and (M >= scn["rocket_m_ign"])
    T_rock = scn["F_rock"] if rocket_on else 0.0
    md_rock = scn["F_rock"] / (G0 * scn["Isp"]) if rocket_on else 0.0
    T = T_air + T_rock

    powered = (m_jp7 > 1e-9) or rocket_on
    g = grav(h)
    if powered:
        h_star = corridor_h(scn["corridor"], M)
        gam_cmd = math.atan2(h_star - h, T_TRACK)
        gmax = math.radians(scn["gmax_deg"])
        gam_cmd = max(-gmax, min(gmax, gam_cmd))
    else:
        gam_cmd = GLIDE_GAMMA
    alpha = alpha_control(m, h, V, gam, T, q, M, g, gam_cmd, db)
    flags["alpha"] = alpha
    a_deg = math.degrees(alpha)

    cl = db.interp(M, a_deg, "C_L")
    cd = db.interp(M, a_deg, "C_D_on" if T > 1e-6 else "C_D_off")
    L = q * S_REF * cl
    D = q * S_REF * cd

    dx = V * math.cos(gam)
    dh = V * math.sin(gam)
    dV = (T * math.cos(alpha) - D) / m - g * math.sin(gam)
    dgam = (T * math.sin(alpha) + L) / (m * max(V, 1.0)) - (g / max(V, 1.0)) * math.cos(gam)
    dm_jp7 = -ff_air if m_jp7 > 0 else 0.0
    dm_pulse = -md_rock if rocket_on else 0.0
    return [dx, dh, dV, dgam, dm_jp7, dm_pulse]


def rk4_step(y, dt, scn, db, flags):
    k1 = deriv(y, scn, db, flags)
    y2 = [y[i] + 0.5 * dt * k1[i] for i in range(6)]
    k2 = deriv(y2, scn, db, flags)
    y3 = [y[i] + 0.5 * dt * k2[i] for i in range(6)]
    k3 = deriv(y3, scn, db, flags)
    y4 = [y[i] + dt * k3[i] for i in range(6)]
    k4 = deriv(y4, scn, db, flags)
    return [y[i] + dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6)]


def sample(t, y, scn, db):
    """기록용 한 줄 — 상태와 힘·동압·열유속."""
    x, h, V, gam, m_jp7, m_pulse = y
    m = M_DRY + m_jp7 + m_pulse
    T_atm, p_atm, rho, a = isa(h)
    M = V / a
    q = 0.5 * rho * V * V
    T_air = 0.0
    ff_air = 0.0
    if m_jp7 > 1e-9 and V > 1.0:
        T_air, ff_air, T_t2 = airbreathing(M, h, scn["capture_limit"])
    rocket_on = (m_pulse > 1e-9) and (M >= scn["rocket_m_ign"])
    T_rock = scn["F_rock"] if rocket_on else 0.0
    T = T_air + T_rock
    flags = {"alpha": 0.0}
    d = deriv(y, scn, db, flags)
    alpha = math.degrees(flags["alpha"])
    cl = db.interp(M, alpha, "C_L")
    cd_on = db.interp(M, alpha, "C_D_on")
    cd_off = db.interp(M, alpha, "C_D_off")
    cd = cd_on if T > 1e-6 else cd_off
    L = q * S_REF * cl
    D = q * S_REF * cd
    q_w = K_SUTTON * math.sqrt(rho / R_CSV) * V ** 3 if V > 1.0 else 0.0
    T0 = T_atm * (1.0 + 0.2 * M * M)
    T_rad = (q_w / (EPS_RAD * SIGMA)) ** 0.25 if q_w > 0 else 0.0
    if rocket_on:
        phase = "rocket"
    elif T_air > 1e-6:
        phase = mode_of(M)
    else:
        phase = "glide"
    return dict(t=t, x=x, h=h, V=V, M=M, gamma_deg=math.degrees(gam), alpha_deg=alpha, q_kPa=q / 1000.0,
                m=m, m_jp7=m_jp7, m_pulse=m_pulse, T_N=T, T_air_N=T_air, T_rock_N=T_rock, D_N=D, L_N=L,
                CL=cl, CD=cd, q_w_MWm2=q_w / 1e6, T0_K=T0, T_rad_K=T_rad, rocket_on=int(rocket_on), phase=phase)


def simulate(scn, db):
    T_atm, p_atm, rho, a0 = isa(H0)
    y = [X0, H0, V0_MACH * a0, math.radians(GAMMA0), M_JP7, scn["m_pulse"]]
    flags = {"alpha": 0.0}
    t = 0.0
    rows = [sample(t, y, scn, db)]
    next_out = scn.get("out_every", OUT_EVERY)
    apex_h = H0; apex_t = 0.0
    t_rock_start = None; t_rock_end = None; t_fuelout = None; x_fuelout = None
    M_max = 0.0; t_maxM = 0.0; h_at_maxM = 0.0
    q_max = 0.0; t_qmax = 0.0; M_at_qmax = 0.0; h_at_qmax = 0.0
    qw_max = 0.0; t_qwmax = 0.0; M_at_qwmax = 0.0; h_at_qwmax = 0.0
    T0_max = 0.0; t_T0max = 0.0
    dv_rocket = 0.0; dv_air = 0.0; dv_drag = 0.0
    passed = {}
    keys_m = [("sub08", 0.8), ("mach1", 1.0), ("mach15", 1.5), ("mach20", 2.0), ("mach25", 2.5),
              ("mach30", 3.0), ("mach35", 3.5), ("mach40", 4.0), ("mach45", 4.5), ("mach50", 5.0)]
    while t < T_MAX:
        y = rk4_step(y, DT, scn, db, flags)
        t += DT
        x, h, V, gam, m_jp7, m_pulse = y
        m = M_DRY + m_jp7 + m_pulse
        T_atm, p_atm, rho, a0 = isa(h)
        M = V / a0
        q = 0.5 * rho * V * V
        T_air_ = 0.0
        if m_jp7 > 1e-9 and V > 1.0:
            T_air_, _, _ = airbreathing(M, h, scn["capture_limit"])
        ron = (m_pulse > 1e-9) and (M >= scn["rocket_m_ign"])
        Tr = scn["F_rock"] if ron else 0.0
        if ron and t_rock_start is None:
            t_rock_start = t
        if t_rock_start is not None and t_rock_end is None and m_pulse <= 1e-9:
            t_rock_end = t
        dv_rocket += (Tr / m) * DT
        dv_air += (T_air_ / m) * DT
        cd_now = db.interp(M, math.degrees(flags["alpha"]), "C_D_on" if (T_air_ + Tr) > 1e-6 else "C_D_off")
        dv_drag += (q * S_REF * cd_now / m) * DT
        if h > apex_h:
            apex_h = h; apex_t = t
        if M > M_max:
            M_max = M; t_maxM = t; h_at_maxM = h
        if q > q_max:
            q_max = q; t_qmax = t; M_at_qmax = M; h_at_qmax = h
        qw = K_SUTTON * math.sqrt(rho / R_CSV) * V ** 3
        if qw > qw_max:
            qw_max = qw; t_qwmax = t; M_at_qwmax = M; h_at_qwmax = h
        T0 = T_atm * (1.0 + 0.2 * M * M)
        if T0 > T0_max:
            T0_max = T0; t_T0max = t
        for mk, mv in keys_m:
            if mk not in passed and M >= mv:
                passed[mk] = (t, x, h, V)
        if t_fuelout is None and m_jp7 <= 1e-9 and m_pulse <= 1e-9:
            t_fuelout = t; x_fuelout = x
        if t >= next_out:
            rows.append(sample(t, y, scn, db))
            next_out += scn.get("out_every", OUT_EVERY)
        if h <= 0.0 and t > 5.0:
            rows.append(dict(sample(t, y, scn, db), h=0.0))
            break

    apex_row = max(rows, key=lambda r: r["h"])
    summary = dict(
        scenario=scn["name"], key=scn["key"],
        F_rock_N=scn["F_rock"], Isp_s=scn["Isp"],
        M_max=round(M_max, 3), t_at_Mmax=round(t_maxM, 1), h_at_Mmax=round(h_at_maxM / 1000.0, 2),
        h_max_km=round(apex_h / 1000.0, 2), t_at_hmax=round(apex_t, 1), x_apex_km=round(apex_row["x"] / 1000.0, 1),
        q_max_kPa=round(q_max / 1000.0, 2), t_at_qmax=round(t_qmax, 1), M_at_qmax=round(M_at_qmax, 2), h_at_qmax=round(h_at_qmax / 1000.0, 2),
        qw_max_MWm2=round(qw_max / 1e6, 3), t_at_qwmax=round(t_qwmax, 1), M_at_qwmax=round(M_at_qwmax, 2), h_at_qwmax=round(h_at_qwmax / 1000.0, 2),
        T0_max_K=round(T0_max, 1), t_at_T0max=round(t_T0max, 1),
        t_total_s=round(t, 1), x_total_km=round(rows[-1]["x"] / 1000.0, 1),
        t_rock_start=round(t_rock_start, 1) if t_rock_start else None,
        t_rock_end=round(t_rock_end, 1) if t_rock_end else None,
        t_fuelout=round(t_fuelout, 1) if t_fuelout else None,
        x_fuelout_km=round(x_fuelout / 1000.0, 1) if x_fuelout is not None else None,
        m_jp7_end=round(rows[-1]["m_jp7"], 2), m_pulse_end=round(rows[-1]["m_pulse"], 2),
        m_end=round(rows[-1]["m"], 2),
        dv_rocket_ms=round(dv_rocket, 1), dv_air_ms=round(dv_air, 1), dv_drag_ms=round(dv_drag, 1),
        passed=passed, rows=rows,
    )
    return summary


def main():
    db = AeroDB(os.path.join(HERE, "aero_db_v0.1.csv"))
    out_dir = os.path.join(HERE, "dl")
    os.makedirs(out_dir, exist_ok=True)
    keys = ["t", "x", "h", "V", "M", "gamma_deg", "alpha_deg", "q_kPa", "m", "m_jp7", "m_pulse",
            "T_N", "T_air_N", "T_rock_N", "D_N", "L_N", "CL", "CD", "q_w_MWm2", "T0_K", "T_rad_K", "rocket_on", "phase"]
    nd = dict(t=1, x=0, h=0, V=1, M=3, gamma_deg=2, alpha_deg=2, q_kPa=2, m=2, m_jp7=2, m_pulse=2,
              T_N=1, T_air_N=1, T_rock_N=1, D_N=1, L_N=1, CL=4, CD=4, q_w_MWm2=4, T0_K=1, T_rad_K=0, rocket_on=0)
    summ = []
    for scn in SCENARIOS:
        s = simulate(scn, db)
        rows = s.pop("rows")
        passed = s.pop("passed")
        fn = os.path.join(out_dir, "traj_3dof_scenario_%s.csv" % scn["key"])
        with open(fn, "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(keys)
            for r in rows:
                w.writerow([round(r[k], nd[k]) if k in nd else r[k] for k in keys])
        s["passed"] = "; ".join("%s %.1fs %.1fkm x%.1fkm" % (k, v[0], v[2] / 1000.0, v[1] / 1000.0) for k, v in passed.items())
        summ.append(s)
        print("== %s" % scn["name"])
        print("   M_max %.3f @ %.1fs h %.2f km | h_max %.2f km @ %.1fs (x %.1f km) | q_max %.2f kPa (M %.2f h %.2f) | qw_max %.3f MW/m² (M %.2f h %.2f) | T0max %.1f K" % (
            s["M_max"], s["t_at_Mmax"], s["h_at_Mmax"], s["h_max_km"], s["t_at_hmax"], s["x_apex_km"],
            s["q_max_kPa"], s["M_at_qmax"], s["h_at_qmax"], s["qw_max_MWm2"], s["M_at_qwmax"], s["h_at_qwmax"], s["T0_max_K"]))
        print("   로켓 %.1f→%.1f s | 전 추진제 소진 %.1f s (x %.1f km) | 총 %.1f s · x_total %.1f km | JP-7 %.2f · pulse %.2f kg" % (
            s["t_rock_start"] or -1, s["t_rock_end"] or -1, s["t_fuelout"] or -1, s["x_fuelout_km"] or -1,
            s["t_total_s"], s["x_total_km"], s["m_jp7_end"], s["m_pulse_end"]))
        print("   ΔV 몫: 로켓 %.0f · 공기흡입 %.0f · 항력 %.0f m/s | 통과점: %s" % (s["dv_rocket_ms"], s["dv_air_ms"], s["dv_drag_ms"], s["passed"]))
    if summ:
        sk = list(summ[0].keys())
        with open(os.path.join(out_dir, "traj_3dof_summary.csv"), "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=sk)
            w.writeheader()
            for s in summ:
                w.writerow(s)


if __name__ == "__main__":
    main()
