#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
traj_3dof_ch2.py — ★ 챌린지 11장(초안) [챌린지 2-2] 단일기체 TRBCC — 진짜 3-DOF 궤적 검증
================================================================================================
10장(2-1)이 닫은 설계점(challenge2_baseline.json)을 **한 글자도 바꾸지 않고** 그대로 읽어,
RK4 3-DOF(점질량 · 수직면)로 궤적을 적분해 「h ≥ 60 km · M ≥ 10.0」을 실제로 검증한다.

읽는 입력 (같은 폴더)
  · challenge2_baseline.json  — 기체(480 kg · L 4.463 m · S_ref 1.0375 m² · A_cap 0.14372 m² · A_core 0.02177 m²),
                                 엔진 상수(π_c 5.0 · T_t4 1,250 K · 애프터버너 1,950 K · DMRJ 2,500 K …),
                                 통로(터보 M 0.3~2.5 · DMRJ q 30 kPa · 로켓 V–h 직선), 질량 모델, 스로틀 정책(a_t 5.0 · a_d 6.0 m/s²)
  · aero_db_v0.1.csv          — 8장 공력표(112행 · M 10점 × α 8점). 10장의 aero_db_v0.2 규칙(기하 스케일 + M>5 확장)을 그대로 적용.

3-DOF 운동방정식 (점질량, 수직면)
  dx/dt  = V cosγ
  dh/dt  = V sinγ
  dV/dt  = (T cosα − D)/m − g(h) sinγ
  dγ/dt  = (T sinα + L)/(m V) − (g(h)/V) cosγ
  dm/dt  = −ṁ  (JP-7: 엔진 1D 연료 유량 · 로켓 추진제: F_rock/(g0·Isp))
  L = q S_ref C_L(M, α),  D = q S_ref C_D(M, α)  (aero_db_v0.2)

추력 (10장 trbcc_closed_sizing.py 와 같은 상수 · 매 순간 실제 대기)
  · 포착 유량  ṁ_air = η_cap · ρ(h) · V · A_cap          (0.5 kg/s 고정 없음)
  · AB 터보젯  M < 2.5 : 코어(ṁ_core = min(ṁ_air, η_cap ρ V A_core)) + 바이패스 + 공용 애프터버너.
               스로틀 θ(0~1)로 T_t7 = T_t6 + θ(1,950 − T_t6), 목표 가속도 a_t 5.0 m/s² (부족하면 최대)
  · DMRJ       M 2.5~6.0 : 공기 전량을 하단 덕트로, T_t7,max 2,500 K, 목표 가속도 a_d 6.0 m/s²
  · 상단 로켓  M 6.0~10.0 : F_rock 4,800 N 일정 · Isp 330 s · 몸체축(α) 분사 · 목표 M 10.0에 도달하면 컷오프
  · 무추력 정점 → 재진입 활공 → 낙하산 회수 (연장 적분): 정점 뒤 α = 0(RCS 자세, q < 2 kPa 구간)로 낙하,
               q ≥ 2 kPa에서 공력 유도(γ → −8°, 하중배수 ≤ 3 g)로 활공, M ≤ 1.0에서 드로그(CdA 4 m², 10 s 제곱 램프 0.03→4) ·
               h ≤ 1.0 km에서 메인(CdA 55 m², 4 s 제곱 램프 0.5→55) → 착지 h = 0.

유도 (10장의 1-D 통로를 그대로 추종)
  · 목표 고도 h*(M) 또는 h*(V), 기울기 되먹임 + 거리 되먹임: γ_cmd = atan( dh*/dt / V + (h*−h)/T_TRACK )
  · γ̇_cmd = K(γ_cmd − γ) → 필요 양력 L_req → C_L,req → α (aero_db 역보간, α ∈ [−2°, +12°], n ≤ 3 g)
  · 양력이 모자라면(α 12° 포화) α = 12°로 두고 궤적을 그대로 적분한다 — 3-DOF의 정직한 차이다.
  · 둔두 정체점 열유속 q_w = K √(ρ/R_n) V³ (Sutton–Graves, K 1.83×10⁻⁴, R_n 2 mm — 8·9·10장과 같은 값)
    복사 평형 T_rad = (q_w/(ε σ))^(1/4), ε 0.85

시나리오
  baseline            480 kg · JP-7 87.47 kg · RP 148.97 kg · F_rock 4,800 N · Isp 330 s  (10장 기준선 그대로, 연장 적분 포함)
  rde435              RDE 상단 435 kg · JP-7 78.0 kg · RP 125.9 kg · F_rock 4,350 N · Isp 363 s (+10 %) — 연료 −45 kg
  rde480              같은 480 kg에 Isp만 363 s (+10 %) — RDE 이득만 따로 본 경우
  closed_tvc_rp116    닫힌 해 A — 480 kg + 로켓 TVC ±8° + RP 172.8 kg (M0 503.8 kg)
  closed_rde480_tvc   닫힌 해 B — 480 kg + 로켓 TVC ±8° + RDE Isp 363 s
  sens_*              JP-7 ±10 %, RP ±10 %, Isp ±5 %, C_D ±10 % 토네이도 민감도 (기준선 바탕, TVC 없음)

TVC (닫힌 해에만): 추력 방향을 몸체축 받음각 α 위로 δ(≤ ±8°) 더 기울여 수직력 T sin(α+δ)를 보탠다.
   기준선(개조 없음)은 δ = 0 — 정직한 실패를 그대로 보여 준다.

출력 (같은 폴더 dl/)
  · traj_3dof_ch2_baseline.csv — 기준선 1 s 이력(상승 → 정점 → 재진입 → 착지)
  · traj_3dof_ch2_rde.csv      — RDE 상단(435 kg) 1 s 이력
  · traj_3dof_ch2_summary.csv  — 시나리오·민감도 요약

실행: python3 traj_3dof_ch2.py   (표준 라이브러리만 사용 · numpy 불필요)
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
SIGMA = 5.670374419e-8
EPS_RAD = 0.85
R_NOSE = 0.002            # 둔두 반경 2 mm (8·9·10장)
K_SUTTON = 1.83e-4        # Sutton–Graves 상수

# ---- 유도·회수 상수 ----
X0, H0, M0_START, GAMMA0 = 0.0, 2000.0, 0.30, 0.0
DT = 0.25                 # RK4 스텝 [s]
T_TRACK = 2500.0          # 통로 추종 거리 [m]
T_TRACK_R = 3000.0        # 로켓 구간 통로 추종 거리 [m]
K_GAMMA = 0.20            # 1/s — γ̇ 명령 추종 이득
GDOT_MAX = math.radians(4.0)
N_MAX = 3.0               # 하중배수 상한 (8장 3 g 기동)
ALPHA_MIN, ALPHA_MAX = -2.0, 12.0
GLIDE_GAMMA = math.radians(-8.0)   # 재진입 활공 비행경로각 [rad]
Q_AERO = 2000.0           # 공력 조종이 유효한 최소 동압 [Pa] (아래는 RCS 자세)
TVC_MAX_DEG = 8.0         # 상단 로켓 추력 편향(gimbal) 상한 ±8° — 닫힌 해(2-2A)에서만 쓴다
H_DROGUE_MAX = 12000.0    # 드로그 전개 상한 고도 (M ≤ 1.0에서 전개) [m]
H_MAIN = 1000.0           # 메인 낙하산 [m]
CDA_DROGUE = 4.0          # 드로그 항력 면적 [m²] (전개 10 s 제곱 램프: 0.03 → 4.0 — 파일럿→드로그 단계 전개)
CDA_MAIN = 55.0           # 메인 항력 면적 [m²] (전개 4 s 제곱 램프: 0.5 → 55 — 슬라이더 전개)
CDA_DROGUE0, T_DROGUE_RAMP = 0.03, 10.0
CDA_MAIN0, T_MAIN_RAMP = 0.5, 4.0
T_MAX = 4200.0

HERE = os.path.dirname(os.path.abspath(__file__))
DL = os.path.join(HERE, "dl")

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


def isa(h_m):
    """USSA1976 0~84.852 km — T[K], p[Pa], rho[kg/m³], a[m/s]."""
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
    hb, Tb, pb, _ = ISA[-1]
    p = pb * math.exp(-G0 * (h - hb) / (R_AIR * Tb))
    T = Tb
    rho = p / (R_AIR * T)
    return T, p, rho, math.sqrt(GAMMA * R_AIR * T)


def p_to_h(p_target):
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


# ============================================================================ 입력
BASE_JSON = os.path.join(HERE, "challenge2_baseline.json")


def load_cfg():
    return json.load(open(BASE_JSON, encoding="utf-8"))


# ============================================================================ 공력 (aero_db_v0.2)
class AeroV02:
    """aero_db_v0.1.csv + 10장 v0.2 규칙(기하 스케일 · M>5 확장) · α 격자 역보간."""

    def __init__(self, path, L_ref, eng_cd_scale=1.0):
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
        self.L_ref = L_ref
        self.cf5 = 0.074 * (rho5 * (5.0 * a5) * self.L_ref / mu5) ** -0.2
        self.cd_scale = eng_cd_scale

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
        h = 30000.0 + 7500.0 * (M - 6.0)
        T, p, rho, a = isa(h)
        V = M * a
        mu = 1.458e-6 * T ** 1.5 / (T + 110.4)
        Re = rho * V * self.L_ref / mu
        cf = 0.074 * max(Re, 1.0e4) ** -0.2
        return cf / self.cf5

    def CD(self, M, a):
        if M <= 5.0:
            cd = self._v01(M, a, self.cd)
        else:
            cd5 = self._v01(5.0, a, self.cd)
            wave = max(0.0, cd5 - 0.0225)
            cd = wave + 0.0065 + 0.016 * self.skin_ratio(M)
        return cd * self.cd_scale

    def alpha_for_CL(self, M, cl_req):
        """α [deg] ∈ [−2, 12] — C_L(M, α) = cl_req 역보간 (단조 구간, 이분법)."""
        lo, hi = ALPHA_MIN, ALPHA_MAX
        f_lo = self.CL(M, lo) - cl_req
        f_hi = self.CL(M, hi) - cl_req
        if f_lo >= 0.0:
            return lo
        if f_hi <= 0.0:
            return hi
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            if self.CL(M, mid) - cl_req < 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)


# ============================================================================ 엔진 (10장과 같은 상수)
class Engine:
    def __init__(self, ej):
        self.e = ej
        self.eta_cap = ej["eta_cap"]
        self.PI_C = ej["PI_C"]
        self.ETA_C = ej["ETA_C"]
        self.T_T4 = ej["T_T4"]
        self.ETA_T = ej["ETA_T"]
        self.ETA_M = ej["ETA_M"]
        self.PI_BCC = ej["PI_BCC"]
        self.PI_BYP = ej["PI_BYP"]
        self.PI_AB = ej["PI_AB"]
        self.TT7_AB = ej["TT7_AB"]
        self.ETA_B_CORE = ej["ETA_B_CORE"]
        self.PI_DMRJ = ej["PI_DMRJ"]
        self.TT7_DMRJ = ej["TT7_DMRJ"]
        self.F_STOICH = ej["F_STOICH"]
        self.ETA_N = ej["ETA_N"]
        self.ETA_B = ej["ETA_B"]
        self.T_T3_LIM = ej["T_T3_LIM"]

    @staticmethod
    def pi_d_turbo(M):
        if M <= 1.0:
            return 0.98
        return max(0.25, 1.0 - 0.075 * (M - 1.0) ** 1.35)

    @staticmethod
    def pi_d_ram(M):
        return max(0.42, 0.92 - 0.085 * (M - 2.5))

    def turbo_state(self, M, h, A_cap, A_core):
        T, p, rho, a = isa(h)
        V = M * a
        Tt2 = T * (1.0 + 0.2 * M * M)
        pt2 = p * (1.0 + 0.2 * M * M) ** 3.5 * self.pi_d_turbo(M)
        mdot_tot = self.eta_cap * rho * V * A_cap
        mdot_core = min(mdot_tot, self.eta_cap * rho * V * A_core)
        Tt3 = Tt2 * (1.0 + (self.PI_C ** ((GAMMA - 1.0) / GAMMA) - 1.0) / self.ETA_C)
        Tt5 = self.T_T4 - (Tt3 - Tt2) / self.ETA_M
        pit = (1.0 - (self.T_T4 - Tt5) / (self.ETA_T * self.T_T4)) ** (-GAMMA / (GAMMA - 1.0))
        pt5 = self.PI_BCC * self.PI_C / pit * pt2
        fc = CP * (self.T_T4 - Tt3) / (LHV_JP7 * self.ETA_B_CORE)
        m_ex = mdot_core * (1.0 + fc)
        m_byp = mdot_tot - mdot_core
        mmix = m_ex + m_byp
        Tt6 = (m_ex * Tt5 + m_byp * Tt2) / max(mmix, 1e-9)
        pt6 = (m_ex * pt5 + m_byp * self.PI_BYP * pt2) / max(mmix, 1e-9)
        return dict(T=T, p=p, rho=rho, a=a, V=V, Tt2=Tt2, pt2=pt2, mdot_tot=mdot_tot,
                    mdot_core=mdot_core, Tt3=Tt3, Tt5=Tt5, pt5=pt5, fc=fc, mmix=mmix,
                    Tt6=Tt6, pt6=pt6)

    def turbo_thrust(self, st, thr, lhv):
        Tt7 = st["Tt6"] + thr * (self.TT7_AB - st["Tt6"])
        f = CP * (Tt7 - st["Tt6"]) / (lhv * self.ETA_B)
        pt7 = self.PI_AB * st["pt6"]
        npr = max(pt7 / max(st["p"], 1e-6), 1.0001)
        Te = Tt7 / npr ** ((GAMMA - 1.0) / GAMMA)
        Ve = math.sqrt(max(0.0, 2.0 * CP * (Tt7 - Te) * self.ETA_N))
        F = st["mmix"] * (1.0 + f) * Ve - st["mdot_tot"] * st["V"]
        ff = st["mdot_core"] * st["fc"] + st["mmix"] * f
        return F, ff, Ve

    def dmrj_state(self, M, h, A_cap):
        T, p, rho, a = isa(h)
        V = M * a
        Tt2 = T * (1.0 + 0.2 * M * M)
        pt2 = p * (1.0 + 0.2 * M * M) ** 3.5 * self.pi_d_ram(M)
        mdot = self.eta_cap * rho * V * A_cap
        return dict(T=T, p=p, rho=rho, a=a, V=V, Tt2=Tt2, pt2=pt2, mdot=mdot)

    def dmrj_thrust(self, st, thr, lhv):
        Tt7 = st["Tt2"] + thr * (self.TT7_DMRJ - st["Tt2"])
        f = CP * (Tt7 - st["Tt2"]) / (lhv * self.ETA_B)
        f = min(f, self.F_STOICH)
        pt7 = self.PI_DMRJ * st["pt2"]
        npr = max(pt7 / max(st["p"], 1e-6), 1.0001)
        Te = Tt7 / npr ** ((GAMMA - 1.0) / GAMMA)
        Ve = math.sqrt(max(0.0, 2.0 * CP * (Tt7 - Te) * self.ETA_N))
        F = st["mdot"] * (1.0 + f) * Ve - st["mdot"] * st["V"]
        return F, st["mdot"] * f, Ve

    def solve_throttle(self, st, dmrj, lhv, T_req):
        fn = self.dmrj_thrust if dmrj else self.turbo_thrust
        F1, ff1, _ = fn(st, 1.0, lhv)
        if T_req >= F1:
            return 1.0, F1, ff1
        F0, ff0, _ = fn(st, 0.0, lhv)
        if T_req <= F0:
            return 0.0, F0, ff0
        lo, hi = 0.0, 1.0
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            Fm, _, _ = fn(st, mid, lhv)
            if Fm < T_req:
                lo = mid
            else:
                hi = mid
        th = 0.5 * (lo + hi)
        F, ff, _ = fn(st, th, lhv)
        return th, F, ff


LHV_JP7 = 43.0e6
ENG = None          # main()에서 JSON으로 채운다


# ============================================================================ 통로 (JSON을 그대로 읽는다)
class Corridors:
    def __init__(self, cj, M_hand, M_target, h_target):
        self.turbo = cj["turbo_points_M_hkm"]
        self.q_dmrj = cj["dmrj_q_Pa"]
        self.M_hand = M_hand
        self.M_target = M_target
        self.h_target = h_target
        self.h_hand = self.dmrj_h(M_hand)
        self.V_ign = M_hand * isa(self.h_hand)[3]
        self.V_end = M_target * isa(h_target)[3]
        self.slope = (h_target - self.h_hand) / (self.V_end - self.V_ign)

    def turbo_h(self, M):
        p = self.turbo
        if M <= p[0][0]:
            return p[0][1] * 1000.0
        for i in range(len(p) - 1):
            m0, h0 = p[i]
            m1, h1 = p[i + 1]
            if M <= m1:
                return (h0 + (h1 - h0) * (M - m0) / (m1 - m0)) * 1000.0
        return p[-1][1] * 1000.0

    def dmrj_h(self, M):
        p = 2.0 * self.q_dmrj / (GAMMA * M * M)
        return p_to_h(p)

    def rocket_h(self, V):
        return self.h_hand + self.slope * (V - self.V_ign)


# ============================================================================ 시나리오
def make_scenarios(base):
    v = base["vehicle"]
    sc = []
    sc.append(dict(key="baseline", name="기준선 · 480 kg · Isp 330 s (+ 재진입 회수 연장)",
                   M0=v["M0_kg"], dry=v["dry_kg"], jp7=v["jp7_load_kg"], rp=v["rp_load_kg"],
                   F_rock=v["F_rock_N"], Isp=v["Isp_s"], A_cap=v["A_cap_m2"], A_core=v["A_core_m2"],
                   L=v["L_m"], S_ref=v["S_ref_m2"], S_wet=v["S_wet_m2"], extended=True,
                   a_t=base["corridors"]["throttle_targets_mps2"]["turbo"],
                   a_d=base["corridors"]["throttle_targets_mps2"]["dmrj"],
                   cd_scale=1.0, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0, cutoff_M=base["target"]["M_max"], tvc=False))
    # RDE 상단 435 kg — 10장 fuel_compare.hybrid_rde (trbcc_closed_sizing.csv fuel_hybrid_rde 행)
    m0 = 435.0
    L = 4.2 * (m0 / 400.0) ** (1.0 / 3.0)
    S_ref = 0.30 * (L / 2.4) ** 2
    S_wet = 1.95 * (L / 2.4) ** 2
    sc.append(dict(key="rde435", name="RDE 상단 · 435 kg · Isp 363 s (+10 %)",
                   M0=m0, dry=222.1, jp7=78.0, rp=125.9, F_rock=4350.0, Isp=363.0,
                   A_cap=0.1367, A_core=v["A_core_m2"], L=L, S_ref=S_ref, S_wet=S_wet, extended=True,
                   a_t=5.0, a_d=6.0, cd_scale=1.0, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0, cutoff_M=10.0, tvc=False))
    # RDE 상단 — 같은 480 kg에 Isp만 +10 %
    sc.append(dict(key="rde480", name="RDE 상단 · 같은 480 kg · Isp 363 s (+10 %)",
                   M0=v["M0_kg"], dry=v["dry_kg"], jp7=v["jp7_load_kg"], rp=v["rp_load_kg"],
                   F_rock=v["F_rock_N"], Isp=363.0, A_cap=v["A_cap_m2"], A_core=v["A_core_m2"],
                   L=v["L_m"], S_ref=v["S_ref_m2"], S_wet=v["S_wet_m2"], extended=True,
                   a_t=5.0, a_d=6.0, cd_scale=1.0, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0, cutoff_M=10.0, tvc=False))
    # 닫힌 해(2-2A) — 상단 로켓 TVC ±8° + RP 172.8 kg (M0 503.8 kg) / 또는 TVC + RDE Isp 363 s (480 kg 그대로)
    for key, name, kw in [
        ("closed_tvc_rp116", "닫힌 해 A · 480 kg + 로켓 TVC ±8° + RP 172.8 kg (M0 503.8 kg)", dict(tvc=True, rp_scale=1.16)),
        ("closed_rde480_tvc", "닫힌 해 B · 480 kg + 로켓 TVC ±8° + RDE Isp 363 s", dict(tvc=True, isp_scale=1.10)),
    ]:
        d = dict(key=key, name=name, M0=v["M0_kg"], dry=v["dry_kg"], jp7=v["jp7_load_kg"], rp=v["rp_load_kg"],
                 F_rock=v["F_rock_N"], Isp=v["Isp_s"], A_cap=v["A_cap_m2"], A_core=v["A_core_m2"],
                 L=v["L_m"], S_ref=v["S_ref_m2"], S_wet=v["S_wet_m2"], extended=True,
                 a_t=5.0, a_d=6.0, cd_scale=1.0, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0, cutoff_M=10.0, tvc=False)
        d.update(kw)
        sc.append(d)
    # 민감도 (±10 % · ±5 %) — 기준선 바탕, 상승+정점까지만
    for key, name, kw in [
        ("sens_fuel_p10", "민감도 · JP-7 +10 %", dict(jp7_scale=1.10)),
        ("sens_fuel_m10", "민감도 · JP-7 −10 %", dict(jp7_scale=0.90)),
        ("sens_rp_p10", "민감도 · 로켓 추진제 +10 %", dict(rp_scale=1.10)),
        ("sens_rp_m10", "민감도 · 로켓 추진제 −10 %", dict(rp_scale=0.90)),
        ("sens_isp_p5", "민감도 · Isp +5 % (330 → 346.5 s)", dict(isp_scale=1.05)),
        ("sens_isp_m5", "민감도 · Isp −5 % (330 → 313.5 s)", dict(isp_scale=0.95)),
        ("sens_cd_p10", "민감도 · C_D +10 %", dict(cd_scale=1.10)),
        ("sens_cd_m10", "민감도 · C_D −10 %", dict(cd_scale=0.90)),
    ]:
        d = dict(key=key, name=name, M0=v["M0_kg"], dry=v["dry_kg"], jp7=v["jp7_load_kg"], rp=v["rp_load_kg"],
                 F_rock=v["F_rock_N"], Isp=v["Isp_s"], A_cap=v["A_cap_m2"], A_core=v["A_core_m2"],
                 L=v["L_m"], S_ref=v["S_ref_m2"], S_wet=v["S_wet_m2"], extended=False,
                 a_t=5.0, a_d=6.0, cd_scale=1.0, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0, cutoff_M=10.0, tvc=False)
        d.update(kw)
        sc.append(d)
    return sc


# ============================================================================ 궤적 적분
STAGE_NAMES = {0: "AB 터보젯", 1: "DMRJ", 2: "로켓", 3: "무추력 정점", 4: "재진입 활공", 5: "드로그 낙하산", 6: "메인 낙하산"}


class Sim:
    def __init__(self, sc, base, aero):
        self.sc = sc
        self.aero = aero
        self.corr = Corridors(base["corridors"], sc.get("M_hand", base["target"]["M_hand"]), base["target"]["M_max"], base["target"]["h_min_m"])
        self.dmrj_mode = sc.get("dmrj_mode", "model")
        self.dmrj_isp_cap = sc.get("dmrj_isp_cap", 1500.0)
        self.dmrj_isp_scale = sc.get("dmrj_isp_scale", 1.0)
        self.dmrj_lit = sc.get("dmrj_lit", [(2.5, 1300.0), (3.5, 1300.0), (4.5, 1250.0), (5.0, 1100.0), (5.5, 900.0), (6.0, 850.0), (6.5, 800.0), (7.0, 750.0)])
        self.jp7_load = sc["jp7"] * sc["jp7_scale"]
        self.rp_load = sc["rp"] * sc["rp_scale"]
        # 비추진제 질량 = M0 − 장입 연료 (건조 + 예비 + 성장 여유). 민감도에서는 이 값이 고정이고 장입량만 변한다.
        self.base_mass = sc["M0"] - sc["jp7"] - sc["rp"]
        self.M0_actual = self.base_mass + self.jp7_load + self.rp_load
        self.Isp = sc["Isp"] * sc["isp_scale"]
        self.a_t = sc["a_t"]
        self.a_d = sc["a_d"]
        self.mdot_rock = sc["F_rock"] / (G0 * self.Isp)
        self.t_now = 0.0
        self.t_drogue = None
        self.t_main = None

    # ---- 통로 목표 고도와 기울기 ----
    def corridor(self, stage, M, V):
        c = self.corr
        if stage == 0:
            h = c.turbo_h(M)
            d = 0.004
            Mlo = max(0.30, M - d)
            Mhi = min(2.5, M + d)
            dhdM = (c.turbo_h(Mhi) - c.turbo_h(Mlo)) / (Mhi - Mlo)
            return h, dhdM / isa(h)[3]
        if stage == 1:
            h = c.dmrj_h(M)
            d = 0.004
            dhdM = (c.dmrj_h(M + d) - c.dmrj_h(M - d)) / (2.0 * d)
            return h, dhdM / isa(h)[3]
        if stage == 2:
            return c.rocket_h(V), c.slope
        return 0.0, 0.0

    def guidance(self, stage, M, h, V, gam, T, q, m, g):
        """반환 (alpha[rad], gamma_cmd, flags)."""
        c = self.corr
        fl = {}
        if stage in (0, 1, 2):
            hstar, dhdV = self.corridor(stage, M, V)
            if stage == 0:
                tt = T_TRACK
            elif stage == 1:
                tt = T_TRACK
            else:
                tt = T_TRACK_R
            d_est = q * self.sc["S_ref"] * self.aero.CD(min(M, 12.0), 2.0)
            a_net = (T * math.cos(math.radians(2.0)) - d_est) / max(m, 1.0) - g * math.sin(gam)
            a_net = max(0.0, a_net)
            gam_ff = math.atan(dhdV * a_net / max(V, 1.0))
            gam_cmd = gam_ff + math.atan((hstar - h) / tt)
            if stage == 0:
                gam_cmd = max(math.radians(-8.0), min(math.radians(30.0), gam_cmd))
            elif stage == 1:
                gam_cmd = max(math.radians(-5.0), min(math.radians(18.0), gam_cmd))
            else:
                gam_cmd = max(math.radians(-2.0), min(math.radians(20.0), gam_cmd))
            fl["hstar"] = hstar
        elif stage == 4:
            gam_cmd = GLIDE_GAMMA
            fl["hstar"] = h
        else:
            gam_cmd = 0.0
            fl["hstar"] = h

        if stage in (3, 5, 6):
            return math.radians(0.0), gam_cmd, fl   # RCS 자세(α=0) · 낙하산

        # γ̇ 명령 추종 → 필요 수직력 → C_L → α (aero_db 역보간) [+ 로켓 TVC δ]
        gdot_cmd = K_GAMMA * (gam_cmd - gam)
        gdot_cmd = max(-GDOT_MAX, min(GDOT_MAX, gdot_cmd))
        need_n = m * V * (gdot_cmd + g * math.cos(gam) / max(V, 1.0))
        alpha = math.radians(2.0)
        delta = 0.0
        sat = False
        for _ in range(5):
            L_req = need_n - T * math.sin(alpha + delta)
            cl_req = L_req / max(q * self.sc["S_ref"], 1e-6)
            cl_nmax = N_MAX * m * g / (q * self.sc["S_ref"]) if q > 1e-3 else 1e9
            a_deg = self.aero.alpha_for_CL(M, min(cl_req, cl_nmax))
            alpha = math.radians(max(ALPHA_MIN, min(ALPHA_MAX, a_deg)))
            L_avail = q * self.sc["S_ref"] * self.aero.CL(M, math.degrees(alpha))
            if stage == 2 and T > 1e-6 and self.sc.get("tvc"):
                rem = need_n - L_avail
                v_rat = max(-1.0, min(1.0, rem / T))
                d_deg = math.degrees(math.asin(v_rat)) - math.degrees(alpha)
                delta = math.radians(max(-TVC_MAX_DEG, min(TVC_MAX_DEG, d_deg)))
            else:
                delta = 0.0
            if L_avail + T * math.sin(alpha + delta) >= need_n - 1e-3:
                break
        # 포화 판정: 양력만으로(or TVC 한도까지) 수직력을 못 낸 경우
        n_avail = (q * self.sc["S_ref"] * self.aero.CL(M, ALPHA_MAX) + T * math.sin(math.radians(ALPHA_MAX + (TVC_MAX_DEG if (stage == 2 and self.sc.get("tvc")) else 0.0)))) / max(m * g, 1e-6)
        if abs(cl_req) > self.aero.CL(M, ALPHA_MAX if cl_req > 0 else ALPHA_MIN) + 1e-6 and (need_n > 0):
            if not (stage == 2 and self.sc.get("tvc") and abs(delta) < math.radians(TVC_MAX_DEG) - 1e-6):
                if need_n / max(m * g, 1e-6) > n_avail + 1e-3:
                    sat = True
        if sat:
            fl["sat"] = True
        fl["delta"] = delta
        return alpha, gam_cmd, fl

    def deriv(self, y, stage, fl):
        x, h, V, gam, m_jp7, m_rp = y
        sc = self.sc
        m = self.base_mass + m_jp7 + m_rp
        keep = fl
        fl = {}
        keep.clear()
        T_atm, p_atm, rho, a = isa(h)
        M = V / a
        q = 0.5 * rho * V * V
        g = grav(h)

        T_air = 0.0
        ff_air = 0.0
        mdot_air = 0.0
        thr = 0.0
        st = None
        if stage == 0 and m_jp7 > 1e-9:
            st = ENG.turbo_state(M, h, sc["A_cap"], sc["A_core"])
            mdot_air = st["mdot_tot"]
            alpha0 = math.radians(2.0)
            # 목표 가속도 a_t: T_req = [D + m(a_t + g sinγ)] / cosα
            D0 = q * sc["S_ref"] * self.aero.CD(M, 2.0)
            T_req = (D0 + m * (self.a_t + g * math.sin(gam))) / max(math.cos(alpha0), 0.5)
            thr, T_air, ff_air = ENG.solve_throttle(st, False, LHV_JP7, T_req)
        elif stage == 1 and m_jp7 > 1e-9:
            st = ENG.dmrj_state(M, h, sc["A_cap"])
            mdot_air = st["mdot"]
            D0 = q * sc["S_ref"] * self.aero.CD(M, 2.0)
            T_req = (D0 + m * (self.a_d + g * math.sin(gam))) / max(math.cos(math.radians(2.0)), 0.5)
            thr, T_air, ff_air = ENG.solve_throttle(st, True, LHV_JP7, T_req)
            if self.dmrj_mode != "model" and ff_air > 1e-9:
                isp_m = T_air / (ff_air * G0)
                mode0 = self.dmrj_mode.replace("_fuel", "")
                if mode0 == "cap":
                    isp_t = min(isp_m, self.dmrj_isp_cap)
                elif mode0 == "scale":
                    isp_t = isp_m * self.dmrj_isp_scale
                elif mode0 == "lit":
                    pts = self.dmrj_lit
                    if M <= pts[0][0]:
                        isp_t = pts[0][1]
                    elif M >= pts[-1][0]:
                        isp_t = pts[-1][1]
                    else:
                        isp_t = pts[-1][1]
                        for i in range(len(pts) - 1):
                            if M <= pts[i + 1][0]:
                                t = (M - pts[i][0]) / (pts[i + 1][0] - pts[i][0])
                                isp_t = pts[i][1] + (pts[i + 1][1] - pts[i][1]) * t
                                break
                else:
                    isp_t = isp_m
                if self.dmrj_mode == "lit_fuel" or self.dmrj_mode == "cap_fuel":
                    ff_air = ff_air * (isp_m / max(isp_t, 1e-6))
                    T_air = T_air   # 추력 유지, 연료 유량을 Isp 비만큼 늘린다
                else:
                    T_air = max(0.0, isp_t * G0 * ff_air)

        T_rock = 0.0
        ff_rock = 0.0
        if stage == 2 and m_rp > 1e-9:
            T_rock = sc["F_rock"]
            ff_rock = self.mdot_rock

        T = T_air + T_rock
        alpha, gam_cmd, fl2 = self.guidance(stage, M, h, V, gam, T, q, m, g)
        fl.update(fl2)
        fl["alpha"] = alpha
        fl["thr"] = thr
        fl["T_air"] = T_air
        fl["T_rock"] = T_rock
        fl["mdot_air"] = mdot_air
        fl["ff_air"] = ff_air
        delta = fl2.get("delta", 0.0) if stage == 2 else 0.0
        fl["delta_deg"] = math.degrees(delta)

        a_deg = math.degrees(alpha)
        cl = self.aero.CL(M, a_deg)
        cd = self.aero.CD(M, a_deg)
        L = q * sc["S_ref"] * cl
        D = q * sc["S_ref"] * cd
        if stage == 5:
            fr = min(1.0, max(0.0, (self.t_now - self.t_drogue) / T_DROGUE_RAMP)) ** 2
            D += q * (CDA_DROGUE0 + (CDA_DROGUE - CDA_DROGUE0) * fr)
            L = 0.0
        elif stage == 6:
            fr = min(1.0, max(0.0, (self.t_now - self.t_main) / T_MAIN_RAMP)) ** 2
            D += q * (CDA_MAIN0 + (CDA_MAIN - CDA_MAIN0) * fr)
            L = 0.0
        fl["D"] = D
        fl["L"] = L
        fl["cl"] = cl
        fl["cd"] = cd

        dx = V * math.cos(gam)
        dh = V * math.sin(gam)
        dV = (T_air * math.cos(alpha) + T_rock * math.cos(alpha + delta) - D) / m - g * math.sin(gam)
        dgam = (T_air * math.sin(alpha) + T_rock * math.sin(alpha + delta) + L) / (m * max(V, 1.0)) - (g / max(V, 1.0)) * math.cos(gam)
        dm_jp7 = -ff_air if (stage in (0, 1) and m_jp7 > 0) else 0.0
        dm_rp = -ff_rock if (stage == 2 and m_rp > 0) else 0.0
        keep.update(fl)
        return [dx, dh, dV, dgam, dm_jp7, dm_rp]

    def rk4(self, y, dt, stage, fl):
        k1 = self.deriv(y, stage, fl)
        y2 = [y[i] + 0.5 * dt * k1[i] for i in range(6)]
        k2 = self.deriv(y2, stage, fl)
        y3 = [y[i] + 0.5 * dt * k2[i] for i in range(6)]
        k3 = self.deriv(y3, stage, fl)
        y4 = [y[i] + dt * k3[i] for i in range(6)]
        k4 = self.deriv(y4, stage, fl)
        return [y[i] + dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6)]

    def row(self, t, y, stage, fl):
        x, h, V, gam, m_jp7, m_rp = y
        sc = self.sc
        m = self.base_mass + m_jp7 + m_rp
        T_atm, p_atm, rho, a = isa(h)
        M = V / a
        q = 0.5 * rho * V * V
        g = grav(h)
        qw = K_SUTTON * math.sqrt(max(rho, 0.0) / R_NOSE) * V ** 3 if V > 1.0 else 0.0
        T0 = T_atm * (1.0 + 0.2 * M * M)
        Trad = (qw / (EPS_RAD * SIGMA)) ** 0.25 if qw > 0 else 0.0
        T = fl.get("T_air", 0.0) + fl.get("T_rock", 0.0)
        alpha = fl.get("alpha", 0.0)
        L = fl.get("L", 0.0)
        delta = math.radians(fl.get("delta_deg", 0.0)) if stage == 2 else 0.0
        n = (L + fl.get("T_air", 0.0) * math.sin(alpha) + fl.get("T_rock", 0.0) * math.sin(alpha + delta)) / max(m * g, 1e-6)
        rcs = 1 if ((stage in (3, 4)) and q < Q_AERO) else 0
        return dict(t=t, x=x, h=h, V=V, M=M, gamma_deg=math.degrees(gam), alpha_deg=math.degrees(alpha),
                    q_Pa=q, m=m, m_jp7=m_jp7, m_rp=m_rp, T_N=T, T_air_N=fl.get("T_air", 0.0),
                    T_rock_N=fl.get("T_rock", 0.0), D_N=fl.get("D", 0.0), L_N=L, n_g=n,
                    CL=fl.get("cl", 0.0), CD=fl.get("cd", 0.0), mdot_air=fl.get("mdot_air", 0.0),
                    q_w_MWm2=qw / 1e6, T0_K=T0, T_rad_K=Trad, stage=STAGE_NAMES[stage],
                    throttle=fl.get("thr", 0.0), rcs=rcs, delta_deg=fl.get("delta_deg", 0.0))

    def run(self):
        sc = self.sc
        T_atm, p_atm, rho0, a0 = isa(H0)
        y = [X0, H0, M0_START * a0, math.radians(GAMMA0), self.jp7_load, self.rp_load]
        stage = 0
        t = 0.0
        fl = {}
        rows = []
        # 이력 기록
        fl = {}
        self.deriv(y, stage, fl)
        rows.append(self.row(0.0, y, stage, fl))
        next_out = 1.0
        # 요약 계측
        rec = dict(stage_start={0: 0.0}, stage_end={}, M_max=0.0, t_Mmax=0.0, h_Mmax=0.0,
                   h_max=H0, t_hmax=0.0, x_hmax=0.0, q_max=0.0, t_qmax=0.0, h_qmax=0.0, M_qmax=0.0,
                   qw_max=0.0, t_qwmax=0.0, h_qwmax=0.0, M_qwmax=0.0,
                   T0_max=0.0, t_T0max=0.0, thr_max={0: 0.0, 1: 0.0}, Tt3_max=0.0,
                   aero_sat_t=0.0, sat_hmin=1e9, sat_hmax=0.0, rcs_t=0.0, rcs_hmin=1e9, rcs_hmax=0.0,
                   t_apex=None, x_cut=None, M_cut=None, h_cut=None, rp_left=None, jp7_left=None,
                   t_land=None, x_land=None, V_land=None, t_drogue=None, t_main=None,
                   q_reentry_max=0.0, t_qreentry=0.0, h_qreentry=0.0, M_qreentry=0.0,
                   qw_hand=None, T0_hand=None, q_at_M25=None, M_at_h60=None, h_at_M10=None,
                   t_M10=None, x_M10=None)
        V_end_rocket = None
        while t < T_MAX:
            self.t_now = t
            # ---- 단계 전이 ----
            x, h, V, gam, m_jp7, m_rp = y
            T_atm, p_atm, rho, a = isa(h)
            M = V / a
            q = 0.5 * rho * V * V
            new_stage = stage
            if stage == 0 and (M >= sc.get('M_turbo', 2.5) or m_jp7 <= 1e-9):
                new_stage = 1
            elif stage == 1 and (M >= self.corr.M_hand or m_jp7 <= 1e-9):
                new_stage = 2
            elif stage == 2 and (M >= sc["cutoff_M"] or m_rp <= 1e-9):
                new_stage = 3
            elif stage == 3 and gam < 0.0 and q >= Q_AERO:
                new_stage = 4
            elif stage == 4 and (M <= 1.0 and h <= 12000.0):
                new_stage = 5
            elif stage == 5 and h <= H_MAIN:
                new_stage = 6
            if new_stage != stage:
                rec["stage_end"][stage] = t
                if "dv" in rec:
                    rec.setdefault("dv_end", {})[stage] = dict(rec["dv"])
                rec["stage_start"][new_stage] = t
                if stage == 2:
                    rec["x_cut"], rec["M_cut"], rec["h_cut"] = x, M, h
                    rec["rp_left"], rec["jp7_left"] = m_rp, m_jp7
                if new_stage == 5:
                    rec["t_drogue"] = t
                    self.t_drogue = t
                if new_stage == 6:
                    rec["t_main"] = t
                    self.t_main = t
                stage = new_stage
            # ---- RK4 ----
            dt = DT if stage <= 3 else (0.05 if stage >= 5 else 0.15)
            self.deriv(y, stage, fl)
            fl_pre = dict(fl)
            m_pre = self.base_mass + y[4] + y[5]
            y = self.rk4(y, dt, stage, fl)
            t += dt
            x, h, V, gam, m_jp7, m_rp = y
            T_atm, p_atm, rho, a = isa(h)
            M = V / a
            q = 0.5 * rho * V * V
            if h < 0.0:
                h = 0.0
                y[1] = 0.0
            # ---- 계측 ----
            self.deriv(y, stage, fl)
            if "dv" not in rec:
                rec["dv"] = dict(air=0.0, rock=0.0, drag=0.0, grav=0.0)
                rec["dv_stage_end"] = {}
            m_post = self.base_mass + m_jp7 + m_rp
            dpre = math.radians(fl_pre.get("delta_deg", 0.0)) if stage == 2 else 0.0
            dpost = math.radians(fl.get("delta_deg", 0.0)) if stage == 2 else 0.0
            a_pre, a_post = fl_pre.get("alpha", 0.0), fl.get("alpha", 0.0)
            r_air = (fl_pre.get("T_air", 0.0) * math.cos(a_pre) / m_pre + fl.get("T_air", 0.0) * math.cos(a_post) / m_post) * 0.5
            r_rock = (fl_pre.get("T_rock", 0.0) * math.cos(a_pre + dpre) / m_pre + fl.get("T_rock", 0.0) * math.cos(a_post + dpost) / m_post) * 0.5
            r_drag = (fl_pre.get("D", 0.0) / m_pre + fl.get("D", 0.0) / m_post) * 0.5
            r_grav = (grav(h) * math.sin(gam) + grav(float(np_h)) * math.sin(float(np_gam))) * 0.5 if False else grav(h) * math.sin(gam)
            rec["dv"]["air"] += r_air * dt
            rec["dv"]["rock"] += r_rock * dt
            rec["dv"]["drag"] += r_drag * dt
            rec["dv"]["grav"] += r_grav * dt
            if fl.get("sat"):
                rec["aero_sat_t"] += dt
                rec["sat_hmin"] = min(rec.get("sat_hmin", 1e9), h)
                rec["sat_hmax"] = max(rec.get("sat_hmax", 0.0), h)
                sb = rec.setdefault("sat_by_stage", {})
                e = sb.setdefault(stage, [0.0, 1e9, 0.0])
                e[0] += dt
                e[1] = min(e[1], h)
                e[2] = max(e[2], h)
            if stage == 0 and fl.get("thr", 0.0) > rec["thr_max"][0]:
                rec["thr_max"][0] = fl["thr"]
            if stage == 1 and fl.get("thr", 0.0) > rec["thr_max"][1]:
                rec["thr_max"][1] = fl["thr"]
            if stage == 0:
                stt = ENG.turbo_state(M, h, sc["A_cap"], sc["A_core"])
                rec["Tt3_max"] = max(rec["Tt3_max"], stt["Tt3"])
            if stage == 1 and abs(M - 2.5) < 0.02 and rec["q_at_M25"] is None:
                rec["q_at_M25"] = q
            if M > rec["M_max"]:
                rec.update(M_max=M, t_Mmax=t, h_Mmax=h)
            if h > rec["h_max"]:
                rec.update(h_max=h, t_hmax=t, x_hmax=x, t_apex=t)
            if q > rec["q_max"]:
                rec.update(q_max=q, t_qmax=t, h_qmax=h, M_qmax=M)
            qw = K_SUTTON * math.sqrt(rho / R_NOSE) * V ** 3
            if qw > rec["qw_max"]:
                rec.update(qw_max=qw, t_qwmax=t, h_qwmax=h, M_qwmax=M)
            T0 = T_atm * (1.0 + 0.2 * M * M)
            if T0 > rec["T0_max"]:
                rec.update(T0_max=T0, t_T0max=t)
            if stage >= 4 and q > rec["q_reentry_max"]:
                rec.update(q_reentry_max=q, t_qreentry=t, h_qreentry=h, M_qreentry=M)
            if stage == 3 and M >= 10.0 and rec["t_M10"] is None and rec["M_cut"] is not None and rec["t_M10"] is None:
                pass
            rcs = 1 if ((stage in (3, 4)) and q < Q_AERO) else 0
            if rcs:
                rec["rcs_t"] += dt
                rec["rcs_hmin"] = min(rec["rcs_hmin"], h)
                rec["rcs_hmax"] = max(rec["rcs_hmax"], h)
            if t >= next_out:
                rows.append(self.row(t, y, stage, fl))
                next_out += 1.0
            if h <= 0.0 and (stage == 6 or t > 10.0):
                rows.append(self.row(t, y, stage, fl))
                rec["t_land"] = t
                rec["x_land"] = x
                rec["V_land"] = V
                rec["stage_end"][stage] = t
                break
            if not sc["extended"] and stage == 3 and t > rec["stage_start"].get(3, 1e9) + 400.0:
                # 민감도용: 컷오프 뒤 정점 통과(내림 시작)까지만
                pass
            if (not sc["extended"]) and stage >= 3 and V < 0.0:
                break
        # 비연장 시나리오: 정점(γ<0 후)에서 종료 — h_max 기록은 이미 잡았다
        if not sc["extended"] and stage >= 3:
            # 정점 뒤 30 s 펀치 후 종료
            extra = 0.0
            while extra < 30.0 and t < T_MAX:
                y = self.rk4(y, DT, stage, fl)
                t += DT
                extra += DT
                x, h, V, gam, m_jp7, m_rp = y
                T_atm, p_atm, rho, a = isa(h)
                M = V / a
                q = 0.5 * rho * V * V
                self.deriv(y, stage, fl)
                if h > rec["h_max"]:
                    rec.update(h_max=h, t_hmax=t, x_hmax=x)
        # h_at_M10: M이 10에 처음 닿은 순간 — 이력 rows에서 찾는다
        for r in rows:
            if r["M"] >= 10.0:
                rec.update(h_at_M10=r["h"], t_M10=r["t"], x_M10=r["x"])
                break
        # M 6.0 핸드오프 · 상승 구간 최대 동압/열유속
        for r in rows:
            if r["M"] >= 6.0 and r["stage"] in ("DMRJ", "로켓", "무추력 정점") and rec.get("qw_hand") is None:
                qw6 = K_SUTTON * math.sqrt(max(isa(r["h"])[2], 0.0) / R_NOSE) * r["V"] ** 3
                rec["qw_hand"] = qw6 / 1e6
                rec["T_rad_hand"] = (qw6 / (EPS_RAD * SIGMA)) ** 0.25
                rec["T0_hand"] = isa(r["h"])[0] * (1.0 + 0.2 * r["M"] ** 2)
                rec["M6_hand"] = r["M"]; rec["h6_hand"] = r["h"]; rec["t6_hand"] = r["t"]; rec["x6_hand"] = r["x"]
                break
        asc = [r for r in rows if r["stage"] in ("AB 터보젯", "DMRJ", "로켓")]
        rec["q_max_asc"] = max((r["q_Pa"] for r in asc), default=0.0)
        rec["qw_max_asc"] = max((r["q_w_MWm2"] * 1e6 for r in asc), default=0.0)
        rec["T0_max_asc"] = max((r["T0_K"] for r in asc), default=0.0)
        rec["V_max_asc"] = max((r["V"] for r in asc), default=0.0)
        rec["M_max_asc"] = max((r["M"] for r in asc), default=0.0)
        # 첫 h >= 60 km 지점
        for r in rows:
            if r["h"] >= 60000.0:
                rec["t_h60"] = r["t"]
                rec["x_h60"] = r["x"]
                rec["M_h60"] = r["M"]
                break
        for r in rows:
            if r["M"] >= 2.5:
                rec["t_M25"] = r["t"]
                rec["x_M25"] = r["x"]
                rec["h_M25"] = r["h"]
                break
        for r in rows:
            if r["M"] >= 6.0:
                rec["t_M6row"] = r["t"]
                rec["x_M6row"] = r["x"]
                rec["h_M6row"] = r["h"]
                break
        # 로켓 소모량
        rp_used = self.rp_load - y[5]
        jp7_used = self.jp7_load - y[4]
        rec.update(rp_used=rp_used, jp7_used=jp7_used, m_end=self.base_mass + y[4] + y[5], M0_actual=self.M0_actual,
                   t_end=t, x_end=x)
        return rec, rows


def summarize(sc, rec, extended_flag, base):
    out = dict(
        key=sc["key"], name=sc["name"], M0_kg=round(rec.get("M0_actual", sc["M0"]), 1), Isp_s=round(sc["Isp"] * sc["isp_scale"], 1),
        A_cap_m2=round(sc["A_cap"], 4), F_rock_N=round(sc["F_rock"], 0),
        jp7_load_kg=round(sc["jp7"] * sc["jp7_scale"], 2), rp_load_kg=round(sc["rp"] * sc["rp_scale"], 2),
        M_max=round(rec["M_max"], 3), t_at_Mmax=round(rec["t_Mmax"], 1), h_at_Mmax_km=round(rec["h_Mmax"] / 1000.0, 2),
        h_max_km=round(rec["h_max"] / 1000.0, 2), t_at_hmax=round(rec["t_hmax"], 1), x_at_hmax_km=round(rec["x_hmax"] / 1000.0, 1),
        h_at_M10_km=(round(rec["h_at_M10"] / 1000.0, 2) if rec.get("h_at_M10") is not None else None),
        t_at_M10=(round(rec["t_M10"], 1) if rec.get("t_M10") is not None else None),
        t_h60=(round(rec.get("t_h60", -1), 1)), M_at_h60=(round(rec.get("M_h60", 0.0), 3)),
        q_max_kPa=round(rec["q_max"] / 1000.0, 2), t_at_qmax=round(rec["t_qmax"], 1),
        h_at_qmax_km=round(rec["h_qmax"] / 1000.0, 2), M_at_qmax=round(rec["M_qmax"], 2),
        qw_max_MWm2=round(rec["qw_max"] / 1e6, 3), t_at_qwmax=round(rec["t_qwmax"], 1),
        h_at_qwmax_km=round(rec["h_qwmax"] / 1000.0, 2), M_at_qwmax=round(rec["M_qwmax"], 2),
        T_rad_max_K=round((rec["qw_max"] / (EPS_RAD * SIGMA)) ** 0.25, 0),
        T0_max_K=round(rec["T0_max"], 0), t_at_T0max=round(rec["t_T0max"], 1),
        qw_hand_MWm2=(round(rec["qw_hand"], 3) if rec.get("qw_hand") else None),
        T_rad_hand_K=(round(rec.get("T_rad_hand", 0.0), 0) if rec.get("qw_hand") else None),
        T0_hand_K=(round(rec["T0_hand"], 0) if rec.get("T0_hand") else None),
        M6_hand=round(rec.get("M6_hand", 0.0), 3), h6_hand_km=round(rec.get("h6_hand", 0.0) / 1000.0, 2),
        t6_hand=(round(rec["t6_hand"], 1) if rec.get("t6_hand") else None),
        q_max_asc_kPa=round(rec.get("q_max_asc", 0.0) / 1000.0, 2),
        qw_max_asc_MWm2=round(rec.get("qw_max_asc", 0.0) / 1e6, 3),
        T0_max_asc_K=round(rec.get("T0_max_asc", 0.0), 0),
        V_max_asc_mps=round(rec.get("V_max_asc", 0.0), 1),
        M_max_asc=round(rec.get("M_max_asc", 0.0), 3),
        sat_turbo_s=round(rec.get("sat_by_stage", {}).get(0, [0.0])[0], 1),
        sat_dmrj_s=round(rec.get("sat_by_stage", {}).get(1, [0.0])[0], 1),
        sat_rocket_s=round(rec.get("sat_by_stage", {}).get(2, [0.0])[0], 1),
        sat_reentry_s=round(rec.get("sat_by_stage", {}).get(4, [0.0])[0], 1),
        t_turbo_s=round(rec["stage_end"].get(0, 0.0) - rec["stage_start"].get(0, 0.0), 1) if 0 in rec["stage_end"] else None,
        t_dmrj_s=round(rec["stage_end"].get(1, 0.0) - rec["stage_start"].get(1, 0.0), 1) if 1 in rec["stage_end"] else None,
        t_rocket_s=round(rec["stage_end"].get(2, 0.0) - rec["stage_start"].get(2, 0.0), 1) if 2 in rec["stage_end"] else None,
        t_cut=round(rec["stage_start"].get(3, 0.0), 1),
        x_cut_km=(round(rec["x_cut"] / 1000.0, 1) if rec.get("x_cut") is not None else None),
        M_cut=(round(rec["M_cut"], 3) if rec.get("M_cut") is not None else None),
        h_cut_km=(round(rec["h_cut"] / 1000.0, 2) if rec.get("h_cut") is not None else None),
        rp_used_kg=round(rec["rp_used"], 2), rp_left_kg=round(rec["rp_left"] if rec.get("rp_left") is not None else rec["m_end"] - sc["dry"] - rec.get("jp7_left", 0.0), 2),
        jp7_used_kg=round(rec["jp7_used"], 2),
        jp7_left_kg=round(rec["jp7_left"] if rec.get("jp7_left") is not None else 0.0, 2),
        t_total_s=round(rec["t_end"], 1), x_total_km=round(rec["x_end"] / 1000.0, 1),
        q_reentry_max_kPa=round(rec["q_reentry_max"] / 1000.0, 2) if rec["q_reentry_max"] > 0 else None,
        h_at_qreentry_km=round(rec["h_qreentry"] / 1000.0, 2) if rec["q_reentry_max"] > 0 else None,
        t_drogue_s=(round(rec["t_drogue"], 1) if rec.get("t_drogue") else None),
        t_main_s=(round(rec["t_main"], 1) if rec.get("t_main") else None),
        t_land_s=(round(rec["t_land"], 1) if rec.get("t_land") else None),
        x_land_km=(round(rec["x_land"] / 1000.0, 1) if rec.get("x_land") is not None else None),
        V_land_mps=(round(rec["V_land"], 1) if rec.get("V_land") is not None else None),
        aero_sat_s=round(rec["aero_sat_t"], 1),
        sat_hmin_km=(round(rec["sat_hmin"] / 1000.0, 1) if rec["aero_sat_t"] > 0 else None),
        sat_hmax_km=(round(rec["sat_hmax"] / 1000.0, 1) if rec["aero_sat_t"] > 0 else None),
        rcs_s=round(rec["rcs_t"], 1),
        rcs_hmin_km=(round(rec["rcs_hmin"] / 1000.0, 1) if rec["rcs_t"] > 0 else None),
        rcs_hmax_km=(round(rec["rcs_hmax"] / 1000.0, 1) if rec["rcs_t"] > 0 else None),
        thr_max_turbo=round(rec["thr_max"][0], 3), thr_max_dmrj=round(rec["thr_max"][1], 3),
        Tt3_max_K=round(rec["Tt3_max"], 1),
        t_M25=(round(rec["t_M25"], 1) if rec.get("t_M25") else None),
        h_M25_km=(round(rec["h_M25"] / 1000.0, 2) if rec.get("h_M25") else None),
        t_M6=(round(rec["t_M6row"], 1) if rec.get("t_M6row") else None),
        h_M6_km=(round(rec["h_M6row"] / 1000.0, 2) if rec.get("h_M6row") else None),
        x_M6_km=(round(rec["x_M6row"] / 1000.0, 1) if rec.get("x_M6row") else None),
        closed_h60=("PASS" if (rec["h_max"] >= 60000.0 and rec["M_max"] >= 10.0) else "FAIL"),
        dv_air_mps=round(rec["dv"]["air"], 1), dv_rock_mps=round(rec["dv"]["rock"], 1),
        dv_drag_mps=round(rec["dv"]["drag"], 1), dv_grav_mps=round(rec["dv"]["grav"], 1),
    )
    prev = dict(air=0.0, rock=0.0, drag=0.0, grav=0.0)
    for stg, nm in ((0, "turbo"), (1, "dmrj"), (2, "rocket")):
        e = rec.get("dv_end", {}).get(stg)
        if e:
            out["dv_%s_air" % nm] = round(e["air"] - prev["air"], 1)
            out["dv_%s_rock" % nm] = round(e["rock"] - prev["rock"], 1)
            out["dv_%s_drag" % nm] = round(e["drag"] - prev["drag"], 1)
            out["dv_%s_grav" % nm] = round(e["grav"] - prev["grav"], 1)
            prev = e
        else:
            out["dv_%s_air" % nm] = None
            out["dv_%s_rock" % nm] = None
            out["dv_%s_drag" % nm] = None
            out["dv_%s_grav" % nm] = None
    return out


CSV_COLS = ["t", "x", "h", "V", "M", "gamma_deg", "alpha_deg", "q_Pa", "m", "m_jp7", "m_rp",
            "T_N", "T_air_N", "T_rock_N", "D_N", "L_N", "n_g", "CL", "CD", "mdot_air",
            "q_w_MWm2", "T0_K", "T_rad_K", "stage", "throttle", "rcs", "delta_deg"]
CSV_FMT = dict(t=1, x=0, h=0, V=1, M=3, gamma_deg=2, alpha_deg=2, q_Pa=0, m=2, m_jp7=2, m_rp=2,
               T_N=1, T_air_N=1, T_rock_N=1, D_N=1, L_N=1, n_g=3, CL=4, CD=4, mdot_air=3,
               q_w_MWm2=4, T0_K=1, T_rad_K=0, throttle=3, rcs=0, delta_deg=2)


def write_traj(fn, rows):
    with open(fn, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(CSV_COLS)
        for r in rows:
            w.writerow([round(r[k], CSV_FMT[k]) if k in CSV_FMT else r[k] for k in CSV_COLS])


def main():
    global ENG
    base = load_cfg()
    ENG = Engine(base["engine"])
    aero = {}
    scen = make_scenarios(base)
    os.makedirs(DL, exist_ok=True)
    summary = []
    for sc in scen:
        key = (round(sc["L"], 4), sc["cd_scale"])
        if key not in aero:
            aero[key] = AeroV02(os.path.join(HERE, "aero_db_v0.1.csv"), sc["L"])
            aero[key].cd_scale = sc["cd_scale"]
        sim = Sim(sc, base, aero[key])
        rec, rows = sim.run()
        s = summarize(sc, rec, sc["extended"], base)
        summary.append(s)
        print("== %-22s %s | M_max %.3f @ %.1fs (h %.2f km) | h_max %.2f km @ %.1fs (x %.1f km) | h@M10 %.2f km | q_max %.1f kPa (M %.2f · h %.2f) | q_w max %.3f MW/m² (M %.2f · h %.2f · %.0f K) | T0 %.0f K" % (
            sc["key"], s["closed_h60"], s["M_max"], s["t_at_Mmax"], s["h_at_Mmax_km"], s["h_max_km"], s["t_at_hmax"], s["x_at_hmax_km"],
            (s["h_at_M10_km"] if s["h_at_M10_km"] is not None else -1),
            s["q_max_kPa"], s["M_at_qmax"], s["h_at_qmax_km"], s["qw_max_MWm2"], s["M_at_qwmax"], s["h_at_qwmax_km"], s["T_rad_max_K"], s["T0_max_K"]))
        print("   터보 %.1f s / DMRJ %.1f s / 로켓 %.1f s (컷오프 %.1f s · M %.2f · h %.2f km · x %.1f km) | RP %.1f kg (남음 %.1f) · JP-7 %.1f kg (남음 %.1f)" % (
            s["t_turbo_s"] or 0, s["t_dmrj_s"] or 0, s["t_rocket_s"] or 0, s["t_cut"], s["M_cut"] or 0, s["h_cut_km"] or 0,
            s["x_cut_km"] or 0, s["rp_used_kg"], s["rp_left_kg"], s["jp7_used_kg"], s["jp7_left_kg"]))
        if sc["extended"]:
            print("   연장: 정점 %.1f s · q_reentry %.1f kPa @ h %.2f km · 드로그 %.1f s · 메인 %.1f s · 착지 %.1f s · x %.1f km · V_land %.1f m/s | RCS %.1f s (h %.1f~%.1f km) · aero sat %.1f s" % (
                s["t_at_hmax"], s["q_reentry_max_kPa"] or 0, s["h_at_qreentry_km"] or 0, s["t_drogue_s"] or 0, s["t_main_s"] or 0,
                s["t_land_s"] or 0, s["x_land_km"] or 0, s["V_land_mps"] or 0, s["rcs_s"], s["rcs_hmin_km"] or 0, s["rcs_hmax_km"] or 0, s["aero_sat_s"]))
        if s["dv_turbo_air"] is not None and s["dv_rocket_rock"] is not None:
            print("   ΔV 장부(상승): 터보 공기 %.0f/항력 %.0f/중력 %.0f | DMRJ %.0f/%.0f/%.0f | 로켓 %.0f/%.0f/%.0f → ΔV합 %.0f m/s" % (
                s["dv_turbo_air"], s["dv_turbo_drag"], s["dv_turbo_grav"],
                s["dv_dmrj_air"], s["dv_dmrj_drag"], s["dv_dmrj_grav"],
                s["dv_rocket_rock"], s["dv_rocket_drag"], s["dv_rocket_grav"],
                s["dv_turbo_air"] + s["dv_dmrj_air"] + s["dv_rocket_rock"] - s["dv_turbo_drag"] - s["dv_dmrj_drag"] - s["dv_rocket_drag"] - s["dv_turbo_grav"] - s["dv_dmrj_grav"] - s["dv_rocket_grav"]))
        if sc["key"] == "baseline":
            write_traj(os.path.join(DL, "traj_3dof_ch2_baseline.csv"), rows)
        if sc["key"] == "rde435":
            write_traj(os.path.join(DL, "traj_3dof_ch2_rde.csv"), rows)
        if sc["key"] in ("closed_tvc_rp116", "closed_rde480_tvc", "rde480"):
            write_traj(os.path.join(HERE, "internal_traj_%s.csv" % sc["key"]), rows)
    # 요약 CSV
    keys = list(summary[0].keys())
    with open(os.path.join(DL, "traj_3dof_ch2_summary.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for s in summary:
            w.writerow(s)
    print("wrote summary:", len(summary), "rows")


if __name__ == "__main__":
    main()
