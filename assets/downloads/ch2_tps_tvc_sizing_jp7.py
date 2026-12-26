#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ch2_tps_tvc_sizing.py — ★ 챌린지 12장(초안) [챌린지 2-3 · 완결]
    단일기체 TRBCC: TPS · 재진입 감속 · TVC ±8° 질량 · 닫힌 해 A vs B 최종 검산
================================================================================================
11장(2-2) 3-DOF 궤적(internal_traj_closed_tvc_rp116.csv = 닫힌 해 A,
internal_traj_closed_rde480_tvc.csv = 닫힌 해 B)이 남긴 재진입 열 · TVC 자세 · 회수 질량을 닫는다.

읽는 입력 (같은 폴더)
  · aero_db_v0.1.csv          — 8장 공력표(112행 · M 10점 × α 8점). 10장의 aero_db_v0.2 규칙(기하 스케일 + M>5 확장).
  · challenge2_baseline.json  — 10장 기준선(기체 L 4.463 m · S_ref 1.0375 m² · S_wet 6.744 m² · A_cap 0.14372 m²,
                                 건조 233.01 = 소계 211.83 + 성장 여유 21.18 kg · JP-7 87.47 · RP 148.97 · 예비 9.6 kg).
  · 11장 1 s 이력의 재진입 시작 상태(TVC 편향 통계 포함)는 아래 CH11_STATE 에 상수로 적어 두었다.

무엇을 계산하나
  ① C-SiC 2,000 K 표기 통일 — 복사 평형 q = ε·σ·T⁴ (ε 0.85 · σ 5.670374419×10⁻⁸)
        2,000 K → 0.7711 MW/m²  (8~11장의 “1.29 MW/m² = 2,000 K” 표기는 2,274.9 K에 해당하는 값이었다)
  ② 재진입 감속 전략 — 11장 재진입 활공(γ −8° · α ≤ 12° · n ≤ 3 g · R_n 2 mm)에
        · 둔두 반경 R_n (2 → 25 → 50 mm)      — q_w ∝ 1/√R_n (Sutton–Graves, 궤적은 그대로)
        · 고받음각(High-α) 뱅크-투-턴 35~40°   — α > 12° 확장: 수정 뉴턴 C_L = C_L(12°)·sin2α/sin24°,
                                                  C_D = C_D(12°) + 1.8(sin³α − sin³12°), 항력 하중 ≤ 3 g
        · 고고도 에어브레이크 CdA 0.15~0.80 m² — q·CdA 항력을 h > 42 km에서 전개
        · 열유속 상한 추종(고고도 감속) q_cap   — γ_cmd = −8° + 3°·(q_w/q_cap − 1), α ≤ 30°, n ≤ 3 g
        를 얹어 RK4 3-DOF(0.15 s)로 다시 적분한다. 산출: 피크 q_w · T_rad · q_max · 하중 · 열량 ∫q_w dt · 착지.
  ③ 부위별 TPS 두께 · 질량 — 기수 둔두(C/C 또는 PICA) · 선단(C-SiC) · 바람면(C-SiC 패널 + 실리카 타일) ·
        윗면(절연 블랭킷) · 바닥 · 내부 절연 · 실·체결재. 10장 예산의 TPS 몫(3.7 kg/m² × 6.744 = 24.95 kg)과 대조.
  ④ TVC ±8° — 4,800 N 로켓 · 짐벌 팔 0.30 m → 토크 T·sin8°·L = 200 N·m · 2축 전기식 액추에이터(외상 1.5) ·
        구동 에너지(11장 δ 이력: 평균 |δ| 6.3° · 포화 73 s / 116.8 s · 최대 slew 16°/s) · 배터리 · 질량 2.8~4.3 kg.
  ⑤ 질량 마감 — 10장 성장 여유 21.18 kg 안에 TVC 3.60 kg + TPS 증감 Δ 를 넣고 잔여 여유를 검산.
        (참고: 여유 밖으로 3.6 kg을 더하면 — 즉 dry 233.01 → 236.61 kg — 11장 3-DOF로 A는 M 9.882 · 63.38 km,
         B는 M 9.994 · 64.18 km로 다시 미달한다. 3.6 kg은 반드시 여유 안에서 써야 한다.)

출력
  · dl/ch2_tps_tvc_sizing.csv — section · key · item · value · unit · note (전 결과 tidy 표)
  실행: python3 ch2_tps_tvc_sizing.py   (표준 라이브러리만 사용)
"""
import os
import csv
import json
import math

# ============================================================================ 상수 (8~11장과 동일)
G0 = 9.80665
R_E = 6371000.0
R_AIR = 287.05287
GAMMA = 1.4
SIGMA = 5.670374419e-8
EPS_RAD = 0.85
K_SUTTON = 1.83e-4
R_NOSE_REF = 0.002          # 8~11장 기준 둔두 반경 2 mm

HERE = os.path.dirname(os.path.abspath(__file__))
DL = os.path.join(HERE, "dl")

# ---- 재진입 유도 상수 (11장 traj_3dof_ch2.py와 같은 값) ----
DT = 0.15
K_GAMMA = 0.20
GDOT_MAX = math.radians(4.0)
N_MAX = 3.0
ALPHA_MIN, ALPHA_MAX = -2.0, 12.0
GLIDE_GAMMA = math.radians(-8.0)
Q_AERO = 2000.0
H_DROGUE_MAX = 12000.0
H_MAIN = 1000.0
CDA_DROGUE, CDA_MAIN = 4.0, 55.0
CDA_DROGUE0, T_DROGUE_RAMP = 0.03, 10.0
CDA_MAIN0, T_MAIN_RAMP = 0.5, 4.0
T_MAX = 3000.0

# ---- 11장 3-DOF 1 s 이력에서 읽은 재진입 시작 상태 (첫 ‘재진입 활공’ 행) ----
CH11_STATE = {
    "A": dict(name="닫힌 해 A · 503.8 kg · Isp 330 s · TVC ±8°",
              x=902430.0, h=56711.0, V=3083.4, gam=-7.03, m=243.38, t_ch11=588.1,
              ch11_qw=16.206, ch11_q=293.9, ch11_xland=1248.4, ch11_tdrogue=759.2),
    "B": dict(name="닫힌 해 B(JP-7) · 496.4 kg · JP-7/GOX RDE Isp 338 s + RP +11 % · TVC ±8°",
              x=921767.0, h=56521.0, V=3083.7, gam=-7.19, m=243.53, t_ch11=598.0,
              ch11_qw=16.211, ch11_q=294.1, ch11_xland=1265.7, ch11_tdrogue=768.6),
    "base": dict(name="11장 기준선 · 480 kg · Isp 330 s · TVC 없음",
                 x=859036.0, h=56333.0, V=2985.5, gam=-4.19, m=243.52, t_ch11=587.1,
                 ch11_qw=15.037, ch11_q=284.9, ch11_xland=1224.9, ch11_tdrogue=768.1),
}

# ---- 11장 closed A/B 로켓 구간 TVC 편향 통계 (1 s 이력 delta_deg 열) ----
TVC_STATS = dict(burn_A_s=116.8, mean_abs_A_deg=6.30, sat_A_s=73, max_slew_deg_s=16.0,
                 burn_B_s=113.0, mean_abs_B_deg=6.30, sat_B_s=68)

ISA = [
    (0.0, 288.15, 101325.0, -0.0065), (11000.0, 216.65, 22632.06, 0.0),
    (20000.0, 216.65, 5474.889, 0.001), (32000.0, 228.65, 868.0187, 0.0028),
    (47000.0, 270.65, 110.9063, 0.0), (51000.0, 270.65, 66.93887, -0.0028),
    (71000.0, 214.65, 3.956420, -0.002), (84852.0, 186.946, 0.3734, 0.0),
]


def isa(h_m):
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


def grav(h):
    return G0 * (R_E / (R_E + h)) ** 2


def q_rad(T):
    """복사 평형 열유속 [W/m²] — q = ε σ T⁴."""
    return EPS_RAD * SIGMA * T ** 4


def T_rad(q):
    """복사 평형 온도 [K] — T = (q/(εσ))^¼."""
    return (q / (EPS_RAD * SIGMA)) ** 0.25


# ============================================================================ 공력 (aero_db_v0.2 + 고받음각 확장)
class Aero:
    def __init__(self, path, L_ref, S_ref):
        rows = list(csv.DictReader(open(path, encoding="utf-8")))
        self.M = sorted({round(float(r["M"]), 3) for r in rows})
        self.A = sorted({float(r["alpha_deg"]) for r in rows})
        self.cl, self.cd = {}, {}
        for r in rows:
            k = (round(float(r["M"]), 3), float(r["alpha_deg"]))
            self.cl[k] = float(r["C_L"])
            self.cd[k] = float(r["C_D_on"])
        T5, _, rho5, a5 = isa(30000.0)
        mu5 = 1.458e-6 * T5 ** 1.5 / (T5 + 110.4)
        self.cf5 = 0.074 * (rho5 * (5.0 * a5) * L_ref / mu5) ** -0.2
        self.L_ref, self.S_ref = L_ref, S_ref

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
        c00 = tab[(self.M[i0], self.A[j0])]; c01 = tab[(self.M[i0], self.A[j1])]
        c10 = tab[(self.M[i1], self.A[j0])]; c11 = tab[(self.M[i1], self.A[j1])]
        c0 = c00 + (c01 - c00) * tA
        c1 = c10 + (c11 - c10) * tA
        return c0 + (c1 - c0) * tM

    def _skin_ratio(self, M):
        h = 30000.0 + 7500.0 * (M - 6.0)
        T, _, rho, a = isa(h)
        mu = 1.458e-6 * T ** 1.5 / (T + 110.4)
        Re = rho * (M * a) * self.L_ref / mu
        cf = 0.074 * max(Re, 1.0e4) ** -0.2
        return cf / self.cf5

    def CD_low(self, M, a):
        if M <= 5.0:
            return self._v01(M, a, self.cd)
        cd5 = self._v01(5.0, a, self.cd)
        wave = max(0.0, cd5 - 0.0225)
        return wave + 0.0065 + 0.016 * self._skin_ratio(M)

    def CL(self, M, a_deg, high_alpha=False):
        if high_alpha and a_deg > 12.0:
            a = math.radians(a_deg)
            cl12 = self._v01(min(M, 5.0), 12.0, self.cl)
            return cl12 * math.sin(2 * a) / math.sin(math.radians(24.0))
        return self._v01(min(M, 5.0), max(-2.0, min(12.0, a_deg)), self.cl)

    def CD(self, M, a_deg, high_alpha=False):
        if high_alpha and a_deg > 12.0:
            a = math.radians(a_deg)
            return self.CD_low(M, 12.0) + 1.8 * (math.sin(a) ** 3 - math.sin(math.radians(12.0)) ** 3)
        return self.CD_low(M, max(-2.0, min(12.0, a_deg)))

    def alpha_for_CL(self, M, cl_req, amax=12.0):
        lo, hi = ALPHA_MIN, amax
        if self.CL(M, lo) >= cl_req:
            return lo
        if self.CL(M, hi) <= cl_req:
            return hi
        for _ in range(24):
            mid = 0.5 * (lo + hi)
            if self.CL(M, mid) < cl_req:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)


AERO = None
ENGINE_CFG = None


# ============================================================================ 재진입 3-DOF (11장 stage 4~6 그대로)
def simulate_reentry(state, mode="glide", rn=0.002, qcap=None, alpha_hi=40.0, h_switch=45000.0,
                     cab=0.0, h_ab=42000.0, n_drag_max=3.0, kq=3.0, amax_deg=12.0, high_alpha_aero=False):
    """state: (x, h, V, gam_deg, m). 반환 (rec, prof)."""
    x, h, V, gam, m = state
    gam = math.radians(gam)
    t = 0.0
    stage = 4
    t_drogue = t_main = None
    rec = dict(qw_max=0.0, q_max=0.0, n_max=0.0, n_drag_max=0.0, Q_load=0.0, t_qw=0.0, h_qw=0.0, M_qw=0.0,
               t_q=0.0, h_q=0.0, M_q=0.0, t_drogue=None, t_main=None, t_land=None, x_land=None, V_land=None,
               dur_reentry=0.0, alpha_max_used=0.0, a_sat_s=0.0)
    prof = []
    prev_qw = None
    next_out = 0.0
    y = [x, h, V, gam]
    S = AERO.S_ref

    def deriv(y, stage, t):
        x, h, V, gam = y
        T_atm, p_atm, rho, a = isa(h)
        M = V / a
        q = 0.5 * rho * V * V
        g = grav(h)
        qw = K_SUTTON * math.sqrt(max(rho, 0.0) / rn) * V ** 3 if V > 1.0 else 0.0
        # qcap 제어는 8~11장과 같은 R_n 2 mm 기준 눈금으로 말한다 (둔두 25 mm면 √(2/25)=0.283배)
        qw_ctrl = K_SUTTON * math.sqrt(max(rho, 0.0) / R_NOSE_REF) * V ** 3 if V > 1.0 else 0.0
        drag_brake = 0.0
        sat = False
        if stage == 4:
            gam_cmd = GLIDE_GAMMA
            if mode == "qcap" and qcap:
                gam_cmd = GLIDE_GAMMA + math.radians(kq) * (qw_ctrl / (qcap * 1e6) - 1.0)
                gam_cmd = max(GLIDE_GAMMA, min(math.radians(6.0), gam_cmd))
            gdot_cmd = max(-GDOT_MAX, min(GDOT_MAX, K_GAMMA * (gam_cmd - gam)))
            need_n = m * V * (gdot_cmd + g * math.cos(gam) / max(V, 1.0))
            if mode == "highalpha" and h > h_switch:
                a_try = alpha_hi
                while a_try > 12.0 and q * S * AERO.CD(M, a_try, high_alpha_aero) > n_drag_max * m * g:
                    a_try -= 0.5
                alpha_deg = max(12.0, a_try)
            else:
                cl_req = need_n / max(q * S, 1e-6)
                cl_nmax = N_MAX * m * g / (q * S) if q > 1e-3 else 1e9
                alpha_deg = AERO.alpha_for_CL(M, min(cl_req, cl_nmax), amax=amax_deg)
                alpha_deg = max(ALPHA_MIN, min(amax_deg, alpha_deg))
                if cl_req > AERO.CL(M, amax_deg) + 1e-9:
                    sat = True
            if mode == "airbrake" and h > h_ab and M > 2.5:
                drag_brake = cab
        else:
            alpha_deg = 0.0
        alpha = math.radians(alpha_deg)
        L = q * S * AERO.CL(M, alpha_deg, high_alpha_aero)
        D = q * S * AERO.CD(M, alpha_deg, high_alpha_aero)
        if stage == 5:
            fr = min(1.0, max(0.0, (t - t_drogue) / T_DROGUE_RAMP)) ** 2
            D += q * (CDA_DROGUE0 + (CDA_DROGUE - CDA_DROGUE0) * fr)
            L = 0.0
        elif stage == 6:
            fr = min(1.0, max(0.0, (t - t_main) / T_MAIN_RAMP)) ** 2
            D += q * (CDA_MAIN0 + (CDA_MAIN - CDA_MAIN0) * fr)
            L = 0.0
        D += q * drag_brake
        return ([V * math.cos(gam), V * math.sin(gam), -D / m - g * math.sin(gam),
                 L / (m * max(V, 1.0)) - (g / max(V, 1.0)) * math.cos(gam)],
                dict(M=M, q=q, qw=qw, g=g, L=L, D=D, alpha=alpha_deg, sat=sat))

    while t < T_MAX:
        fl = deriv(y, stage, t)[1]
        if stage == 4 and fl["M"] <= 1.0 and y[1] <= H_DROGUE_MAX:
            stage = 5; t_drogue = t; rec["t_drogue"] = t
        elif stage == 5 and y[1] <= H_MAIN:
            stage = 6; t_main = t; rec["t_main"] = t
        if t >= next_out - 1e-9:
            prof.append(dict(t=t, x=y[0], h=y[1], V=y[2], gam=math.degrees(y[3]), M=fl["M"], q=fl["q"],
                             qw=fl["qw"] / 1e6, alpha=fl["alpha"], n=fl["L"] / (m * fl["g"]),
                             D=fl["D"], T_rad=T_rad(fl["qw"]) if fl["qw"] > 0 else 0.0))
            next_out += 1.0
        if prev_qw is not None:
            rec["Q_load"] += 0.5 * (fl["qw"] + prev_qw) * DT
        prev_qw = fl["qw"]
        if fl["qw"] > rec["qw_max"]:
            rec.update(qw_max=fl["qw"], t_qw=t, h_qw=y[1], M_qw=fl["M"])
        if fl["q"] > rec["q_max"]:
            rec.update(q_max=fl["q"], t_q=y[1] * 0 + t, h_q=y[1], M_q=fl["M"])
        rec["n_max"] = max(rec["n_max"], fl["L"] / (m * fl["g"]))
        rec["n_drag_max"] = max(rec["n_drag_max"], fl["D"] / (m * fl["g"]))
        rec["alpha_max_used"] = max(rec["alpha_max_used"], fl["alpha"])
        if stage == 4:
            rec["dur_reentry"] = t
            if fl["sat"]:
                rec["a_sat_s"] += DT
        dt = DT if stage == 4 else (0.05 if stage >= 5 else 0.15)
        d1 = deriv(y, stage, t)[0]
        d2 = deriv([y[i] + 0.5 * dt * d1[i] for i in range(4)], stage, t + 0.5 * dt)[0]
        d3 = deriv([y[i] + 0.5 * dt * d2[i] for i in range(4)], stage, t + 0.5 * dt)[0]
        d4 = deriv([y[i] + dt * d3[i] for i in range(4)], stage, t + dt)[0]
        y = [y[i] + dt / 6.0 * (d1[i] + 2 * d2[i] + 2 * d3[i] + d4[i]) for i in range(4)]
        t += dt
        if y[1] < 0.0:
            rec.update(t_land=t, x_land=y[0], V_land=y[2])
            break
    rec["qw_max_MWm2"] = rec["qw_max"] / 1e6
    rec["T_rad_peak_K"] = T_rad(rec["qw_max"])
    rec["q_max_kPa"] = rec["q_max"] / 1000.0
    rec["Q_load_MJm2"] = rec["Q_load"] / 1e6
    rec["x_land_km"] = (rec["x_land"] or 0.0) / 1000.0
    return rec, prof


# ============================================================================ TPS 부위별 사이징
# 부위 면적 [m²] — S_wet 6.744 m² 배분 (기수 0.12 · 선단 0.60 · 바람면 앞 0.55 · 바람면 뒤 1.30 · 윗면 2.60 · 바닥 0.45 · 내부 1.12)
ZONES = [
    ("nose", "기수 둔두 캡 (R 25 mm)", 0.12, 1.00),
    ("le", "날개 앞전 · 흡입구 립 · 카울 (R 12 mm · 후퇴 45°)", 0.60, 0.40),
    ("wind_hot", "바람면 앞 (램프 · 흡입구 배쪽 · 동체 앞)", 0.55, 0.35),
    ("wind_aft", "바람면 뒤 (날개 배쪽 · 동체 뒤)", 1.30, 0.18),
    ("lee", "윗면 (leeside) · 날개 윗면", 2.60, 0.08),
    ("base", "바닥 · 노즐 스커트", 0.45, 0.15),
    ("inner", "내부 덕트 · 탱크 절연", 1.12, 0.00),
]


def tps_zone_table(q_stag_MW, Q_stag_MJ):
    """설계 정체점 q_w · 열량 Q에서 부위별 TPS 두께 · 면적밀도 · 질량. 반환 list of dict."""
    out = []
    for key, name, area, k in ZONES:
        ql = q_stag_MW * k
        Tl = T_rad(ql * 1e6) if ql > 0 else 0.0
        if key == "nose":
            # 교체형 C/C + UHTC 코팅: 두께 8 mm + 3 mm/(MW/m²) (1차)
            mat = "C/C (탄소-탄소) + UHTC 코팅 · 교체형"
            t = 8.0 + 3.0 * q_stag_MW
            areal = 1.7 * t + 1.0
            pica_areal = 1.5 * Q_stag_MJ / 25.0          # H_eff 25 MJ/kg · 1.5배 여유
            note = "대안 PICA(페놀릭 어블레이터) %.0f mm · %.1f kg/m² (H_eff 25 MJ/kg)" % (
                pica_areal / 350.0 * 1000.0, pica_areal)
        elif key in ("le", "wind_hot"):
            if ql <= 0.77:
                mat = "C-SiC CMC (탄화규소 세라믹 기지 복합재)"
                t = 5.0 if key == "le" else 3.0
                areal = 2.0 * t + 0.5
                note = "C-SiC 2,000 K 이내 (%s)" % ("따뜻함" if ql > 0.5 else "여유")
            else:
                mat = "C/C + UHTC 코팅"
                t = 8.0 if key == "le" else 6.0
                areal = 1.7 * t + 1.0
                note = "C-SiC 한계 초과 → C/C"
        elif key == "wind_aft":
            if ql <= 0.27:
                mat = "실리카 타일 LI-900 + RTV · 스트레인 패드 · RCG"
                t = 30.0
                areal = 0.144 * t + 0.6 + 0.3
                note = "표면 ≤ 1,533 K (HRSI 한계 0.27 MW/m²)"
            else:
                mat = "C-SiC CMC 패널"
                t = 3.0
                areal = 2.0 * t + 0.5
                note = "타일 한계 초과 → C-SiC"
        elif key == "lee":
            mat = "세라믹 섬유 절연 블랭킷"
            t = 10.0
            areal = 1.0
            note = "복사 냉각 · 구조 보호"
        elif key == "base":
            if ql > 0.25:
                mat = "C/C 4 mm"
                t = 4.0
                areal = 1.7 * t + 0.5
                note = "낙하산 전개 뒤 저열"
            else:
                mat = "Inconel 스커트 + 블랭킷"
                t = 2.0
                areal = 2.5
                note = "낙하산 전개 뒤 저열"
        else:  # inner
            mat = "세라믹 절연 + 알루미나 블랭킷"
            t = 5.0
            areal = 0.8
            note = "덕트 · 탱크 열 차단"
        out.append(dict(key=key, zone=name, area_m2=area, k_local=k, q_local_MWm2=ql, T_rad_K=Tl,
                        material=mat, thickness_mm=t, areal_kg_m2=areal, mass_kg=area * areal, note=note))
    subtotal = sum(r["mass_kg"] for r in out)
    seals = subtotal * 0.08
    out.append(dict(key="seals", zone="실 · 체결재 · RTV (소계의 8 %)", area_m2=0.0, k_local=0.0,
                    q_local_MWm2=0.0, T_rad_K=0.0, material="실리콘 · 세라믹 접착 · Ti 체결구", thickness_mm=0.0,
                    areal_kg_m2=0.0, mass_kg=seals, note="열팽창 · 간극 · 박리 방지"))
    out.append(dict(key="total", zone="TPS 합계", area_m2=sum(r["area_m2"] for r in out[:-1]), k_local=0.0,
                    q_local_MWm2=0.0, T_rad_K=0.0, material="—", thickness_mm=0.0, areal_kg_m2=0.0,
                    mass_kg=subtotal + seals, note="10장 예산 TPS 몫 24.95 kg과 대조"))
    return out


# ============================================================================ TVC ±8° 사이징
def tvc_sizing(F_rock=4800.0, L_arm=0.30, delta_max_deg=8.0, slew_max_deg_s=20.0,
               n_act=2, ema_mass_each=0.80, safety=1.5):
    """TVC 구동계 질량 · 토크 · 에너지 (1차 산정)."""
    tau_peak = F_rock * math.sin(math.radians(delta_max_deg)) * L_arm       # [N·m]
    tau_design = tau_peak / (2 ** 0.5) * safety                              # 2기 분담(45°) × 1.5
    omega = math.radians(slew_max_deg_s)                                     # [rad/s]
    P_peak = tau_peak * omega / 0.7                                          # [W] 1축, 효율 0.7
    E = 0.0
    for key in ("A", "B"):
        burn = TVC_STATS["burn_%s_s" % key]
        mabs = TVC_STATS["mean_abs_%s_deg" % key]
        deg_travel = burn * mabs
        E_slew = tau_peak * math.radians(deg_travel)                         # [J] δ 변화에 쓴 일(1차)
        E_hold = 30.0 * burn                                                 # [J] 제어기 · 홀딩 30 W
        E = max(E, E_slew + E_hold)
    Wh = E / 3600.0
    battery_Wh = max(20.0, Wh * 4.0)                                         # 4배 여유(피크 전류 · 저온)
    items = [
        ("gimbal", "짐벌 조립체 (플렉스 베어링 · 짐벌 링 · 추력 프레임 러그 · 열 차폐)", 0.90,
         "T sin8° · L_arm %.2f m → %.0f N·m" % (L_arm, tau_peak)),
        ("ema", "전기식 액추에이터 2기 (%.0f N·m · %.0f°/s · 0.8 kg/기)" % (tau_design, slew_max_deg_s),
         n_act * ema_mass_each, "2축 45° 배치 · 설계 토크 %.0f N·m (1.5배)" % tau_design),
        ("ctrl", "2채널 드라이버 · 컨트롤러 (PWM · 엔코더 · 전류 제한)", 0.45, "FTS 인터록 포함"),
        ("batt", "배터리 28 V %.0f Wh + 배선·커넥터" % battery_Wh,
         0.45 + 0.25, "구동 에너지 %.0f J = %.1f Wh (4배 여유 %.0f Wh)" % (E, Wh, battery_Wh)),
    ]
    total = sum(i[2] for i in items)
    return dict(tau_peak=tau_peak, tau_design=tau_design, P_peak=P_peak, E_J=E, Wh=Wh,
                battery_Wh=battery_Wh, items=items, total=total,
                lo=total * 0.78, hi=total * 1.20)


# ============================================================================ main
def main():
    global AERO
    base = json.load(open(os.path.join(HERE, "challenge2_baseline.json"), encoding="utf-8"))
    v = base["vehicle"]
    AERO = Aero(os.path.join(HERE, "aero_db_v0.1.csv"), v["L_m"], v["S_ref_m2"])
    os.makedirs(DL, exist_ok=True)
    rows = []          # tidy CSV rows: section,key,item,value,unit,note

    def add(section, key, item, value, unit, note=""):
        rows.append(dict(section=section, key=key, item=item, value=value, unit=unit, note=note))

    print("=" * 110)
    print("C-SiC 2,000 K 표기 통일 — q = εσT⁴ (ε 0.85 · σ 5.670374419e-8)")
    q2000 = q_rad(2000.0)
    T129 = T_rad(1.29e6)
    print("  2,000 K → q = %.4f MW/m² | 1.29 MW/m² → T_rad = %.1f K | 0.77 MW/m² → T_rad = %.1f K" % (
        q2000 / 1e6, T129, T_rad(0.77e6)))
    add("csic", "q_2000K", "C-SiC 2,000 K 복사 평형 열유속 (ε 0.85)", round(q2000 / 1e6, 4), "MW/m²",
        "q = εσT⁴ — 8~11장 표기 통일 기준")
    add("csic", "T_129", "1.29 MW/m²의 복사 평형 온도", round(T129, 1), "K", "구 표기 ‘2,000 K = 1.29 MW/m²’의 정체")
    add("csic", "T_077", "0.77 MW/m²의 복사 평형 온도", round(T_rad(0.77e6), 1), "K", "통일 표기")

    # ------------------------------------------------------------------ 재진입 전략
    print("=" * 110)
    print("재진입 감속 전략 — 11장 3-DOF stage 4~6 재적분 (닫힌 해 A 재진입 시작점에서)")
    sA = CH11_STATE["A"]
    stA = (sA["x"], sA["h"], sA["V"], sA["gam"], sA["m"])
    stB = (CH11_STATE["B"]["x"], CH11_STATE["B"]["h"], CH11_STATE["B"]["V"], CH11_STATE["B"]["gam"], CH11_STATE["B"]["m"])

    # (key, name, kwargs, rn_mm, design)
    strategies = [
        ("glide", "γ −8° 기준 (R_n 2 mm)", dict(mode="glide"), 2.0),
        ("highalpha", "고받음각 40° (45 km까지) · 둔두 25 mm", dict(mode="highalpha", alpha_hi=40.0, h_switch=45000.0,
                                                              high_alpha_aero=True), 25.0),
        ("airbrake", "에어브레이크 CdA 0.50 m² (42 km) · 둔두 25 mm", dict(mode="airbrake", cab=0.50, h_ab=42000.0), 25.0),
        ("qcap20", "열유속 상한 2.0 MW/m²(R_n 2 mm 기준) 추종 · 둔두 25 mm",
         dict(mode="qcap", qcap=2.0, kq=3.0, amax_deg=30.0, high_alpha_aero=True), 25.0),
        ("qcap15", "열유속 상한 1.5 MW/m²(R_n 2 mm 기준) 추종 · 둔두 25 mm",
         dict(mode="qcap", qcap=1.5, kq=3.0, amax_deg=30.0, high_alpha_aero=True), 25.0),
        ("blunt25", "둔두 25 mm + γ −8° 기준 (감속 없음)", dict(mode="glide"), 25.0),
        ("blunt50", "둔두 50 mm + γ −8° 기준 (감속 없음)", dict(mode="glide"), 50.0),
    ]
    results = {}
    prof_rows = []
    for key, name, kw, rn_mm in strategies:
        rec, prof = simulate_reentry(stA, rn=rn_mm / 1000.0, **kw)
        for p_ in prof:
            if p_["t"] <= (rec["t_drogue"] or 0.0) + 1.0:
                prof_rows.append((key, round(p_["t"], 1), round(p_["h"] / 1000.0, 3), round(p_["M"], 3),
                                  round(p_["qw"], 4), round(p_["T_rad"], 0), round(p_["q"] / 1000.0, 3),
                                  round(p_["alpha"], 2), round(p_["n"], 3)))
        # R_n 2 mm 환산도 함께 (비교용)
        qw2 = rec["qw_max_MWm2"] * math.sqrt(rn_mm / 2.0)
        results[key] = dict(rec=rec, prof=prof, rn_mm=rn_mm, name=name, qw_ref2=rec["qw_max_MWm2"] * math.sqrt(rn_mm / 2.0))
        print("%-12s | q_w %.2f MW/m² (T_rad %.0f K) | q_max %5.1f kPa | n_L %.2f · n_D %.2f | Q %6.0f MJ/m² | t_drogue %5.1f s | x_land %6.1f km | αmax %4.1f°" % (
            key, rec["qw_max_MWm2"], rec["T_rad_peak_K"], rec["q_max_kPa"], rec["n_max"], rec["n_drag_max"],
            rec["Q_load_MJm2"], rec["t_drogue"] or 0, rec["x_land_km"], rec["alpha_max_used"]))
        add("reentry_strategy", key, name,
            round(rec["qw_max_MWm2"], 3), "MW/m² (R_n %g mm)" % rn_mm,
            "T_rad %.0f K · q_max %.1f kPa · n_L %.2f · n_D %.2f · Q %.0f MJ/m² · drogue %.1f s · x %.1f km · αmax %.1f°" % (
                rec["T_rad_peak_K"], rec["q_max_kPa"], rec["n_max"], rec["n_drag_max"], rec["Q_load_MJm2"],
                rec["t_drogue"] or 0, rec["x_land_km"], rec["alpha_max_used"]))

    # 닫힌 해 B 참고 (glide · qcap20)
    print("-" * 110)
    for key, kw, rn_mm, nm in [("B_glide", dict(mode="glide"), 25.0, "B · γ −8° · 둔두 25 mm"),
                               ("B_qcap15", dict(mode="qcap", qcap=1.5, kq=3.0, amax_deg=30.0, high_alpha_aero=True), 25.0,
                                "B · 열유속 상한 1.5(R_n 2 mm 기준) · 둔두 25 mm")]:
        rec, prof = simulate_reentry(stB, rn=rn_mm / 1000.0, **kw)
        print("%-12s | q_w %.2f MW/m² (T_rad %.0f K) | q_max %5.1f kPa | Q %6.0f MJ/m² | t_drogue %5.1f s | x_land %6.1f km" % (
            key, rec["qw_max_MWm2"], rec["T_rad_peak_K"], rec["q_max_kPa"], rec["Q_load_MJm2"], rec["t_drogue"] or 0, rec["x_land_km"]))
        add("reentry_strategy_B", key, nm, round(rec["qw_max_MWm2"], 3), "MW/m² (R_n 25 mm)",
            "T_rad %.0f K · q_max %.1f kPa · Q %.0f MJ/m² · drogue %.1f s · x %.1f km" % (
                rec["T_rad_peak_K"], rec["q_max_kPa"], rec["Q_load_MJm2"], rec["t_drogue"] or 0, rec["x_land_km"]))

    # ------------------------------------------------------------------ TPS 설계점
    print("=" * 110)
    print("TPS 설계점 — 닫힌 해 A + 둔두 25 mm + 열유속 상한 1.5 MW/m²(R_n 2 mm 기준) 추종 (α ≤ 30° · n ≤ 3 g)")
    d = results["qcap15"]["rec"]
    q_stag = d["qw_max_MWm2"]
    Q_stag = d["Q_load_MJm2"]
    print("  정체점 q_w %.3f MW/m² · T_rad %.0f K · Q %.0f MJ/m² · q_max %.1f kPa · drogue %.1f s · x_land %.1f km" % (
        q_stag, d["T_rad_peak_K"], Q_stag, d["q_max_kPa"], d["t_drogue"], d["x_land_km"]))
    zt = tps_zone_table(q_stag, Q_stag)
    for r in zt:
        if r["key"] == "total":
            continue
        print("  %-8s %-34s A %4.2f m² | q %5.2f MW/m² T_rad %5.0f K | %4.1f mm %5.1f kg/m² | %5.2f kg | %s" % (
            r["key"], r["zone"][:34], r["area_m2"], r["q_local_MWm2"], r["T_rad_K"], r["thickness_mm"],
            r["areal_kg_m2"], r["mass_kg"], r["material"]))
        add("tps_zone", r["key"], r["zone"], round(r["mass_kg"], 3), "kg",
            "area %.2f m² · q %.2f MW/m² · T_rad %.0f K · %.1f mm · %.1f kg/m² · %s" % (
                r["area_m2"], r["q_local_MWm2"], r["T_rad_K"], r["thickness_mm"], r["areal_kg_m2"], r["material"]))
    tps_total = zt[-1]["mass_kg"]
    provision = 3.7 * v["S_wet_m2"]
    print("  TPS 합계 %.2f kg | 10장 TPS 몫 3.7 kg/m² × %.3f m² = %.2f kg | 차이 %+.2f kg" % (
        tps_total, v["S_wet_m2"], provision, tps_total - provision))
    add("tps_budget", "tps_total", "부위별 TPS 합계 (설계점)", round(tps_total, 2), "kg", "아래 항목 합")
    add("tps_budget", "provision", "10장 예산의 TPS 몫 (3.7 kg/m² × S_wet)", round(provision, 2), "kg",
        "8장 TPS 1.5 + 10장 재사용 보강 2.2 kg/m²")
    add("tps_budget", "delta", "TPS 증감 (합계 − 몫)", round(tps_total - provision, 2), "kg", "성장 여유에서 차감/환급")

    # 다른 전략의 TPS 질량 (설계점을 같은 모델로 — 정체점 q · Q를 전략 값으로)
    print("-" * 110)
    print("전략별 TPS 질량 (같은 부위 · 같은 규칙, 정체점 q · Q만 바꿈)")
    for key in ("glide", "blunt50", "blunt25", "highalpha", "airbrake", "qcap15", "qcap20"):
        rr = results[key]["rec"] if key != "glide" else None
        if key == "glide":
            # glide with R_n 2 mm is infeasible; use 2 mm numbers
            qq, QQ = results["glide"]["rec"]["qw_max_MWm2"], results["glide"]["rec"]["Q_load_MJm2"]
        else:
            qq, QQ = rr["qw_max_MWm2"], rr["Q_load_MJm2"]
        z = tps_zone_table(qq, QQ)
        tot = z[-1]["mass_kg"]
        Tr = T_rad(qq * 1e6)
        if Tr > 3400:
            verdict = "불가(승화)"
        elif tot - provision > 21.18 - 3.6:
            verdict = "질량 초과"
        elif Tr > 2900:
            verdict = "가능(한계 근접)"
        else:
            verdict = "가능"
        print("  %-12s q_w %5.2f MW/m² | T_rad %4.0f K | TPS %5.2f kg (%+5.2f) | %s" % (
            key, qq, T_rad(qq * 1e6), tot, tot - provision, verdict))
        add("tps_by_strategy", key, results[key]["name"] if key != "glide" else "γ −8° 기준 (R_n 2 mm)",
            round(tot, 2), "kg", "q_w %.2f MW/m² · T_rad %.0f K · Δ %+.2f kg · %s" % (
                qq, T_rad(qq * 1e6), tot - provision, verdict))

    # ------------------------------------------------------------------ TVC
    print("=" * 110)
    print("TVC ±8° 구동계 — 4,800 N 로켓 · 짐벌 팔 0.30 m")
    tv = tvc_sizing()
    print("  토크 T sin8° L = %.1f N·m (설계 %.1f N·m = 2기 분담 · 1.5배) | 피크 전력 %.0f W | 구동 에너지 %.0f J = %.2f Wh (배터리 %.0f Wh)" % (
        tv["tau_peak"], tv["tau_design"], tv["P_peak"], tv["E_J"], tv["Wh"], tv["battery_Wh"]))
    for k, nm, kg, nt in tv["items"]:
        print("  %-8s %-70s %5.2f kg | %s" % (k, nm, kg, nt))
        add("tvc_item", k, nm, round(kg, 2), "kg", nt)
    print("  TVC 합계 %.2f kg (범위 %.2f~%.2f kg)" % (tv["total"], tv["lo"], tv["hi"]))
    add("tvc_budget", "tvc_total", "TVC ±8° 구동계 합계", round(tv["total"], 2), "kg",
        "범위 %.1f~%.1f kg · 토크 %.0f N·m · 배터리 %.0f Wh" % (tv["lo"], tv["hi"], tv["tau_peak"], tv["battery_Wh"]))
    add("tvc_budget", "tau_peak_Nm", "TVC 최대 토크 T·sin8°·L_arm (L 0.30 m)", round(tv["tau_peak"], 1), "N·m", "4,800 N × 0.1392 × 0.30 m")
    add("tvc_budget", "energy_Wh", "로켓 116.8 s 구간 구동 에너지 (δ 이력 기반)", round(tv["Wh"], 2), "Wh",
        "평균 |δ| 6.3° · 포화 73 s · slew 16°/s → 설계 20°/s")
    add("tvc_stats", "delta_mean_A", "11장 closed A 로켓 구간 평균 |δ|", TVC_STATS["mean_abs_A_deg"], "deg",
        "로켓 116.8 s · 최대 8.00° (포화)")
    add("tvc_stats", "delta_sat_A", "11장 closed A 로켓 구간 ±8° 포화 시간", TVC_STATS["sat_A_s"], "s",
        "116.8 s 중 73 s (62 %) — TVC가 관문 폭")
    add("tvc_stats", "delta_mean_B", "11장 closed B 로켓 구간 평균 |δ|", TVC_STATS["mean_abs_B_deg"], "deg",
        "로켓 110.8 s · 포화 65 s")
    add("tvc_stats", "slew_max", "11장 closed A δ 최대 변화율 (1 s 이력)", TVC_STATS["max_slew_deg_s"], "deg/s",
        "설계 slew 20°/s (여유 25 %)")

    # ------------------------------------------------------------------ 질량 마감
    print("=" * 110)
    print("질량 마감 — 10장 dry 233.01 kg (소계 211.83 + 성장 여유 21.18 kg)")
    margin = v["parts_kg"]["margin"]
    dry = v["dry_kg"]
    d_tps = tps_total - provision
    remain = margin - tv["total"] - d_tps
    print("  성장 여유 %.2f − TVC %.2f − TPS %+.2f = 잔여 %.2f kg (사용률 %.1f %%)" % (
        margin, tv["total"], d_tps, remain, 100.0 * (tv["total"] + d_tps) / margin))
    for nm, val, note in [
        ("dry_10ch", dry, "10장 건조 = 소계 211.83 + 여유 21.18"),
        ("growth_margin", margin, "10 % 성장 여유 (이미 dry 안에 포함)"),
        ("tvc_total", tv["total"], "TVC ±8° 구동계 (여유에서 차감)"),
        ("tps_delta", d_tps, "TPS 재설계 증감 (부위별 합계 − 10장 몫)"),
        ("margin_after_tvc", margin - tv["total"], "TVC 차감 뒤 여유"),
        ("margin_remaining", remain, "TPS 증감까지 반영한 잔여 여유"),
        ("tvc_hi_case", margin - tv["hi"] - d_tps, "TVC 최대(4.3 kg) 경우 잔여"),
    ]:
        add("mass_ledger", nm, nm, round(val, 2), "kg", note)
    print("  참고 — 여유 밖으로 TVC 3.6 kg을 더하면(11장 3-DOF 재적분): A M 9.882 · 63.38 km / B M 9.994 · 64.18 km로 다시 미달.")
    add("mass_ledger", "outside_margin_A", "여유 밖 +3.6 kg일 때 A 3-DOF (11장 재적분)", 9.882, "M_max", "h_max 63.38 km — 미달")
    add("mass_ledger", "outside_margin_B", "여유 밖 +3.6 kg일 때 B 3-DOF (11장 재적분)", 9.994, "M_max", "h_max 64.18 km — 미달")
    add("mass_ledger", "reclose_A", "A 재닫힘 RP (여유 밖 +3.6 kg 경우)", 180.3, "kg", "rp_scale 1.2125 · M0 515.0 kg · M 9.994")
    add("mass_ledger", "reclose_B", "B 재닫힘 RP (여유 밖 +3.6 kg 경우)", 149.4, "kg", "rp_scale 1.0063 · M0 484.1 kg · M 9.999")

    # ------------------------------------------------------------------ 프로파일(내부 · 차트용)
    pp = os.path.join(HERE, "internal_profiles.csv")
    with open(pp, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["key", "t", "h_km", "M", "qw_MWm2", "T_rad_K", "q_kPa", "alpha_deg", "n_g"])
        w.writerows(prof_rows)
    print("wrote", pp, "rows:", len(prof_rows))

    # ------------------------------------------------------------------ CSV
    out = os.path.join(DL, "ch2_tps_tvc_sizing.csv")
    with open(out, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["section", "key", "item", "value", "unit", "note"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("=" * 110)
    print("wrote", out, "rows:", len(rows))


if __name__ == "__main__":
    main()
