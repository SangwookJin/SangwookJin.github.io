#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
vehicle_aero_integration.py — 21편 3장(초안) 챌린지 비행체 형상 · 공력 통합 설계 계산기
=====================================================================================================
목적
  · 21편 「다중복합 사이클 챌린지」 기준 기체(35 kg 급, 길이 2.4 m, 날개 면적 0.30 m²)에 대해
    형상 통합 설계의 1차 수치를 계산한다.
      1) 무게중심(CG) 이동과 정적 안정 여유(Static Margin, SM) — 연료·추진제 소모 상태별
      2) θ-β-M 경사 충격파 — 전압축 램프(θ = 8°)의 압력비·마하 감소·전압 회복률
      3) 흡입구 포착 면적·립(Cowl Lip) 체결 길이, 탈설계(off-design) 충격선 이탈
      4) 립 정체점 열유속(Sutton–Graves)과 복사 평형 온도
      5) 회수 방식(착륙 기어·낙하산/에어백·스키드)의 질량·하강 속도·에너지 비교
      6) 단일팽창 램프 노즐(SERN)의 이상 팽창 면적비·추력 계수

가정 (모두 1차 계산용 — 실제 설계 전 확정 필요)
  1) 기준 기체 35.0 kg = 건조 25.0 kg + 등유 6.6 kg + CH₄/GOX 펄스 추진제 3.4 kg.
     (21편 1장 표 2-2의 '35 kg 기체 기준', 램 점화 400 N×25 s = 3.40 kg과 같은 가정)
  2) 기준 치수: 전장 L_ref = 2.40 m, 날개 면적 S_ref = 0.30 m², 날개폭 b = 1.20 m.
     건조 무게중심 x_dry = 1.25 m(코끝 기준), 등유 탱크·펄스 추진제 탱크 모두 x = 1.20 m(기준 배치).
     비교용 '앞쪽 배치': 등유 1.05 m, 펄스 1.10 m.
  3) 공력중심(CP) 1차 추정: 아음속 M 0.3 → 1.38 m, 천음속 M 1.2 → 1.47 m, 초음속 M 4 → 1.56 m.
     (CFD·풍동 전 초안값. 정적 안정 여유 SM = (x_CP − x_CG)/L_ref × 100 %, 양수 = 안정)
  4) 전압축 램프: 2D 경사각 θ = 8°, 설계점 M 4.0 · 고도 18 km, 공기 유량 0.5 kg/s, γ = 1.4.
     흡입구 폭 w = 80 mm, 포착 면적 A_c = ṁ/(ρ∞ V∞), 충격선이 립에 닿는(shock-on-lip) 길이로 램프 길이 결정.
  5) 립 정체점 열유속: Sutton–Graves q = K √(ρ∞/R_n) V∞³, K = 1.83×10⁻⁴ (SI: kg^0.5/m).
     복사 평형 온도 T_rad = (q/(εσ))^¼, ε = 0.85. '냉벽(cold wall)' 1차 추정.
  6) 회수: 낙하산 C_D = 1.5, 해수면 t = 20 °C ρ = 1.225 kg/m³, V_d = 8 m/s 기준.
     에어백 스트로크 0.30 m. 착륙 기어·낙하산·스키드 질량은 문헌 대표값의 1차 추정.
  7) SERN: 배기 γ = 1.3, 연소기 압력 p₀ = 0.5 MPa(18 km), 이상(1차원) 팽창 기준.
     추력 계수 C_F = √[(2γ²/(γ−1))(2/(γ+1))^((γ+1)/(γ−1))(1−(p_e/p₀)^((γ−1)/γ))] + (p_e−p_a)/p₀ · A_e/A*.
  8) 표준대기: USSA1976, 기하 고도(geometric) → 지오포텐셜 고도 환산(r = 6356.766 km).
     γ = 1.4, R = 287.05287 J/(kg·K), g0 = 9.80665 m/s².

출력
  · vehicle_aero_integration.csv — record_type 열로 구분
      ref(pᅳ기준 제원) · state(CG 5상태) · tank_alt(탱크 앞쪽 배치) · shock(θ=8° 충격파) ·
      lip_geo(립 체결·탈설계) · lip_heat(립 열유속) · recovery(회수 4후보) ·
      recovery_calc(낙하산·에어백 계산) · sern(SERN 팽창)
  · 콘솔 요약표.

실행: python3 vehicle_aero_integration.py
(표준 라이브러리만 사용, numpy 불필요)
"""
import math
import csv
import os

G0 = 9.80665
GAMMA = 1.4
R_AIR = 287.05287
R_EARTH = 6356.766

# ---- 기준 기체 ------------------------------------------------------------
M0_KG = 35.0
M_DRY = 25.0
M_KERO = 6.6
M_PULSE = 3.4
M_TOTAL = M_DRY + M_KERO + M_PULSE
X_DRY = 1.25
X_KERO = 1.20
X_PULSE = 1.20
L_REF = 2.40
S_REF = 0.30
B_SPAN = 1.20
X_CP_SUB = 1.38     # M 0.3
X_CP_TRANS = 1.47   # M 1.2
X_CP_SUP = 1.56     # M 4.0

# ---- 충격파 · 흡입구 -------------------------------------------------------
THETA_DEG = 8.0
M_DES = 4.0
ALT_DES_KM = 18.0
MDOT_AIR = 0.5
W_INLET = 0.080
M_SHOCK = (2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0)
M_OFF = (3.0, 3.5, 4.0, 4.5, 5.0)

# ---- 립 열유속 -------------------------------------------------------------
K_SG = 1.83e-4
EMISS = 0.85
SIGMA = 5.670374419e-8
LIP_R_MM = (2.0, 5.0, 10.0, 15.0)
HEAT_CONDS = (("M4-18km", 4.0, 18.0), ("M5-25km", 5.0, 25.0),
              ("M6-30km", 6.0, 30.0), ("M10-60km", 10.0, 60.0))

# ---- 회수 방식 -------------------------------------------------------------
RECOVERY = [
    # key, 이름, 질량 kg, 턴어라운드 min, 접지/접근 속도 m/s, 메모
    dict(key="gear_fixed", name="착륙 기어 (고정 3점)", mass=2.0, turn=30, v=30.0,
         note="활주로 착륙. 타이어·브레이크 소모품, 정비 가장 빠름"),
    dict(key="gear_retract", name="착륙 기어 (접이식)", mass=4.0, turn=35, v=30.0,
         note="기어 베이·액추에이터 추가. 35 kg 급에는 과중"),
    dict(key="chute_airbag", name="낙하산 + 에어백", mass=1.6, turn=90, v=8.0,
         note="포장·재충전 필요. 활주로 없이 회수, 바람·물 영향"),
    dict(key="skid", name="스키드 + 낙하산 감속", mass=0.8, turn=45, v=25.0,
         note="마멸 스트립 교체. 활주로 필요, 불꽃·마찰"),
]
CHUTE_CD = 1.5
CHUTE_VD = 8.0
AIR_RHO = 1.225
AIRBAG_STROKE = 0.30
CL_MAX = 1.2

# ---- SERN -----------------------------------------------------------------
GAMMA_NOZ = 1.3
SERN_DES = [
    # 이름, p0 [Pa], 고도 km
    ("M4 · 18 km · p0 0.5 MPa", 0.5e6, 18.0),
    ("M6 · 30 km · p0 0.1 MPa", 0.1e6, 30.0),
    ("M10 · 60 km · p0 0.1 MPa", 0.1e6, 60.0),
]


def ussa(alt_km):
    """USSA1976 표준대기 — 기하 고도(km) → (T[K], p[Pa], rho[kg/m³])."""
    h = alt_km * R_EARTH / (R_EARTH + alt_km)
    T = 288.15
    p = 101325.0
    layers = [(0.0, 11.0, -0.0065), (11.0, 20.0, 0.0), (20.0, 32.0, 0.001),
              (32.0, 47.0, 0.0028), (47.0, 51.0, 0.0), (51.0, 71.0, -0.0028),
              (71.0, 84.852, 0.0)]
    for hb, ht, L in layers:
        dh = (min(h, ht) - hb) * 1000.0
        Tb = T
        if L == 0.0:
            p = p * math.exp(-G0 * dh / (R_AIR * Tb))
        else:
            T = Tb + L * dh
            p = p * (T / Tb) ** (-G0 / (R_AIR * L))
        if h <= ht:
            break
    rho = p / (R_AIR * T)
    return T, p, rho


# ---------------------------------------------------------------------------
# θ-β-M 경사 충격파
# ---------------------------------------------------------------------------
def beta_theta_m(M, theta_deg, gamma=GAMMA):
    """약한 충격파(weak shock) 해 — θ-β-M 관계식을 β에 대해 이분법으로 푼다."""
    th = math.radians(theta_deg)
    lo = math.asin(1.0 / M) + 1e-9
    hi = math.radians(70.0)

    def f(b):
        return math.tan(th) - 2.0 / math.tan(b) * (M * M * math.sin(b) ** 2 - 1.0) / (
            M * M * (gamma + math.cos(2.0 * b)) + 2.0)

    flo = f(lo)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if flo * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def oblique_shock(M, theta_deg, gamma=GAMMA):
    """경사 충격파 뒤 상태: beta[rad], Mn1, p2/p1, T2/T1, M2, pt2/pt1."""
    b = beta_theta_m(M, theta_deg, gamma)
    Mn = M * math.sin(b)
    p2_p1 = (2.0 * gamma * Mn * Mn - (gamma - 1.0)) / (gamma + 1.0)
    rho2_rho1 = (gamma + 1.0) * Mn * Mn / ((gamma - 1.0) * Mn * Mn + 2.0)
    T2_T1 = p2_p1 / rho2_rho1
    Mn2 = math.sqrt((1.0 + (gamma - 1.0) / 2.0 * Mn * Mn) / (gamma * Mn * Mn - (gamma - 1.0) / 2.0))
    M2 = Mn2 / math.sin(b - math.radians(theta_deg))
    pt2_pt1 = (((gamma + 1.0) * Mn * Mn / ((gamma - 1.0) * Mn * Mn + 2.0)) ** (gamma / (gamma - 1.0))
               * ((gamma + 1.0) / (2.0 * gamma * Mn * Mn - (gamma - 1.0))) ** (1.0 / (gamma - 1.0)))
    return b, Mn, p2_p1, T2_T1, M2, pt2_pt1


# ---------------------------------------------------------------------------
# CG · 정적 안정 여유
# ---------------------------------------------------------------------------
def cg_of(m_kero, m_pulse, x_kero=X_KERO, x_pulse=X_PULSE, x_dry=X_DRY,
          m_dry=M_DRY):
    m = m_dry + m_kero + m_pulse
    return (m_dry * x_dry + m_kero * x_kero + m_pulse * x_pulse) / m, m


def sm_pct(x_cp, x_cg, L=L_REF):
    return (x_cp - x_cg) / L * 100.0


def state_rows():
    # (이름, 등유 잔량, 펄스 잔량, 설명)
    states = [
        ("이륙", M_KERO, M_PULSE, "건조 + 등유 6.6 + 펄스 3.4 (가득)"),
        ("천음속 돌파", M_KERO, M_PULSE - 1.53, "펄스 1.53 kg 소진 (표 2-2 천음속 300 N×15 s)"),
        ("램/DMRJ 진입", M_KERO, 0.0, "펄스 3.40 kg 소진 (천음속+램 점화 400 N×25 s)"),
        ("DMRJ 종료", 1.0, 0.0, "등유 5.6 kg 소진 (램·DMRJ 주 연소)"),
        ("건조", 0.0, 0.0, "모든 연료·추진제 소진"),
    ]
    rows = []
    x_dry_cg = X_DRY
    for name, mk, mp, note in states:
        xcg, m = cg_of(mk, mp)
        rows.append(dict(record_type="state", state=name, m_kero_kg=round(mk, 2),
                         m_pulse_kg=round(mp, 2), m_total_kg=round(m, 2),
                         x_cg_m=round(xcg, 4), x_cp_sub_m=X_CP_SUB, sm_sub_pct=round(sm_pct(X_CP_SUB, xcg), 2),
                         x_cp_trans_m=X_CP_TRANS, sm_trans_pct=round(sm_pct(X_CP_TRANS, xcg), 2),
                         x_cp_sup_m=X_CP_SUP, sm_sup_pct=round(sm_pct(X_CP_SUP, xcg), 2),
                         cg_shift_vs_dry_mm=round((x_dry_cg - xcg) * 1000.0, 1), note=note))
    return rows


def tank_alt_row():
    xcg, m = cg_of(M_KERO, M_PULSE, x_kero=1.05, x_pulse=1.10)
    xcg_dry, _ = cg_of(0.0, 0.0)
    return dict(record_type="tank_alt", state="앞쪽 배치 (등유 1.05 m · 펄스 1.10 m)",
                m_total_kg=round(m, 2), x_cg_m=round(xcg, 4),
                x_cg_dry_m=round(xcg_dry, 4),
                cg_shift_mm=round((xcg_dry - xcg) * 1000.0, 1),
                cg_shift_pct_L=round((xcg_dry - xcg) / L_REF * 100.0, 2),
                sm_sub_initial_pct=round(sm_pct(X_CP_SUB, xcg), 2),
                sm_sub_dry_pct=round(sm_pct(X_CP_SUB, xcg_dry), 2))


# ---------------------------------------------------------------------------
# 충격파 · 흡입구
# ---------------------------------------------------------------------------
def shock_rows():
    rows = []
    for M in M_SHOCK:
        b, Mn, p2, T2, M2, pr = oblique_shock(M, THETA_DEG)
        rows.append(dict(record_type="shock", mach=M, theta_deg=THETA_DEG,
                         beta_deg=round(math.degrees(b), 2), Mn1=round(Mn, 3),
                         p2_p1=round(p2, 3), T2_T1=round(T2, 3), M2=round(M2, 2),
                         pt2_pt1=round(pr, 4)))
    return rows


def lip_geometry_rows():
    T, p, rho = ussa(ALT_DES_KM)
    a = math.sqrt(GAMMA * R_AIR * T)
    V = M_DES * a
    A_c = MDOT_AIR / (rho * V)
    h_cap = A_c / W_INLET
    b, *_ = oblique_shock(M_DES, THETA_DEG)
    th = math.radians(THETA_DEG)
    # 수직 방향(자유류 기준)으로 잰 립 높이 h = L_r (cosθ tanβ − sinθ)
    k = math.cos(th) * math.tan(b) - math.sin(th)
    L_r = h_cap / k
    rows = []
    for M in M_OFF:
        bb, *_ = oblique_shock(M, THETA_DEG)
        kk = math.cos(th) * math.tan(bb) - math.sin(th)
        h_shock = L_r * kk
        T2, p2, rho2 = ussa(ALT_DES_KM)
        a2 = math.sqrt(GAMMA * R_AIR * T2)
        V2 = M * a2
        rows.append(dict(record_type="lip_geo", mach=M, alt_km=ALT_DES_KM,
                         beta_deg=round(math.degrees(bb), 2),
                         A_capture_cm2=round(A_c * 1e4, 2),
                         h_lip_mm=round(h_cap * 1000.0, 1),
                         L_ramp_mm=round(L_r * 1000.0, 1),
                         h_shock_mm=round(h_shock * 1000.0, 1),
                         mismatch_mm=round((h_shock - h_cap) * 1000.0, 1),
                         rhoV_ratio=round((rho2 * V2) / (rho * V), 3)))
    return rows, dict(A_c_cm2=A_c * 1e4, h_lip_mm=h_cap * 1000.0, L_ramp_mm=L_r * 1000.0,
                      beta_des=math.degrees(b))


def lip_heat_rows():
    rows = []
    for cname, M, alt in HEAT_CONDS:
        T, p, rho = ussa(alt)
        a = math.sqrt(GAMMA * R_AIR * T)
        V = M * a
        T0 = T * (1.0 + (GAMMA - 1.0) / 2.0 * M * M)
        for rmm in LIP_R_MM:
            R = rmm / 1000.0
            q = K_SG * math.sqrt(rho / R) * V ** 3
            Trad = (q / (EMISS * SIGMA)) ** 0.25
            rows.append(dict(record_type="lip_heat", cond=cname, mach=M, alt_km=alt,
                             T_inf_K=round(T, 2), p_kPa=round(p / 1000.0, 3),
                             rho_kgm3=rho, V_ms=round(V, 1), T0_K=round(T0, 0),
                             R_mm=rmm, q_MWm2=round(q / 1e6, 2),
                             T_rad_K=round(Trad, 0)))
    return rows


# ---------------------------------------------------------------------------
# 회수 방식
# ---------------------------------------------------------------------------
def recovery_rows():
    rows = []
    Wn = M0_KG * G0
    for r in RECOVERY:
        rows.append(dict(record_type="recovery", key=r["key"], option=r["name"],
                         mass_kg=r["mass"], mass_pct=round(r["mass"] / M0_KG * 100.0, 1),
                         turnaround_min=r["turn"], approach_v_ms=r["v"], note=r["note"]))
    return rows


def recovery_calc_rows():
    Wn = M0_KG * G0
    v_stall = math.sqrt(2.0 * Wn / (AIR_RHO * S_REF * CL_MAX))
    A8 = 2.0 * Wn / (AIR_RHO * CHUTE_CD * CHUTE_VD ** 2)
    D8 = math.sqrt(4.0 * A8 / math.pi)
    A10 = 2.0 * Wn / (AIR_RHO * CHUTE_CD * 10.0 ** 2)
    D10 = math.sqrt(4.0 * A10 / math.pi)
    E8 = 0.5 * M0_KG * CHUTE_VD ** 2
    E25 = 0.5 * M0_KG * 25.0 ** 2
    E30 = 0.5 * M0_KG * 30.0 ** 2
    E_stall = 0.5 * M0_KG * v_stall ** 2
    F_bag = E8 / AIRBAG_STROKE
    g_bag = F_bag / Wn
    rows = [
        dict(record_type="recovery_calc", item="stall_speed_sea_level_ms", value=round(v_stall, 1),
             unit="m/s", note="CLmax 1.2, S 0.30 m², 35 kg"),
        dict(record_type="recovery_calc", item="chute_area_Vd8_m2", value=round(A8, 2),
             unit="m²", note="C_D 1.5, V_d 8 m/s"),
        dict(record_type="recovery_calc", item="chute_diam_Vd8_m", value=round(D8, 2),
             unit="m", note="원형 낙하산 등가 지름"),
        dict(record_type="recovery_calc", item="chute_area_Vd10_m2", value=round(A10, 2),
             unit="m²", note="V_d 10 m/s"),
        dict(record_type="recovery_calc", item="chute_diam_Vd10_m", value=round(D10, 2),
             unit="m", note=""),
        dict(record_type="recovery_calc", item="KE_Vd8_kJ", value=round(E8 / 1000.0, 2),
             unit="kJ", note="½ m V², V 8 m/s"),
        dict(record_type="recovery_calc", item="KE_25ms_kJ", value=round(E25 / 1000.0, 2),
             unit="kJ", note="스키드 접지 25 m/s"),
        dict(record_type="recovery_calc", item="KE_30ms_kJ", value=round(E30 / 1000.0, 2),
             unit="kJ", note="착륙 기어 접지 30 m/s"),
        dict(record_type="recovery_calc", item="KE_stall_kJ", value=round(E_stall / 1000.0, 2),
             unit="kJ", note="실속 속도(CLmax 1.2)"),
        dict(record_type="recovery_calc", item="airbag_force_kN", value=round(F_bag / 1000.0, 2),
             unit="kN", note="E8/스트로크 0.30 m"),
        dict(record_type="recovery_calc", item="airbag_g", value=round(g_bag, 1),
             unit="g", note="평균 감속도 / g0"),
    ]
    return rows


# ---------------------------------------------------------------------------
# SERN
# ---------------------------------------------------------------------------
def area_ratio(M, gm=GAMMA_NOZ):
    return (1.0 / M) * ((2.0 / (gm + 1.0)) * (1.0 + (gm - 1.0) / 2.0 * M * M)) ** (
        (gm + 1.0) / (2.0 * (gm - 1.0)))


def me_from_npr(npr, gm=GAMMA_NOZ):
    x = npr ** ((gm - 1.0) / gm)
    return math.sqrt((x - 1.0) * 2.0 / (gm - 1.0))


def cf_ideal(M, pe_p0, pa_p0, eps, gm=GAMMA_NOZ):
    term = math.sqrt(2.0 * gm * gm / (gm - 1.0) * (2.0 / (gm + 1.0)) ** ((gm + 1.0) / (gm - 1.0))
                     * (1.0 - pe_p0 ** ((gm - 1.0) / gm)))
    return term + (pe_p0 - pa_p0) * eps


def sern_rows():
    rows = []
    for name, p0, alt in SERN_DES:
        T, p, rho = ussa(alt)
        npr = p0 / p
        Me = me_from_npr(npr)
        eps = area_ratio(Me)
        pe_p0 = 1.0 / npr
        pa_p0 = p / p0
        cf_full = cf_ideal(Me, pe_p0, pa_p0, eps)
        x = 1.0 + (GAMMA_NOZ - 1.0) / 2.0 * 1.0
        pe_p0_1 = x ** (-GAMMA_NOZ / (GAMMA_NOZ - 1.0))
        cf_eps1 = cf_ideal(1.0, pe_p0_1, pa_p0, 1.0)
        rows.append(dict(record_type="sern", point=name, alt_km=alt, p_inf_kPa=round(p / 1000.0, 3),
                         p0_MPa=round(p0 / 1e6, 2), NPR=round(npr, 1), M_e_ideal=round(Me, 2),
                         A_e_At_ideal=round(eps, 1), CF_full=round(cf_full, 3),
                         CF_eps1=round(cf_eps1, 3), CF_gain_pct=round((cf_full / cf_eps1 - 1.0) * 100.0, 1)))
    return rows


def ref_row():
    T, p, rho = ussa(0.0)
    v_stall = math.sqrt(2.0 * M0_KG * G0 / (rho * S_REF * CL_MAX))
    D_trans = 0.085 * 25.0e3 * S_REF
    return dict(record_type="ref", m0_kg=M0_KG, m_dry_kg=M_DRY, m_kero_kg=M_KERO, m_pulse_kg=M_PULSE,
                L_ref_m=L_REF, S_ref_m2=S_REF, b_span_m=B_SPAN,
                wing_loading_kgm2=round(M0_KG / S_REF, 1),
                v_stall_ms=round(v_stall, 1),
                drag_q25kPa_N=round(D_trans, 1),
                thrust_turbo_plus_pulse_N=650.0, note="Cd 0.085 · q 25 kPa · 250 N RC 터보 + 400 N 펄스")


def main(outdir=None):
    here = os.path.dirname(os.path.abspath(__file__))
    outdir = outdir or here
    rows = [ref_row()] + state_rows() + [tank_alt_row()] + shock_rows()
    lip_rows, lip_meta = lip_geometry_rows()
    rows += lip_rows + lip_heat_rows() + recovery_rows() + recovery_calc_rows() + sern_rows()

    # 컬럼 합집합(순서 고정)
    fields = ["record_type", "state", "m_kero_kg", "m_pulse_kg", "m_total_kg", "x_cg_m",
              "x_cp_sub_m", "sm_sub_pct", "x_cp_trans_m", "sm_trans_pct", "x_cp_sup_m",
              "sm_sup_pct", "cg_shift_vs_dry_mm", "note",
              "x_cg_dry_m", "cg_shift_mm", "cg_shift_pct_L", "sm_sub_initial_pct", "sm_sub_dry_pct",
              "mach", "theta_deg", "beta_deg", "Mn1", "p2_p1", "T2_T1", "M2", "pt2_pt1",
              "alt_km", "A_capture_cm2", "h_lip_mm", "L_ramp_mm", "h_shock_mm", "mismatch_mm", "rhoV_ratio",
              "cond", "T_inf_K", "p_kPa", "rho_kgm3", "V_ms", "T0_K", "R_mm", "q_MWm2", "T_rad_K",
              "key", "option", "mass_kg", "mass_pct", "turnaround_min", "approach_v_ms",
              "item", "value", "unit", "point", "p_inf_kPa", "p0_MPa", "NPR", "M_e_ideal",
              "A_e_At_ideal", "CF_full", "CF_eps1", "CF_gain_pct",
              "m0_kg", "m_dry_kg", "L_ref_m", "S_ref_m2", "b_span_m", "wing_loading_kgm2",
              "v_stall_ms", "drag_q25kPa_N", "thrust_turbo_plus_pulse_N"]
    path = os.path.join(outdir, "vehicle_aero_integration.csv")
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("wrote", path, len(rows), "rows")

    print("\n=== 기준 기체 ===")
    print(ref_row())
    print("\n=== CG · SM ===")
    for r in rows:
        if r["record_type"] == "state":
            print("%-12s m=%5.2f xCG=%.4f  SM(0.3)=%5.2f%%  SM(1.2)=%5.2f%%  SM(4.0)=%5.2f%%  Δ=%5.1f mm" % (
                r["state"], r["m_total_kg"], r["x_cg_m"], r["sm_sub_pct"], r["sm_trans_pct"],
                r["sm_sup_pct"], r["cg_shift_vs_dry_mm"]))
    print(tank_alt_row())
    print("\n=== 충격파 θ=8° ===")
    for r in rows:
        if r["record_type"] == "shock":
            print("M%-4.1f β=%5.2f Mn=%.3f p2/p1=%.3f T2/T1=%.3f M2=%.2f pt=%.4f" % (
                r["mach"], r["beta_deg"], r["Mn1"], r["p2_p1"], r["T2_T1"], r["M2"], r["pt2_pt1"]))
    print("lip meta:", lip_meta)
    print("\n=== 립 체결(탈설계) ===")
    for r in rows:
        if r["record_type"] == "lip_geo":
            print("M%-4.1f β=%5.2f h_shock=%5.1f mm (립 %.1f) mismatch=%+5.1f mm ρV비=%.3f" % (
                r["mach"], r["beta_deg"], r["h_shock_mm"], r["h_lip_mm"], r["mismatch_mm"], r["rhoV_ratio"]))
    print("\n=== 립 열유속 ===")
    for r in rows:
        if r["record_type"] == "lip_heat" and r["R_mm"] in (2.0, 5.0, 10.0, 15.0):
            print("%-10s R=%4.1f mm q=%5.2f MW/m² T_rad=%4.0f K T0=%.0f K" % (
                r["cond"], r["R_mm"], r["q_MWm2"], r["T_rad_K"], r["T0_K"]))
    print("\n=== 회수 ===")
    for r in rows:
        if r["record_type"] in ("recovery", "recovery_calc"):
            print(r)
    print("\n=== SERN ===")
    for r in rows:
        if r["record_type"] == "sern":
            print(r)


if __name__ == "__main__":
    main()
