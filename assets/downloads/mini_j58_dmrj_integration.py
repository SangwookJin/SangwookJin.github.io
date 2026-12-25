#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
mini_j58_dmrj_integration.py — 21편 ★ 챌린지 5장(초안) '미니 J58 · 단품 DMRJ · 보조 로켓(RDE) · 공용 노즐' 1D 통합 계산기
=====================================================================================================================
목적
  · RC 터보 1기(250 N급)를 순정 그대로 두고 외부 바이패스를 붙인 '미니 J58'과
    단품 DMRJ, 보조 로켓(CH4/GOX 정통 vs RDE +10 %)의 마하 0 → 4.5 추력 분담을 1차 계산한다.
      1) 상승 통로(고도 스케줄)를 따라 압축기 입구 정체온도 T_t2 와 RC 터보 한계선(435 K / 540 K)
      2) 바이패스 유량비 β 스윕 — M 1.5(천이) · M 2.5(고속)에서의 추력·비추력
      3) 3모드+인계의 추력 분담: RC 터보 / 바이패스 램 / DMRJ / 보조 로켓(정통 CH4 vs RDE +10 %)
      4) 구간별 연료 유량·전체 비추력

가정 (모두 1차 계산용 — 초안)
  A1) 기준 기체 35 kg · 포착 면적 34.8 cm² · 기준 공기 유량 0.5 kg/s (1~4장과 같은 약속).
      마하·고도에 따른 실제 포착 유량 변화는 무시하고, 각 공기흡입 유로의 기준 유량을 0.5 kg/s로 둔다
      (초과분은 유출 spillage로 본다).
  A2) 상승 통로 고도 h(M): (0,0) (0.5,3) (0.8,6) (1.1,9) (1.5,10.5) (2.0,12) (2.5,14) (3.0,16)
      (3.5,17) (4.0,18) (4.5,19) km — 1장의 천음속 q≈25 kPa(M 1.1)와 3장의 M 4.0·18 km를 지난다.
  A3) 단열 흡입구: 압축기 입구 정체온도 T_t2 = T∞(1 + 0.2 M²) (1장 식 1-1과 같은 정체온도).
      RC 터보 연속 한계 435 K(1장 경계선, M 1.5·300 K 기준) · 일시(보호 유량) 한계 540 K.
  A4) RC 터보(순정 무개조): 압축비 π_c 2.9 · 압축기 효율 0.78 · 터빈 입구 온도 상한 T_t4 1,140 K ·
      터빈 효율 0.86 · 기계 효율 0.99 · 연소실 압력손실 5 % · 노즐 효율 0.95 · 등유 LHV 43 MJ/kg ·
      연소효율 0.95 · cp 1,005 J/(kg K) · γ 1.4.
      → 정지(해면) 추력 약 250 N (1~4장의 '250 N급 RC 터보').
  A5) 미니 J58 바이패스: 흡입구 앞에서 갈라지는 전방 외부 바이패스(환형 또는 2관) · 압력손실 6 % ·
      애프터버너/램 연소 온도 상한 T_t7 1,900 K(모드 ②) / 2,100 K(모드 ③) · 노즐 효율 0.95.
      유량비 β 일정: M≤0.8 → 0 · 0.8→2.0 → 0→0.45 · 2.0→2.5 → 0.45→0.85(코어 15 % 보호 유량) ·
      2.5→3.0 → 0.85→0 (DMRJ 인계) · M>2.5 → 코어 격리(0).
  A6) DMRJ(단품 이중램, 램 모드): 기준 유량 0.5 kg/s · 압력손실 20 % · T_t7 2,150 K · 노즐 효율 0.96 ·
      M 2.5→3.0 에서 0→100 % 인계.
  A7) 보조 로켓: M 0.8~1.6 구간(천음속 + 램 점화, 4장 결정 로그의 400 N×25 s) ·
      정통 CH4/GOX 비추력 300 s · RDE 비추력 +10 % → 330 s (같은 추진제 유량 0.136 kg/s에서 추력 440 N).
  A8) 표준대기 USSA1976(지오포텐셜 고도), g0 9.80665 m/s², R 287.05287 J/(kg K).

출력
  · mini_j58_dmrj_integration.csv — M 0.1 간격 0→4.5 (46행) 추력 분담·온도·연료
  · mini_j58_dmrj_beta_sweep.csv — β 0→0.85 스윕 (M 1.5 · M 2.5)
  · 콘솔 요약표.

실행: python3 mini_j58_dmrj_integration.py
(표준 라이브러리만 사용, numpy 불필요)
"""
import math
import csv
import os

G0 = 9.80665
R = 287.05287
GAMMA = 1.4
CP = 1005.0
LHV = 43.0e6          # 등유 Jet-A1 낮은 발열량 [J/kg]
ETA_B = 0.95

# ---- 기준 기체 (1~4장) ----
M0_KG = 35.0
A_C_M2 = 34.8e-4      # 포착 면적 34.8 cm²
MDOT_REF = 0.5        # 기준 공기 유량 [kg/s]

# ---- RC 터보 (순정 무개조, 250 N급) ----
PI_C = 2.9
ETA_C = 0.78
TT4_MAX = 1140.0
ETA_T = 0.86
ETA_M = 0.99
PI_BCC = 0.95
ETA_N_CORE = 0.95

# ---- 미니 J58 바이패스 ----
ETA_N_BYP = 0.95
PI_BYP = 0.94
TT7_AB = 1900.0
TT7_RAM = 2100.0

# ---- DMRJ ----
ETA_N_DMRJ = 0.96
PI_DMRJ = 0.80
TT7_DMRJ = 2150.0

# ---- 보조 로켓 ----
ISP_AUX_CONV = 300.0
ISP_AUX_RDE = 330.0
F_AUX_CONV = 400.0
AUX_M0, AUX_M1 = 0.8, 1.6

# ---- RC 터보 한계선 ----
T_LIM_CONT = 435.0    # 1장 경계선 (M 1.5 · 300 K 기준)
T_LIM_INT = 540.0     # 일시 · 보호 유량 한계 (M 2.0 · 300 K 기준)

# ---- 상승 통로 고도 스케줄 [Mach, km] ----
CORRIDOR = [(0.0, 0.0), (0.5, 3.0), (0.8, 6.0), (1.1, 9.0), (1.5, 10.5), (2.0, 12.0),
            (2.5, 14.0), (3.0, 16.0), (3.5, 17.0), (4.0, 18.0), (4.5, 19.0)]


# ============================================================================ 표준대기
def ussa1976(h_km):
    """USSA1976 0~20 km — T[K], p[Pa], rho[kg/m³], a[m/s] (지오포텐셜 고도)."""
    H = h_km * 1000.0
    if H <= 11000.0:
        T = 288.15 - 0.0065 * H
        p = 101325.0 * (T / 288.15) ** (G0 / (0.0065 * R))
    else:
        T = 216.65
        p11 = 101325.0 * (216.65 / 288.15) ** (G0 / (0.0065 * R))
        p = p11 * math.exp(-G0 * (H - 11000.0) / (R * T))
    rho = p / (R * T)
    a = math.sqrt(GAMMA * R * T)
    return T, p, rho, a


def corridor_alt(m):
    """상승 통로 고도 [km] — 구간 선형 보간."""
    if m <= CORRIDOR[0][0]:
        return CORRIDOR[0][1]
    for i in range(len(CORRIDOR) - 1):
        m0, h0 = CORRIDOR[i]
        m1, h1 = CORRIDOR[i + 1]
        if m <= m1:
            return h0 + (h1 - h0) * (m - m0) / (m1 - m0)
    return CORRIDOR[-1][1]


# ============================================================================ 유량 일정
def beta_schedule(m):
    """바이패스 유량비 β — 밸브 개도(0→90°)에 비례(1차)."""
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
    return "3D DMRJ 인계"


def valve_deg(m):
    """서보 밸브 개도 각 [°] — β_max 0.85를 90°로 1차 환산."""
    return min(90.0, beta_schedule(m) / 0.85 * 90.0)


# ============================================================================ RC 터보 코어
def core_perf(T_t2, p_t2, p_inf, V_inf):
    """순정 RC 터보 1기 — 단위 유량당 추력 [N/(kg/s)] 과 연료/온도 반환."""
    T_t3 = T_t2 * (1.0 + (PI_C ** ((GAMMA - 1.0) / GAMMA) - 1.0) / ETA_C)
    T_t4 = TT4_MAX
    dT_comp = T_t3 - T_t2
    T_t5 = T_t4 - dT_comp / ETA_M
    dT_t_isen = (T_t4 - T_t5) / ETA_T
    pi_t = (1.0 - dT_t_isen / T_t4) ** (-GAMMA / (GAMMA - 1.0))
    p_t5 = PI_BCC * PI_C / pi_t * p_t2            # 터빈 출구 전압(절대)
    npr = p_t5 / p_inf                            # 노즐 압력비
    T_e = T_t5 * (1.0 / npr) ** ((GAMMA - 1.0) / GAMMA)
    V_e = math.sqrt(max(0.0, 2.0 * CP * (T_t5 - T_e) * ETA_N_CORE))
    f_per_kg = CP * (T_t4 - T_t3) / (LHV * ETA_B)
    thrust_per_kg = V_e - V_inf
    return dict(T_t3=T_t3, T_t4=T_t4, T_t5=T_t5, T_e=T_e, V_e=V_e, f_per_kg=f_per_kg,
                thrust_per_kg=thrust_per_kg, pi_t=pi_t, p_t5_p_t2=p_t5 / p_t2, npr=npr)


# ============================================================================ 바이패스 · DMRJ 버너
def ramjet_perf(T_t2, p_t2_abs, p_inf, V_inf, T_t7, pi_loss, eta_n):
    """램 연소(단위 유량당) — p_t2_abs: 흡입구 전압(Pa), p_inf: 외기 정압(Pa)."""
    p_t7 = p_t2_abs * pi_loss
    npr = p_t7 / p_inf
    T_e = T_t7 * (1.0 / npr) ** ((GAMMA - 1.0) / GAMMA)
    V_e = math.sqrt(max(0.0, 2.0 * CP * (T_t7 - T_e) * eta_n))
    f_per_kg = CP * (T_t7 - T_t2) / (LHV * ETA_B)
    return dict(T_e=T_e, V_e=V_e, f_per_kg=f_per_kg, thrust_per_kg=V_e - V_inf, npr=npr, p_t7=p_t7, p_t7_kPa=p_t7 / 1000.0)


# ============================================================================ 목 면적
def astar(mdot, p_t, T_t, gamma=GAMMA):
    """초킹 질량유량식의 역산 — 목 면적 [m²]. mdot = A* · p_t/√T_t · √(γ/R) · (2/(γ+1))^((γ+1)/(2(γ−1)))."""
    if mdot <= 0 or p_t <= 0:
        return 0.0
    flux = p_t / math.sqrt(T_t) * math.sqrt(gamma / R) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    return mdot / flux


# ============================================================================ 마하 스윕
def mach_sweep(m_list):
    rows = []
    for m in m_list:
        h = corridor_alt(m)
        T_inf, p_inf, rho_inf, a_inf = ussa1976(h)
        V_inf = m * a_inf
        q = 0.5 * rho_inf * V_inf ** 2
        T_t2 = T_inf * (1.0 + 0.2 * m * m)
        p_t2 = p_inf * (1.0 + 0.2 * m * m) ** (GAMMA / (GAMMA - 1.0))

        beta = beta_schedule(m)
        core_frac = (1.0 - beta) if m <= 2.5 else 0.0
        byp_frac = beta if m <= 3.0 else 0.0
        dmrj_frac = 0.0
        if 2.5 < m <= 3.0:
            dmrj_frac = (m - 2.5) / 0.5
            byp_frac = beta            # beta_schedule gives fade 0.85→0 over 2.5→3.0
        elif m > 3.0:
            dmrj_frac = 1.0

        m_core = MDOT_REF * core_frac
        m_byp = MDOT_REF * byp_frac
        m_dmrj = MDOT_REF * dmrj_frac

        # 코어
        c = core_perf(T_t2, p_t2, p_inf, V_inf)
        F_core = m_core * c["thrust_per_kg"] if m_core > 0 else 0.0
        f_core = m_core * c["f_per_kg"]

        # 바이패스 (모드 ②: AB 1900 K, 모드 ③: 램 2100 K)
        T_t7_byp = TT7_AB if m <= 2.0 else TT7_RAM
        b = ramjet_perf(T_t2, p_t2, p_inf, V_inf, T_t7_byp, PI_BYP, ETA_N_BYP)
        F_byp = m_byp * b["thrust_per_kg"] if m_byp > 0 else 0.0
        f_byp = m_byp * b["f_per_kg"]

        # DMRJ (램 모드)
        d = ramjet_perf(T_t2, p_t2, p_inf, V_inf, TT7_DMRJ, PI_DMRJ, ETA_N_DMRJ)
        F_dmrj = m_dmrj * d["thrust_per_kg"] if m_dmrj > 0 else 0.0
        f_dmrj = m_dmrj * d["f_per_kg"]

        # 보조 로켓 (M 0.8~1.6)
        aux_on = AUX_M0 <= m <= AUX_M1
        F_aux_c = F_AUX_CONV if aux_on else 0.0
        F_aux_r = F_AUX_CONV * (ISP_AUX_RDE / ISP_AUX_CONV) if aux_on else 0.0
        f_aux_c = F_aux_c / (G0 * ISP_AUX_CONV)
        f_aux_r = F_aux_r / (G0 * ISP_AUX_RDE)

        F_tot_c = F_core + F_byp + F_dmrj + F_aux_c
        F_tot_r = F_core + F_byp + F_dmrj + F_aux_r
        f_tot_c = f_core + f_byp + f_dmrj + f_aux_c
        f_tot_r = f_core + f_byp + f_dmrj + f_aux_r
        isp_c = F_tot_c / (f_tot_c * G0) if f_tot_c > 1e-9 else 0.0
        isp_r = F_tot_r / (f_tot_r * G0) if f_tot_r > 1e-9 else 0.0

        if T_t2 <= T_LIM_CONT:
            flag = "연속 한계 이내"
        elif T_t2 <= T_LIM_INT:
            flag = "연속 초과 · 보호 유량"
        else:
            flag = "일시 한계 초과 · 격리"

        rows.append(dict(
            mach=round(m, 2), alt_km=round(h, 2), T_inf_K=round(T_inf, 1), p_inf_kPa=round(p_inf / 1000.0, 3),
            rho_kgm3=round(rho_inf, 4), V_inf_ms=round(V_inf, 1), q_kPa=round(q / 1000.0, 1),
            T_t2_K=round(T_t2, 1), T_lim_cont_K=T_LIM_CONT, T_lim_int_K=T_LIM_INT, temp_flag=flag,
            mode=mode_of(m), valve_deg=round(valve_deg(m), 1), beta=round(beta, 3),
            core_frac=round(core_frac, 3), byp_frac=round(byp_frac, 3), dmrj_frac=round(dmrj_frac, 3),
            mdot_core_kgs=round(m_core, 4), mdot_byp_kgs=round(m_byp, 4), mdot_dmrj_kgs=round(m_dmrj, 4),
            T_t3_K=round(c["T_t3"], 1), T_t4_K=round(c["T_t4"], 1), T_t5_K=round(c["T_t5"], 1),
            T_t7_byp_K=round(T_t7_byp, 1) if m_byp > 0 else 0.0, T_t7_dmrj_K=round(TT7_DMRJ, 1) if m_dmrj > 0 else 0.0,
            V_e_core_ms=round(c["V_e"], 1) if m_core > 0 else 0.0,
            V_e_byp_ms=round(b["V_e"], 1) if m_byp > 0 else 0.0,
            V_e_dmrj_ms=round(d["V_e"], 1) if m_dmrj > 0 else 0.0,
            Astar_core_cm2=round(astar(m_core, c["p_t5_p_t2"] * p_t2, c["T_t5"], 1.4) * 1e4, 2),
            Astar_byp_cm2=round(astar(m_byp, b["p_t7"], T_t7_byp, 1.4) * 1e4, 2),
            Astar_dmrj_cm2=round(astar(m_dmrj, d["p_t7"], TT7_DMRJ, 1.3) * 1e4, 2) if m_dmrj > 0 else 0.0,
            F_core_N=round(F_core, 1), F_bypass_N=round(F_byp, 1), F_dmrj_N=round(F_dmrj, 1),
            F_aux_conv_N=round(F_aux_c, 1), F_aux_rde_N=round(F_aux_r, 1),
            F_total_conv_N=round(F_tot_c, 1), F_total_rde_N=round(F_tot_r, 1),
            fuel_core_kgs=round(f_core, 5), fuel_byp_kgs=round(f_byp, 5), fuel_dmrj_kgs=round(f_dmrj, 5),
            fuel_aux_conv_kgs=round(f_aux_c, 5), fuel_aux_rde_kgs=round(f_aux_r, 5),
            fuel_total_conv_kgs=round(f_tot_c, 5), fuel_total_rde_kgs=round(f_tot_r, 5),
            Isp_conv_s=round(isp_c, 0), Isp_rde_s=round(isp_r, 0),
        ))
    return rows


# ============================================================================ β 스윕
def beta_sweep(m, betas):
    h = corridor_alt(m)
    T_inf, p_inf, rho_inf, a_inf = ussa1976(h)
    V_inf = m * a_inf
    T_t2 = T_inf * (1.0 + 0.2 * m * m)
    p_t2 = p_inf * (1.0 + 0.2 * m * m) ** (GAMMA / (GAMMA - 1.0))
    T_t7 = TT7_AB if m <= 2.0 else TT7_RAM
    c = core_perf(T_t2, p_t2, p_inf, V_inf)
    b = ramjet_perf(T_t2, p_t2, p_inf, V_inf, T_t7, PI_BYP, ETA_N_BYP)
    out = []
    for bt in betas:
        mc = MDOT_REF * (1.0 - bt)
        mb = MDOT_REF * bt
        Fc = mc * c["thrust_per_kg"]
        Fb = mb * b["thrust_per_kg"]
        fc = mc * c["f_per_kg"]
        fb = mb * b["f_per_kg"]
        F = Fc + Fb
        f = fc + fb
        isp = F / (f * G0) if f > 1e-9 else 0.0
        out.append(dict(mach=m, alt_km=round(h, 2), T_t2_K=round(T_t2, 1), valve_deg=round(min(90.0, bt / 0.85 * 90.0), 1),
                        beta=round(bt, 2), core_frac=round(1.0 - bt, 3),
                        mdot_core_kgs=round(mc, 4), mdot_byp_kgs=round(mb, 4),
                        F_core_N=round(Fc, 1), F_bypass_N=round(Fb, 1), F_total_N=round(F, 1),
                        fuel_kgs=round(f, 5), Isp_s=round(isp, 0),
                        T_t7_K=round(T_t7, 1), mode=mode_of(m)))
    return out


def fmt_row(r, keys):
    return ",".join(str(r[k]) for k in keys)


def main():
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "downloads_c5")
    os.makedirs(out_dir, exist_ok=True)

    m_list = [round(0.1 * i, 1) for i in range(0, 46)]
    rows = mach_sweep(m_list)

    keys = list(rows[0].keys())
    p1 = os.path.join(out_dir, "mini_j58_dmrj_integration.csv")
    with open(p1, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    betas = [round(0.05 * i, 2) for i in range(0, 18)]   # 0 → 0.85
    sweep = beta_sweep(1.5, betas) + beta_sweep(2.5, betas)
    p2 = os.path.join(out_dir, "mini_j58_dmrj_beta_sweep.csv")
    with open(p2, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sweep[0].keys()))
        w.writeheader()
        for r in sweep:
            w.writerow(r)

    # ---- 콘솔 요약 ----
    print("== 미니 J58 · DMRJ 1D 통합 — 주요 지점 ==")
    hdr = f"{'M':>4} {'h':>5} {'T_t2':>6} {'flag':<10} {'beta':>5} {'valve':>5} {'core':>6} {'byp':>6} {'dmrj':>6} {'auxC':>6} {'totC':>6} {'totR':>6} {'IspC':>5}"
    print(hdr)
    for r in rows:
        if r["mach"] in (0.0, 0.4, 0.8, 1.0, 1.2, 1.5, 1.6, 2.0, 2.2, 2.5, 2.7, 3.0, 3.5, 4.0, 4.5):
            print(f"{r['mach']:>4.1f} {r['alt_km']:>5.1f} {r['T_t2_K']:>6.1f} {r['temp_flag']:<10} {r['beta']:>5.2f} {r['valve_deg']:>5.1f} "
                  f"{r['F_core_N']:>6.1f} {r['F_bypass_N']:>6.1f} {r['F_dmrj_N']:>6.1f} {r['F_aux_conv_N']:>6.1f} "
                  f"{r['F_total_conv_N']:>6.1f} {r['F_total_rde_N']:>6.1f} {r['Isp_conv_s']:>5.0f}")

    # 한계선 교차 마하 (보간)
    def cross(limit):
        for i in range(len(rows) - 1):
            a, b = rows[i], rows[i + 1]
            if a["T_t2_K"] <= limit < b["T_t2_K"]:
                return a["mach"] + (limit - a["T_t2_K"]) / (b["T_t2_K"] - a["T_t2_K"]) * (b["mach"] - a["mach"])
        return None
    print("\n435 K 교차 M =", round(cross(T_LIM_CONT), 2), "| 540 K 교차 M =", round(cross(T_LIM_INT), 2))

    print("\n== β 스윕 (M 1.5 / M 2.5) ==")
    for r in sweep:
        if r["beta"] in (0.0, 0.2, 0.4, 0.45, 0.6, 0.85):
            print(f"M {r['mach']:.1f} β {r['beta']:.2f} valve {r['valve_deg']:>5.1f}° core {r['core_frac']:.2f} "
                  f"F_core {r['F_core_N']:>6.1f} F_byp {r['F_bypass_N']:>6.1f} F_tot {r['F_total_N']:>6.1f} Isp {r['Isp_s']:>5.0f}")

    # 정지 추력 확인
    r0 = rows[0]
    print("\n정지(M 0) 순정 RC 터보 추력:", r0["F_core_N"], "N | 연료:", r0["fuel_core_kgs"], "kg/s | V_e:", r0["V_e_core_ms"], "m/s")
    print("M 4.0 DMRJ:", [r for r in rows if r["mach"] == 4.0][0]["F_dmrj_N"], "N | 연료:", [r for r in rows if r["mach"] == 4.0][0]["fuel_dmrj_kgs"], "kg/s")
    print("wrote", p1, "and", p2)


if __name__ == "__main__":
    main()
