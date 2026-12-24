#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""26편 「터보머시너리 총람」 2부(4~6장) 통합 계산기 — 표준 라이브러리만 사용.

계산 항목
  · 4장 ACM(부트스트랩 팩) — 압축기·터빈 일, 팬 몫, 냉각 능력
  · 4장 줄-톰슨 밸브 vs 터보익스팬더 — 등엔탈피/등엔트로피 팽창 비교
  · 5장 로켓 터보펌프 — RS-25 HPFTP(3단 원심+2단 터빈)의 양정·팁 속도·ψ·비속도
  · 5장 F-1 터보펌프 — LOX·RP-1 펌프 수력 일, 터빈 일, NPSH, 흡입 비속도
  · 5장 터보펌프 비교 — F-1·RS-25·Merlin 1D·Raptor 2
  · 6장 터보차저 — 압축기·터빈 1D 계산, 회전수·비속도
  · 6장 비속도(Ns) 하나로 줄 세우기 — ACM 터빈·터보익스팬더·원심 압축기·축류 압축기 단·
    터보차저·로켓 터보펌프·터보차저 터빈
  · 4~6장 손계산 예제(ch04_ex1/2, ch05_ex1/2, ch06_ex1/2)와 1D 스윕

실행:  python3 turbomachinery_compare_1d.py  →  turbomachinery_compare_1d.csv
"""
import csv
import math

# ── 상수 ────────────────────────────────────────────────────────────────
G = 9.80665
GAMMA_A = 1.4          # 공기·질소 비열비
CP_A = 1005.0          # 공기 정압비열 [J/(kg·K)]
CP_N2 = 1040.0         # 질소 정압비열 [J/(kg·K)]
GAMMA_G = 1.33         # 연소 가스(터빈) 비열비
CP_G = 1150.0          # 연소 가스 정압비열 [J/(kg·K)]
RHO_LOX = 1141.0       # 액체산소 밀도 [kg/m³] (90 K, 1 atm)
RHO_LH2 = 70.8         # 액체수소 밀도 [kg/m³] (20.3 K, 1 atm)
RHO_RP1 = 810.0        # RP-1 밀도 [kg/m³]
P_ATM = 101325.0       # 1 atm [Pa]
HP = 745.7             # 1 hp [W]

rows = []


def add(section, name, value, unit, note=""):
    rows.append(dict(section=section, name=name, value=value, unit=unit, note=note))


def fmt(v, nd=3):
    if isinstance(v, float):
        if abs(v) >= 1000:
            return round(v, 1)
        return round(v, nd)
    return v


def comp_t(P_in, T_in, pr, eta, gamma=GAMMA_A):
    """압축기: 등엔트로피 출구 온도와 실제 출구 온도 [K]."""
    t_s = T_in * pr ** ((gamma - 1.0) / gamma)
    return t_s, T_in + (t_s - T_in) / eta


def turb_t(T_in, pr, eta, gamma=GAMMA_A):
    """터빈(팽창, pr = p_in/p_out > 1): 등엔트로피·실제 출구 온도 [K]."""
    t_s = T_in * pr ** (-(gamma - 1.0) / gamma)
    return t_s, T_in - eta * (T_in - t_s)


def ns_metric(n_rpm, q_m3s, h_m):
    """비속도 Ns = N·√Q / H^(3/4)  (rpm, m³/s, m)."""
    return n_rpm * math.sqrt(q_m3s) / h_m ** 0.75


# ======================================================================
#  4장 — ACM(부트스트랩 팩)과 터보익스팬더
# ======================================================================
def ch04():
    # ── A320 계열 부트스트랩 ACM 예시 (프롤로그 표 0-2와 같은 값) ──
    T_c_in, p_c_in, p_c_out = 403.0, 1.7, 2.3
    pr_c = p_c_out / p_c_in
    t_c_s, t_c_out = comp_t(p_c_in, T_c_in, pr_c, 0.80)
    w_c = CP_A * (t_c_out - T_c_in) / 1000.0

    T_t_in, p_t_in, p_t_out = 283.15, 2.15, 0.8
    pr_t = p_t_in / p_t_out
    t_t_s, t_t_out = turb_t(T_t_in, pr_t, 0.80)
    w_t = CP_A * (T_t_in - t_t_out) / 1000.0

    w_fan = w_t - w_c
    m_dot = 0.5   # kg/s
    q_cool = CP_A * (295.15 - t_t_out) / 1000.0   # 객실 22 °C 기준 냉각 능력 [kJ/kg]
    add("ch04_acm", "comp_PR", fmt(pr_c), "–", "2.3/1.7")
    add("ch04_acm", "comp_Tin", fmt(T_c_in, 1), "K", "1차 열교환기 출구 403 K")
    add("ch04_acm", "comp_Tout_s", fmt(t_c_s, 1), "K", "eta_c 0.80")
    add("ch04_acm", "comp_Tout", fmt(t_c_out, 1), "K", "")
    add("ch04_acm", "comp_w", fmt(w_c, 1), "kJ/kg", "")
    add("ch04_acm", "turb_PR", fmt(pr_t), "–", "2.15→0.8 bar")
    add("ch04_acm", "turb_Tin", fmt(T_t_in, 1), "K", "")
    add("ch04_acm", "turb_Tout_s", fmt(t_t_s, 1), "K", "eta_t 0.80")
    add("ch04_acm", "turb_Tout", fmt(t_t_out, 1), "K", "")
    add("ch04_acm", "turb_Tout_C", fmt(t_t_out - 273.15, 1), "°C", "프롤로그 −45.7 °C")
    add("ch04_acm", "turb_w", fmt(w_t, 1), "kJ/kg", "")
    add("ch04_acm", "fan_w", fmt(w_fan, 1), "kJ/kg", "팬이 가져가는 몫 = w_t − w_c")
    add("ch04_acm", "fan_share", fmt(w_fan / w_t * 100.0, 1), "%", "터빈 일 중 팬 몫")
    add("ch04_acm", "q_cool_per_kg", fmt(q_cool, 1), "kJ/kg", "22 °C(295.15 K) 기준")
    add("ch04_acm", "m_dot", fmt(m_dot, 2), "kg/s", "예시 유량")
    add("ch04_acm", "P_turb", fmt(w_t * m_dot, 1), "kW", "")
    add("ch04_acm", "P_comp", fmt(w_c * m_dot, 1), "kW", "")
    add("ch04_acm", "P_fan", fmt(w_fan * m_dot, 1), "kW", "")
    add("ch04_acm", "Q_cool", fmt(q_cool * m_dot, 1), "kW", "0.5 kg/s 냉각 능력")

    # ── 줄-톰슨 밸브 vs 터보익스팬더 (질소 5→1 bar, 300 K) ──
    T0, pr, eta = 300.0, 5.0, 0.80
    t_s, t_act = turb_t(T0, pr, eta, gamma=GAMMA_A)
    w_s = CP_A * (T0 - t_s) / 1000.0
    w_act = CP_A * (T0 - t_act) / 1000.0
    mu_jt = 0.25   # K/bar, 질소 300 K 부근
    dT_jt = mu_jt * (5.0 - 1.0)
    add("ch04_expander", "T_in", fmt(T0, 1), "K", "공기 5 bar")
    add("ch04_expander", "PR", fmt(pr), "–", "")
    add("ch04_expander", "T_out_s", fmt(t_s, 1), "K", "등엔트로피")
    add("ch04_expander", "T_out", fmt(t_act, 1), "K", "eta 0.80")
    add("ch04_expander", "T_out_C", fmt(t_act - 273.15, 1), "°C", "")
    add("ch04_expander", "dT_expander", fmt(T0 - t_act, 1), "K", "")
    add("ch04_expander", "w_s", fmt(w_s, 1), "kJ/kg", "등엔트로피 일")
    add("ch04_expander", "w_act", fmt(w_act, 1), "kJ/kg", "eta 0.80")
    add("ch04_expander", "mu_JT", fmt(mu_jt, 2), "K/bar", "질소 300 K 부근")
    add("ch04_expander", "dT_JT", fmt(dT_jt, 2), "K", "5→1 bar 줄-톰슨")
    add("ch04_expander", "T_out_JT", fmt(T0 - dT_jt, 1), "K", "")
    add("ch04_expander", "ratio_dT", fmt((T0 - t_act) / dT_jt, 0), "배", "익스팬더 ΔT ÷ JT ΔT")
    add("ch04_expander", "m_dot", 2.0, "kg/s", "")
    add("ch04_expander", "P_expander", fmt(w_act * 2.0, 1), "kW", "2 kg/s")
    add("ch04_expander", "T_inv_N2", 607, "K", "줄-톰슨 역전 온도(질소)")
    add("ch04_expander", "T_inv_H2", 202, "K", "줄-톰슨 역전 온도(수소)")
    add("ch04_expander", "T_inv_He", 40, "K", "줄-톰슨 역전 온도(헬륨)")

    # ── 4장 예제 1 (ACM 팩) ──
    add("ch04_ex1", "comp_Tout", fmt(t_c_out, 1), "K", "")
    add("ch04_ex1", "comp_w", fmt(w_c, 1), "kJ/kg", "")
    add("ch04_ex1", "turb_Tout", fmt(t_t_out, 1), "K", "")
    add("ch04_ex1", "turb_w", fmt(w_t, 1), "kJ/kg", "")
    add("ch04_ex1", "fan_w", fmt(w_fan, 1), "kJ/kg", "")
    add("ch04_ex1", "fan_share", fmt(w_fan / w_t * 100.0, 1), "%", "")
    add("ch04_ex1", "Q_cool_05", fmt(q_cool * m_dot, 1), "kW", "")
    # 터빈 출구 압력을 0.75 bar로 더 낮추면
    t_s2, t_act2 = turb_t(T_t_in, p_t_in / 0.75, 0.80)
    add("ch04_ex1", "turb_Tout_p075", fmt(t_act2 - 273.15, 1), "°C", "2.15→0.75 bar")
    add("ch04_ex1", "turb_w_p075", fmt(CP_A * (T_t_in - t_act2) / 1000.0, 1), "kJ/kg", "")

    # ── 4장 예제 2 (줄-톰슨 vs 익스팬더) ──
    add("ch04_ex2", "T_out_s", fmt(t_s, 1), "K", "")
    add("ch04_ex2", "T_out", fmt(t_act, 1), "K", "")
    add("ch04_ex2", "w_act", fmt(w_act, 1), "kJ/kg", "")
    add("ch04_ex2", "P_2kgs", fmt(w_act * 2.0, 1), "kW", "")
    add("ch04_ex2", "dT_JT", fmt(dT_jt, 2), "K", "")
    add("ch04_ex2", "T_JT", fmt(T0 - dT_jt, 1), "K", "")


# ======================================================================
#  5장 — 로켓 터보펌프
# ======================================================================
def ch05():
    # ── RS-25 HPFTP ──
    m = 73.0            # kg/s LH2
    rho = RHO_LH2
    q = m / rho
    dp = 45.0e6 - 1.9e6
    p_hyd = q * dp
    p_shaft = 53.05e6
    eta = p_hyd / p_shaft
    d_imp = 0.3048     # 12 in
    n = 35360.0
    u = math.pi * d_imp * n / 60.0
    h_stage = (dp / rho) / 3.0 / G
    psi = (dp / rho) / 3.0 / (u * u)
    ns = ns_metric(n, q, h_stage)
    add("ch05_hpftp", "m_dot", fmt(m, 1), "kg/s", "LH2 162 lb/s")
    add("ch05_hpftp", "Q", fmt(q, 3), "m³/s", "≈ %.0f gpm" % (q * 15850.3))
    add("ch05_hpftp", "dp", fmt(dp / 1e6, 1), "MPa", "1.9→45 MPa (276→6,515 psia)")
    add("ch05_hpftp", "P_hyd", fmt(p_hyd / 1e6, 1), "MW", "Q·Δp")
    add("ch05_hpftp", "P_shaft", 53.05, "MW", "71,140 hp")
    add("ch05_hpftp", "eta_pump", fmt(eta * 100.0, 1), "%", "수력 일 ÷ 축 일")
    add("ch05_hpftp", "N", 35360, "rpm", "")
    add("ch05_hpftp", "D_imp", 0.3048, "m", "12 in 임펠러")
    add("ch05_hpftp", "U_tip", fmt(u, 1), "m/s", "πDN/60")
    add("ch05_hpftp", "H_stage", fmt(h_stage, 0), "m", "3단 중 한 단 양정")
    add("ch05_hpftp", "psi_stage", fmt(psi, 3), "–", "Δh_stage/U²")
    add("ch05_hpftp", "Ns", fmt(ns, 1), "rpm·m³/s·m", "Ns = N√Q/H^0.75")
    add("ch05_hpftp", "Os", fmt(0.0189 * ns, 2), "–", "무차원 Ωs = 0.0189·Ns")
    add("ch05_hpftp", "P_per_kg", fmt(p_shaft / m / 1000.0, 1), "kJ/kg", "축 일/질량")
    # LPFTP (저압 연료 터보펌프)
    q_lp = q
    dp_lp = 1.903e6 - 0.207e6
    h_lp = (dp_lp / rho) / G
    ns_lp = ns_metric(16185.0, q_lp, h_lp)
    add("ch05_hpftp", "LPFTP_N", 16185, "rpm", "축류 펌프")
    add("ch05_hpftp", "LPFTP_dp", fmt(dp_lp / 1e6, 2), "MPa", "30→276 psia")
    add("ch05_hpftp", "LPFTP_H", fmt(h_lp, 0), "m", "")
    add("ch05_hpftp", "LPFTP_Ns", fmt(ns_lp, 1), "rpm·m³/s·m", "낮은 회전수 → 낮은 Ns")

    # ── F-1 터보펌프 ──
    n_f1 = 5492.0
    q_lox = 25063.0 * 0.00378541 / 60.0     # gpm → m³/s
    q_rp1 = 15621.0 * 0.00378541 / 60.0
    dp_lox = (1602.0 - 65.0) * 6894.76
    dp_rp1 = (1870.0 - 45.0) * 6894.76
    p_lox = q_lox * dp_lox
    p_rp1 = q_rp1 * dp_rp1
    p_turb_f1 = 53146.0 * HP
    npsh_lox = (65.0 * 6894.76 - P_ATM) / (RHO_LOX * G)
    npsh_rp1 = (45.0 * 6894.76 - 100.0) / (RHO_RP1 * G)
    ss_lox = n_f1 * math.sqrt(q_lox) / npsh_lox ** 0.75
    ss_lox_us = n_f1 * math.sqrt(25063.0) / (npsh_lox * 3.28084) ** 0.75
    h_lox_pump = dp_lox / (RHO_LOX * G)
    add("ch05_f1", "N", 5492, "rpm", "터빈·펌프 한 축")
    add("ch05_f1", "Q_LOX", fmt(q_lox, 3), "m³/s", "25,063 gpm")
    add("ch05_f1", "Q_RP1", fmt(q_rp1, 3), "m³/s", "15,621 gpm")
    add("ch05_f1", "dp_LOX", fmt(dp_lox / 1e6, 2), "MPa", "65→1,602 psia")
    add("ch05_f1", "dp_RP1", fmt(dp_rp1 / 1e6, 2), "MPa", "45→1,870 psia")
    add("ch05_f1", "P_LOX_hyd", fmt(p_lox / 1e6, 2), "MW", "")
    add("ch05_f1", "P_RP1_hyd", fmt(p_rp1 / 1e6, 2), "MW", "")
    add("ch05_f1", "P_hyd_total", fmt((p_lox + p_rp1) / 1e6, 2), "MW", "")
    add("ch05_f1", "P_turbine", fmt(p_turb_f1 / 1e6, 2), "MW", "53,146 bhp")
    add("ch05_f1", "eta_pumps", fmt((p_lox + p_rp1) / p_turb_f1 * 100.0, 1), "%", "수력 일 ÷ 터빈 일")
    add("ch05_f1", "NPSH_LOX", fmt(npsh_lox, 1), "m", "(65 psia − p_v)/(ρg)")
    add("ch05_f1", "NPSH_RP1", fmt(npsh_rp1, 1), "m", "RP-1 증기압 무시")
    add("ch05_f1", "Ss_LOX_metric", fmt(ss_lox, 0), "m", "N√Q/NPSH^0.75")
    add("ch05_f1", "Ss_LOX_US", fmt(ss_lox_us, 0), "–", "rpm·√gpm/ft^0.75")
    add("ch05_f1", "H_LOX_pump", fmt(h_lox_pump, 0), "m", "펌프 전양정")
    add("ch05_f1", "inducer_head_lo", fmt(0.02 * h_lox_pump, 0), "m", "인듀서 양정 2 %")
    add("ch05_f1", "inducer_head_hi", fmt(0.10 * h_lox_pump, 0), "m", "인듀서 양정 10 %")
    add("ch05_f1", "GG_flow", fmt(167.0, 0), "lb/s", "가스 발생기 167 lb/s")
    add("ch05_f1", "GG_share", fmt(167.0 / 5736.0 * 100.0, 2), "%", "전 추진제 대비")
    add("ch05_f1", "turb_PR", fmt(945.0 / 58.0, 1), "–", "945→58 psia")
    add("ch05_f1", "turb_Tin_C", fmt((1453.0 - 32.0) / 1.8, 1), "°C", "1,453 °F")
    add("ch05_f1", "turb_Tin_K", fmt((1453.0 - 32.0) / 1.8 + 273.15, 1), "K", "")
    # F-1 터빈 비속도 (출구 체적유량 기준)
    T_out_f1 = (1152.0 - 32.0) / 1.8 + 273.15
    q_out_f1 = (172.0 * 0.45359237) / (58.0 * 6894.76 / (287.0 * T_out_f1))
    dh_f1 = CP_G * ((1453.0 - 1152.0) / 1.8) / 1000.0
    ns_f1_t = ns_metric(n_f1, q_out_f1, dh_f1 * 1000.0 / G)
    add("ch05_f1", "turb_Qout", fmt(q_out_f1, 3), "m³/s", "출구 1,152 °F, 58 psia")
    add("ch05_f1", "turb_dh", fmt(dh_f1, 1), "kJ/kg", "")
    add("ch05_f1", "turb_Ns", fmt(ns_f1_t, 1), "rpm·m³/s·m", "충동·2단 터빈")

    # ── 터보펌프 비교 표 ──
    add("ch05_compare", "F1_thrust_kN", 6770, "kN", "1,522,000 lbf 해수면")
    add("ch05_compare", "F1_pc_bar", fmt(1125.0 * 6894.76 / 1e5, 1), "bar", "1,125 psia")
    add("ch05_compare", "F1_mdot", fmt(5736.0 * 0.45359237, 0), "kg/s", "5,736 lb/s")
    add("ch05_compare", "F1_turb_MW", fmt(p_turb_f1 / 1e6, 1), "MW", "53,146 bhp")
    add("ch05_compare", "RS25_thrust_kN", fmt(418000 * 4.44822 / 1000.0, 0), "kN", "418,000 lbf 해수면 109 %")
    add("ch05_compare", "RS25_pc_bar", fmt(2994.0 * 6894.76 / 1e5, 1), "bar", "2,994 psia")
    add("ch05_compare", "RS25_lox_kgs", fmt(1153.0 * 0.45359237, 0), "kg/s", "HPOTP 1,153 lb/s")
    add("ch05_compare", "RS25_h2_kgs", fmt(162.0 * 0.45359237, 0), "kg/s", "HPFTP 약 162 lb/s")
    add("ch05_compare", "RS25_HPFTP_MW", 53.05, "MW", "71,140 hp")
    add("ch05_compare", "RS25_HPOTP_MW", fmt(23260 * HP / 1e6, 1), "MW", "23,260 hp")
    add("ch05_compare", "Merlin1D_thrust_kN", 845, "kN", "해수면")
    add("ch05_compare", "Merlin1D_pc_bar", 97.0, "bar", "9.7 MPa")
    add("ch05_compare", "Merlin1D_N", 36000, "rpm", "단일축 LOX·RP-1 쌍임펠러")
    add("ch05_compare", "Merlin1D_P", 7.5, "MW", "10,000 hp")
    add("ch05_compare", "Merlin1D_flow", fmt(305, 0), "kg/s", "LOX 214 + RP-1 91 (추정)")
    add("ch05_compare", "Raptor2_thrust_kN", fmt(230 * 9.80665, 0), "kN", "230 tf 해수면")
    add("ch05_compare", "Raptor2_pc_bar", 300, "bar", "Raptor 2")
    add("ch05_compare", "Raptor2_T_preburner_K", 811, "K", "공개 해석 예 (FFSC)")
    add("ch05_compare", "Raptor3_pc_bar", 350, "bar", "2023 시험 기준")

    # ── 5장 예제 1 (RS-25 HPFTP) ──
    add("ch05_ex1", "Q", fmt(q, 3), "m³/s", "")
    add("ch05_ex1", "P_hyd", fmt(p_hyd / 1e6, 1), "MW", "")
    add("ch05_ex1", "eta_pump", fmt(eta * 100.0, 1), "%", "")
    add("ch05_ex1", "H_stage", fmt(h_stage, 0), "m", "")
    add("ch05_ex1", "U_tip", fmt(u, 1), "m/s", "")
    add("ch05_ex1", "psi_stage", fmt(psi, 3), "–", "")
    add("ch05_ex1", "Ns", fmt(ns, 1), "rpm·m³/s·m", "")
    add("ch05_ex1", "Os", fmt(0.0189 * ns, 2), "–", "")
    add("ch05_ex1", "P_per_kg", fmt(p_shaft / m / 1000.0, 1), "kJ/kg", "")
    add("ch05_ex1", "LPFTP_ratio", fmt(1.903 / 0.207, 1), "배", "30→276 psia")
    add("ch05_ex1", "LPFTP_Ns", fmt(ns_lp, 1), "rpm·m³/s·m", "")

    # ── 5장 예제 2 (F-1 NPSH·흡입 비속도) ──
    add("ch05_ex2", "NPSH_LOX", fmt(npsh_lox, 1), "m", "")
    add("ch05_ex2", "NPSH_RP1", fmt(npsh_rp1, 1), "m", "")
    add("ch05_ex2", "Ss_LOX_metric", fmt(ss_lox, 0), "m", "")
    add("ch05_ex2", "Ss_LOX_US", fmt(ss_lox_us, 0), "–", "")
    add("ch05_ex2", "status", "인듀서 필요", "–", "Ss 200 m(10,000 US) 초과")
    add("ch05_ex2", "tank_p_for_25m_MPa", fmt((P_ATM + RHO_LOX * G * 25.0) / 1e6, 3), "MPa", "액주 없이 NPSH 25 m")
    add("ch05_ex2", "tank_p_for_25m_psia", fmt((P_ATM + RHO_LOX * G * 25.0) / 6894.76, 1), "psia", "")
    add("ch05_ex2", "NPSH_tank20_15m", fmt((20.0 * 6894.76 + RHO_LOX * G * 15.0 - P_ATM) / (RHO_LOX * G), 1), "m", "탱크 20 psia + 15 m 액주")


# ======================================================================
#  6장 — 터보차저 · 비속도 · 1D 비교
# ======================================================================
def ch06():
    # ── 터보차저 1D ──
    m_c = 0.25
    T_c_in, p_c_in, pr_c, eta_c = 298.0, 1.0, 2.0, 0.75
    t_s, t_out = comp_t(p_c_in, T_c_in, pr_c, eta_c)
    w_c = CP_A * (t_out - T_c_in) / 1000.0
    p_c = m_c * w_c
    rho_in = 1.0e5 / (287.05 * T_c_in)
    q_c = m_c / rho_in
    d_imp = 0.060
    u_tip = math.pi * d_imp * 110000.0 / 60.0
    n_tc = 110000.0
    h_c = (CP_A * (t_s - T_c_in)) / G
    ns_c = ns_metric(n_tc, q_c, h_c)

    m_t = 0.26
    T_t_in, pr_t, eta_t = 950.0, 1.6, 0.72
    t_ts, t_tout = turb_t(T_t_in, pr_t, eta_t, gamma=GAMMA_G)
    w_t = CP_G * (T_t_in - t_tout) / 1000.0
    p_t = m_t * w_t
    rho_out = 1.0e5 / (287.05 * t_tout)
    q_t = m_t / rho_out
    h_t = (CP_G * (T_t_in - t_ts)) / G
    ns_t = ns_metric(n_tc, q_t, h_t)

    add("ch06_turbo", "comp_PR", fmt(pr_c, 2), "–", "")
    add("ch06_turbo", "comp_Tout", fmt(t_out, 1), "K", "298 K 입구, eta 0.75")
    add("ch06_turbo", "comp_Tout_C", fmt(t_out - 273.15, 1), "°C", "")
    add("ch06_turbo", "comp_w", fmt(w_c, 1), "kJ/kg", "")
    add("ch06_turbo", "comp_P", fmt(p_c, 1), "kW", "0.25 kg/s")
    add("ch06_turbo", "comp_Q", fmt(q_c, 3), "m³/s", "")
    add("ch06_turbo", "N", 110000, "rpm", "예시 회전수")
    add("ch06_turbo", "U_tip", fmt(u_tip, 1), "m/s", "D 60 mm, 110,000 rpm")
    add("ch06_turbo", "comp_Ns", fmt(ns_c, 1), "rpm·m³/s·m", "")
    add("ch06_turbo", "comp_Os", fmt(0.0189 * ns_c, 2), "–", "")
    add("ch06_turbo", "turb_PR", fmt(pr_t, 2), "–", "")
    add("ch06_turbo", "turb_Tout", fmt(t_tout, 1), "K", "950 K 입구, eta 0.72")
    add("ch06_turbo", "turb_Tout_C", fmt(t_tout - 273.15, 1), "°C", "")
    add("ch06_turbo", "turb_w", fmt(w_t, 1), "kJ/kg", "")
    add("ch06_turbo", "turb_P", fmt(p_t, 1), "kW", "0.26 kg/s")
    add("ch06_turbo", "turb_Qout", fmt(q_t, 3), "m³/s", "")
    add("ch06_turbo", "turb_Ns", fmt(ns_t, 1), "rpm·m³/s·m", "")
    add("ch06_turbo", "turb_Os", fmt(0.0189 * ns_t, 2), "–", "")
    add("ch06_turbo", "balance", fmt(p_t - p_c, 1), "kW", "터빈 − 압축기")
    # 같은 축에서 터빈이 압축기를 돌리려면 필요한 터빈 압력비
    pr_bal = (1.0 - (p_c / (m_t * CP_G / 1000.0 * eta_t * T_t_in))) ** (-1.0 / ((GAMMA_G - 1.0) / GAMMA_G))
    add("ch06_turbo", "turb_PR_balance", fmt(pr_bal, 2), "–", "P_t = P_c 맞춤")

    # ── 비속도로 줄 세우기 (7대) ──
    # 1) 터보익스팬더 — 질소 5→1 bar, 300 K, 2 kg/s, 30,000 rpm
    q_te = 2.0 / (5.0e5 / (287.05 * 300.0))
    dh_te_s = CP_A * (300.0 - 300.0 * 5.0 ** (-0.2857)) / 1000.0
    h_te = dh_te_s * 1000.0 / G
    ns_te = ns_metric(30000.0, q_te, h_te)
    add("ch06_ns", "TE_Ns", fmt(ns_te, 1), "rpm·m³/s·m", "터보익스팬더 30,000 rpm")
    add("ch06_ns", "TE_Os", fmt(0.0189 * ns_te, 2), "–", "")
    add("ch06_ns", "TE_P", fmt(0.80 * dh_te_s * 2.0, 1), "kW", "eta_t 0.80")

    # 2) 로켓 터보펌프 — RS-25 HPFTP (5장 값)
    q_r = 73.0 / RHO_LH2
    h_r = ((45.0e6 - 1.9e6) / RHO_LH2) / 3.0 / G
    ns_r = ns_metric(35360.0, q_r, h_r)
    add("ch06_ns", "RocketPump_Ns", fmt(ns_r, 1), "rpm·m³/s·m", "RS-25 HPFTP 1단 기준")
    add("ch06_ns", "RocketPump_Os", fmt(0.0189 * ns_r, 2), "–", "")
    add("ch06_ns", "RocketPump_P", 53050.0, "kW", "53.05 MW")

    # 3) ACM 터빈 — 0.5 kg/s, 2.15→0.8 bar, 283 K, 50,000 rpm
    q_acm = 0.5 / (2.15e5 / (287.05 * 283.0))
    dh_acm_s = CP_A * (283.0 - 283.0 * 2.15 / 0.8) ** 0  # placeholder (아래에서 다시 계산)
    dh_acm_s = CP_A * (283.0 - 283.0 * (0.8 / 2.15) ** 0.2857) / 1000.0
    h_acm = dh_acm_s * 1000.0 / G
    ns_acm = ns_metric(50000.0, q_acm, h_acm)
    add("ch06_ns", "ACM_Ns", fmt(ns_acm, 1), "rpm·m³/s·m", "ACM 터빈 50,000 rpm")
    add("ch06_ns", "ACM_Os", fmt(0.0189 * ns_acm, 2), "–", "")
    add("ch06_ns", "ACM_P", fmt(0.80 * dh_acm_s * 0.5, 1), "kW", "")

    # 4) 원심 압축기 1단 — 6 kg/s, PR 2.5, 20,000 rpm, eta 0.80
    q_cc = (6.0 / 1.2)
    dh_cc_s = CP_A * 288.15 * (2.5 ** 0.2857 - 1.0) / 1000.0
    h_cc = dh_cc_s * 1000.0 / G
    ns_cc = ns_metric(20000.0, q_cc, h_cc)
    add("ch06_ns", "CentComp_Ns", fmt(ns_cc, 1), "rpm·m³/s·m", "원심 1단 20,000 rpm")
    add("ch06_ns", "CentComp_Os", fmt(0.0189 * ns_cc, 2), "–", "")
    add("ch06_ns", "CentComp_P", fmt(dh_cc_s / 0.80 * 6.0, 0), "kW", "eta_c 0.80")

    # 5) 터보차저 압축기 (위 값)
    add("ch06_ns", "TCComp_Ns", fmt(ns_c, 1), "rpm·m³/s·m", "터보차저 110,000 rpm")
    add("ch06_ns", "TCComp_Os", fmt(0.0189 * ns_c, 2), "–", "")
    add("ch06_ns", "TCComp_P", fmt(p_c, 1), "kW", "")

    # 6) 터보차저 터빈 (위 값)
    add("ch06_ns", "TCTurb_Ns", fmt(ns_t, 1), "rpm·m³/s·m", "터보차저 터빈 110,000 rpm")
    add("ch06_ns", "TCTurb_Os", fmt(0.0189 * ns_t, 2), "–", "")
    add("ch06_ns", "TCTurb_P", fmt(p_t, 1), "kW", "")

    # 7) 축류 압축기 한 단 — 30 kg/s, 단당 PR 1.32, 12,000 rpm, eta 0.90
    q_ax = 30.0 / 1.2
    dh_ax_s = CP_A * 288.15 * (1.32 ** 0.2857 - 1.0) / 1000.0
    h_ax = dh_ax_s * 1000.0 / G
    ns_ax = ns_metric(12000.0, q_ax, h_ax)
    add("ch06_ns", "AxComp_Ns", fmt(ns_ax, 1), "rpm·m³/s·m", "9단 축류의 한 단 12,000 rpm")
    add("ch06_ns", "AxComp_Os", fmt(0.0189 * ns_ax, 2), "–", "")
    add("ch06_ns", "AxComp_P_stage", fmt(dh_ax_s / 0.90 * 30.0, 0), "kW", "한 단")
    add("ch06_ns", "AxComp_P_total", fmt(dh_ax_s / 0.90 * 30.0 * 9.0, 0), "kW", "9단")

    # 8) 축류 터빈 한 단 — 30 kg/s, Δh 120 kJ/kg, 1,700 K 입구, 10,000 rpm, 출구 1,100 K·1 bar
    q_at = 30.0 / (1.0e5 / (287.05 * 1100.0))
    h_at = 120.0e3 / G
    ns_at = ns_metric(10000.0, q_at, h_at)
    add("ch06_ns", "AxTurb_Ns", fmt(ns_at, 1), "rpm·m³/s·m", "축류 터빈 한 단 10,000 rpm")
    add("ch06_ns", "AxTurb_Os", fmt(0.0189 * ns_at, 2), "–", "")
    add("ch06_ns", "AxTurb_P", fmt(0.90 * 120.0 * 30.0, 0), "kW", "eta 0.90")

    # ── 6장 예제 1 (터보차저) ──
    add("ch06_ex1", "comp_Tout", fmt(t_out, 1), "K", "")
    add("ch06_ex1", "comp_w", fmt(w_c, 1), "kJ/kg", "")
    add("ch06_ex1", "comp_P", fmt(p_c, 1), "kW", "")
    add("ch06_ex1", "turb_Tout", fmt(t_tout, 1), "K", "")
    add("ch06_ex1", "turb_w", fmt(w_t, 1), "kJ/kg", "")
    add("ch06_ex1", "turb_P", fmt(p_t, 1), "kW", "")
    add("ch06_ex1", "N", 110000, "rpm", "")
    add("ch06_ex1", "U_tip", fmt(u_tip, 1), "m/s", "")
    add("ch06_ex1", "comp_Ns", fmt(ns_c, 1), "rpm·m³/s·m", "")
    add("ch06_ex1", "comp_Os", fmt(0.0189 * ns_c, 2), "–", "")
    add("ch06_ex1", "turb_Ns", fmt(ns_t, 1), "rpm·m³/s·m", "")
    add("ch06_ex1", "balance", fmt(p_t - p_c, 1), "kW", "")
    add("ch06_ex1", "turb_PR_balance", fmt(pr_bal, 2), "–", "")

    # ── 6장 예제 2 (비속도 줄 세우기) ──
    add("ch06_ex2", "TE_Ns", fmt(ns_te, 1), "rpm·m³/s·m", "")
    add("ch06_ex2", "TE_Os", fmt(0.0189 * ns_te, 2), "–", "")
    add("ch06_ex2", "ACM_Ns", fmt(ns_acm, 1), "rpm·m³/s·m", "")
    add("ch06_ex2", "CentComp_Ns", fmt(ns_cc, 1), "rpm·m³/s·m", "")
    add("ch06_ex2", "AxComp_Ns", fmt(ns_ax, 1), "rpm·m³/s·m", "")
    add("ch06_ex2", "RocketPump_Ns", fmt(ns_r, 1), "rpm·m³/s·m", "")
    # 터보익스팬더 회전수를 60,000 rpm으로 올리면
    add("ch06_ex2", "TE_Ns_60k", fmt(ns_te * 2.0, 1), "rpm·m³/s·m", "60,000 rpm")
    # ACM 터빈을 2 bar→1 bar로 (PR 2) 바꾸면
    dh_acm2 = CP_A * (283.0 - 283.0 * 0.5 ** 0.2857) / 1000.0
    ns_acm2 = ns_metric(50000.0, 0.5 / (2.0e5 / (287.05 * 283.0)), dh_acm2 * 1000.0 / G)
    add("ch06_ex2", "ACM_Ns_PR2", fmt(ns_acm2, 1), "rpm·m³/s·m", "2→1 bar, 283 K")

    # ── 1D 스윕 (ACM 터빈 팽창비, 원심 압축기 압력비) ──
    for pr in (2.0, 2.5, 3.0, 3.5, 4.0):
        t_s, t_a = turb_t(283.0, pr, 0.80)
        add("ch06_sweep_acm", "PR_%.1f" % pr, fmt(t_a - 273.15, 1), "°C", "출구 온도, 283 K 입구")
        add("ch06_sweep_acm", "w_%.1f" % pr, fmt(CP_A * (283.0 - t_a) / 1000.0, 1), "kJ/kg", "")
    for pr in (1.5, 2.0, 2.5, 3.0, 4.0, 6.0):
        t_s, t_a = comp_t(288.15, 288.15, pr, 0.80)
        ww = CP_A * (t_a - 288.15) / 1000.0
        qq = 6.0 / 1.2
        hh = (CP_A * (t_s - 288.15)) / G
        add("ch06_sweep_comp", "PR_%.1f_Tout" % pr, fmt(t_a, 1), "K", "288.15 K 입구, eta 0.80")
        add("ch06_sweep_comp", "PR_%.1f_w" % pr, fmt(ww, 1), "kJ/kg", "")
        add("ch06_sweep_comp", "PR_%.1f_Ns" % pr, fmt(ns_metric(20000.0, qq, hh), 1), "rpm·m³/s·m", "6 kg/s, 20,000 rpm")


def main():
    ch04()
    ch05()
    ch06()
    with open("turbomachinery_compare_1d.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=["section", "name", "value", "unit", "note"])
        w.writeheader()
        w.writerows(rows)
    print("rows:", len(rows))
    for r in rows:
        print("%-22s %-26s %12s %-16s %s" % (r["section"], r["name"], r["value"], r["unit"], r["note"]))


if __name__ == "__main__":
    main()
