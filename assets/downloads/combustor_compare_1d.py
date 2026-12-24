#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""24편 「연소기 총람」 2부(4~6장) 통합 계산기 — 레일리 유동·열적 폐색, 고체 연소·음향 모드,
c*·L*, C-J 폭굉과 5대 연소기 1D 비교.

표준 라이브러리만 쓴다. 실행:  python3 combustor_compare_1d.py
같은 폴더에 combustor_compare_1d.csv 를 쓴다 (section,name,value,unit,note).
모든 값은 본문에 적은 가정과 식에서 그대로 나온다.
1부 combustor_overview.py 와 같은 상수(LHV_JETA 43.0 MJ/kg, FAR_ST 0.0680,
R_AIR 287.05, GAMMA 1.4, CP_GAS 1.20 kJ/(kg K))를 쓴다.
"""
import csv
import math
import os

GAMMA = 1.4
R_AIR = 287.05
CP_GAS = 1.20e3        # J/(kg K), 연소 가스 어림 (1부와 같음)
LHV_JETA = 43.0e6      # J/kg
FAR_ST = 0.0680        # Jet A-1 화학양론 연료-공기비
LHV_H2 = 120.0e6       # J/kg
FAR_ST_H2 = 0.0292     # H2 화학양론 연료-공기비
G0 = 9.80665
P_SEA = 101325.0

ROWS = []


def add(section, name, value, unit, note=""):
    if isinstance(value, float):
        s = f"{value:.6g}"
    else:
        s = str(value)
    ROWS.append((section, name, s, unit, note))
    return value


# ---------------------------------------------------------------- 표준 대기
def stdatm(h_m):
    """ISA 0~32 km: (T [K], p [Pa])."""
    if h_m <= 11000.0:
        T = 288.15 - 0.0065 * h_m
        p = P_SEA * (T / 288.15) ** 5.25588
    elif h_m <= 20000.0:
        T = 216.65
        p = 22632.1 * math.exp(-(h_m - 11000.0) / 6341.62)
    else:
        T = 216.65 + 0.001 * (h_m - 20000.0)
        p = 5474.89 * (T / 216.65) ** (-34.1632)
    return T, p


def sound_speed(T, gamma=GAMMA, R=R_AIR):
    return math.sqrt(gamma * R * T)


# ---------------------------------------------------------------- 레일리 유동
def rayleigh_T0_ratio(M, g=GAMMA):
    """T0 / T0* — 마하 M에서 열적 폐색(M=1)까지의 정온도 비."""
    return 2.0 * (1.0 + g) * M * M / (1.0 + g * M * M) ** 2 * (1.0 + (g - 1.0) / 2.0 * M * M)


def rayleigh_p_ratio(M, g=GAMMA):
    """p / p* — 정압 비(폐색 때 p* = 1)."""
    return (1.0 + g) / (1.0 + g * M * M)


def rayleigh_p0_ratio(M, g=GAMMA):
    """p0 / p0* — 총압 비(폐색 때 p0* = 1)."""
    return (1.0 + g) / (1.0 + g * M * M) * ((2.0 + (g - 1.0) * M * M) / (g + 1.0)) ** (g / (g - 1.0))


def solve_M_from_T0_ratio(ratio, branch="sub", g=GAMMA):
    """T0/T0* = ratio 를 만족하는 M (branch: 'sub' 0~1, 'sup' 1~10)."""
    lo, hi = (1e-5, 1.0) if branch == "sub" else (1.0, 10.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rayleigh_T0_ratio(mid, g) > ratio:   # T0/T0* 는 M=1에서 최대 1
            if branch == "sub":
                hi = mid
            else:
                lo = mid
        else:
            if branch == "sub":
                lo = mid
            else:
                hi = mid
    return 0.5 * (lo + hi)


def normal_shock_p0_ratio(M, g=GAMMA):
    """수직 충격파 전후 총압력비 p02/p01."""
    return (((g + 1.0) * M * M) / ((g - 1.0) * M * M + 2.0)) ** (g / (g - 1.0)) * \
           ((g + 1.0) / (2.0 * g * M * M - (g - 1.0))) ** (1.0 / (g - 1.0))


def mil_recovery(M):
    """MIL-E-5008B 아음속 연소 흡입구 총압 회복률 (1 < M < 5 외삽 포함)."""
    return 1.0 - 0.075 * (M - 1.0) ** 1.35


# ---------------------------------------------------------------- 레일리 표
def rayleigh():
    for M in (0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60):
        add("rayleigh_sub", f"M_{M:.2f}/T0_star_over_T0", 1.0 / rayleigh_T0_ratio(M), "-", "열폐색까지 온도비")
        add("rayleigh_sub", f"M_{M:.2f}/p_star_over_p", 1.0 / rayleigh_p_ratio(M), "-", "폐색까지 정압 변화 p*/p")
        add("rayleigh_sub", f"M_{M:.2f}/p0_star_over_p0", 1.0 / rayleigh_p0_ratio(M), "-", "폐색까지 총압력비 p0*/p0")
    for M in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0):
        add("rayleigh_sup", f"M_{M:.1f}/T0_star_over_T0", 1.0 / rayleigh_T0_ratio(M), "-", "초음속 가지: 열폐색까지 온도비")
        add("rayleigh_sup", f"M_{M:.1f}/p_star_over_p", 1.0 / rayleigh_p_ratio(M), "-")
        add("rayleigh_sup", f"M_{M:.1f}/p0_star_over_p0", 1.0 / rayleigh_p0_ratio(M), "-")

    # 비행 마하 3~7 (11 km) — 램→스크램 전환의 온도·회복률
    for M in (3.0, 4.0, 5.0, 6.0, 7.0):
        T, p = stdatm(11000.0)
        T0 = T * (1.0 + (GAMMA - 1.0) / 2.0 * M * M)
        p0 = p * (1.0 + (GAMMA - 1.0) / 2.0 * M * M) ** (GAMMA / (GAMMA - 1.0))
        add("flight_11km", f"M{M:.0f}/T0", T0, "K", "11 km 정체 온도")
        add("flight_11km", f"M{M:.0f}/p0", p0 / 1e6, "MPa", "11 km 정체 압력")
        add("flight_11km", f"M{M:.0f}/T_t4_2400_over_T0", 2400.0 / T0, "-", "출구 2,400 K 한도에서 쓸 수 있는 온도비")
        add("flight_11km", f"M{M:.0f}/normal_shock_p0_ratio", normal_shock_p0_ratio(M), "-", "수직 충격파 총압력비")
        add("flight_11km", f"M{M:.0f}/MIL_recovery", mil_recovery(M), "-", "1-0.075(M-1)^1.35")
        add("flight_11km", f"M{M:.0f}/T0star_sub_Mc0.30", T0 / rayleigh_T0_ratio(0.30), "K", "아음속 연소 M 0.30의 폐색 온도")
        add("flight_11km", f"M{M:.0f}/T0star_sup_Mc2.5", T0 / rayleigh_T0_ratio(2.5), "K", "스크램(초음속 연소) M 2.5의 폐색 온도")
        add("flight_11km", f"M{M:.0f}/T0star_sup_Mc3.0", T0 / rayleigh_T0_ratio(3.0), "K", "스크램 M 3.0의 폐색 온도")


# ---------------------------------------------------------------- 4장
def ch04():
    # --- 램제트 설계점: M 3.0 · 12 km · T_t4 2,100 K
    T, p = stdatm(12000.0)
    a = sound_speed(T)
    M0 = 3.0
    V0 = M0 * a
    T0 = T * (1.0 + 0.2 * M0 * M0)
    p0 = p * (1.0 + 0.2 * M0 * M0) ** 3.5
    add("ch04_ramjet", "altitude", 12.0, "km")
    add("ch04_ramjet", "T_amb", T, "K")
    add("ch04_ramjet", "p_amb_kPa", p / 1e3, "kPa")
    add("ch04_ramjet", "a_amb", a, "m/s")
    add("ch04_ramjet", "V0", V0, "m/s")
    add("ch04_ramjet", "T0", T0, "K", "M3 정체 온도")
    add("ch04_ramjet", "p0_MPa", p0 / 1e6, "MPa")
    rec = mil_recovery(M0)
    add("ch04_ramjet", "MIL_recovery", rec, "-")
    p03 = p0 * rec
    add("ch04_ramjet", "p03_MPa", p03 / 1e6, "MPa")
    Tt4 = 2100.0
    ratio = Tt4 / T0
    add("ch04_ramjet", "T_t4", Tt4, "K")
    add("ch04_ramjet", "T_ratio_t4_t3", ratio, "-")
    Mc = solve_M_from_T0_ratio(1.0 / ratio, "sub")
    add("ch04_ramjet", "Mc_design", Mc, "-", "T_t4/T_t3를 꽉 채우는 폐색 입구 마하")
    add("ch04_ramjet", "T0star_over_T0_at_Mc", 1.0 / rayleigh_T0_ratio(Mc), "-")
    add("ch04_ramjet", "p_exit_over_p_in", 1.0 / rayleigh_p_ratio(Mc), "-", "일정 단면적 레일리 열폐색 정압비 p*/p3")
    add("ch04_ramjet", "p04_over_p03", 1.0 / rayleigh_p0_ratio(Mc), "-", "레일리 총압력비(폐색)")
    add("ch04_ramjet", "dp0_loss_pct", (1.0 - 1.0 / rayleigh_p0_ratio(Mc)) * 100.0, "%")
    q_add = CP_GAS * (Tt4 - T0)
    add("ch04_ramjet", "q_add_MJ_kg", q_add / 1e6, "MJ/kg")
    phi = q_add / (FAR_ST * LHV_JETA * 0.90)
    add("ch04_ramjet", "phi_design", phi, "-", "η_b 0.90 · Jet A")
    add("ch04_ramjet", "mdot_fuel_30kgs", 30.0 * phi * FAR_ST, "kg/s")
    # M_c 0.30으로 들어갔다면
    T0star_030 = T0 / rayleigh_T0_ratio(0.30)
    add("ch04_ramjet", "T0star_if_Mc_0.30", T0star_030, "K", "M 0.30에서 열폐색 상한")
    add("ch04_ramjet", "q_max_if_Mc_0.30", CP_GAS * (T0star_030 - T0) / 1e6, "MJ/kg")
    add("ch04_ramjet", "p_star_over_p_if_Mc_0.30", 1.0 / rayleigh_p_ratio(0.30), "-")
    add("ch04_ramjet", "p04_over_p03_if_Mc_0.30", 1.0 / rayleigh_p0_ratio(0.30), "-")

    # --- 전환 대역: 11 km에서 T_t4 2,400 K에 닿는 조건
    for M0 in (3.0, 4.0, 5.0, 6.0):
        T, p = stdatm(11000.0)
        T0 = T * (1.0 + 0.2 * M0 * M0)
        ratio = 2400.0 / T0
        add("ch04_crossover", f"M{M0:.0f}/T_t4_2400_over_T0", ratio, "-")
        if ratio < 1.0 / rayleigh_T0_ratio(0.03):
            add("ch04_crossover", f"M{M0:.0f}/Mc_sub_needed", solve_M_from_T0_ratio(1.0 / ratio, "sub"), "-", "아음속 연소로 2,400 K에 닿는 입구 마하")
        # 초음속 가지: T0*/T0 = ratio 를 만족하는 Mc가 있으면
        add("ch04_crossover", f"M{M0:.0f}/T0star_sup_Mc2.5", T0 / rayleigh_T0_ratio(2.5), "K")
        add("ch04_crossover", f"M{M0:.0f}/T0star_sup_Mc3.0", T0 / rayleigh_T0_ratio(3.0), "K")
    # 11 km에서 T0*(Mc) = 2,400 K가 되는 비행 마하
    T, p = stdatm(11000.0)
    for Mc in (2.5, 3.0):
        T0_need = 2400.0 * rayleigh_T0_ratio(Mc)
        Mneed = math.sqrt((T0_need / T - 1.0) / 0.2)
        add("ch04_crossover", f"flight_M_where_T0star_Mc{Mc}_is_2400K", Mneed, "-", "11 km · 스크램 초음속 연소의 2,400 K 도달 비행 마하")

    # --- 스크램제트 설계점: M 6.0 · 25 km
    T, p = stdatm(25000.0)
    a = sound_speed(T)
    M0 = 6.0
    V0 = M0 * a
    T0 = T * (1.0 + 0.2 * M0 * M0)
    p0 = p * (1.0 + 0.2 * M0 * M0) ** 3.5
    add("ch04_scram", "altitude", 25.0, "km")
    add("ch04_scram", "T_amb", T, "K")
    add("ch04_scram", "p_amb_kPa", p / 1e3, "kPa")
    add("ch04_scram", "a_amb", a, "m/s")
    add("ch04_scram", "V0", V0, "m/s")
    add("ch04_scram", "T0", T0, "K")
    add("ch04_scram", "p0_MPa", p0 / 1e6, "MPa")
    rec = mil_recovery(M0)
    add("ch04_scram", "MIL_recovery", rec, "-")
    add("ch04_scram", "p03_MPa", p0 * rec / 1e6, "MPa")
    for Mc in (2.5, 3.0):
        T0s = T0 / rayleigh_T0_ratio(Mc)
        tag = f"Mc_{Mc:.1f}"
        add("ch04_scram", f"{tag}/T0_star_over_T0", 1.0 / rayleigh_T0_ratio(Mc), "-")
        add("ch04_scram", f"{tag}/T0_star", T0s, "K", "레일리 열폐색 온도 상한")
        add("ch04_scram", f"{tag}/q_max_MJ_kg", CP_GAS * (T0s - T0) / 1e6, "MJ/kg")
        for Tt4 in (2400.0, 2600.0):
            r = Tt4 / T0s
            if r >= 1.0:
                add("ch04_scram", f"{tag}/T_t4_{int(Tt4)}/state", "choked", "-", "T_t4가 폐색 온도 이상")
            else:
                Me = solve_M_from_T0_ratio(r, "sup")
                add("ch04_scram", f"{tag}/T_t4_{int(Tt4)}/M_exit", Me, "-", "확산 없는 레일리 유선의 출구 마하")
                add("ch04_scram", f"{tag}/T_t4_{int(Tt4)}/p_exit_over_p_in", rayleigh_p_ratio(Mc) / rayleigh_p_ratio(Me), "-")
        # M_c 2.5에서 T_t4 2,600 K는 이미 폐색: 팍 줄 그대로 2,400 K만 계산
    add("ch04_scram", "Mc_2.5/T_t4_2400/p04_over_p03", rayleigh_p0_ratio(1.3863) / rayleigh_p0_ratio(2.5), "-", "일정 단면적 레일리 가열만 했을 때의 총압력비")
    add("ch04_scram", "phi_at_Tt4_2400", CP_GAS * (2400.0 - T0) / (FAR_ST * LHV_JETA * 0.80), "-", "η_b 0.80 · Jet A 계열")
    add("ch04_scram", "phi_at_Tt4_2600", CP_GAS * (2600.0 - T0) / (FAR_ST * LHV_JETA * 0.80), "-")


# ---------------------------------------------------------------- 5장
def ch05():
    # --- 고체 연소속도 법칙 r = a p^n (p MPa, r mm/s), AP/HTPB 계열 대표 어림
    a_s, n_s = 3.0, 0.35
    add("ch05_solid", "a_mm_s", a_s, "mm/s", "r = a·(p/MPa)^n, AP/HTPB 대표 어림")
    add("ch05_solid", "n", n_s, "-")
    add("ch05_solid", "pressure_exponent_1_over_1mn", 1.0 / (1.0 - n_s), "-", "p_c ∝ A_b^(1/(1-n))")
    for pp in (3.0, 5.0, 6.9, 10.0):
        add("ch05_solid", f"r_at_{pp:g}MPa", a_s * pp ** n_s, "mm/s")
    add("ch05_solid", "r_ratio_2x_p", 2.0 ** n_s, "-", "압력 2배 → 연소속도 몇 배")
    web = 40.0
    add("ch05_solid", "web_40mm_burn_time_at_5MPa", web / (a_s * 5.0 ** n_s), "s", "웹 40 mm · 5 MPa")
    # 하이브리드 회귀율 rdot = a G^n (G kg/(m2 s), r mm/s), HTPB 계열 대표 어림
    a_h, n_h = 0.050, 0.65
    add("ch05_hybrid", "a_mm_s", a_h, "mm/s")
    add("ch05_hybrid", "n", n_h, "-", "r_dot = a·G_ox^n, HTPB 계열 대표 어림")
    for G in (100.0, 200.0, 400.0):
        add("ch05_hybrid", f"rdot_G{G:g}", a_h * G ** n_h, "mm/s")
    add("ch05_hybrid", "rdot_ratio_2x_G", 2.0 ** n_h, "-", "산화제 유속 2배 → 회귀율 몇 배")
    # 포트 지름 50 → 80 mm에서 같은 산화제 유량일 때 G 변화
    mox = 0.5
    for D in (0.05, 0.08):
        A = math.pi / 4.0 * D * D
        add("ch05_hybrid", f"G_at_port_{int(D*1000)}mm", mox / A, "kg/(m2 s)", "ṁ_ox 0.5 kg/s")
    G1 = mox / (math.pi / 4.0 * 0.05 ** 2)
    G2 = mox / (math.pi / 4.0 * 0.08 ** 2)
    add("ch05_hybrid", "rdot_ratio_50_to_80mm", (G2 / G1) ** n_h, "-", "포트가 커지면 G가 줄어 회귀율이 식는다")

    # --- 로켓 연소실 음향 모드: D 0.40 m · L 0.60 m · T 3,500 K · γ 1.2 · MW 22 g/mol
    gamma_c, T_c, MW_c = 1.2, 3500.0, 0.022
    R_c = 8.314 / MW_c
    c_hot = math.sqrt(gamma_c * R_c * T_c)
    add("ch05_acoustics", "c_hot", c_hot, "m/s", "γ 1.2 · 3,500 K · MW 22 g/mol")
    forgot = 0
    for D, L, tag in ((0.40, 0.60, "D0.40_L0.60"), (1.00, 1.10, "F1_D1.00_L1.10")):
        add("ch05_acoustics", f"{tag}/1L", c_hot / (2.0 * L), "Hz", "세로 1차 f = c/2L")
        add("ch05_acoustics", f"{tag}/1T", 1.841 * c_hot / (math.pi * D), "Hz", "접선 1차 f = 1.841 c/πD")
        add("ch05_acoustics", f"{tag}/1R", 3.832 * c_hot / (math.pi * D), "Hz", "반경 1차 f = 3.832 c/πD")
    f1T = 1.841 * c_hot / (math.pi * 0.40)
    add("ch05_acoustics", "quarter_wave_depth_for_1T", c_hot / (4.0 * f1T), "m", "1T를 잡는 1/4파 공동 깊이 예")
    add("ch05_acoustics", "chug_line_A_0.005_L_1.0", (1.0 / (2 * math.pi)) * math.sqrt(1.2 * 7.0e6 * 0.005 / (0.05 * 1141.0 * 1.0)), "Hz",
        "처깅 어림: f=(1/2π)√(γ p_c A_l/(V_c ρ_l L_l)), p_c 7 MPa·V 0.05 m³·L 1 m")

    # --- c* 와 L* : RS-25급(실측 치수) · F-1급
    # RS-25: 목 면적 93.02 in², 주입구 D 17.74 in, 주입구–목 길이 14.7 in, 수축비 2.66
    At_rs = 93.02 * 0.00064516          # m²
    Ain_rs = At_rs * 2.66
    Lin_rs = 14.7 * 0.0254              # m
    V_rs = Lin_rs * (Ain_rs + At_rs + math.sqrt(Ain_rs * At_rs)) / 3.0   # 원뿔대 어림
    pc_rs, mdot_rs = 19.75e6, 502.0     # 104.5% RPL: 2,865 psia, 502 kg/s
    cstar_rs = pc_rs * At_rs / mdot_rs
    rho_rs = pc_rs * 0.013 / (8.314 * 3590.0)
    Lstar_rs = V_rs / At_rs
    tau_rs = rho_rs * V_rs / mdot_rs
    # 이상 c*: Γ = √γ (2/(γ+1))^((γ+1)/(2(γ-1))), γ 1.13 · MW 13 g/mol
    g_c, mw = 1.13, 0.013
    Gam = math.sqrt(g_c) * (2.0 / (g_c + 1.0)) ** ((g_c + 1.0) / (2.0 * (g_c - 1.0)))
    cstar_ideal = math.sqrt((8.314 / mw) * 3590.0) / Gam
    add("ch05_cstar", "RS25/At_m2", At_rs, "m2", "93.02 in²")
    add("ch05_cstar", "RS25/A_injector_m2", Ain_rs, "m2", "수축비 2.66")
    add("ch05_cstar", "RS25/D_throat_m", math.sqrt(4.0 * At_rs / math.pi), "m")
    add("ch05_cstar", "RS25/V_chamber_m3", V_rs, "m3", "원뿔대 어림(길이 14.7 in)")
    add("ch05_cstar", "RS25/Lstar_m", Lstar_rs, "m", "V_c/A_t")
    add("ch05_cstar", "RS25/cstar_m_s", cstar_rs, "m/s", "p_c A_t/ṁ (19.75 MPa·502 kg/s)")
    add("ch05_cstar", "RS25/cstar_ideal_m_s", cstar_ideal, "m/s", "γ 1.13·MW 13 g/mol·3,590 K")
    add("ch05_cstar", "RS25/eta_cstar", cstar_rs / cstar_ideal, "-")
    add("ch05_cstar", "RS25/rho_c", rho_rs, "kg/m3")
    add("ch05_cstar", "RS25/tau_res_ms", tau_rs * 1e3, "ms", "ρ_c V_c/ṁ")

    # F-1: 목 면적 961.4 in², p_c 7.0 MPa, ṁ 2,578 kg/s (LOX 1,789 + RP-1 788), T_c 3,572 K, MW 22
    At_f1 = 961.4 * 0.00064516
    pc_f1, mdot_f1, T_f1 = 7.0e6, 2578.0, 3572.0
    cstar_f1 = pc_f1 * At_f1 / mdot_f1
    rho_f1 = pc_f1 * 0.022 / (8.314 * T_f1)
    Lstar_f1 = 1.14                     # LOX/RP-1 전형 1.02~1.27 m의 가운데
    V_f1 = At_f1 * Lstar_f1
    tau_f1 = rho_f1 * V_f1 / mdot_f1
    add("ch05_cstar", "F1/At_m2", At_f1, "m2", "961.4 in²")
    add("ch05_cstar", "F1/D_throat_m", math.sqrt(4.0 * At_f1 / math.pi), "m")
    add("ch05_cstar", "F1/cstar_m_s", cstar_f1, "m/s", "p_c 7.0 MPa · 2,578 kg/s")
    add("ch05_cstar", "F1/rho_c", rho_f1, "kg/m3")
    add("ch05_cstar", "F1/Lstar_m", Lstar_f1, "m", "LOX/RP-1 1.02~1.27 m 중앙값")
    add("ch05_cstar", "F1/V_chamber_m3", V_f1, "m3")
    add("ch05_cstar", "F1/tau_res_ms", tau_f1 * 1e3, "ms")

    # 인젝터 차압 20% 예
    add("ch05_injector", "F1/elements", 6300, "개", "44 in 인젝터 판의 분사 구멍")
    add("ch05_injector", "F1/flow_per_element", 2578.0 / 6300, "kg/s", "질량유량/구멍 수")
    add("ch05_injector", "F1/baffles", "2 circular + 12 radial = 13 compartments", "-", "구리 배플 높이 3 in")
    add("ch05_injector", "RS25/elements", 600, "개", "동축(셰어 동축) LOX 포스트")
    add("ch05_injector", "RS25/baffle_compartments", 6, "구역", "75개 요소가 배플(원형 1 + 방사 5)")
    add("ch05_injector", "RS25/F1_flow_per_RS25_element", 502.0 / 600, "kg/s")
    add("ch05_injector", "dp_injector_20pct_of_19.75MPa", 0.20 * 19.75, "MPa")
    # 분사 속도: v = Cd·sqrt(2Δp/ρ), Cd 0.6
    Cd = 0.6
    for label, dp_mpa, rho in (("RS25_LOX_20pct", 0.20 * 19.75, 1141.0),
                               ("RS25_H2rich_gas_20pct", 0.20 * 19.75, 13.6),
                               ("F1_LOX_20pct", 0.20 * 7.0, 1141.0),
                               ("F1_RP1_20pct", 0.20 * 7.0, 810.0)):
        add("ch05_injector", f"v_{label}", Cd * math.sqrt(2.0 * dp_mpa * 1e6 / rho), "m/s", "v = Cd·√(2Δp/ρ), Cd 0.6")
    add("ch05_injector", "H2_gas_density", 13.6, "kg/m3", "19.75 MPa · 700 K · MW 4 g/mol 어림")


# ---------------------------------------------------------------- 6장
def cj_detonation(T1, q, gamma, R=R_AIR):
    """C-J 폭굉(일정 γ): M_CJ, p2/p1, T2/T1, V_CJ."""
    cp = gamma * R / (gamma - 1.0)
    a1 = math.sqrt(gamma * R * T1)

    def q_of_M(M):
        x = ((1.0 + gamma * M * M) / (M * (1.0 + gamma))) ** 2
        return cp * T1 * (x - 1.0) + 0.5 * gamma * R * T1 * (x - M * M)

    lo, hi = 1.1, 20.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if q_of_M(mid) < q:
            lo = mid
        else:
            hi = mid
    M = 0.5 * (lo + hi)
    x = ((1.0 + gamma * M * M) / (M * (1.0 + gamma))) ** 2
    p2p1 = (1.0 + gamma * M * M) / (1.0 + gamma)
    return dict(M=M, V=M * a1, a1=a1, T2_over_T1=x, p2_over_p1=p2p1, T2=T1 * x)


def cycles(T1=300.0, q=1.0e6, gamma=GAMMA, R=R_AIR):
    cp = gamma * R / (gamma - 1.0)
    cv = R / (gamma - 1.0)
    out = {}
    for rp in (5.0, 10.0, 20.0):
        # Brayton (정압 가열)
        T2 = T1 * rp ** ((gamma - 1.0) / gamma)
        T3b = T2 + q / cp
        T4b = T3b / rp ** ((gamma - 1.0) / gamma)
        eta_b = 1.0 - (T4b - T1) / (T3b - T2)
        # Humphrey (정적 가열)
        T3h = T2 + q / cv
        p3p2 = T3h / T2
        p3p1 = rp * p3p2
        T4h = T3h * (1.0 / p3p1) ** ((gamma - 1.0) / gamma)
        eta_h = 1.0 - cp * (T4h - T1) / q
        # 등가 브레이턴 압력비: η_B(r_eq) = η_H
        r_eq = (1.0 - eta_h) ** (-gamma / (gamma - 1.0))
        out[rp] = dict(T2=T2, T3b=T3b, T3h=T3h, p3p2=p3p2, eta_b=eta_b, eta_h=eta_h, r_eq=r_eq,
                       gain_pp=(eta_h - eta_b) * 100.0)
    return out


def ch06():
    # --- C-J 폭굉: H2-공기 φ 0.8 (γ_eff 1.25, 일정 비열비 어림), 300 K
    phi = 0.8
    q = phi * FAR_ST_H2 * LHV_H2
    add("ch06_cj", "H2_air_phi0.8/q_MJ_kg", q / 1e6, "MJ/kg", "FAR 0.0292 · LHV 120 MJ/kg")
    cj = cj_detonation(300.0, q, 1.25)
    add("ch06_cj", "H2_air_phi0.8/M_CJ", cj["M"], "-", "γ_eff 1.25 일정 비열비 어림")
    add("ch06_cj", "H2_air_phi0.8/a1", cj["a1"], "m/s")
    add("ch06_cj", "H2_air_phi0.8/V_CJ_model", cj["V"], "m/s", "C-J 일정 비열비 어림")
    add("ch06_cj", "H2_air_phi0.8/p2_over_p1", cj["p2_over_p1"], "-", "C-J 순간 압력비(어림)")
    add("ch06_cj", "H2_air_phi0.8/T2_over_T1", cj["T2_over_T1"], "-")
    add("ch06_cj", "H2_air_phi0.8/T2", cj["T2"], "K")
    add("ch06_cj", "H2_air_phi0.8/V_CJ_literature", 1970.0, "m/s", "문헌 대표값(1.8~2.1 km/s) — 주파수 계산에 사용")
    add("ch06_cj", "H2_air_phi0.8/p2_over_p1_literature", 15.6, "-", "문헌 대표값(15~18)")
    Vlit = 1970.0
    for D in (0.10, 0.15, 0.20):
        add("ch06_cj", f"RDE_D{int(D*1000)}mm/f_1wave", Vlit / (math.pi * D), "Hz", "f = V_CJ/(πD), V_CJ 1,970 m/s")
        add("ch06_cj", f"RDE_D{int(D*1000)}mm/f_2waves", 2.0 * Vlit / (math.pi * D), "Hz")
        add("ch06_cj", f"RDE_D{int(D*1000)}mm/f_1wave_model", cj["V"] / (math.pi * D), "Hz", "어림 V_CJ로 계산")
    add("ch06_cj", "RDE_D100mm/period_ms", 1e3 / (Vlit / (math.pi * 0.10)), "ms")

    # --- 사이클: 브레이턴 vs 험프리 (T1 300 K, q 1.0 MJ/kg)
    cyc = cycles()
    for rp, d in cyc.items():
        tag = f"rp{int(rp)}"
        add("ch06_cycle", f"{tag}/T2", d["T2"], "K")
        add("ch06_cycle", f"{tag}/T3_brayton", d["T3b"], "K")
        add("ch06_cycle", f"{tag}/T3_humphrey", d["T3h"], "K")
        add("ch06_cycle", f"{tag}/p3_over_p2_humphrey", d["p3p2"], "-", "정적 가열의 순간 압력비")
        add("ch06_cycle", f"{tag}/eta_brayton", d["eta_b"], "-")
        add("ch06_cycle", f"{tag}/eta_humphrey", d["eta_h"], "-")
        add("ch06_cycle", f"{tag}/eta_gain_pp", d["gain_pp"], "%p")
        add("ch06_cycle", f"{tag}/brayton_equivalent_rp", d["r_eq"], "-")

    # --- Fickett-Jacobs (FJ) 이상 폭굉 사이클의 폭굉 단계: 압축 직후(T1 578.7 K)에서
    T1, q = 578.7, 1.0e6
    cj2 = cj_detonation(T1, q, 1.4)
    add("ch06_cycle", "FJ/T1", T1, "K", "압력비 10 등엔트로피 압축 직후")
    add("ch06_cycle", "FJ/M_CJ", cj2["M"], "-")
    add("ch06_cycle", "FJ/p2_over_p1", cj2["p2_over_p1"], "-")
    add("ch06_cycle", "FJ/T2", cj2["T2"], "K")

    # --- 5대 연소기 1D 비교 (1부 prologue_map 의 대표 조건을 그대로 잇는다)
    # (가족, 이름, p_comb MPa, 고도 km, q GW/m3, tau ms, dp0 (− = 손실, + = 이득))
    rows = [
        ("가스터빈", "가스터빈 주연소기", 2.3, 0.0, 2.129, 2.696, -0.04),
        ("애프터버너", "애프터버너 (켜짐)", 0.30, 10.0, 0.2165, 3.209, -0.04),
        ("램/스크램", "램제트 M 3 (12 km)", 0.60, 12.0, 0.731, 1.991, -0.08),
        ("램/스크램", "스크램제트 M 6 (25 km)", 0.1265, 25.0, 0.941, 0.711, -0.10),
        ("로켓", "액체 로켓 (RS-25급)", 20.6, 0.0, 69.4, 2.272, -0.20),
        ("로켓", "고체 로켓 (SRB급)", 5.4, 0.0, 1.868, 0.80, -0.02),
        ("RDE", "RDE (H2-공기)", 1.5, 0.0, 24.79, 0.2364, 0.03),
    ]
    for fam, name, pc, h, qv, tau, dp in rows:
        key = name.split(" (")[0].replace(" ", "_")
        T, pa = stdatm(h * 1000.0)
        add("ch06_compare", f"{key}/family", fam, "-")
        add("ch06_compare", f"{key}/p_comb_MPa", pc, "MPa", f"{h:g} km 대표 조건")
        add("ch06_compare", f"{key}/p_amb_MPa", pa / 1e6, "MPa", f"{h:g} km 주위 압력")
        add("ch06_compare", f"{key}/pressure_ratio", pc * 1e6 / pa, "-", "연소실 압력 ÷ 주위 대기압")
        add("ch06_compare", f"{key}/q_GW_m3", qv, "GW/m3", "부피당 열발생률")
        add("ch06_compare", f"{key}/tau_ms", tau, "ms", "체류시간")
        add("ch06_compare", f"{key}/dp0_over_p0", dp, "-", "전체 압력 손실(−)/이득(+)")
    add("ch06_compare", "RDE/dp0_note", "실험 보고 -5~+8 %, 대표 +3 % (이론 험프리 이득은 사이클 절 참고)", "-")
    # RDE 예시: 1부 prologue_map 의 RDE 부피·유량으로 D=0.10 m일 때 f
    return cj


def main():
    add("constants", "LHV_JetA", LHV_JETA / 1e6, "MJ/kg", "Jet A-1 저위발열량")
    add("constants", "FAR_st_JetA", FAR_ST, "-", "Jet A-1 화학양론 연료-공기비")
    add("constants", "R_air", R_AIR, "J/(kg K)")
    add("constants", "gamma_air", GAMMA, "-")
    add("constants", "cp_gas", CP_GAS / 1e3, "kJ/(kg K)", "연소 가스 어림(1부와 같음)")
    add("constants", "LHV_H2", LHV_H2 / 1e6, "MJ/kg")
    add("constants", "FAR_st_H2", FAR_ST_H2, "-")
    rayleigh()
    ch04()
    ch05()
    ch06()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "combustor_compare_1d.csv")
    with open(out, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["section", "name", "value", "unit", "note"])
        w.writerows(ROWS)
    print(f"wrote {out}  rows={len(ROWS)}")
    # 요약 출력
    for sec in ("flight_11km", "ch04_ramjet", "ch04_scram", "ch04_crossover", "ch05_solid", "ch05_hybrid", "ch05_acoustics",
                "ch05_cstar", "ch06_cj", "ch06_cycle", "ch06_compare"):
        for r in ROWS:
            if r[0] == sec:
                print(f"{r[0]:14s} {r[1]:44s} {r[2]:>14s} {r[3]}")


if __name__ == "__main__":
    main()
