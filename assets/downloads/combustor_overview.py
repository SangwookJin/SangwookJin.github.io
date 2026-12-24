#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""24편 「연소기 총람」 1부(프롤로그 + 1~3장) 통합 계산기.

표준 라이브러리만 쓴다. 실행:  python3 combustor_overview.py
같은 폴더에 combustor_overview.csv 를 쓴다 (section,name,value,unit,note).
모든 값은 본문에 적은 가정과 식에서 그대로 나온다.
"""
import csv
import math
import os

GAMMA = 1.4
R_AIR = 287.05
P0 = 101.325  # kPa
LHV_JETA = 43.0e6  # J/kg
FAR_ST = 0.0680  # Jet A-1 화학양론 연료–공기비
CP_GAS = 1.20e3  # J/(kg K) 연소 가스 어림
E_NOX_R = 38370.0  # K, Zeldovich(thermal NOx) 지수 어림
CH_ASSUMED = 0.50e-3  # s, Jet A 반응시간 어림

ROWS = []


def add(section, name, value, unit, note=""):
    if isinstance(value, float):
        s = f"{value:.6g}"
    else:
        s = str(value)
    ROWS.append((section, name, s, unit, note))
    return value


# ---------------------------------------------------------------- prologue
def air_density(p_pa, T):
    return p_pa / (R_AIR * T)


def sound_speed(T, gamma=GAMMA):
    return math.sqrt(gamma * R_AIR * T)


def map_row(label, mdot, T_out, p_out_pa, V, mfuel, T_in=None, note="", rho_T=None):
    """대표 연소기 한 줄 — 체류시간·열발생률·부하 매개변수."""
    sec = "prologue_map"
    Q = mfuel * LHV_JETA
    rho = air_density(p_out_pa, T_out if rho_T is None else rho_T)
    tau = rho * V / mdot
    qv = Q / V
    qp = qv / (p_out_pa / 101325.0)
    theta = mdot / (V * (p_out_pa / 1000.0))
    add(sec, f"{label}/mdot", mdot, "kg/s", note)
    add(sec, f"{label}/T_out", T_out, "K")
    add(sec, f"{label}/p_out", p_out_pa / 1e6, "MPa")
    add(sec, f"{label}/V", V, "m3")
    add(sec, f"{label}/rho_out", rho, "kg/m3")
    add(sec, f"{label}/tau_res", tau * 1e3, "ms")
    add(sec, f"{label}/Q", Q / 1e6, "MW")
    add(sec, f"{label}/q_vol", qv / 1e6, "MW/m3")
    add(sec, f"{label}/q_vol_atm", qp / 1e6, "MW/(m3 atm)")
    add(sec, f"{label}/loading_theta", theta, "kg/(s m3 kPa)")
    return dict(label=label, mdot=mdot, T=T_out, p=p_out_pa, V=V, mfuel=mfuel,
                rho=rho, tau=tau * 1e3, Q=Q / 1e6, qv=qv / 1e6, qp=qp / 1e6, theta=theta)


def prologue():
    add("constants", "LHV_JetA", LHV_JETA / 1e6, "MJ/kg", "Jet A-1 저위발열량")
    add("constants", "FAR_st", FAR_ST, "-", "화학양론 연료-공기비 (공기:연료 ≈ 14.7:1)")
    add("constants", "R_air", R_AIR, "J/(kg K)")
    add("constants", "cp_gas", CP_GAS / 1e3, "kJ/(kg K)", "연소 가스 어림")
    add("constants", "p0", P0, "kPa", "표준 대기압")

    # ① 가스터빈 주연소기 (11편 8장의 기준 조건과 같은 계열: 25 kg/s, 700→1,700 K)
    gt = map_row("gas_turbine_annular", 25.0, 1700.0, 2.3e6, 0.0143, 0.708, T_in=700.0,
                 note="120 kN급 터보팬 코어 · 700→1,700 K · 30 MW")
    gt_phi = (0.708 / 25.0) / FAR_ST
    add("prologue_map", "gas_turbine_annular/eta_b", 0.99, "-", "연소 효율(설계 가정)")
    add("prologue_map", "gas_turbine_annular/dp0_over_p0", 0.04, "-", "전체 압력 손실 4 %")
    add("prologue_map", "gas_turbine_annular/phi_overall", gt_phi, "-")
    add("prologue_map", "gas_turbine_annular/Da", gt["tau"] / (CH_ASSUMED * 1e3), "-", "τ_res/τ_chem (Jet A 0.5 ms 가정)")

    # ② 애프터버너 (60 kg/s, 900→1,900 K, 0.30 MPa)
    ab_mfuel = 60.0 * CP_GAS * (1900.0 - 900.0) / (0.95 * LHV_JETA)
    ab = map_row("afterburner", 60.0, 1900.0, 0.30e6, 0.35, ab_mfuel, T_in=900.0,
                 note="60 kg/s · 900→1,900 K · η_b 0.95")
    add("prologue_map", "afterburner/phi_AB", (ab_mfuel / 60.0) / FAR_ST, "-")
    add("prologue_map", "afterburner/eta_b", 0.95, "-")
    add("prologue_map", "afterburner/dp0_over_p0", 0.04, "-", "켜졌을 때 어림 (건조 시 1.5~2 %)")
    add("prologue_map", "afterburner/Da", ab["tau"] / (CH_ASSUMED * 1e3), "-")

    # ③ 램제트 (M 3.0 · 12 km, ṁ 30 kg/s, 600→2,100 K, 0.60 MPa)
    ram_phi = 0.50
    ram_mfuel = 30.0 * ram_phi * FAR_ST
    ram = map_row("ramjet_M3", 30.0, 2100.0, 0.60e6, 0.060, ram_mfuel,
                  note="M 3.0 · 12 km · φ 0.50 · 30 kg/s")
    add("prologue_map", "ramjet_M3/phi_overall", ram_phi, "-")
    add("prologue_map", "ramjet_M3/eta_b", 0.90, "-")
    add("prologue_map", "ramjet_M3/dp0_over_p0", 0.08, "-")
    add("prologue_map", "ramjet_M3/Da", ram["tau"] / (CH_ASSUMED * 1e3), "-")

    # ④ 스크램제트 (M 6 · 25 km, 11편 8장과 같은 조건: 3.14 kg/s, 0.71 ms)
    scr_phi = 0.41
    scr_mfuel = 3.14 * scr_phi * FAR_ST
    scr = map_row("scramjet_M6", 3.14, 2500.0, 0.1265e6, 0.0040, scr_mfuel,
                  note="M 6 · 25 km · φ 0.41 · 3.14 kg/s · 0.10×0.04 m × 1.0 m", rho_T=790.0)
    add("prologue_map", "scramjet_M6/phi_overall", scr_phi, "-")
    add("prologue_map", "scramjet_M6/eta_b", 0.80, "-")
    add("prologue_map", "scramjet_M6/dp0_over_p0", 0.10, "-")
    add("prologue_map", "scramjet_M6/Da", 0.71 / (CH_ASSUMED * 1e3), "-", "τ 0.71 ms ÷ 0.5 ms = 1.4")

    # ⑤ 액체 로켓 (RS-25급: 486 kg/s, p_c 20.6 MPa, T_c 3,500 K, V 0.12 m3, LH2 69.4 kg/s)
    lr_mfuel = 69.4
    Q_lr = lr_mfuel * 120.0e6  # LH2 LHV 120 MJ/kg
    rho_lr = 20.6e6 * 0.013 / (8.314 * 3500.0)
    tau_lr = rho_lr * 0.12 / 486.0
    add("prologue_map", "liquid_rocket_RS25/mdot", 486.0, "kg/s")
    add("prologue_map", "liquid_rocket_RS25/mdot_LH2", lr_mfuel, "kg/s")
    add("prologue_map", "liquid_rocket_RS25/p_c", 20.6, "MPa")
    add("prologue_map", "liquid_rocket_RS25/T_c", 3500.0, "K")
    add("prologue_map", "liquid_rocket_RS25/V", 0.12, "m3")
    add("prologue_map", "liquid_rocket_RS25/rho_c", rho_lr, "kg/m3", "MW 13 g/mol 가정")
    add("prologue_map", "liquid_rocket_RS25/tau_res", tau_lr * 1e3, "ms")
    add("prologue_map", "liquid_rocket_RS25/Q", Q_lr / 1e9, "GW", "LH2 LHV 120 MJ/kg 기준")
    add("prologue_map", "liquid_rocket_RS25/q_vol", Q_lr / 0.12 / 1e9, "GW/m3")
    add("prologue_map", "liquid_rocket_RS25/q_vol_atm", Q_lr / 0.12 / (20.6e6 / 101325.0) / 1e9, "GW/(m3 atm)")
    add("prologue_map", "liquid_rocket_RS25/loading_theta", 486.0 / (0.12 * 20600.0), "kg/(s m3 kPa)")
    add("prologue_map", "liquid_rocket_RS25/eta_b", 0.96, "-")
    add("prologue_map", "liquid_rocket_RS25/dp0_over_p0", 0.20, "-", "인젝터 차압 15~25 % (분사기 설계 몫)")
    add("prologue_map", "liquid_rocket_RS25/Da", tau_lr * 1e3 / 0.02, "-", "τ_chem 0.02 ms 가정")

    # ⑥ 고체 로켓 (SRB급 어림: 4,060 kg/s, AP/HTPB 9.2 MJ/kg, 자유 부피 20 m3, 5.4 MPa)
    s_mdot = 503600.0 / 124.0
    Q_s = s_mdot * 9.2e6
    add("prologue_map", "solid_rocket_SRB/mdot_prop", s_mdot, "kg/s")
    add("prologue_map", "solid_rocket_SRB/Q", Q_s / 1e9, "GW", "AP/HTPB 9.2 MJ/kg 기준")
    add("prologue_map", "solid_rocket_SRB/V_free", 20.0, "m3", "어림")
    add("prologue_map", "solid_rocket_SRB/q_vol", Q_s / 20.0 / 1e9, "GW/m3")
    add("prologue_map", "solid_rocket_SRB/p_c", 5.4, "MPa")
    add("prologue_map", "solid_rocket_SRB/q_vol_atm", Q_s / 20.0 / (5.4e6 / 101325.0) / 1e9, "GW/(m3 atm)")
    add("prologue_map", "solid_rocket_SRB/tau_res", 0.8, "ms", "어림(연소실 통과)")
    add("prologue_map", "solid_rocket_SRB/eta_b", 0.95, "-")
    add("prologue_map", "solid_rocket_SRB/dp0_over_p0", 0.02, "-", "노즐·그레인 손실 어림")

    # ⑦ RDE (어림: 환형 0.1/0.08 m D, 길이 0.08 m, 공기 2.0 kg/s, H2 φ 0.8, 1.5 MPa)
    V_rde = math.pi / 4.0 * (0.10**2 - 0.08**2) * 0.08
    mf_h2 = 2.0 * 0.8 * 0.0292
    Q_rde = mf_h2 * 120.0e6
    rho_rde = 1.5e6 / (R_AIR * 2500.0)
    tau_rde = rho_rde * V_rde / 2.0
    add("prologue_map", "RDE/mdot_air", 2.0, "kg/s", "어림")
    add("prologue_map", "RDE/mdot_H2", mf_h2, "kg/s", "φ 0.8 (H2 화학양론 FAR 0.0292)")
    add("prologue_map", "RDE/V_chamber", V_rde, "m3", "환형 D 0.10/0.08 m · L 0.08 m")
    add("prologue_map", "RDE/rho", rho_rde, "kg/m3", "1.5 MPa · 2,500 K 가정")
    add("prologue_map", "RDE/tau_res", tau_rde * 1e3, "ms")
    add("prologue_map", "RDE/Q", Q_rde / 1e6, "MW", "H2 LHV 120 MJ/kg")
    add("prologue_map", "RDE/q_vol", Q_rde / V_rde / 1e9, "GW/m3")
    add("prologue_map", "RDE/q_vol_atm", Q_rde / V_rde / (1.5e6 / 101325.0) / 1e9, "GW/(m3 atm)")
    add("prologue_map", "RDE/Da", (tau_rde * 1e3) / 0.005, "-", "H2 반응시간 0.005 ms 가정(폭굉)")
    add("prologue_map", "RDE/dp0_over_p0", 0.05, "-", "폭굉파 총압 손실 어림")

    # 핵심 지표 4가지 — 유형별 대표값 (prologue_fig2 용)
    metrics = [
        ("gas_turbine", 0.99, 0.04, gt["tau"] / (CH_ASSUMED * 1e3), gt["qv"]),
        ("afterburner", 0.95, 0.04, ab["tau"] / (CH_ASSUMED * 1e3), ab["qv"]),
        ("ramjet_M3", 0.90, 0.08, ram["tau"] / (CH_ASSUMED * 1e3), ram["qv"]),
        ("scramjet_M6", 0.80, 0.10, 1.42, scr["qv"]),
        ("liquid_rocket", 0.96, 0.20, tau_lr * 1e3 / 0.02, Q_lr / 0.12 / 1e9 * 1e3),
        ("RDE", 0.94, 0.05, (tau_rde * 1e3) / 0.005, Q_rde / V_rde / 1e9 * 1e3),
    ]
    for k, eta, dp, da, qv in metrics:
        add("prologue_metrics", f"{k}/eta_b", eta, "-")
        add("prologue_metrics", f"{k}/dp0_over_p0", dp, "-")
        add("prologue_metrics", f"{k}/Da", da, "-")
        add("prologue_metrics", f"{k}/q_vol_MW_m3", qv, "MW/m3")

    # 예제 1용: 같은 η_b 0.99, 0.95로 T4, Q 비교
    T3 = 700.0
    for eta in (0.99, 0.95):
        Q = 0.708 * LHV_JETA * eta
        T4 = T3 + Q / (25.0 * CP_GAS)
        add("prologue_ex1", f"eta_{eta}/Q", Q / 1e6, "MW")
        add("prologue_ex1", f"eta_{eta}/T4", T4, "K")
    # 예제 2용: 체류시간·Da 변화
    for V in (0.0143, 0.010, 0.020):
        tau = air_density(2.3e6, 1700.0) * V / 25.0 * 1e3
        add("prologue_ex2", f"V_{V*1000:.1f}L/tau", tau, "ms")
        add("prologue_ex2", f"V_{V*1000:.1f}L/Da", tau / 0.5, "-")
    return gt, ab, ram, scr


# ---------------------------------------------------------------- ch01
def phi_mix(phi):
    return phi


def T_adiabatic(phi, T3=700.0, eta=0.90, cp=CP_GAS):
    """해리 무시 어림. φ 0.42에서 1,700 K가 나오도록 η=1을 쓰면 1,695 K."""
    heat = phi * FAR_ST * LHV_JETA * eta
    return T3 + heat / ((1.0 + phi * FAR_ST) * cp)


def nox_index(T):
    """thermal NOx 상대지수 (1,800 K = 1). Zeldovich 지수 어림."""
    return math.exp(-E_NOX_R * (1.0 / T - 1.0 / 1800.0))


def co_index(T, tau_ms=2.69):
    """잔류 CO 상대지수 (1,500 K = 1). 체류시간 2.69 ms 기준."""
    tau_co = 0.5e-3 * math.exp(20000.0 * (1.0 / T - 1.0 / 1900.0))
    res = math.exp(-(tau_ms * 1e-3) / tau_co)
    res1500 = math.exp(-(tau_ms * 1e-3) / (0.5e-3 * math.exp(20000.0 * (1.0 / 1500.0 - 1.0 / 1900.0))))
    return res / res1500


def ch01():
    mdot = 25.0
    mfuel = 0.708
    FAR = mfuel / mdot
    phi = FAR / FAR_ST
    add("ch01", "overall_FAR", FAR, "-")
    add("ch01", "overall_phi", phi, "-")
    add("ch01", "mdot", mdot, "kg/s")
    add("ch01", "mfuel", mfuel, "kg/s")
    add("ch01", "Q", mfuel * LHV_JETA / 1e6, "MW")
    # 공기 분배
    splits = [("primary", 0.30, "주연소실"), ("secondary", 0.25, "2차(중간)"),
              ("dilution", 0.27, "희석"), ("cooling", 0.18, "냉각")]
    cum = 0.0
    for name, frac, ko in splits:
        cum += frac
        ph = phi / cum
        add("ch01", f"split_{name}/fraction", frac, "-", ko)
        add("ch01", f"split_{name}/cumulative", cum, "-")
        add("ch01", f"split_{name}/phi_local", ph, "-")
        add("ch01", f"split_{name}/mdot", mdot * frac, "kg/s")
        add("ch01", f"split_{name}/T_mixed", T_adiabatic(ph, 700.0, 1.0), "K",
            "해리 무시 어림(참고용)")
    add("ch01", "T_primary_phi1.40", T_adiabatic(1.40, 700.0, 0.95), "K")
    # RQL
    for phi_r in (1.2, 1.4, 1.6):
        add("ch01", f"RQL/phi_rich_{phi_r}/air_fraction", phi / phi_r, "-", "연료 전량이 이 공기 몫에 들어감")
        add("ch01", f"RQL/phi_rich_{phi_r}/air_fraction_pct", phi / phi_r * 100.0, "%")
    add("ch01", "RQL/phi_lean_burn", 0.60, "-")
    add("ch01", "RQL/air_fraction_lean", phi / 0.60, "-")
    add("ch01", "RQL/quench_air_extra", phi / 0.60 - phi / 1.50, "-", "φ 1.5 농후 → φ 0.6 묽음 급랭")
    add("ch01", "RQL/quench_air_extra_pct", (phi / 0.60 - phi / 1.50) * 100.0, "%")
    # LPP
    for phi_pp in (0.45, 0.48, 0.50, 0.55):
        add("ch01", f"LPP/phi_{phi_pp}/T_pz", T_adiabatic(phi_pp, 700.0, 0.99), "K")
        add("ch01", f"LPP/phi_{phi_pp}/air_fraction_used", phi / phi_pp, "-")
    # NOx / CO 커브 (1,500 ~ 2,400 K, 50 K 간격)
    for T in range(1500, 2401, 50):
        add("ch01_curve", f"T_{T}/nox_index", nox_index(T), "-", "1,800 K = 1")
        add("ch01_curve", f"T_{T}/co_index", co_index(T), "-", "1,500 K = 1")
    # 예제 1용: 공기 분배 검산
    add("ch01_ex1", "primary_phi", phi / 0.30, "-")
    add("ch01_ex1", "after_secondary_phi", phi / 0.55, "-")
    add("ch01_ex1", "after_dilution_phi", phi / 0.82, "-")
    add("ch01_ex1", "primary_mdot", 0.30 * mdot, "kg/s")
    add("ch01_ex1", "primary_mfuel_FAR", (0.708 / (0.30 * mdot)), "-")
    # 예제 2용: RQL vs LPP 온도
    add("ch01_ex2", "RQL_phi_rich_1.5_T", T_adiabatic(1.5, 700.0, 0.90), "K", "해리 무시")
    add("ch01_ex2", "RQL_phi_lean_0.6_T", T_adiabatic(0.6, 700.0, 0.95), "K")
    add("ch01_ex2", "LPP_phi_0.48_T", T_adiabatic(0.48, 700.0, 0.99), "K")
    add("ch01_ex2", "LPP_phi_0.55_T", T_adiabatic(0.55, 700.0, 0.99), "K")
    add("ch01_ex2", "nox_ratio_2300_vs_1800", nox_index(2300.0) / nox_index(1800.0), "-")
    add("ch01_ex2", "co_index_1700", co_index(1700.0), "-")
    add("ch01_ex2", "co_index_1900", co_index(1900.0), "-")
    # 캔 vs 애뉼러 부피 비교
    V_ann = 0.0143
    V_can10 = 10 * math.pi / 4.0 * 0.15**2 * 0.30
    add("ch01", "V_annular", V_ann * 1e3, "L")
    add("ch01", "V_can10_each", math.pi / 4.0 * 0.15**2 * 0.30 * 1e3, "L", "D 0.15 m × L 0.30 m")
    add("ch01", "V_can10_total", V_can10 * 1e3, "L")
    add("ch01", "V_ratio_can10_over_annular", V_can10 / V_ann, "-")


# ---------------------------------------------------------------- ch02
def swirl_number(vane_angle_deg):
    return (2.0 / 3.0) * math.tan(math.radians(vane_angle_deg))


def ch02():
    for ang in (30, 38, 45, 50, 60):
        S = swirl_number(ang)
        add("ch02", f"swirl/vane_{ang}/S", S, "-", "평판 베인 (2/3)tanθ")
        add("ch02", f"swirl/vane_{ang}/CRZ", "yes" if S > 0.6 else "no", "-", "S > 0.6 이면 중심 재순환 영역")
        U = 60.0
        add("ch02", f"swirl/vane_{ang}/U_tan", U * math.sin(math.radians(ang)), "m/s", "축방향 60 m/s 가정")
        add("ch02", f"swirl/vane_{ang}/U_ax", U * math.cos(math.radians(ang)), "m/s")
        add("ch02", f"swirl/vane_{ang}/swirl_angle", math.degrees(math.atan2(U * math.sin(math.radians(ang)), U * math.cos(math.radians(ang)))), "deg")
    T_g = 1700.0
    T_c = 700.0
    h = 800.0  # W/m2K
    rad = 150e3  # W/m2
    for name, eta_c, note in (("film", 0.60, "단일벽 루버 막냉각"), ("effusion", 0.70, "이퓨전(발한) 냉각")):
        T_aw = T_g - eta_c * (T_g - T_c)
        q_conv = h * (T_g - T_aw)
        q_tot = q_conv + rad
        add("ch02", f"cool_{name}/eta", eta_c, "-", note)
        add("ch02", f"cool_{name}/T_aw", T_aw, "K")
        add("ch02", f"cool_{name}/q_conv", q_conv / 1e3, "kW/m2")
        add("ch02", f"cool_{name}/q_rad", rad / 1e3, "kW/m2")
        add("ch02", f"cool_{name}/q_total", q_tot / 1e3, "kW/m2")
    # TBC: YSZ k 1.0 W/mK, 두께 0.25 / 0.35 mm, q 630 kW/m2
    q = 630e3
    for t_mm in (0.15, 0.25, 0.35):
        dT = q * t_mm * 1e-3 / 1.0
        add("ch02", f"tbc/t_{t_mm}mm/dT", dT, "K", "k = 1.0 W/(m K) YSZ, q 630 kW/m2")
        add("ch02", f"tbc/t_{t_mm}mm/T_metal_from_1100", 1100.0 - dT, "K", "막냉각 T_aw 1,100 K 가정")
    # TBC with effusion: T_aw 1,000 K, q = 800*(1700-1000)+150k = 710 kW/m2
    q_eff = 800.0 * (1700.0 - 1000.0) + rad
    add("ch02", "tbc_effusion/q_total", q_eff / 1e3, "kW/m2")
    add("ch02", "tbc_effusion/dT_0.25mm", q_eff * 0.25e-3 / 1.0, "K")
    add("ch02", "tbc_effusion/T_metal", 1000.0 - q_eff * 0.25e-3 / 1.0, "K")
    # 패턴 팩터
    T3, Tavg = 700.0, 1700.0
    for Tmax in (1850.0, 1900.0, 1950.0, 2000.0):
        add("ch02", f"pattern/Tmax_{int(Tmax)}/PF", (Tmax - Tavg) / (Tavg - T3), "-", "PF = (Tmax-Tavg)/(Tavg-T3)")
    # Da / blowout / flashback
    tau = air_density(2.3e6, 1700.0) * 0.0143 / 25.0 * 1e3
    add("ch02", "Da/tau_res", tau, "ms")
    add("ch02", "Da/tau_chem_JetA", 0.5, "ms", "어림")
    add("ch02", "Da/Da_value", tau / 0.5, "-")
    add("ch02", "blowout/phi_lean_LBO", 0.45, "-", "대표 희박 꺼짐 한계(문헌 범위 0.4~0.5)")
    add("ch02", "flashback/S_L_phi0.6", 0.40, "m/s", "Jet A-공기 층류 화염속도 어림")
    add("ch02", "flashback/U_swirler", 60.0, "m/s")
    add("ch02", "flashback/margin_ratio", 60.0 / 0.40, "-")
    # 예제 1용: 선회 수와 속도 삼각
    add("ch02_ex1", "vane_45_S", swirl_number(45.0), "-")
    add("ch02_ex1", "vane_45_CRZ", "yes", "-")
    add("ch02_ex1", "vane_45_U_tan", 60.0 * math.sin(math.radians(45.0)), "m/s")
    add("ch02_ex1", "vane_45_U_ax", 60.0 * math.cos(math.radians(45.0)), "m/s")
    # 예제 2용: 냉각 T_aw, TBC, PF
    add("ch02_ex2", "T_aw_eta0.6", 1700.0 - 0.6 * 1000.0, "K")
    add("ch02_ex2", "T_aw_eta0.7", 1700.0 - 0.7 * 1000.0, "K")
    add("ch02_ex2", "TBC_dT_250um", 630e3 * 0.25e-3 / 1.0, "K")
    add("ch02_ex2", "PF_1900", (1900.0 - 1700.0) / 1000.0, "-")


# ---------------------------------------------------------------- ch03
def ch03():
    mdot = 60.0
    V0 = 269.5  # M 0.9, 10 km
    Ve_dry = 600.0
    mf_dry = 0.55
    F_dry = mdot * (Ve_dry - V0)
    tsfc_dry = mf_dry * 3600.0 / F_dry
    add("ch03", "dry/V0", V0, "m/s", "M 0.9 · 10 km")
    add("ch03", "dry/Ve", Ve_dry, "m/s")
    add("ch03", "dry/F", F_dry / 1e3, "kN")
    add("ch03", "dry/mdot_f", mf_dry, "kg/s")
    add("ch03", "dry/TSFC", tsfc_dry, "kg/(N h)")
    add("ch03", "dry/TSFC_lb_lbfh", tsfc_dry / 0.101972, "lb/(lbf h)")
    T7 = 900.0
    add("ch03", "dry/Tt7", T7, "K")
    for TAB in (1700.0, 1900.0, 2100.0, 2200.0):
        ratio = math.sqrt(TAB / T7)
        Ve = Ve_dry * ratio
        F = mdot * (Ve - V0)
        mf_ab = mdot * CP_GAS * (TAB - T7) / (0.95 * LHV_JETA)
        mf_tot = mf_dry + mf_ab
        tsfc = mf_tot * 3600.0 / F
        phi_ab = (mf_ab / mdot) / FAR_ST
        add("ch03", f"AB_{int(TAB)}/Ve", Ve, "m/s")
        add("ch03", f"AB_{int(TAB)}/F", F / 1e3, "kN")
        add("ch03", f"AB_{int(TAB)}/gain_pct", (F / F_dry - 1.0) * 100.0, "%")
        add("ch03", f"AB_{int(TAB)}/mf_ab", mf_ab, "kg/s")
        add("ch03", f"AB_{int(TAB)}/mf_total", mf_tot, "kg/s")
        add("ch03", f"AB_{int(TAB)}/TSFC", tsfc, "kg/(N h)")
        add("ch03", f"AB_{int(TAB)}/TSFC_ratio", tsfc / tsfc_dry, "-")
        add("ch03", f"AB_{int(TAB)}/phi_AB", phi_ab, "-")
    # 예제 1용: T_AB 2,100 K의 단계별
    TAB = 2100.0
    add("ch03_ex1", "T_ratio_sqrt", math.sqrt(TAB / T7), "-")
    add("ch03_ex1", "Ve", Ve_dry * math.sqrt(TAB / T7), "m/s")
    add("ch03_ex1", "F_kN", mdot * (Ve_dry * math.sqrt(TAB / T7) - V0) / 1e3, "kN")
    add("ch03_ex1", "gain_pct", (mdot * (Ve_dry * math.sqrt(TAB / T7) - V0) / F_dry - 1.0) * 100.0, "%")
    add("ch03_ex1", "mf_ab", mdot * CP_GAS * (TAB - T7) / (0.95 * LHV_JETA), "kg/s")
    add("ch03_ex1", "phi_AB", (mdot * CP_GAS * (TAB - T7) / (0.95 * LHV_JETA) / mdot) / FAR_ST, "-")
    add("ch03_ex1", "TSFC", (mf_dry + mdot * CP_GAS * (TAB - T7) / (0.95 * LHV_JETA)) * 3600.0 / (mdot * (Ve_dry * math.sqrt(TAB / T7) - V0)), "kg/(N h)")
    # 음향 모드
    c_ab = sound_speed(1900.0, 1.33)
    add("ch03", "acoustics/c_hot", c_ab, "m/s", "γ 1.33 · 1,900 K")
    for h in (0.15, 0.20, 0.25):
        add("ch03", f"acoustics/radial_h_{h}/f", c_ab / (2.0 * h), "Hz", "환형 덕트 반경 방향 1차 모드 c/(2h)")
    for D in (0.5, 0.6, 0.8):
        add("ch03", f"acoustics/tangential_D_{D}/f", 1.841 * c_ab / (math.pi * D), "Hz", "원형 덕트 접선 모드 1.841c/(πD)")
    # Helmholtz 스크리치 라이너
    d = 3.0e-3
    t = 1.6e-3
    por = 0.01
    A_hole = math.pi / 4.0 * d * d
    Leff = t + 0.85 * d
    for depth in (0.015, 0.025, 0.040):
        V_cell = A_hole / por * depth
        fH = c_ab / (2.0 * math.pi) * math.sqrt(A_hole / (V_cell * Leff))
        add("ch03", f"liner/depth_{int(depth*1000)}mm/f", fH, "Hz", "d 3 mm · t 1.6 mm · 다공률 1 %")
        add("ch03", f"liner/depth_{int(depth*1000)}mm/V_cell", V_cell * 1e6, "cm3")
    add("ch03", "liner/Leff", Leff * 1e3, "mm", "t + 0.85d")
    add("ch03", "liner/A_hole", A_hole * 1e6, "mm2")
    # 예제 2용: 헬름홀츠 주파수
    V_cell = A_hole / por * 0.025
    fH = c_ab / (2.0 * math.pi) * math.sqrt(A_hole / (V_cell * Leff))
    add("ch03_ex2", "f_H_25mm", fH, "Hz")
    add("ch03_ex2", "f_radial_h0.20", c_ab / (2.0 * 0.20), "Hz")
    add("ch03_ex2", "f_tangential_D0.6", 1.841 * c_ab / (math.pi * 0.6), "Hz")
    # V-거터 후류 체류시간
    for w in (0.03, 0.05, 0.08):
        U = 120.0
        add("ch03", f"gutter/w_{int(w*1000)}mm/tau_wake", 5.0 * w / (0.3 * U) * 1e3, "ms", "재순환 길이 5w ÷ 0.3U")
        add("ch03", f"gutter/w_{int(w*1000)}mm/drag_coeff", 2.0 * w / 0.20, "-", "막음비 2w/H, H 0.20 m — 항력계수 어림")


def main():
    gt, ab, ram, scr = prologue()
    ch01()
    ch02()
    ch03()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "combustor_overview.csv")
    with open(out, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["section", "name", "value", "unit", "note"])
        w.writerows(ROWS)
    print("wrote", out, len(ROWS), "rows")
    # 요약
    print("\n== prologue map")
    for r in ROWS:
        if r[0] == "prologue_map" and any(k in r[1] for k in ("tau_res", "q_vol", "/Q", "Da", "theta", "phi")):
            print(f"  {r[1]:46s} {r[2]:>10s} {r[3]}")
    print("\n== metrics")
    for r in ROWS:
        if r[0] == "prologue_metrics":
            print(f"  {r[1]:36s} {r[2]:>10s} {r[3]}")
    print("\n== ch01")
    for r in ROWS:
        if r[0] == "ch01" and ("phi" in r[1] or "quench" in r[1] or "T_" in r[1] or "V_" in r[1]):
            print(f"  {r[1]:42s} {r[2]:>10s} {r[3]}")
    print("\n== ch02")
    for r in ROWS:
        if r[0] == "ch02" and any(k in r[1] for k in ("S", "T_aw", "dT", "T_metal", "PF", "Da_value", "margin", "q_total")):
            print(f"  {r[1]:42s} {r[2]:>10s} {r[3]}")
    print("\n== ch03")
    for r in ROWS:
        if r[0] == "ch03" and any(k in r[1] for k in ("Ve", "gain", "TSFC", "phi_AB", "/f", "tau_wake")):
            print(f"  {r[1]:42s} {r[2]:>10s} {r[3]}")


if __name__ == "__main__":
    main()
