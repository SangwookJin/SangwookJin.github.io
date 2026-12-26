#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
소형 RDE(회전폭굉엔진) 단독 펄스 로켓 1D 사이징 계산기 — JP-7/GOX 기준 (2026-12-26 연료 기준 전환)
small_rde_pulse_sizing_jp7.py — ★ 축소형 챌린지 8장(구 6장, 초안)

기준 설계점: 440 N · 0.5~3.0 s 펄스 · JP-7/GOX (비교: GCH4/GOX · C2H4/GOX — 이전 검토)
환형 채널: 평균 직경 60 mm · 폭 5 mm · 길이 70 mm · 1파 회전

연료 기준 전환 (2026-12-26)
  · 이전: GCH4/GOX (O/F 4.0 · q 10.0 MJ/kg · D_CJ 2,397 m/s · Isp 330 s)
  · 지금: JP-7/GOX (O/F 2.6 · 연료 과잉 케로신) — JP-7 대리 조성 C12H23 (M 167.3 g/mol, LHV 43.9 MJ/kg)
      생성물: 수성가스 평형(CO + H2O ⇌ CO2 + H2, 3,500 K 부근 Kp 0.15)으로 CO·H2 몫을 정함
      → CO 6.55 · CO2 5.45 · H2O 9.74 · H2 1.76 mol/mol-fuel · M_prod 25.6 g/mol · R 324 J/kgK
      → q_mix 8.41 MJ/kg (연료 과잉 몫) · D_CJ 2,208 m/s · T_CJ,ideal 3,742 K
  · 실효 가스 온도 T_gas = 0.675 × T_CJ,ideal (CH4/GOX 3,100 / 4,591 = 0.675, 해리 몫을 같은 비율로 가정)
      → JP-7/GOX 2,526 K · c* 1,421 m/s (CH4/GOX c* 1,539 m/s의 0.923배)
  · RDE 설계 Isp = 330 s × 0.923 = 307 s (5장의 '정통 300 → RDE +10 % 330' 관행에 모델 c* 비 보정)

계산 항목
  1) Chapman–Jouguet(CJ) 폭굉 속도 D_CJ (이상기체 1단 열량 모델) · CJ 압력비
  2) 환형 채널 면적 · 등가 지름 · 주입 유량 · 슬롯 면적 · 분사 속도
  3) 신선 혼합기 채움 높이 h_fill · 회전 주파수 f_rot · 파수 N
  4) 목 면적 A* · 목 지름(연소실 정체압 5 bar 기준)
  5) Bartz 형 열유속 · OFHC 무산소동 히트싱크 1D 비정상 열전도(벽온 상승)
  6) JP-7/GOX vs GCH4/GOX vs C2H4/GOX 비교 · 0.5/1/3/25 s 캠페인 벽온 · JP-7 탱크 부피

출력 CSV (이 스크립트와 같은 폴더)
  small_rde_pulse_sizing_jp7.csv     — 설계점 요약 (JP-7/GOX vs GCH4/GOX vs C2H4/GOX)
  small_rde_wave_map_jp7.csv         — 직경×채널 폭 지도 (f_rot · h_fill · w/λ)
  small_rde_wall_transient_jp7.csv   — 벽온 시간 곡선 (두께 8/12/18/25/32 mm)

실행:  python3 small_rde_pulse_sizing_jp7.py
"""
import math
import os
import csv

import numpy as np

G0 = 9.80665          # 표준 중력 [m/s²]
RU = 8.314462618      # 보통 기체 상수 [J/mol/K]
T_REF = 298.15        # 기준 온도 [K]
P_ATM = 101325.0      # 1 atm [Pa]

DESIGN = dict(
    F_N=440.0,            # 목표 추력 [N] — 5장 RDE +10 % 와 같은 값
    D_mm=60.0,            # 환형 채널 평균 직경 [mm]
    w_mm=5.0,             # 채널 폭 [mm]
    L_mm=70.0,            # 채널 길이 [mm]
    N_wave=1,             # 동시에 도는 폭굉파 수
    wave_util=0.85,       # 실제 파속 / D_CJ (문헌 0.8~0.9 의 중앙값)
    p_c_bar=5.0,          # 연소실 평균(정체) 압력 [bar] — 열유속·목 기준
    p_inj_bar=10.0,       # 분사 매니폴드 압력 [bar] — Δp 5 bar
    T_wall0_K=300.0,      # 초기 벽온 [K]
    T_lim_K=700.0,        # OFHC 히트싱크 벽온 한계(연화·산화 여유) [K]
    p_cell_bar=5.0,       # 폭굉 셀 크기 λ를 읽는 압력 [bar]
    C_d=0.75,             # 인젝터 유량 계수

    expand_ratio=2.0,     # 노즐 팽창비 A_e/A* (수축-발산 링)
)
# slot_area는 산화제 슬롯 0.6×2.0 mm × 48 = 0.576 cm² + 연료 오리피스 24 × Ø0.36 mm = 0.0244 cm²
DESIGN["slot_area_cm2"] = 0.576 + 0.0244

JP7 = dict(rho_liq=793.0, LHV_MJ=43.9, M_fuel=0.16732, nC=12, nH=23)

# ---------------------------------------------------------------- 추진제 물성
# T_gas_K = 0.675 × T_CJ,ideal (해리 포함 실효). CH4/GOX 3,100 K · JP-7/GOX 2,526 K.
PROPELLANTS = {
    "JP7/GOX": dict(
        key="jp7_gox", fuel="JP-7(액체)", of=2.60, ofs=(2.40, 2.80, 3.00),
        q_mix=8.41e6, M_prod=0.02563, gamma_cj=1.13,
        isp_s=307.0,                       # 330 s × c* 비 0.923
        lam_1bar_mm=0.35,                  # 1 bar·298 K 폭굉 셀 크기 [mm] (케로신/O2 문헌 대표값)
        T_boil_C=(182.0, 288.0),           # 끓는 범위 [°C]
        T_gas_K=2526.0, gamma_prod=1.14,
        cp_gas=2638.0, mu_gas=9.5e-5, Pr=0.72,
        T_inj_mix_K=400.0,                 # 증발·예열된 신선 혼합기 온도 가정 [K]
        M_mix=0.04130,                     # 신선 혼합기 몰질량 (C12H23 + 13.59 O2) [kg/mol]
    ),
    "CH4/GOX": dict(
        key="ch4_gox", fuel="GCH₄", of=4.00,
        q_mix=10.0e6, M_prod=0.02667, gamma_cj=1.13,
        isp_s=330.0,
        lam_1bar_mm=0.40,
        T_boil_C=-161.5,
        T_gas_K=3100.0, gamma_prod=1.15,
        cp_gas=3000.0, mu_gas=9.0e-5, Pr=0.72,
        T_inj_mix_K=298.15,
        M_mix=0.02667,
    ),
    "C2H4/GOX": dict(
        key="c2h4_gox", fuel="C₂H₄", of=3.43,
        q_mix=10.65e6, M_prod=0.0310, gamma_cj=1.12,
        isp_s=322.0,
        lam_1bar_mm=0.20,
        T_boil_C=-103.7,
        T_gas_K=3100.0, gamma_prod=1.15,
        cp_gas=3000.0, mu_gas=9.5e-5, Pr=0.72,
        T_inj_mix_K=298.15,
        M_mix=0.0310,
    ),
}

CU = dict(rho=8960.0, cp=385.0, k=390.0, T_melt_K=1357.0)
CU["alpha"] = CU["k"] / (CU["rho"] * CU["cp"])


# ---------------------------------------------------------------- JP-7/GOX 생성물 (수성가스 평형)
def jp7_products(of, K=0.15):
    """C12H23 + O2 → CO2·CO·H2O·H2. O 균형 x+y = 부족 O, 수성가스 평형으로 x(CO)·y(H2)를 푼다."""
    nC, nH = JP7["nC"], JP7["nH"]
    Mf = JP7["M_fuel"]
    nO2 = of * Mf / 0.031998
    deficit = (2 * nC + nH / 2.0) - 2 * nO2
    x = max(deficit * 0.5, 1e-3)
    for _ in range(200):
        y = deficit - x
        f = (nC - x) * y / (x * (nH / 2.0 - y)) - K
        dx = 1e-6
        y2 = deficit - (x + dx)
        f2 = (nC - (x + dx)) * y2 / ((x + dx) * (nH / 2.0 - y2)) - K
        x = max(x - f / ((f2 - f) / dx), 1e-4)
    y = deficit - x
    Q = JP7["LHV_MJ"] * 1e6 * Mf - (283.0 * x + 241.8 * y) * 1000.0     # J / mol-fuel
    mass = Mf * (1.0 + of)
    q = Q / mass
    moles = (nC - x) + x + (nH / 2.0 - y) + y
    M_prod = mass / moles
    return dict(of=of, CO=x, CO2=nC - x, H2O=nH / 2.0 - y, H2=y, q_MJ=q / 1e6,
                M_prod=M_prod, R=RU / M_prod)


# ---------------------------------------------------------------- 1) CJ 폭굉
def cj_detonation(p):
    R = RU / p["M_prod"]
    a1 = math.sqrt(p["gamma_cj"] * R * T_REF)
    A = (p["gamma_cj"] ** 2 - 1.0) / (2.0 * p["gamma_cj"])
    Q = p["q_mix"] / (R * T_REF)
    D = a1 * (math.sqrt(1.0 + A * Q) + math.sqrt(A * Q))
    rho1 = P_ATM * p["M_prod"] / (RU * T_REF)
    p_ratio = rho1 * D * D / ((p["gamma_cj"] + 1.0) * P_ATM)
    rho_ratio = (p["gamma_cj"] + 1.0) / p["gamma_cj"]
    T_cj_ideal = T_REF * p_ratio / rho_ratio
    return dict(R=R, a1=a1, D_CJ=D, p_ratio=p_ratio, rho1=rho1,
                rho_ratio=rho_ratio, T_cj_ideal=T_cj_ideal)


# ---------------------------------------------------------------- 2) 기하
def geometry(design):
    D = design["D_mm"] * 1e-3
    w = design["w_mm"] * 1e-3
    L = design["L_mm"] * 1e-3
    A_c = math.pi * D * w
    Dh = 2.0 * w
    Ri = D / 2.0 - w / 2.0
    Ro = D / 2.0 + w / 2.0
    circ = math.pi * D
    return dict(D=D, w=w, L=L, A_c=A_c, Dh=Dh, Ri=Ri, Ro=Ro, circ=circ)


# ---------------------------------------------------------------- 3) 분사 · 목 · 열유속
def feed_and_nozzle(p, design, geo, mdot):
    p_inj = design["p_inj_bar"] * 1e5
    rho_j = p_inj * p["M_mix"] / (RU * p["T_inj_mix_K"])      # 분사 매니폴드 신선 혼합기 밀도 [kg/m³]
    A_slot = design["slot_area_cm2"] * 1e-4
    v_slot = mdot / (rho_j * A_slot * design["C_d"])

    gam = p["gamma_prod"]
    R_g = RU / p["M_prod"]
    T0 = p["T_gas_K"]
    p_c = design["p_c_bar"] * 1e5
    G_star = (p_c / math.sqrt(T0)) * math.sqrt(gam / R_g) * (2.0 / (gam + 1.0)) ** ((gam + 1.0) / (2.0 * (gam - 1.0)))
    A_star = mdot / G_star
    d_star = math.sqrt(4.0 * A_star / math.pi)
    A_e = A_star * design["expand_ratio"]
    d_e = math.sqrt(4.0 * A_e / math.pi)
    c_star = p_c / G_star

    mu = p["mu_gas"]; cp = p["cp_gas"]; Pr = p["Pr"]
    h_g = (0.026 / geo["Dh"] ** 0.2) * (mu ** 0.2 * cp / Pr ** 0.6) * G_star ** 0.8
    q_wall = h_g * (T0 - design["T_wall0_K"])
    return dict(rho_j=rho_j, v_slot=v_slot, G_star=G_star, A_star=A_star,
                d_star=d_star, A_e=A_e, d_e=d_e, c_star=c_star,
                h_g=h_g, q_wall=q_wall)


# ---------------------------------------------------------------- 4) 채움 높이 · 주파수
def wave_sizing(cj, design, geo, mdot, rho_j):
    D_cj = cj["D_CJ"]
    D_des = D_cj * design["wave_util"]
    N = design["N_wave"]
    f_ideal = N * D_cj / geo["circ"]
    f_design = N * D_des / geo["circ"]
    h_fill_design = mdot / (N * rho_j * geo["w"] * D_des)
    h_fill_ideal = mdot / (N * rho_j * geo["w"] * D_cj)
    return dict(D_des=D_des, f_ideal=f_ideal, f_design=f_design,
                h_fill_design=h_fill_design, h_fill_ideal=h_fill_ideal)


# ---------------------------------------------------------------- 5) OFHC 1D 벽온
def wall_transient(Lw, h_g, T_gas, t_end, dt=2e-4, n_nodes=41,
                   T0=300.0, cu=CU, record_every=0.05):
    dx = Lw / (n_nodes - 1)
    alpha = cu["alpha"]
    dt_max = 0.45 * dx * dx / alpha
    dt = min(dt, dt_max)
    T = np.full(n_nodes, T0, dtype=float)
    n_steps = int(round(t_end / dt))
    rec_steps = max(1, int(round(record_every / dt)))
    ts = [0.0]
    Ts = [T0]
    coef = alpha * dt / (dx * dx)
    for step in range(1, n_steps + 1):
        Tn = T.copy()
        Tn[0] = T[0] + (dt / (cu["rho"] * cu["cp"] * dx / 2.0)) * (
            h_g * (T_gas - T[0]) + cu["k"] * (T[1] - T[0]) / dx)
        Tn[1:-1] = T[1:-1] + coef * (T[2:] - 2.0 * T[1:-1] + T[:-2])
        Tn[-1] = T[-1] + 2.0 * coef * (T[-2] - T[-1])
        T = Tn
        if step % rec_steps == 0:
            ts.append(step * dt)
            Ts.append(T[0])
    return np.array(ts), np.array(Ts)


def crossing_time(t, Ts, T_lim):
    idx = np.where(Ts >= T_lim)[0]
    return float(t[idx[0]]) if len(idx) else None


# ---------------------------------------------------------------- 6) 설계점 요약
def design_point(name, p, design, geo, mdot):
    cj = cj_detonation(p)
    wn = feed_and_nozzle(p, design, geo, mdot)
    ws = wave_sizing(cj, design, geo, mdot, wn["rho_j"])
    lam_p = p["lam_1bar_mm"] * 1.0 / design["p_cell_bar"]
    return dict(name=name, prop=p, cj=cj, wn=wn, ws=ws, lam_p=lam_p,
                w_over_lam=design["w_mm"] / lam_p)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    d = dict(DESIGN)
    geo = geometry(d)
    print("=== 소형 RDE 단독 펄스 로켓 1D 사이징 — JP-7/GOX 기준 (2026-12-26) ===")
    print(f"목표 추력 {d['F_N']:.0f} N · D {d['D_mm']:.0f} mm · w {d['w_mm']:.0f} mm · L {d['L_mm']:.0f} mm · N {d['N_wave']}")

    print("\n[JP-7/GOX 생성물 · O/F 민감도]")
    for of in (2.4, 2.6, 2.8, 3.0, 3.394):
        pr = jp7_products(of)
        gam = 1.13
        R = pr["R"]; a1 = math.sqrt(gam * R * T_REF)
        A = (gam ** 2 - 1) / (2 * gam); Q = pr["q_MJ"] * 1e6 / (R * T_REF)
        D = a1 * (math.sqrt(1 + A * Q) + math.sqrt(A * Q))
        print(f"  O/F {of:.3f}: q {pr['q_MJ']:.2f} MJ/kg · M_prod {pr['M_prod']*1e3:.1f} g/mol · R {R:.0f} J/kgK"
              f" · CO {pr['CO']:.2f} · H2 {pr['H2']:.2f} · D_CJ {D:.0f} m/s")

    res = {}
    for name, p in PROPELLANTS.items():
        mdot = d["F_N"] / (G0 * p["isp_s"])
        r = design_point(name, p, d, geo, mdot)
        res[name] = (r, mdot)
        print(f"\n[{name}]  O/F {p['of']:.2f} · mdot {mdot:.4f} kg/s (연료 {mdot/(1+p['of']):.4f} · 산화제 {mdot*p['of']/(1+p['of']):.4f})")
        print(f"  R {r['cj']['R']:.1f} J/kgK · a1 {r['cj']['a1']:.1f} m/s · D_CJ {r['cj']['D_CJ']:.0f} m/s · p_CJ/p1 {r['cj']['p_ratio']:.1f}"
              f" · 5 bar에서 첨두 약 {r['cj']['p_ratio']*5:.0f} bar · T_CJ,ideal {r['cj']['T_cj_ideal']:.0f} K")
        print(f"  T_gas {p['T_gas_K']:.0f} K · c* {r['wn']['c_star']:.0f} m/s · ρ_j {r['wn']['rho_j']:.2f} kg/m³ · 슬롯 유속 {r['wn']['v_slot']:.0f} m/s")
        print(f"  h_fill {r['ws']['h_fill_design']*1e3:.2f} mm (D_CJ 기준 {r['ws']['h_fill_ideal']*1e3:.2f}) · f 12.72 → 이상 {r['ws']['f_ideal']/1e3:.2f} kHz · 85 % {r['ws']['f_design']/1e3:.2f} kHz"
              f" · 한 주기 {1e6/r['ws']['f_design']:.1f} µs")
        print(f"  목 A* {r['wn']['A_star']*1e4:.2f} cm² (Ø {r['wn']['d_star']*1e3:.1f} mm) · 출구 Ø {r['wn']['d_e']*1e3:.1f} mm")
        print(f"  h_g {r['wn']['h_g']:.0f} W/m²K · q 초기 {r['wn']['q_wall']/1e6:.2f} MW/m² · λ(5 bar) {r['lam_p']:.3f} mm · w/λ {r['w_over_lam']:.0f}")

    # ---------------- 벽온 계산 (JP-7/GOX 기준)
    r_j, mdot_j = res["JP7/GOX"]
    h_g = r_j["wn"]["h_g"]
    T_g = PROPELLANTS["JP7/GOX"]["T_gas_K"]
    thick_mm = [8.0, 12.0, 18.0, 25.0, 32.0]
    tmax = 10.0
    curves = {}
    print("\n=== OFHC 히트싱크 벽온 (JP-7/GOX · 5 bar) ===")
    for Lmm in thick_mm:
        t, Ts = wall_transient(Lmm * 1e-3, h_g, T_g, tmax)
        curves[Lmm] = (t, Ts)
        tc = crossing_time(t, Ts, d["T_lim_K"])
        def at(tt):
            return float(Ts[int(round(tt / (t[1] - t[0])))])
        print(f"  OFHC {Lmm:4.1f} mm: T(0.5 s) {at(0.5):.0f} K · T(1 s) {at(1.0):.0f} K · T(3 s) {at(3.0):.0f} K"
              f" · 700 K 도달 {('%.2f s' % tc) if tc else '10 s 내 없음'}")

    scale_3bar = (3.0 / d["p_c_bar"]) ** 0.8
    h_g_3bar = h_g * scale_3bar
    print(f"\n  압력 낮춤(3 bar, q×{scale_3bar:.2f}): h_g {h_g_3bar:.0f} W/m²K")
    curves_3bar = {}
    for Lmm in (18.0, 25.0, 32.0):
        t, Ts = wall_transient(Lmm * 1e-3, h_g_3bar, T_g, tmax)
        curves_3bar[Lmm] = (t, Ts)
        tc = crossing_time(t, Ts, d["T_lim_K"])
        def at(tt):
            return float(Ts[int(round(tt / (t[1] - t[0])))])
        print(f"  OFHC {Lmm:4.1f} mm · 3 bar: T(3 s) {at(3.0):.0f} K · 700 K 도달 {('%.2f s' % tc) if tc else '10 s 내 없음'}")

    # ---------------- JP-7 탱크 부피
    print("\n=== JP-7 액체 탱크 부피 (ρ 793 kg/m³) ===")
    for t_s in (0.5, 1.0, 3.0, 25.0):
        m_f = mdot_j / (1 + PROPELLANTS["JP7/GOX"]["of"]) * t_s
        print(f"  {t_s:4.1f} s: JP-7 {m_f:.3f} kg → {m_f/JP7['rho_liq']*1e3:.2f} L · GOX {mdot_j*PROPELLANTS['JP7/GOX']['of']/(1+PROPELLANTS['JP7/GOX']['of'])*t_s:.2f} kg")

    # ---------------- CSV 1
    rows = []
    def add(item, a, b, c, unit, note=""):
        rows.append(dict(item=item, jp7_gox=a, ch4_gox=b, c2h4_gox=c, unit=unit, note=note))

    a, b, cc = res["JP7/GOX"][0], res["CH4/GOX"][0], res["C2H4/GOX"][0]
    ma, mb, mc = res["JP7/GOX"][1], res["CH4/GOX"][1], res["C2H4/GOX"][1]
    add("propellant", "JP-7/GOX", "GCH4/GOX", "C2H4/GOX", "-", "기준: 액체 JP-7 + 기체 산소")
    add("OF_stoich", "3.40", "4.00", "3.43", "kg/kg", "정량 질량비 O/F")
    add("OF_design", f"{a['prop']['of']:.2f}", f"{b['prop']['of']:.2f}", f"{cc['prop']['of']:.2f}", "kg/kg", "설계 O/F — JP-7은 연료 과잉 2.60")
    add("mixture_M", f"{a['prop']['M_prod']*1e3:.2f}", f"{b['prop']['M_prod']*1e3:.2f}", f"{cc['prop']['M_prod']*1e3:.2f}", "g/mol", "생성물 평균 몰질량")
    add("q_mix", f"{a['prop']['q_mix']/1e6:.2f}", f"{b['prop']['q_mix']/1e6:.2f}", f"{cc['prop']['q_mix']/1e6:.2f}", "MJ/kg", "혼합기 단위 질량당 열량")
    add("Isp_design", f"{a['prop']['isp_s']:.0f}", f"{b['prop']['isp_s']:.0f}", f"{cc['prop']['isp_s']:.0f}", "s", "JP-7: 330 × c* 비 0.923")
    add("thrust_target", f"{d['F_N']:.0f}", f"{d['F_N']:.0f}", f"{d['F_N']:.0f}", "N", "5장과 같은 440 N")
    add("mdot_total", f"{ma:.4f}", f"{mb:.4f}", f"{mc:.4f}", "kg/s", "F/(g0·Isp)")
    add("mdot_fuel", f"{ma/(1+a['prop']['of']):.4f}", f"{mb/(1+b['prop']['of']):.4f}", f"{mc/(1+cc['prop']['of']):.4f}", "kg/s", "")
    add("mdot_oxidizer", f"{ma*a['prop']['of']/(1+a['prop']['of']):.4f}", f"{mb*b['prop']['of']/(1+b['prop']['of']):.4f}", f"{mc*cc['prop']['of']/(1+cc['prop']['of']):.4f}", "kg/s", "")
    add("R_products", f"{a['cj']['R']:.1f}", f"{b['cj']['R']:.1f}", f"{cc['cj']['R']:.1f}", "J/kgK", "")
    add("gamma_CJ", f"{a['prop']['gamma_cj']:.2f}", f"{b['prop']['gamma_cj']:.2f}", f"{cc['prop']['gamma_cj']:.2f}", "-", "이상기체 1단 모델")
    add("a1_298K", f"{a['cj']['a1']:.1f}", f"{b['cj']['a1']:.1f}", f"{cc['cj']['a1']:.1f}", "m/s", "기준상태 음속")
    add("D_CJ", f"{a['cj']['D_CJ']:.1f}", f"{b['cj']['D_CJ']:.1f}", f"{cc['cj']['D_CJ']:.1f}", "m/s", "이상 CJ 폭굉 속도")
    add("D_design_85pct", f"{a['ws']['D_des']:.0f}", f"{b['ws']['D_des']:.0f}", f"{cc['ws']['D_des']:.0f}", "m/s", "실제 파속 가정 0.85 D_CJ")
    add("p_CJ_over_p1", f"{a['cj']['p_ratio']:.1f}", f"{b['cj']['p_ratio']:.1f}", f"{cc['cj']['p_ratio']:.1f}", "-", "CJ 압력비")
    add("p_CJ_peak_at_5bar", f"{a['cj']['p_ratio']*5:.0f}", f"{b['cj']['p_ratio']*5:.0f}", f"{cc['cj']['p_ratio']*5:.0f}", "bar", "연소실 5 bar 기준 첨두")
    add("T_CJ_ideal", f"{a['cj']['T_cj_ideal']:.0f}", f"{b['cj']['T_cj_ideal']:.0f}", f"{cc['cj']['T_cj_ideal']:.0f}", "K", "해리 무시 상한")
    add("T_gas_eff", f"{a['prop']['T_gas_K']:.0f}", f"{b['prop']['T_gas_K']:.0f}", f"{cc['prop']['T_gas_K']:.0f}", "K", "T_CJ,ideal × 0.675")
    add("c_star", f"{a['wn']['c_star']:.0f}", f"{b['wn']['c_star']:.0f}", f"{cc['wn']['c_star']:.0f}", "m/s", "특성 속도")
    add("rho_mix_1atm", f"{a['cj']['rho1']:.3f}", f"{b['cj']['rho1']:.3f}", f"{cc['cj']['rho1']:.3f}", "kg/m3", "298 K")
    add("rho_inj_10bar", f"{a['wn']['rho_j']:.2f}", f"{b['wn']['rho_j']:.2f}", f"{cc['wn']['rho_j']:.2f}", "kg/m3", "분사 매니폴드 10 bar 신선 혼합기")
    add("slot_area_total", f"{d['slot_area_cm2']:.3f}", f"{d['slot_area_cm2']:.3f}", f"{d['slot_area_cm2']:.3f}", "cm2", "JP-7: 연료 오리피스 24×Ø0.36 + GOX 슬롯 48×0.6×2.0 mm")
    add("slot_velocity", f"{a['wn']['v_slot']:.0f}", f"{b['wn']['v_slot']:.0f}", f"{cc['wn']['v_slot']:.0f}", "m/s", "C_d 0.75")
    add("h_fill_design", f"{a['ws']['h_fill_design']*1e3:.2f}", f"{b['ws']['h_fill_design']*1e3:.2f}", f"{cc['ws']['h_fill_design']*1e3:.2f}", "mm", "N=1 · 0.85 D_CJ")
    add("h_fill_ideal", f"{a['ws']['h_fill_ideal']*1e3:.2f}", f"{b['ws']['h_fill_ideal']*1e3:.2f}", f"{cc['ws']['h_fill_ideal']*1e3:.2f}", "mm", "N=1 · D_CJ")
    add("f_rot_N1_ideal", f"{a['ws']['f_ideal']/1e3:.2f}", f"{b['ws']['f_ideal']/1e3:.2f}", f"{cc['ws']['f_ideal']/1e3:.2f}", "kHz", "f = N·D_CJ/(πD), D 60 mm")
    add("f_rot_N1_design", f"{a['ws']['f_design']/1e3:.2f}", f"{b['ws']['f_design']/1e3:.2f}", f"{cc['ws']['f_design']/1e3:.2f}", "kHz", "0.85 D_CJ")
    add("f_rot_N2_ideal", f"{2*a['ws']['f_ideal']/1e3:.2f}", f"{2*b['ws']['f_ideal']/1e3:.2f}", f"{2*cc['ws']['f_ideal']/1e3:.2f}", "kHz", "2파")
    add("period_N1_us", f"{1e6/a['ws']['f_design']:.1f}", f"{1e6/b['ws']['f_design']:.1f}", f"{1e6/cc['ws']['f_design']:.1f}", "us", "0.85 D_CJ 기준 한 주기")
    add("samples_100kHz", f"{1e5/a['ws']['f_design']:.1f}", f"{1e5/b['ws']['f_design']:.1f}", f"{1e5/cc['ws']['f_design']:.1f}", "pts/cycle", "100 kS/s")
    add("samples_1MHz", f"{1e6/a['ws']['f_design']:.1f}", f"{1e6/b['ws']['f_design']:.1f}", f"{1e6/cc['ws']['f_design']:.1f}", "pts/cycle", "1 MS/s 권장")
    add("cell_size_5bar", f"{a['lam_p']:.3f}", f"{b['lam_p']:.3f}", f"{cc['lam_p']:.3f}", "mm", "λ ∝ 1/p 가정")
    add("w_over_cell", f"{a['w_over_lam']:.0f}", f"{b['w_over_lam']:.0f}", f"{cc['w_over_lam']:.0f}", "-", "w 5 mm · 권장 ≥ 10")
    add("G_star", f"{a['wn']['G_star']:.0f}", f"{b['wn']['G_star']:.0f}", f"{cc['wn']['G_star']:.0f}", "kg/m2s", "p_c 5 bar")
    add("A_star", f"{a['wn']['A_star']*1e4:.2f}", f"{b['wn']['A_star']*1e4:.2f}", f"{cc['wn']['A_star']*1e4:.2f}", "cm2", "")
    add("d_star", f"{a['wn']['d_star']*1e3:.1f}", f"{b['wn']['d_star']*1e3:.1f}", f"{cc['wn']['d_star']*1e3:.1f}", "mm", "")
    add("d_exit", f"{a['wn']['d_e']*1e3:.1f}", f"{b['wn']['d_e']*1e3:.1f}", f"{cc['wn']['d_e']*1e3:.1f}", "mm", "A_e/A* 2.0")
    add("h_g_bartz", f"{a['wn']['h_g']:.0f}", f"{b['wn']['h_g']:.0f}", f"{cc['wn']['h_g']:.0f}", "W/m2K", "D_h 10 mm")
    add("q_wall_initial", f"{a['wn']['q_wall']/1e6:.2f}", f"{b['wn']['q_wall']/1e6:.2f}", f"{cc['wn']['q_wall']/1e6:.2f}", "MW/m2", "T_wall 300 K")
    add("q_wall_3bar", f"{a['wn']['q_wall']*scale_3bar/1e6:.2f}", f"{b['wn']['q_wall']*scale_3bar/1e6:.2f}", f"{cc['wn']['q_wall']*scale_3bar/1e6:.2f}", "MW/m2", "3 s 캠페인 — 압력 3 bar")
    add("LHV_fuel", f"{JP7['LHV_MJ']:.1f}", "50.0", "47.2", "MJ/kg", "")
    add("propellant_0.5s", f"{ma*0.5:.3f}", f"{mb*0.5:.3f}", f"{mc*0.5:.3f}", "kg", "")
    add("propellant_3s", f"{ma*3:.3f}", f"{mb*3:.3f}", f"{mc*3:.3f}", "kg", "")
    add("propellant_25s", f"{ma*25:.2f}", f"{mb*25:.2f}", f"{mc*25:.2f}", "kg", "")
    add("jp7_tank_3s", f"{ma/(1+a['prop']['of'])*3/JP7['rho_liq']*1e3:.2f}", "nan", "nan", "L", "JP-7 ρ 793 kg/m³")
    add("jp7_tank_25s", f"{ma/(1+a['prop']['of'])*25/JP7['rho_liq']*1e3:.2f}", "nan", "nan", "L", "")
    for Lmm in thick_mm:
        t, Ts = curves[Lmm]
        dt_rec = t[1] - t[0]
        T05 = float(Ts[int(round(0.5 / dt_rec))]); T10 = float(Ts[int(round(1.0 / dt_rec))]); T30 = float(Ts[int(round(3.0 / dt_rec))])
        tc = crossing_time(t, Ts, d["T_lim_K"])
        add(f"OFHC_{Lmm:.0f}mm_T0.5s", f"{T05:.0f}", "", "", "K", "JP-7/GOX 5 bar")
        add(f"OFHC_{Lmm:.0f}mm_T1s", f"{T10:.0f}", "", "", "K", "")
        add(f"OFHC_{Lmm:.0f}mm_T3s", f"{T30:.0f}", "", "", "K", "")
        add(f"OFHC_{Lmm:.0f}mm_cross700K", f"{(tc if tc else float('nan')):.2f}", "", "", "s", "700 K 도달")
    for Lmm in (18.0, 25.0, 32.0):
        t, Ts = curves_3bar[Lmm]
        tc = crossing_time(t, Ts, d["T_lim_K"])
        add(f"OFHC_{Lmm:.0f}mm_3bar_cross700K", f"{(tc if tc else float('nan')):.2f}", "", "", "s", "압력 3 bar")

    fixed = 2.20 + 0.55 + 0.91 + 0.40 + 0.85
    cu_mass = {t: math.pi / 4.0 * ((65.0 + 2 * t) ** 2 - 65.0 ** 2) * 70.0 * 1e-9 * CU["rho"] for t in (8, 12, 25)}
    A_wall = math.pi * 0.055 * 0.070
    Q_wall = a["wn"]["q_wall"] * A_wall
    heat_regen = Q_wall * (1 - 0.55)
    dT_single = Q_wall / (ma / (1 + a["prop"]["of"]) * 3500.0)
    dT_stage3 = heat_regen / (ma / (1 + 3.2) * 3500.0)
    add("mass_fixed_parts", f"{fixed:.2f}", f"{fixed:.2f}", f"{fixed:.2f}", "kg", "A 2.20 + B 0.55 + C 외피·중심체 1.31 + D 0.85")
    for t in (8, 12, 25):
        add(f"ofhc_{t}mm_mass", f"{cu_mass[t]:.2f}", f"{cu_mass[t]:.2f}", f"{cu_mass[t]:.2f}", "kg", "OFHC 링 Ø65 안지름 · L 70 mm")
    add("stage1_mass_8mm", f"{fixed + cu_mass[8]:.2f}", f"{fixed + cu_mass[8]:.2f}", f"{fixed + cu_mass[8]:.2f}", "kg", "0.5 s 첫 불 기사")
    add("stage1_mass_12mm", f"{fixed + cu_mass[12]:.2f}", f"{fixed + cu_mass[12]:.2f}", f"{fixed + cu_mass[12]:.2f}", "kg", "0.5~1 s 기사")
    add("stage2_mass_25mm", f"{fixed + cu_mass[25]:.2f}", f"{fixed + cu_mass[25]:.2f}", f"{fixed + cu_mass[25]:.2f}", "kg", "3 s 지상 캠페인 A안")
    add("wall_area", f"{A_wall:.4f}", f"{A_wall:.4f}", f"{A_wall:.4f}", "m2", "πDL (D_i 55 mm · L 70 mm)")
    add("heat_load", f"{Q_wall/1e3:.1f}", f"{Q_wall/1e3:.1f}", f"{Q_wall/1e3:.1f}", "kW", "벽면적 × q")
    add("regen_dT_single", f"{dT_single:.0f}", f"{dT_single:.0f}", f"{dT_single:.0f}", "K", "재생냉각 단독 · JP-7 cp 3.5 kJ/kgK(열분해 포함)")
    add("regen_dT_film55_of3.2", f"{dT_stage3:.0f}", f"{dT_stage3:.0f}", f"{dT_stage3:.0f}", "K", "막냉각 55 % + O/F 3.2")
    print(f"  단계 질량: OFHC 8/12/25 mm {cu_mass[8]:.2f}/{cu_mass[12]:.2f}/{cu_mass[25]:.2f} kg · 고정부 {fixed:.2f} kg")
    print(f"  열수지: 벽면적 {A_wall:.4f} m² · 열부하 {Q_wall/1e3:.1f} kW · 재생 단독 ΔT {dT_single:.0f} K · 막냉각 55 % ΔT {dT_stage3:.0f} K → {300+dT_stage3:.0f} K")

    p1 = os.path.join(here, "small_rde_pulse_sizing_jp7.csv")
    with open(p1, "w", newline="", encoding="utf-8-sig") as f:
        wtr = csv.DictWriter(f, fieldnames=["item", "jp7_gox", "ch4_gox", "c2h4_gox", "unit", "note"])
        wtr.writeheader(); wtr.writerows(rows)
    print(f"\nwrote {p1} ({len(rows)} rows)")

    p2 = os.path.join(here, "small_rde_wave_map_jp7.csv")
    map_rows = []
    for Dmm in [40, 45, 50, 55, 60, 65, 70, 80, 90, 100]:
        for wmm in [2, 3, 4, 5, 6, 8, 10]:
            D = Dmm * 1e-3; w = wmm * 1e-3
            circ = math.pi * D
            rj = res["JP7/GOX"][0]
            f1 = rj["cj"]["D_CJ"] / circ
            f1d = rj["cj"]["D_CJ"] * d["wave_util"] / circ
            hfill = mdot_j / (1 * rj["wn"]["rho_j"] * w * rj["cj"]["D_CJ"] * d["wave_util"])
            map_rows.append(dict(
                D_mm=Dmm, w_mm=wmm, f_N1_ideal_kHz=round(f1 / 1e3, 2), f_N1_design_kHz=round(f1d / 1e3, 2),
                f_N2_ideal_kHz=round(2 * f1 / 1e3, 2), h_fill_N1_mm=round(hfill * 1e3, 2),
                w_over_lambda_jp7=round(wmm / rj["lam_p"], 1), f_in_8_16k=int(8000 <= f1 <= 16000),
            ))
    with open(p2, "w", newline="", encoding="utf-8-sig") as f:
        wtr = csv.DictWriter(f, fieldnames=list(map_rows[0].keys()))
        wtr.writeheader(); wtr.writerows(map_rows)
    print(f"wrote {p2} ({len(map_rows)} rows)")

    p3 = os.path.join(here, "small_rde_wall_transient_jp7.csv")
    t0, _ = curves[8.0]
    with open(p3, "w", newline="", encoding="utf-8-sig") as f:
        cols = ["t_s"] + [f"Ts_{int(L)}mm_5bar_K" for L in thick_mm] + [f"Ts_{int(L)}mm_3bar_K" for L in (18.0, 25.0, 32.0)]
        wtr = csv.writer(f); wtr.writerow(cols)
        for i, tt in enumerate(t0):
            if i % 5 != 0:
                continue
            row = [f"{tt:.2f}"]
            for L in thick_mm:
                t, Ts = curves[L]; row.append(f"{float(Ts[min(i, len(Ts)-1)]):.1f}")
            for L in (18.0, 25.0, 32.0):
                t, Ts = curves_3bar[L]; row.append(f"{float(Ts[min(i, len(Ts)-1)]):.1f}")
            wtr.writerow(row)
    print(f"wrote {p3}")


if __name__ == "__main__":
    main()
