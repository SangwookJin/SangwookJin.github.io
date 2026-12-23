#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_combustor.py — 17편 8장 「연소기 설계」 계산 스크립트
================================================================

가스터빈 환형 연소기와 스크램제트 연소기를 1차원 어림으로 설계한다.
표준 라이브러리만 쓴다.  python3 design_combustor.py

A. 가스터빈 환형 연소기 (이륙, 120 kN급 터보팬 코어)
-----------------------------------------------------
  조건: 공기 25 kg/s, 압축기 출구 T₃ 700 K·p₃ 2.4 MPa, 터빈 입구 평균 T₄ 1,700 K.
  · 연료–공기비:  f = c_p (T₄ − T₃) / (η_b LHV − c_p T₄)
        Jet A-1 LHV 43.0 MJ/kg, f_st 0.0676, c_p 1.15 kJ/(kg·K), η_b 0.99
  · 공기 배분(주연소 30 % · 2차 25 % · 희석 27 % · 냉각 18 %):
        각 구역 국부 당량비 φ_i = (f / 배분)/f_st
  · 기하: 평균지름 0.46 m·라이너 높이 0.055 m·길이 0.18 m 인 환형 연소실
        기준 단면적 A_ref = π D_m H, 체적 V = A_ref L, 기준 속도 v_ref = ṁ/(ρ₃ A_ref)
        체류시간 τ = V / (ṁ_exit/ρ_exit),  열방출 밀도 Q_v = ṁ_f LHV / V
  · 압력 손실 Δp/p₃ 4 %, 라이너 차압 3 % → 희석공(지름 8 mm) 제트 속도·구멍 수
        A_구멍 = ṁ_dil / (C_d √(2 ρ₃ Δp)),  운동량비 J = ρ_j v_j² / (ρ_g v_g²)
        침투 깊이 어림 y ≈ d √J  (덕트 높이의 1/3~1/2 이 목표)
  · 냉각: 벽 한도 1,100 K, 대류 h_g 800 W/(m²·K), 복사 150 kW/m²
        필요한 막냉각 효율 η_f = (T₄ − T_w)/(T₄ − T₃)
        막 온도 상승 ΔT_f = q L / (m'' c_p),  에너지 한도 최소 냉각 공기 분율
        이중벽(충돌+발한) 냉각 효율 가정 0.70 → 벽 온도
  · 패턴 팩터 PF = (T_max − T₄)/(T₄ − T₃),  촉매 아닌 혼합 품질 η_mix 모델:
        T_max = T₄ + (1−η_mix)(T_burn − T₄), T_burn 2,250 K 대표火焰溫度

B. 스크램제트 연소기 (마하 6, 고도 25 km, 수소·메탄·JP-7 비교)
---------------------------------------------------------------
  · 유입구: M∞ 6, T₀ 1,817 K, 전압력 회복률 0.55 → 격리부 입구 M 2.5
        (T, p, ρ, u, 질량유량은 등엔트로피 관계식)
  · 격리부: 등단면 높이 0.04 m, 길이 0.45 m — 월트럽–빌리그(Waltrup–Billig)
        L_ST = [50(r−1)+170(r−1)²] √(θH) / [(M₁²−1) Re_θ^0.25]
        로 압력상승비 r=p₂/p₁에 대한 충격파열 길이를 내고, L_ST = L_iso 인 r_max를 푼다.
  · 연소기: 길이 1.0 m(앞 0.15 m 등단면 + 뒤 0.85 m 발산, 면적비 1.5)
        준1차원 면적–열부가 방정식:
          dM²/M² = [2(1+0.2M²)/(M²−1)] dA/A + [(1+γM²)(1+0.2M²)/(1−M²)] dT₀/T₀
        (γ_h 1.3) 을 RK4로 적분. 마하가 1에 닿으면 열적 폐색(초크) —
        φ를 이분법으로 올려 폐색 당량비 φ_choke를 찾는다.
        등단면 레일리 한계: T₀/T₀* = [2(γ+1)M²/(1+γM²)²][1+(γ−1)/2 M²].
  · 체류시간 τ = L/u_in (≈ 0.7 ms), 다므쾰러 수 Da = τ/τ_chem.
        τ_chem 대표값: H₂ 0.05 ms, CH₄ 0.20 ms, JP-7 0.50 ms (~1,100–1,400 K 문헌 경향).
  · 캐비티: 비대칭 사다리꼴 — 수직 앞벽 + 경사 뒷벽 22°, 깊이 0.015 m,
        길이 0.12 m (L/D 8). 재순환 체류시간 τ_cav = L_c/(0.4 u_in) 가정.
  · 재생냉각: 벽 열유속 1.5 MW/m² × 젖은 면적(상·하·측벽 0.28 m²) = 0.42 MW.
        연료 열침전: JP-7 3.214 MJ/kg(4편 11장 값 — 700 °C·23 bar 물리 2.22 + 흡열
        0.99), CH₄ 7.4 MJ/kg(20 K? 액체 111 K→900 K 현열·잠열 + 열분해 4.7), H₂ 11.6 MJ/kg
        (20 K 액체→800 K 기체, c_p 14.3 kJ/(kg·K) 가정) → 가용 냉각 동력과 배수.
        수소 채널(2 mm × 2 mm, 66개): 수력지름·Re·Nu 0.023 Re^0.8 Pr^0.4·h·ΔT·
        압력손실(Blasius f 0.184 Re^−0.2).

한계: 1차원·정상·이상기체, 해리·복사 열전달 상세·3차원 유동·점화 지연의 Arrhenius
      의존성·연료 분사 혼합 상세는 뺐다. 숫자는 경향과 비교를 읽는 도구로 쓴다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_combustor.csv        — 설계 한 묶음(item/value/unit/note)
  · design_combustor_sweep.csv  — group: gt_split / pattern / film / rayleigh /
                                  choke / residence / isolator / heat_sink / channel
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G0 = 9.80665
R_AIR = 287.05

# ---------------------------------------------------------------------------
# A. 가스터빈 환형 연소기
# ---------------------------------------------------------------------------
GT = dict(
    mdot_air=25.0,      # kg/s
    T3=700.0,           # K
    p3=2.4e6,           # Pa
    T4=1700.0,          # K
    LHV=43.0e6,         # J/kg
    f_st=0.0676,        # Jet A-1 화학양론 연료–공기비
    cp=1150.0,          # J/(kg·K)
    eta_b=0.99,
    split=dict(primary=0.30, secondary=0.25, dilution=0.27, cooling=0.18),
    Dm=0.46,            # m, 평균지름
    H=0.055,            # m, 라이너 높이
    L=0.18,             # m, 길이
    dp_frac=0.04,       # 전체 압력 손실 / p3
    dp_liner=0.03,      # 라이너 차압 / p3
    d_hole=0.008,       # m, 희석공 지름
    Cd=0.80,
    T_wall=1100.0,      # K, 라이너 금속 한도
    h_g=800.0,          # W/(m²·K)
    q_rad=150.0e3,      # W/m²
    PF_target=0.20,
    T_burn=2250.0,      # K, 주연소실 대표 화염온도
)

# ---------------------------------------------------------------------------
# B. 스크램제트 연소기
# ---------------------------------------------------------------------------
SC = dict(
    M_inf=6.0, alt=25000.0, M_c=2.5, pi_inlet=0.55,
    W=0.10, H=0.04, L_iso=0.45, L_comb=1.0, L_const=0.15, AR_exit=1.5,
    L_cav=0.12, D_cav=0.015, aft_deg=22.0,
    gamma_h=1.3, cp_h=1250.0, eta_c=0.90,
    q_wall=1.5e6,       # W/m²
)

FUELS = {
    "H2": dict(name="수소", LHV=120.0e6, f_st=0.0292, h_sink=11.6e6,
               tau_chem=0.05e-3, rho_liq=70.8),
    "CH4": dict(name="메탄", LHV=50.0e6, f_st=0.0580, h_sink=7.4e6,
                tau_chem=0.20e-3, rho_liq=422.6),
    "JP-7": dict(name="JP-7", LHV=43.9e6, f_st=0.0680, h_sink=3.214e6,
                 tau_chem=0.50e-3, rho_liq=790.0),
}


def isa(h):
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    else:
        T = 216.65
        p = 22632.0 * math.exp(-G0 * (h - 11000.0) / (R_AIR * T))
    rho = p / (R_AIR * T)
    a = math.sqrt(1.4 * R_AIR * T)
    return T, p, rho, a


# ===========================================================================
# A. 가스터빈 연소기 계산
# ===========================================================================
def gt_design():
    c = GT
    f = c["cp"] * (c["T4"] - c["T3"]) / (c["eta_b"] * c["LHV"] - c["cp"] * c["T4"])
    phi = f / c["f_st"]
    mdot_f = f * c["mdot_air"]
    Q = mdot_f * c["LHV"] * c["eta_b"]

    zones = {}
    cum = 0.0
    for k, frac in c["split"].items():
        cum += frac
        # 국부 당량비는 그 구역까지 들어온 누적 공기로 계산한다
        zones[k] = dict(frac=frac, cum=cum, phi=(f / cum) / c["f_st"])

    A_ref = math.pi * c["Dm"] * c["H"]
    V = A_ref * c["L"]
    rho3 = c["p3"] / (R_AIR * c["T3"])
    v_ref = c["mdot_air"] / (rho3 * A_ref)
    p_exit = c["p3"] * (1.0 - c["dp_frac"])
    rho_exit = p_exit / (R_AIR * c["T4"])
    mdot_exit = c["mdot_air"] * (1.0 + f)
    tau = V * rho_exit / mdot_exit
    Qv = Q / V
    Qv_atm = Qv / (c["p3"] / 101325.0)

    dp = c["dp_frac"] * c["p3"]
    q_ref = 0.5 * rho3 * v_ref * v_ref
    K_loss = dp / q_ref

    # 희석 제트
    dp_liner = c["dp_liner"] * c["p3"]
    v_j = c["Cd"] * math.sqrt(2.0 * dp_liner / rho3)
    mdot_dil = c["split"]["dilution"] * c["mdot_air"]
    A_holes = mdot_dil / (rho3 * v_j)
    a_hole = math.pi * (c["d_hole"] ** 2) / 4.0
    n_holes = A_holes / a_hole
    v_g = mdot_exit / (rho_exit * A_ref)
    J_jet = rho3 * v_j * v_j / (rho_exit * v_g * v_g)
    y_pen = c["d_hole"] * math.sqrt(J_jet)

    # 막 냉각·이중벽
    eta_f_req = (c["T4"] - c["T_wall"]) / (c["T4"] - c["T3"])
    q_wall = c["h_g"] * (c["T4"] - c["T_wall"]) + c["q_rad"]
    A_lin = math.pi * c["Dm"] * c["L"]          # 한쪽 라이너 면 (외측)
    mdot_cool = c["split"]["cooling"] * c["mdot_air"]
    mflux_cool = mdot_cool / A_lin
    dT_film = q_wall * c["L"] / (mflux_cool * c["cp"])
    mflux_min = q_wall * c["L"] / (c["cp"] * (c["T_wall"] - c["T3"]))
    cool_frac_min = mflux_min * A_lin / c["mdot_air"]
    eta_dw = 0.70
    T_wall_dw = c["T4"] - eta_dw * (c["T4"] - c["T3"])

    # 패턴 팩터
    eta_mix_req = 1.0 - c["PF_target"] * (c["T4"] - c["T3"]) / (c["T_burn"] - c["T4"])
    return dict(f=f, phi=phi, mdot_f=mdot_f, Q=Q, zones=zones, A_ref=A_ref, V=V,
                rho3=rho3, v_ref=v_ref, rho_exit=rho_exit, tau=tau, Qv=Qv,
                Qv_atm=Qv_atm, dp=dp, q_ref=q_ref, K_loss=K_loss,
                v_j=v_j, A_holes=A_holes, n_holes=n_holes, J_jet=J_jet,
                y_pen=y_pen, eta_f_req=eta_f_req, q_wall=q_wall, A_lin=A_lin,
                mdot_cool=mdot_cool, mflux_cool=mflux_cool, dT_film=dT_film,
                cool_frac_min=cool_frac_min, T_wall_dw=T_wall_dw,
                eta_mix_req=eta_mix_req)


# ===========================================================================
# B. 스크램제트 연소기 계산
# ===========================================================================
def rayleigh_t0_ratio(M, gam):
    """T0/T0* (레일리 흐름) — M=1에서 1."""
    return (2.0 * (gam + 1.0) * M * M / (1.0 + gam * M * M) ** 2) * (1.0 + 0.5 * (gam - 1.0) * M * M)


def inlet_exit_state():
    c = SC
    T_inf, p_inf, rho_inf, a_inf = isa(c["alt"])
    V_inf = c["M_inf"] * a_inf
    T0 = T_inf * (1.0 + 0.2 * c["M_inf"] ** 2)
    p0 = p_inf * (1.0 + 0.2 * c["M_inf"] ** 2) ** 3.5
    p0c = p0 * c["pi_inlet"]
    Mc = c["M_c"]
    Tc = T0 / (1.0 + 0.2 * Mc * Mc)
    pc = p0c / (1.0 + 0.2 * Mc * Mc) ** 3.5
    rhoc = pc / (R_AIR * Tc)
    uc = Mc * math.sqrt(1.4 * R_AIR * Tc)
    A_c = c["W"] * c["H"]
    mdot = rhoc * uc * A_c
    mu = sutherland(Tc)
    return dict(T_inf=T_inf, p_inf=p_inf, rho_inf=rho_inf, a_inf=a_inf, V_inf=V_inf,
                T0=T0, p0=p0, p0c=p0c, Tc=Tc, pc=pc, rhoc=rhoc, uc=uc, A_c=A_c,
                mdot=mdot, mu=mu)


def sutherland(T):
    """공기 점성 — Sutherland (kg/(m·s))."""
    return 1.458e-6 * T ** 1.5 / (T + 110.3)


def area_at(x):
    """연소기 단면적 A(x) — 앞 L_const 등단면, 뒤 발산."""
    c = SC
    A0 = c["W"] * c["H"]
    if x <= c["L_const"]:
        return A0
    frac = (x - c["L_const"]) / (c["L_comb"] - c["L_const"])
    return A0 * (1.0 + (c["AR_exit"] - 1.0) * frac)


def march_combustor(phi, fuel_key, n=400):
    """준1차원 적분 — 등단면 + 발산, 균일 열부가. 반환: 상태 dict (초크면 choke=True)."""
    c = SC
    f = FUELS[fuel_key]
    st = inlet_exit_state()
    gam = c["gamma_h"]
    mdot = st["mdot"]
    f_fuel = phi * f["f_st"]
    q_tot = f_fuel * f["LHV"] * c["eta_c"]          # J / kg_air
    T0_in = st["T0"]
    # 전체 전온도 상승
    dT0 = q_tot / ((1.0 + f_fuel) * c["cp_h"])
    T0_end = T0_in + dT0
    # 열은 L_const 이후 (L_comb − L_const) 구간에 균일하게
    x_start = c["L_const"]
    x_end = c["L_comb"]
    M2 = c["M_c"] ** 2
    x = 0.0
    dx = c["L_comb"] / n
    states = []
    for i in range(n):
        A1 = area_at(x)
        A2 = area_at(x + dx)
        dA_A = (A2 - A1) / A1
        if x >= x_start - 1e-12:
            dT0_T0 = dT0 / T0_end * (dx / (x_end - x_start))
        else:
            dT0_T0 = 0.0
        denom1 = (M2 - 1.0)
        denom2 = (1.0 - M2)
        if abs(denom1) < 1e-3 or abs(denom2) < 1e-3:
            return dict(choke=True, x=x, M=math.sqrt(M2), T0=T0_end, T0_in=T0_in, dT0=dT0)
        dM2 = M2 * (2.0 * (1.0 + 0.2 * M2) / denom1 * dA_A +
                    (1.0 + gam * M2) * (1.0 + 0.2 * M2) / denom2 * dT0_T0)
        M2_new = M2 + dM2
        if M2_new <= 1.0 or M2_new > 100.0:
            return dict(choke=True, x=x, M=math.sqrt(max(M2, 1e-6)), T0=T0_end, T0_in=T0_in, dT0=dT0)
        # T0 at station
        if x + dx <= x_start:
            T0_loc = T0_in
        else:
            T0_loc = T0_in + dT0 * min(1.0, (x + dx - x_start) / (x_end - x_start))
        M2 = M2_new
        x += dx
        states.append((x, math.sqrt(M2), T0_loc))
    # exit pressure ratio via mass flow: p ∝ √T0 / (A · F(M)) · (1+0.2M²)⁻... 유도:
    # p = ṁ √T0 / (A · F(M)) / √(γ/R) / (1+0.2M²)^3.5?  → 정압 p = p0/(1+0.2M²)^3.5,
    # p0 = (ṁ/A) √T0 / (F(M) √(γ/R))
    ep = 0.5 * (gam - 1.0)

    def static_p(A, M, T0):
        # 질량유량 ṁ = A p0 F(M) √(γ/R)/√T0,  p = p0 (1+ ((γ−1)/2) M²)^{-γ/(γ−1)}
        F = M * (1.0 + ep * M * M) ** (-(gam + 1.0) / (2.0 * (gam - 1.0)))
        p0 = (mdot / A) * math.sqrt(T0) / (F * math.sqrt(gam))   # R·상수는 비에서 소거
        return p0 / (1.0 + ep * M * M) ** (gam / (gam - 1.0))
    # 상수는 p/p_in 비에서 소거된다 (같은 γ, R 가정)
    p_in_rel = static_p(st["A_c"], c["M_c"], T0_in)
    p_out_rel = static_p(area_at(c["L_comb"]), states[-1][1], states[-1][2])
    return dict(choke=False, x=c["L_comb"], M=states[-1][1], T0=states[-1][2],
                T0_in=T0_in, dT0=dT0, p_ratio=p_out_rel / p_in_rel,
                states=states)


def phi_choke_rayleigh(fuel_key, M_c, T0_in):
    """등단면 레일리 열적 폐색 당량비."""
    c = SC
    gam = c["gamma_h"]
    f = FUELS[fuel_key]
    r = rayleigh_t0_ratio(M_c, gam)          # T0/T0*
    dT_max = T0_in * (1.0 / r - 1.0)
    f_fuel = dT_max * (1.0 + 0.0) * c["cp_h"] / (f["LHV"] * c["eta_c"])
    return f_fuel / f["f_st"], dT_max


def phi_choke_divergent(fuel_key):
    """발산 연소기(면적비 1.5)의 폐색 당량비 — 이분법."""
    lo, hi = 0.01, 2.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        res = march_combustor(mid, fuel_key, n=200)
        if res["choke"]:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def waltrup_billig(r, M1, Re_theta, theta, H):
    """월트럽–빌리그(1973) 충격파열 길이 — Billig(1993) 직사각형 형태."""
    return (50.0 * (r - 1.0) + 170.0 * (r - 1.0) ** 2) * math.sqrt(theta * H) / \
        ((M1 * M1 - 1.0) * Re_theta ** 0.25)


def isolator_state():
    c = SC
    st = inlet_exit_state()
    theta = 0.001
    Re_theta = st["rhoc"] * st["uc"] * theta / st["mu"]
    # L_ST = L_iso 인 r 풀기 (이분법)
    lo, hi = 1.001, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if waltrup_billig(mid, c["M_c"], Re_theta, theta, c["H"]) < c["L_iso"]:
            lo = mid
        else:
            hi = mid
    r_max = 0.5 * (lo + hi)
    return dict(theta=theta, Re_theta=Re_theta, r_max=r_max, st=st)


def cooling_design(mdot_f_h2):
    """수소 재생냉각 채널 1개 기준 — Re, Nu, h, ΔT, Δp."""
    c = SC
    w = h = 0.002
    n_ch = 66
    A_ch = w * h
    Dh = 4.0 * A_ch / (2.0 * (w + h))
    mdot_ch = mdot_f_h2 / n_ch
    p_ch = 8.0e6        # Pa, 냉각 채널 압력 (가정)
    T_bulk = 500.0      # K, 평균 유체 온도
    R_H2 = 4124.0
    rho = p_ch / (R_H2 * T_bulk)
    mu = 1.7e-5
    k = 0.25
    Pr = 0.70
    cp = 14.3e3
    v = mdot_ch / (rho * A_ch)
    Re = rho * v * Dh / mu
    if Re > 2300.0:
        Nu = 0.023 * Re ** 0.8 * Pr ** 0.4
    else:
        Nu = 3.66
    h_tc = Nu * k / Dh
    # 벽 한쪽(폭 w + 두 측면 h)이 가열된다고 보고 단위 길이당 가열 둘레 p_h = w + 2h
    p_h = w + 2.0 * h
    Q_tot = c["q_wall"] * 0.28
    q_ch = Q_tot / n_ch
    q_flux = q_ch / (p_h * c["L_comb"])
    dT_wall = q_flux / h_tc
    f_fric = 0.184 * Re ** (-0.2) if Re > 2300.0 else 64.0 / Re
    dp = f_fric * (c["L_comb"] / Dh) * 0.5 * rho * v * v
    return dict(n_ch=n_ch, w=w, h=h, Dh=Dh, mdot_ch=mdot_ch, rho=rho, v=v, Re=Re,
                Nu=Nu, h_tc=h_tc, q_flux=q_flux, dT_wall=dT_wall, dp=dp,
                Q_tot=Q_tot, f_fric=f_fric)


def main():
    g = gt_design()
    st = inlet_exit_state()
    iso = isolator_state()

    # -------- 설계표 --------
    rows = []

    def add(item, val, unit="", note=""):
        rows.append((item, val, unit, note))

    # 가스터빈
    add("gt_mdot_air", GT["mdot_air"], "kg/s", "코어 공기 유량")
    add("gt_T3", GT["T3"], "K", "압축기 출구 온도")
    add("gt_p3_kPa", round(GT["p3"] / 1000.0, 0), "kPa", "압축기 출구 압력")
    add("gt_T4", GT["T4"], "K", "터빈 입구 평균 온도(연소기 출구)")
    add("gt_fuel_air_ratio", round(g["f"], 5), "-", "전체 연료–공기비 f")
    add("gt_phi_overall", round(g["phi"], 3), "-", "전체 당량비 φ (f/f_st 0.0676)")
    add("gt_mdot_fuel", round(g["mdot_f"], 4), "kg/s", "연료 유량")
    add("gt_heat_MW", round(g["Q"] / 1e6, 2), "MW", "열방출(η_b 포함)")
    for k in ("primary", "secondary", "dilution", "cooling"):
        z = g["zones"][k]
        add("gt_zone_%s" % k, "%.0f %%" % (z["frac"] * 100), "-", "누적 공기 %.2f · 국부 당량비 φ %.2f" % (z["cum"], z["phi"]))
    add("gt_A_ref", round(g["A_ref"], 4), "m2", "기준 단면적 π·Dm·H")
    add("gt_volume", round(g["V"], 5), "m3", "연소실 체적 (Dm 0.46·H 0.055·L 0.18 m)")
    add("gt_rho3", round(g["rho3"], 2), "kg/m3", "압축기 출구 밀도")
    add("gt_v_ref", round(g["v_ref"], 1), "m/s", "기준 속도")
    add("gt_residence_ms", round(g["tau"] * 1000.0, 2), "ms", "체류시간 V/Q_exit")
    add("gt_Qv_MWm3", round(g["Qv"] / 1e6, 0), "MW/m3", "열방출 밀도")
    add("gt_Qv_atm", round(g["Qv_atm"] / 1e6, 1), "MW/(m3·atm)", "압력 1기압 당 열방출 밀도")
    add("gt_dp_kPa", round(g["dp"] / 1000.0, 0), "kPa", "전체 압력 손실 4 %")
    add("gt_K_loss", round(g["K_loss"], 1), "-", "Δp / 동압(기준 속도)")
    add("gt_v_dil_jet", round(g["v_j"], 1), "m/s", "희석 제트 속도 (차압 3 %)")
    add("gt_n_dil_holes", round(g["n_holes"], 0), "개", "희석공 지름 8 mm 개수")
    add("gt_dil_J", round(g["J_jet"], 1), "-", "제트–주류 운동량비 J")
    add("gt_dil_penetration_mm", round(g["y_pen"] * 1000.0, 1), "mm", "침투 깊이 어림 d·√J (덕트 높이 55 mm)")
    add("gt_film_eta_req", round(g["eta_f_req"], 2), "-", "벽 1,100 K에 필요한 막냉각 효율")
    add("gt_q_wall_kWm2", round(g["q_wall"] / 1000.0, 0), "kW/m2", "대류+복사 벽 열유속")
    add("gt_film_dT_K", round(g["dT_film"], 1), "K", "막 온도 상승 ΔT_f (냉각 공기 18 %)")
    add("gt_cool_frac_min", round(g["cool_frac_min"] * 100.0, 1), "%", "에너지 한도 최소 냉각 공기 분율")
    add("gt_T_wall_double", round(g["T_wall_dw"], 0), "K", "이중벽 냉각 효율 0.70 가정 시 벽 온도")
    add("gt_eta_mix_req", round(g["eta_mix_req"], 2), "-", "PF 0.20에 필요한 혼합 품질 η_mix")

    # 스크램제트
    add("sc_M_inf", SC["M_inf"], "-", "비행 마하수")
    add("sc_alt_km", SC["alt"] / 1000.0, "km", "고도")
    add("sc_T_inf", round(st["T_inf"], 1), "K", "자유류 정온도")
    add("sc_p_inf", round(st["p_inf"], 0), "Pa", "자유류 정압")
    add("sc_V_inf", round(st["V_inf"], 0), "m/s", "비행 속도")
    add("sc_T0", round(st["T0"], 1), "K", "전온도")
    add("sc_p0c_kPa", round(st["p0c"] / 1000.0, 1), "kPa", "흡입구 출구 전압력 (회복률 0.55)")
    add("sc_Tc", round(st["Tc"], 1), "K", "격리부 입구 정온도 (M 2.5)")
    add("sc_pc_kPa", round(st["pc"] / 1000.0, 1), "kPa", "격리부 입구 정압")
    add("sc_rhoc", round(st["rhoc"], 3), "kg/m3", "격리부 입구 밀도")
    add("sc_uc", round(st["uc"], 0), "m/s", "격리부 입구 속도")
    add("sc_mdot", round(st["mdot"], 3), "kg/s", "질량유량 (W 0.10 × H 0.04 m)")
    add("sc_Re_theta", round(iso["Re_theta"], 0), "-", "격리부 입구 운동량 두께 레이놀즈 수 (θ 1 mm)")
    add("sc_r_max", round(iso["r_max"], 2), "-", "격리부 길이 0.45 m가 감당하는 최대 압력상승비 p2/p1")
    add("sc_residence_ms", round(SC["L_comb"] / st["uc"] * 1000.0, 2), "ms", "체류시간 L/u_in")
    add("sc_cav_LD", round(SC["L_cav"] / SC["D_cav"], 1), "-", "캐비티 L/D (앞벽 90°·뒷벽 22°)")
    add("sc_cav_tau_ms", round(SC["L_cav"] / (0.4 * st["uc"]) * 1000.0, 3), "ms", "캐비티 체류시간 가정 L_c/(0.4u)")
    rc = rayleigh_t0_ratio(SC["M_c"], SC["gamma_h"])
    add("sc_rayleigh_T0star", round(1.0 / rc, 3), "-", "등단면 레일리 T0*/T0 (M 2.5, γ 1.3)")
    add("sc_rayleigh_dTmax_K", round(st["T0"] * (1.0 / rc - 1.0), 0), "K", "등단면 최대 열부가 상승")
    for key in ("H2", "CH4", "JP-7"):
        phc, _ = phi_choke_rayleigh(key, SC["M_c"], st["T0"])
        add("sc_phi_choke_rayleigh_%s" % key, round(phc, 3), "-", "등단면(면적 변화 없음) 열적 폐색 당량비")
        add("sc_phi_choke_div_%s" % key, round(phi_choke_divergent(key), 3), "-", "발산(면적비 1.5) 열적 폐색 당량비")
        f = FUELS[key]
        add("sc_da_%s" % key, round((SC["L_comb"] / st["uc"]) / f["tau_chem"], 1), "-",
            "다므쾰러 수 Da (τ 0.70 ms / τ_chem %.2f ms)" % (f["tau_chem"] * 1000.0))
    res05 = march_combustor(0.5, "H2")
    add("sc_exit_M_H2_phi05", round(res05["M"], 3), "-", "발산 연소기 출구 마하수 (H2 φ 0.5)")
    add("sc_exit_T0_H2_phi05", round(res05["T0"], 0), "K", "발산 연소기 출구 전온도")
    add("sc_p_ratio_H2_phi05", round(res05["p_ratio"], 2), "-", "발산 연소기 정압비 p_exit/p_in")
    add("sc_cooling_load_MW", round(0.28 * SC["q_wall"] / 1e6, 3), "MW", "벽 열부하 1.5 MW/m² × 0.28 m²")
    for key in ("JP-7", "CH4", "H2"):
        f = FUELS[key]
        mf = 0.5 * f["f_st"] * st["mdot"]
        avail = mf * f["h_sink"]
        add("sc_%s_mdot_phi05" % key, round(mf, 4), "kg/s", "φ 0.5 연료 유량")
        add("sc_%s_heat_sink" % key, round(f["h_sink"] / 1e6, 2), "MJ/kg", "열침전")
        add("sc_%s_cool_avail_MW" % key, round(avail / 1e6, 2), "MW", "φ 0.5 가용 냉각 동력")
        add("sc_%s_cool_margin" % key, round(avail / (0.28 * SC["q_wall"]), 2), "-", "열부하 대비 배수")
    mf_h2 = 0.5 * FUELS["H2"]["f_st"] * st["mdot"]
    cd = cooling_design(mf_h2)
    add("sc_ch_n", cd["n_ch"], "개", "수소 냉각 채널 수 (2 mm × 2 mm)")
    add("sc_ch_Dh_mm", round(cd["Dh"] * 1000.0, 2), "mm", "수력지름")
    add("sc_ch_v", round(cd["v"], 1), "m/s", "채널 유속 (8 MPa·500 K)")
    add("sc_ch_Re", round(cd["Re"], 0), "-", "레이놀즈 수")
    add("sc_ch_h", round(cd["h_tc"], 0), "W/(m2·K)", "대류 열전달 계수")
    add("sc_ch_qflux_MW", round(cd["q_flux"] / 1e6, 2), "MW/m2", "채널 가열 열유속")
    add("sc_ch_dT", round(cd["dT_wall"], 0), "K", "벽–유체 온도차")
    add("sc_ch_dp_kPa", round(cd["dp"] / 1000.0, 1), "kPa", "채널 압력손실 (L 1.0 m)")

    with open(os.path.join(HERE, "design_combustor.csv"), "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["item", "value", "unit", "note"])
        for r in rows:
            w.writerow(r)

    # -------- 스윕 --------
    with open(os.path.join(HERE, "design_combustor_sweep.csv"), "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["group", "series", "x", "v1", "v2", "v3", "v4", "note"])

        # gt_split: 누적 공기 비율과 국부 φ
        for k in ("primary", "secondary", "dilution", "cooling"):
            z = g["zones"][k]
            w.writerow(["gt_split", k, round(z["cum"], 2), round(z["frac"], 3),
                        round(z["phi"], 3), "", "", "누적 공기 분율 x, 구역 분율 v1, 국부 당량비 v2"])

        # pattern: 혼합 품질 vs 패턴 팩터
        for i in range(0, 101, 5):
            eta = i / 100.0
            Tmax = GT["T4"] + (1.0 - eta) * (GT["T_burn"] - GT["T4"])
            PF = (Tmax - GT["T4"]) / (GT["T4"] - GT["T3"])
            w.writerow(["pattern", "mix", eta, round(PF, 4), round(Tmax, 1), "", "",
                        "η_mix, PF, T_max"])

        # film: 벽 온도 한도 vs 필요한 막냉각 효율 (T4 고정)
        for i in range(800, 1701, 25):
            Tw = float(i)
            eta = (GT["T4"] - Tw) / (GT["T4"] - GT["T3"])
            q = GT["h_g"] * (GT["T4"] - Tw) + GT["q_rad"]
            w.writerow(["film", "wall", Tw, round(eta, 4), round(q / 1000.0, 1), "", "",
                        "T_wall, 필요한 η_f, 벽 열유속 kW/m²"])

        # rayleigh: T0/T0* vs M
        for i in range(10, 401, 5):
            M = i / 100.0
            w.writerow(["rayleigh", "gamma1.3", M, round(rayleigh_t0_ratio(M, 1.3), 5),
                        round(1.0 / rayleigh_t0_ratio(M, 1.3), 4), "", "",
                        "T0/T0* v1, T0*/T0 v2"])

        # choke: 폐색 당량비 vs 연소기 입구 마하 (등단면 레일리, 3연료)
        for mi in range(150, 451, 25):
            Mc = mi / 100.0
            K = 1.0 + 0.2 * Mc * Mc
            T0 = st["T0"]
            r = rayleigh_t0_ratio(Mc, SC["gamma_h"])
            dT = T0 * (1.0 / r - 1.0)
            for key in ("JP-7", "CH4", "H2"):
                f = FUELS[key]
                ff = dT * SC["cp_h"] / (f["LHV"] * SC["eta_c"])
                w.writerow(["choke", key, Mc, round(ff / f["f_st"], 3), round(dT, 0), "", "",
                            "M_c, 등단면 φ_choke, ΔT0_max"])

        # residence: 연소기 길이 vs 체류시간·Da
        for i in range(2, 21):
            L = i / 10.0
            tau = L / st["uc"]
            w.writerow(["residence", "len", L, round(tau * 1000.0, 3),
                        round(tau / FUELS["H2"]["tau_chem"], 1),
                        round(tau / FUELS["CH4"]["tau_chem"], 1),
                        round(tau / FUELS["JP-7"]["tau_chem"], 1),
                        "L m, τ ms, Da(H2/CH4/JP-7)"])

        # isolator: 월트럽–빌리그 길이 vs 압력상승비
        for i in range(101, 701, 10):
            r = i / 100.0
            Lst = waltrup_billig(r, SC["M_c"], iso["Re_theta"], iso["theta"], SC["H"])
            w.writerow(["isolator", "Lst", round(r, 2), round(Lst, 3), round(iso["r_max"], 2), "", "",
                        "압력상승비 r, 충격파열 길이 m, L_iso에서의 r_max"])

        # heat_sink: 연료 열침전과 가용 냉각 동력 (φ 0.5)
        for key in ("JP-7", "CH4", "H2"):
            f = FUELS[key]
            mf = 0.5 * f["f_st"] * st["mdot"]
            avail = mf * f["h_sink"]
            w.writerow(["heat_sink", key, round(f["h_sink"] / 1e6, 2), round(mf, 4),
                        round(avail / 1e6, 3), round(avail / (0.28 * SC["q_wall"]), 2), "",
                        "열침전 MJ/kg, 연료 kg/s, 가용 MW, 배수"])

        # scram_x: 연소기 축방향 마하·전온도 (H2 φ 0.5, CH4 φ 0.5)
        for key in ("H2", "CH4"):
            res = march_combustor(0.5, key, n=200)
            if not res.get("choke", False):
                w.writerow(["scram_x", key, 0.0, round(SC["M_c"], 3), round(st["T0"], 1), "", "",
                            "x m, M, T0 K (다음 행부터 상태)"])
                for (xx, MM, TT) in res["states"]:
                    w.writerow(["scram_x", key, round(xx, 4), round(MM, 4), round(TT, 1), "", "",
                                "x m, M, T0 K"])

        # channel: 채널 높이(정사각) vs h, ΔT, Δp — 수소
        for hi in range(2, 9):
            sz = hi * 0.0005
            w_ch = h_ch = sz
            A_ch = w_ch * h_ch
            Dh = 4.0 * A_ch / (2.0 * (w_ch + h_ch))
            mdot_ch = mf_h2 / 66.0
            rho = 8.0e6 / (4124.0 * 500.0)
            v = mdot_ch / (rho * A_ch)
            mu = 1.7e-5
            Re = rho * v * Dh / mu
            Nu = 0.023 * Re ** 0.8 * 0.7 ** 0.4 if Re > 2300 else 3.66
            h_tc = Nu * 0.25 / Dh
            Q_ch = 0.28 * SC["q_wall"] / 66.0
            q_flux = Q_ch / ((w_ch + 2 * h_ch) * SC["L_comb"])
            dT = q_flux / h_tc
            fric = 0.184 * Re ** (-0.2) if Re > 2300 else 64.0 / Re
            dp = fric * (SC["L_comb"] / Dh) * 0.5 * rho * v * v
            w.writerow(["channel", "h2", round(sz * 1000.0, 2), round(Re, 0),
                        round(h_tc, 0), round(dT, 1), round(dp / 1000.0, 1),
                        "한변 mm, Re, h W/m2K, ΔT K, Δp kPa"])

    print("CSV 작성: design_combustor.csv, design_combustor_sweep.csv")
    print("GT: f %.4f φ %.3f, ṁf %.3f kg/s, V %.4f m³, τ %.2f ms, Qv %.0f MW/m³ (%.1f MW/m³·atm)" %
          (g["f"], g["phi"], g["mdot_f"], g["V"], g["tau"] * 1000, g["Qv"] / 1e6, g["Qv_atm"] / 1e6))
    print("GT: v_ref %.1f m/s, Δp %.0f kPa, v_j %.0f m/s, n_holes %.0f, J %.1f, y %.1f mm" %
          (g["v_ref"], g["dp"] / 1000, g["v_j"], g["n_holes"], g["J_jet"], g["y_pen"] * 1000))
    print("GT: η_f req %.2f, q_wall %.0f kW/m², ΔT_film %.1f K, cool_min %.1f %%, T_wall_dw %.0f K, η_mix req %.2f" %
          (g["eta_f_req"], g["q_wall"] / 1000, g["dT_film"], g["cool_frac_min"] * 100, g["T_wall_dw"], g["eta_mix_req"]))
    print("SC: T0 %.0f K, pc %.1f kPa, Tc %.0f K, u %.0f m/s, mdot %.2f kg/s, Reθ %.0f, r_max %.2f" %
          (st["T0"], st["pc"] / 1000, st["Tc"], st["uc"], st["mdot"], iso["Re_theta"], iso["r_max"]))
    print("SC: τ %.2f ms, T0*/T0 %.3f, ΔTmax %.0f K" % (SC["L_comb"] / st["uc"] * 1000, 1.0 / rc, st["T0"] * (1.0 / rc - 1.0)))
    for key in ("H2", "CH4", "JP-7"):
        print("  %-4s φ_choke: Rayleigh %.3f, divergent %.3f, Da %.1f" %
              (key, phi_choke_rayleigh(key, SC["M_c"], st["T0"])[0], phi_choke_divergent(key),
               (SC["L_comb"] / st["uc"]) / FUELS[key]["tau_chem"]))
    print("  H2 φ0.5: exit M %.2f, T0 %.0f K, p_ratio %.2f" % (res05["M"], res05["T0"], res05["p_ratio"]))
    print("  cooling: %.3f MW load; avail JP-7 %.2f / CH4 %.2f / H2 %.2f MW" %
          (0.28 * SC["q_wall"] / 1e6,
           FUELS["JP-7"]["h_sink"] * 0.5 * FUELS["JP-7"]["f_st"] * st["mdot"] / 1e6,
           FUELS["CH4"]["h_sink"] * 0.5 * FUELS["CH4"]["f_st"] * st["mdot"] / 1e6,
           FUELS["H2"]["h_sink"] * 0.5 * FUELS["H2"]["f_st"] * st["mdot"] / 1e6))
    print("  H2 channel: Dh %.2f mm, v %.1f m/s, Re %.0f, h %.0f, q %.2f MW/m², ΔT %.0f K, Δp %.1f kPa" %
          (cd["Dh"] * 1000, cd["v"], cd["Re"], cd["h_tc"], cd["q_flux"] / 1e6, cd["dT_wall"], cd["dp"] / 1000))


if __name__ == "__main__":
    main()
