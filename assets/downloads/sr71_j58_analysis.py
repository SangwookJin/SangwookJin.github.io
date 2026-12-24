#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""22편 SR-71 / J58 1부 계산 스크립트 (표준 라이브러리만).

표·그래프·풀이 예제의 모든 숫자가 이 스크립트에서 나온다.
실행: python3 sr71_j58_analysis.py  ->  sr71_j58_analysis.csv 를 같은 폴더에 쓴다.

포함 계산
  A. USSA1976 표준대기 (0~32 km) 와 마하 3.2 정체온도·정체압 (프롤로그·1장 예제 1)
  B. 경사 충격파 θ-β-M, 수직 충격파, 3단 경사 충격파 vs 단일 수직 충격파 총압 회복률 (1장 예제 2)
  C. 흡입구 포획 유량·블리드 튜브 유량·단면적 감각 (1장·2장)
  D. 압축기 T_t2·T_t3 (마하 0 vs 3.2), 실효 압력비 한계 (2장 예제 1)
  E. 6개 바이패스 튜브 분기 유량·속도 (2장 예제 2)
  F. JP-7 열관리 ΔT, 순항 비거리·연료 유량 (3장 예제 1·2)
"""
import math, csv, os

G0 = 9.80665
R = 287.05287      # J/(kg K)  (USSA1976)
GAMMA = 1.4
CP = GAMMA * R / (GAMMA - 1.0)
HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------- USSA 1976
def ussa(h_km):
    """기하 고도 h_km (0~32 km) 의 T[K], p[Pa], rho[kg/m3], a[m/s]."""
    # layer bottoms: (h0 km, T0 K, p0 Pa, lapse K/km)
    layers = [
        (0.0, 288.15, 101325.0, -6.5),
        (11.0, 216.65, 22632.06, 0.0),
        (20.0, 216.65, 5474.889, 1.0),
        (32.0, 228.65, 868.0187, 2.8),
    ]
    L = layers[0]
    for lay in layers:
        if h_km >= lay[0]:
            L = lay
    h0, T0, p0, lam = L
    dh = (h_km - h0) * 1000.0
    if abs(lam) < 1e-9:
        T = T0
        p = p0 * math.exp(-G0 * dh / (R * T0))
    else:
        Lm = lam / 1000.0   # K/m
        T = T0 + Lm * dh
        p = p0 * (T / T0) ** (-G0 / (R * Lm))
    rho = p / (R * T)
    a = math.sqrt(GAMMA * R * T)
    return T, p, rho, a


def t_stag(T, M):
    return T * (1.0 + 0.5 * (GAMMA - 1.0) * M * M)


def p_ratio_isentropic(M):
    return (1.0 + 0.5 * (GAMMA - 1.0) * M * M) ** (GAMMA / (GAMMA - 1.0))


# ---------------------------------------------------------------- shocks
def theta_of_beta(M, b):
    num = 2.0 / math.tan(b) * (M * M * math.sin(b) ** 2 - 1.0)
    den = M * M * (GAMMA + math.cos(2.0 * b)) + 2.0
    return math.atan(num / den)


def oblique_beta(M, theta_deg):
    """θ-β-M (weak shock) — β_max(θ 최대)까지 이분법으로 약충격파 β를 찾는다 (deg)."""
    th = math.radians(theta_deg)
    mu = math.asin(1.0 / M) + 1e-9
    # find beta at theta_max by golden-section search
    a, b = mu, math.radians(89.0)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    for _ in range(120):
        if theta_of_beta(M, c) < theta_of_beta(M, d):
            a = c
        else:
            b = d
        c = b - gr * (b - a)
        d = a + gr * (b - a)
    bmax = 0.5 * (a + b)
    tmax = theta_of_beta(M, bmax)
    if th > tmax:
        raise ValueError(f"no weak oblique shock solution (theta {theta_deg} > max {math.degrees(tmax):.1f})")
    lo, hi = mu, bmax
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if theta_of_beta(M, mid) < th:
            lo = mid
        else:
            hi = mid
    return math.degrees(0.5 * (lo + hi))


def oblique(M, beta_deg):
    """경사 충격파 후 Mach, p2/p1, p02/p01, T2/T1, θ(deg)."""
    b = math.radians(beta_deg)
    Mn1 = M * math.sin(b)
    Mn2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * Mn1 * Mn1) /
                    (GAMMA * Mn1 * Mn1 - 0.5 * (GAMMA - 1.0)))
    M2 = Mn2 / math.sin(b - theta_of_beta(M, b))
    p2p1 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn1 * Mn1 - 1.0)
    rho2rho1 = ((GAMMA + 1.0) * Mn1 * Mn1) / ((GAMMA - 1.0) * Mn1 * Mn1 + 2.0)
    T2T1 = p2p1 / rho2rho1
    pr = (((GAMMA + 1.0) / 2.0 * Mn1 * Mn1) / (1.0 + 0.5 * (GAMMA - 1.0) * Mn1 * Mn1)) ** (GAMMA / (GAMMA - 1.0)) \
        * (1.0 / (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn1 * Mn1 - 1.0))) ** (1.0 / (GAMMA - 1.0))
    theta = math.degrees(theta_of_beta(M, b))
    return M2, p2p1, pr, T2T1, theta


def normal_shock(M):
    Mn1 = M
    M2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * Mn1 * Mn1) /
                   (GAMMA * Mn1 * Mn1 - 0.5 * (GAMMA - 1.0)))
    p2p1 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn1 * Mn1 - 1.0)
    rho2rho1 = ((GAMMA + 1.0) * Mn1 * Mn1) / ((GAMMA - 1.0) * Mn1 * Mn1 + 2.0)
    T2T1 = p2p1 / rho2rho1
    pr = (((GAMMA + 1.0) * Mn1 * Mn1) / ((GAMMA - 1.0) * Mn1 * Mn1 + 2.0)) ** (GAMMA / (GAMMA - 1.0)) \
        * ((GAMMA + 1.0) / (2.0 * GAMMA * Mn1 * Mn1 - (GAMMA - 1.0))) ** (1.0 / (GAMMA - 1.0))
    return M2, p2p1, pr, T2T1


def multi_ramp(M, thetas, terminal_normal=True):
    """연속 경사 충격파 (thetas: deg 리스트) + (선택) 수직 충격파."""
    Mx = M
    pr_tot = 1.0
    pk = 1.0
    rows = []
    for i, th in enumerate(thetas):
        b = oblique_beta(Mx, th)
        M2, p2p1, pr, T2T1, theta = oblique(Mx, b)
        pr_tot *= pr
        pk *= p2p1
        rows.append(dict(i=i + 1, M_in=Mx, theta=theta, beta=b, M_out=M2, p2p1=p2p1, pr=pr, p_tot_k=pk))
        Mx = M2
    if terminal_normal:
        M2, p2p1, pr, T2T1 = normal_shock(Mx)
        pr_tot *= pr
        pk *= p2p1
        rows.append(dict(i=len(thetas) + 1, M_in=Mx, theta=90.0, beta=90.0, M_out=M2, p2p1=p2p1, pr=pr, p_tot_k=pk))
        Mx = M2
    return pr_tot, pk, Mx, rows


def mil_e_5008b(M):
    """MIL-E-5008B 2D 피토 흡입구 최대 총압 회복률 (M 1~5)."""
    if M <= 1.0:
        return 1.0
    if M <= 5.0:
        return 1.0 - 0.075 * (M - 1.0) ** 1.35
    return 800.0 / (M ** 4 + 935.0)


def oswatitsch_optimum(M, n_oblique):
    """Oswatitsch 최적 (n 경사 + 1 수직): 모든 충격파의 압력비가 같을 때.
    각 충격파 압력비 k를 이분법으로 찾아 총 정체압 회복률을 돌려준다."""
    def march(k):
        m = M
        pr_tot = 1.0
        for j in range(n_oblique):
            s2 = (k - 1.0) * (GAMMA + 1.0) / (2.0 * GAMMA * m * m) + 1.0 / (m * m)
            if s2 >= 1.0:
                return None, 0.0, 0.0
            beta = math.asin(math.sqrt(s2))
            if beta <= math.asin(1.0 / m) or theta_of_beta(m, beta) <= 0:
                return None, 0.0, 0.0
            m2, _, prj, _, _ = oblique(m, math.degrees(beta))
            pr_tot *= prj
            m = m2
        mn = math.sqrt((k - 1.0) * (GAMMA + 1.0) / (2.0 * GAMMA) + 1.0)
        return m, mn, pr_tot

    lo, hi = 1.0 + 1e-9, normal_shock(M)[1]
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        out = march(mid)
        if out[0] is None:
            hi = mid
            continue
        m_after, mn, pr_tot = out
        if mn > m_after:     # k too large
            hi = mid
        else:
            lo = mid
    k = 0.5 * (lo + hi)
    out = march(k)
    if out[0] is None:
        return None
    m_after, mn, pr_tot = out
    _, _, pr_n, _ = normal_shock(m_after)
    return pr_tot * pr_n


# ---------------------------------------------------------------- core results
def main():
    rows = []   # CSV rows: section, name, value, unit, note

    def add(sec, name, val, unit, note=""):
        rows.append([sec, name, val, unit, note])

    # ---------- A. 프롤로그 / 1장 예제 1
    print("=== A. USSA 1976 / M 3.2 정체 상태")
    for h in (11, 15, 20, 24, 25, 25.9, 26, 30):
        T, p, rho, a = ussa(h)
        print(f"h={h:5.1f} km  T={T:7.2f} K  p={p:9.2f} Pa  rho={rho:.5f} kg/m3  a={a:6.1f} m/s")

    H = 25.9
    T, p, rho, a = ussa(H)
    add("A_atm", "altitude", H, "km", "SR-71 설계 순항 고도 85,000 ft")
    add("A_atm", "T", round(T, 2), "K", "USSA1976 25.9 km")
    add("A_atm", "p", round(p, 1), "Pa", "")
    add("A_atm", "rho", round(rho, 5), "kg/m3", "")
    add("A_atm", "a", round(a, 1), "m/s", "")
    M = 3.2
    T0 = t_stag(T, M)
    pr = p_ratio_isentropic(M)
    p0 = p * pr
    V = M * a
    print(f"T0 = {T0:.1f} K = {T0 - 273.15:.1f} C ; p0/p = {pr:.2f} ; p0 = {p0/1000:.1f} kPa ; V = {V:.0f} m/s = {V*3.6:.0f} km/h")
    add("A_atm", "M", M, "-", "")
    add("A_atm", "T0", round(T0, 1), "K", f"{T0-273.15:.1f} C")
    add("A_atm", "p0_over_p", round(pr, 2), "-", "")
    add("A_atm", "p0", round(p0 / 1000, 1), "kPa", "")
    add("A_atm", "V", round(V, 0), "m/s", f"{V*3.6:.0f} km/h")
    # 복원 계수 r = 0.85~0.9 외피 온도 (절대벽온)
    for r in (0.85, 0.90, 1.0):
        Tw = T * (1.0 + r * 0.2 * M * M)
        add("A_atm", f"T_wall_r{int(r*100)}", round(Tw, 1), "K", f"{Tw-273.15:.0f} C (복원계수 {r})")
    print("외피(절대벽) T r=0.85:", T * (1 + 0.85 * 0.2 * M * M) - 273.15, "C ; r=0.9:", T * (1 + 0.9 * 0.2 * M * M) - 273.15, "C")
    # 마하별 정체온도 (24 km, 25.9 km)
    for Mx in (1.6, 2.0, 2.2, 2.5, 3.0, 3.2, 3.3):
        add("A_atm_profile", f"T0_M{Mx}_25.9km", round(t_stag(T, Mx), 1), "K", f"{t_stag(T, Mx)-273.15:.0f} C")
        add("A_atm_profile", f"p0p_M{Mx}", round(p_ratio_isentropic(Mx), 2), "-", "")
        print(f"  M={Mx}: T0={t_stag(T, Mx):.1f} K ({t_stag(T, Mx)-273.15:.0f} C)  p0/p={p_ratio_isentropic(Mx):.1f}")

    # ---------- B. 충격파 회복률
    print("\n=== B. 충격파")
    M2n, p2p1, pr_n, T2T1 = normal_shock(3.2)
    print(f"M 3.2 수직 충격파: M2={M2n:.3f} p2/p1={p2p1:.2f} T2/T1={T2T1:.2f} p02/p01={pr_n:.4f} ({pr_n*100:.1f} %)")
    add("B_shock", "M3.2_normal_pr", round(pr_n, 4), "-", f"{pr_n*100:.1f} % ; M2={M2n:.3f} p2/p1={p2p1:.2f} T2/T1={T2T1:.2f}")
    add("B_shock", "M3.2_normal_M2", round(M2n, 3), "-", "")
    add("B_shock", "M3.2_normal_p2p1", round(p2p1, 2), "-", "")
    add("B_shock", "M3.2_normal_T2T1", round(T2T1, 2), "-", "")
    print("Mil-E-5008B(M3.2) =", round(mil_e_5008b(3.2), 4))
    add("B_shock", "M3.2_MilE5008B", round(mil_e_5008b(3.2), 4), "-", "2D 피토 흡입구 최대")
    for ramp in ([8.0, 8.0, 8.0], [10.0, 10.0], [13.0]):
        prt, pk, Mend, rws = multi_ramp(3.2, ramp, terminal_normal=True)
        print(f"  ramp {ramp}: p02/p01={prt:.4f} ({prt*100:.1f} %)  p_tot/p_inf={pk:.1f}  M_end={Mend:.3f}")
        for rw in rws:
            print(f"     step{rw['i']}: M_in={rw['M_in']:.3f} theta={rw['theta']:.1f} beta={rw['beta']:.1f} M_out={rw['M_out']:.3f} p2/p1={rw['p2p1']:.2f} pr={rw['pr']:.4f} cum_p={rw['p_tot_k']:.1f}")
        add("B_shock", "ramp_" + "-".join(str(int(x)) for x in ramp), round(prt, 4), "-",
            f"{prt*100:.1f} % ; p_tot/p_inf={pk:.1f} ; M_end={Mend:.3f}")
    for n in (1, 2, 3, 4):
        v = oswatitsch_optimum(3.2, n)
        print(f"  Oswatitsch n_oblique={n}: {v:.4f}" if v else "None")
        if v:
            add("B_shock", f"oswatitsch_n{n}", round(v, 4), "-", f"{v*100:.1f} %")
    # 13도 원뿔: 경사충격파 1회 + 수직
    b13 = oblique_beta(3.2, 13.0)
    Mx, p21, pr1, T21, th = oblique(3.2, b13)
    M2c, p21n, prn, T21n = normal_shock(Mx)
    print(f"  cone 13 deg: beta={b13:.2f} M_after={Mx:.3f} pr_obl={pr1:.4f} pr_norm={prn:.4f} total={pr1*prn:.4f} p_tot/p_inf={p21*p21n:.1f}")
    add("B_shock", "cone13_beta", round(b13, 2), "deg", "")
    add("B_shock", "cone13_M_after_oblique", round(Mx, 3), "-", "")
    add("B_shock", "cone13_pr_total", round(pr1 * prn, 4), "-", f"{pr1*prn*100:.1f} % ; p_tot/p_inf={p21*p21n:.1f}")
    # M 1.5~3.5 스윕 (그래프용)
    for Mx in (1.5, 2.0, 2.2, 2.5, 3.0, 3.2, 3.3, 3.5):
        prn = normal_shock(Mx)[2]
        mil = mil_e_5008b(Mx)
        try:
            pr3 = multi_ramp(Mx, [8.0, 8.0, 8.0], True)[0] if Mx >= 2.0 else None
        except ValueError:
            pr3 = None
        osw3 = oswatitsch_optimum(Mx, 3) if Mx > 1.9 else None
        add("B_curve", f"pr_M{Mx}", f"{prn:.4f}", "-", f"normal={prn:.4f} mil={mil:.4f} ramp3={pr3 if pr3 else ''} osw3={osw3 if osw3 else ''}")
        print(f"  M={Mx}: normal={prn:.4f} mil={mil:.4f} ramp3={pr3 if pr3 else float('nan')} osw3={osw3 if osw3 else float('nan')}")

    # ---------- C. 흡입구 포획 유량
    print("\n=== C. 흡입구 유량")
    Ac_ft2 = 18.7
    Ac = Ac_ft2 * 0.09290304
    mdot_inlet = rho * V * Ac
    print(f"Ac = {Ac:.3f} m2 ; mdot(100% capture) = {mdot_inlet:.1f} kg/s = {mdot_inlet*2.20462:.0f} lb/s")
    add("C_flow", "Ac", round(Ac, 3), "m2", "18.7 ft2 (Lockheed Anderson 2014)")
    add("C_flow", "mdot_inlet_100", round(mdot_inlet, 1), "kg/s", f"{mdot_inlet*2.20462:.0f} lb/s, 25.9 km M3.2")
    add("C_flow", "mdot_2inlets", round(2 * mdot_inlet, 1), "kg/s", "")
    # 20% 바이패스
    for frac in (0.15, 0.20, 0.25):
        add("C_flow", f"bypass_{int(frac*100)}pct", round(mdot_inlet * frac, 1), "kg/s", "한 기당")
        print(f"  bypass {int(frac*100)}% = {mdot_inlet*frac:.1f} kg/s per engine ; per tube(/6) {mdot_inlet*frac/6:.2f} kg/s")

    # ---------- D. 압축기 온도 (2장 예제 1)
    print("\n=== D. 압축기 T_t3")
    eta_c = 0.85
    def Tt3(Tt2, pic, eta=0.85):
        return Tt2 * (1.0 + (pic ** ((GAMMA - 1.0) / GAMMA) - 1.0) / eta)
    for Tt2, pic, lab in ((288.15, 8.8, "M0 ISA, πc 8.8"), (678.2, 8.8, "M3.2 Tt2 678 K, πc 8.8"),
                          (678.2, 3.3, "M3.2, πc 3.3"), (678.2, 2.4, "M3.2, πc 2.4"), (678.2, 2.0, "M3.2, πc 2.0")):
        t3 = Tt3(Tt2, pic)
        print(f"  {lab}: Tt3 = {t3:.0f} K = {t3-273.15:.0f} C")
        add("D_comp", f"Tt3_T{int(Tt2)}_pi{pic}", round(t3, 0), "K", f"{t3-273.15:.0f} C ; {lab}")
    # πc needed for Tt3 target
    for targ in (850, 900, 1000, 1090 + 273.15):
        ratio = targ / 678.2
        pic = (1.0 + (ratio - 1.0) * eta_c) ** (GAMMA / (GAMMA - 1.0))
        print(f"  Tt3 target {targ:.0f} K -> πc = {pic:.2f}")
        add("D_comp", f"pi_needed_T{int(targ)}", round(pic, 2), "-", f"Tt3 {targ:.0f} K (Tt2 678 K, ηc 0.85)")
    print(f"  TIT 1090 C = {1090+273.15:.0f} K ; πc needed = "
          f"{(1.0 + ((1090+273.15)/678.2 - 1.0) * eta_c) ** (GAMMA / (GAMMA - 1.0)):.2f}")
    # 정정 회전수 감소
    for Tt2, lab in ((288.15, "M0"), (678.2, "M3.2")):
        theta = Tt2 / 288.15
        print(f"  {lab}: theta={theta:.2f} sqrt={math.sqrt(theta):.2f} N_corr(7400)={7400/math.sqrt(theta):.0f} rpm")
        add("D_comp", f"Ncorr_{lab}", round(7400 / math.sqrt(theta), 0), "rpm", f"θ={theta:.2f}")

    # ---------- E. 6개 튜브 (2장 예제 2)
    print("\n=== E. 6개 바이패스 튜브")
    md = mdot_inlet * 0.20
    for d_in in (4.0, 5.0, 5.5, 6.0):
        d = d_in * 0.0254
        A1 = math.pi * d * d / 4.0
        Atot = 6 * A1
        # 4단 후 공기 상태 가정: p 255 kPa, T 900 K
        p_b, T_b = 255e3, 900.0
        rho_b = p_b / (R * T_b)
        vel = md / (rho_b * Atot)
        print(f"  d={d_in} in: A_tot={Atot:.4f} m2 ; rho={rho_b:.2f} ; v={vel:.0f} m/s")
        add("E_tube", f"d{d_in}in_Atot", round(Atot, 4), "m2", f"v={vel:.0f} m/s at 255 kPa 900 K ; per-tube {md/6:.2f} kg/s")
    # 정압·온도에 따른 민감도
    for p_b, T_b in ((200e3, 800.0), (255e3, 900.0), (300e3, 1000.0)):
        rho_b = p_b / (R * T_b)
        d = 5.0 * 0.0254
        Atot = 6 * math.pi * d * d / 4
        print(f"  p={p_b/1e3:.0f} kPa T={T_b:.0f} K: rho={rho_b:.2f} v={md/(rho_b*Atot):.0f} m/s")
        add("E_tube", f"p{int(p_b/1e3)}_T{int(T_b)}", round(md / (rho_b * Atot), 0), "m/s", "d 5 in, 20 % 분기")

    # ---------- F. JP-7 열관리·비거리 (3장 예제)
    print("\n=== F. JP-7 열관리·비거리")
    cp_jp7 = 2.2   # kJ/(kg K) 대표값 (150~200 C 부근)
    mdot_fuel_total = 2 * 21000 * 0.45359237 / 3600.0   # 21,000 lb/h per engine
    print(f"연료 유량(순항, 기당 21,000 lb/h) = {21000*0.45359237/3600:.2f} kg/s per engine ; 총 {mdot_fuel_total:.2f} kg/s = {mdot_fuel_total*3600:.0f} kg/h")
    add("F_fuel", "mdot_cruise_total", round(mdot_fuel_total, 2), "kg/s", f"{mdot_fuel_total*3600:.0f} kg/h (2×21,000 lb/h)")
    add("F_fuel", "mdot_cruise_per_engine", round(mdot_fuel_total / 2, 2), "kg/s", "21,000 lb/h")
    for Q in (433, 700, 1000, 2000):   # kW
        dT = Q / (mdot_fuel_total * cp_jp7)
        print(f"  Q={Q} kW -> ΔT={dT:.1f} K")
        add("F_fuel", f"dT_Q{Q}", round(dT, 1), "K", f"ṁ={mdot_fuel_total:.2f} kg/s, cp={cp_jp7} kJ/kgK")
    # 열침전 용량: -40 C -> 177 C
    dT_span = 177 - (-40)
    print(f"  JP-7 열침전 용량 -40→177 C: {cp_jp7*dT_span:.0f} kJ/kg ; {mdot_fuel_total*cp_jp7*dT_span/1000:.2f} MW")
    add("F_fuel", "heat_sink_capacity_kJkg", round(cp_jp7 * dT_span, 0), "kJ/kg", "-40 → 177 C")
    add("F_fuel", "heat_sink_capacity_MW", round(mdot_fuel_total * cp_jp7 * dT_span / 1000, 2), "MW", "")
    # 비거리
    fuel_kg = 80000 * 0.45359237
    print(f"  연료 80,000 lb = {fuel_kg:.0f} kg ; 연료 용량 46,255 L (ρ 0.781 kg/L -> {46255*0.781:.0f} kg)")
    add("F_fuel", "fuel_mass_lb80000", round(fuel_kg, 0), "kg", "80,000 lb")
    add("F_fuel", "fuel_volume_L", 46255, "L", "12,219.2 US gal")
    add("F_fuel", "fuel_density", round(fuel_kg / 46255, 3), "kg/L", "80,000 lb / 46,255 L")
    endurance_h = fuel_kg / (mdot_fuel_total * 3600)
    print(f"  지속 시간 = {endurance_h:.2f} h ; 거리 = {endurance_h*3600*V/1000:.0f} km (V={V:.0f} m/s)")
    add("F_fuel", "endurance_h", round(endurance_h, 2), "h", "80,000 lb 전량")
    add("F_fuel", "range_km", round(endurance_h * 3600 * V / 1000, 0), "km", "M3.2 25.9 km V 기준")
    add("F_fuel", "range_km_3540", round(endurance_h * 3540, 0), "km", "3,540 km/h 기준")
    add("F_fuel", "specific_range_km_per_kg", round(V * 3.6 / (mdot_fuel_total * 3600), 4), "km/kg", "")
    add("F_fuel", "fuel_per_km", round(mdot_fuel_total * 3600 / (V * 3.6), 2), "kg/km", "")
    print(f"  km/kg = {V*3.6/(mdot_fuel_total*3600):.4f} ; kg/km = {mdot_fuel_total*3600/(V*3.6):.2f}")
    # 1 kg JP-7 발열량 43.5 MJ/kg -> 에너지 기준
    E = fuel_kg * 43.5e6   # J
    print(f"  화학 에너지 총량 = {E/1e12:.2f} TJ ; 추력일 기준 효율 감각 — 3,446 km/h 비행에 필요한 항력 62 kN → {62e3*V/1e6:.1f} MW")
    add("F_fuel", "chemical_energy_TJ", round(E / 1e12, 2), "TJ", "80,000 lb × 43.5 MJ/kg")

    with open(os.path.join(HERE, "sr71_j58_analysis.csv"), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["section", "name", "value", "unit", "note"])
        w.writerows(rows)
    print(f"\nwrote sr71_j58_analysis.csv ({len(rows)} rows)")


if __name__ == "__main__":
    main()
