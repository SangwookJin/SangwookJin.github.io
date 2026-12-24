#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""22편 SR-71 / J58 1D 사이클·스파이크 이동 계산 스크립트 (표준 라이브러리만).

마하 0.0 → 3.2 (해면 → 25.9 km) 전 구간을 0.1 마하 간격으로 훑으며
  1) 정체온도 T0 · 정체압 p0 (램 압축)
  2) 스파이크 이동 위치 Xs (0~26 in)
  3) 흡입구 총압 회복률 eta_r (θ-β-M / Oswatitsch / 정규충격파)
  4) 4단 블리드 분기율 b (0 → 20 %)  ·  5) 실효 압력비 pi_c · 정정 회전수 N_corr
  6) 정미 추력 F_n · 연료유량 mdot_f · 추력비연료소비율(TSFC)
를 계산해 sr71_j58_cycle_1d.csv 로 쓴다.

가정(본문 5장에 명시):
  · 표준대기 USSA 1976. 상승 스케줄 h(M)은 대표값(급유 고도 7.6 km·M 0.75 → 순항 25.9 km)을
    선형 보간한 가정이다.
  · 스파이크는 M 1.6까지 26 in 전진, 1.6→3.2에서 0 in까지 후퇴(0.1 M당 1.6 in, Lockheed).
  · 회복률: M<=1.0 → 1.0, 1.0<M<=1.6 → 정규충격파, M>1.6 → Oswatitsch 3경사 최적 × 1.019
    (M 3.2에서 0.794 × 1.019 = 0.809, 즉 SR-71의 공개값 40:1 회복률에 맞춘다).
  · 블리드 분기율 b: M<=2.2 → 0, 2.2<M<3.0 → 선형으로 0.20, M>=3.0 → 0.20.
  · 압축기: 이륙 pi_c 8.8, 압축기 출구온도 T_t3 상한 950 K(공개된 실효 pi_c 2.4~3 범위의 중앙값).
  · 연소기 출구 T_t4 1,363 K(연속 한계 1,090 C), 애프터버너 출구 T_t7 2,000 K(습식).
  · 효율: eta_c 0.85, eta_t 0.90, eta_b 0.98, eta_n 0.90, 연소기·AB 압력손실 4 %·7 %.

실행: python3 sr71_j58_cycle_1d.py  ->  sr71_j58_cycle_1d.csv
"""
import math, csv, os

G0 = 9.80665
R = 287.05287
GAMMA = 1.4
CP_C = 1.005      # kJ/(kg K) 압축기·터빈 공기
CP_H = 1.150      # kJ/(kg K) 연소가스
LHV = 43.5e6      # J/kg JP-7
ETA_C = 0.85
ETA_T = 0.90
ETA_B = 0.98
ETA_N = 0.90
PI_B = 0.96       # 연소기 총압 손실
PI_AB = 0.93      # 애프터버너 총압 손실
TT3_MAX = 950.0   # K 압축기 출구 상한 (제어 법칙)
TT4 = 1363.0      # K 연소기 출구 (1,090 C)
TT7_WET = 2000.0  # K 애프터버너 출구 (습식)
MDOT_REF = 136.08  # kg/s 정지 공기 유량 300 lb/s
AC = 18.7 * 0.09290304  # m2 포획 면적
HERE = os.path.dirname(os.path.abspath(__file__))

# 대표 상승 스케줄: (마하, 고도 km)
SCHEDULE = [(0.0, 0.0), (0.3, 0.0), (0.75, 7.6), (1.6, 13.0), (2.2, 18.0), (2.8, 23.5), (3.2, 25.9)]


def altitude_km(M):
    if M <= SCHEDULE[0][0]:
        return SCHEDULE[0][1]
    for (m0, h0), (m1, h1) in zip(SCHEDULE, SCHEDULE[1:]):
        if M <= m1:
            return h0 + (h1 - h0) * (M - m0) / (m1 - m0)
    return SCHEDULE[-1][1]


def ussa(h_km):
    layers = [(0.0, 288.15, 101325.0, -6.5), (11.0, 216.65, 22632.06, 0.0),
              (20.0, 216.65, 5474.889, 1.0), (32.0, 228.65, 868.0187, 2.8)]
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
        Lm = lam / 1000.0
        T = T0 + Lm * dh
        p = p0 * (T / T0) ** (-G0 / (R * Lm))
    rho = p / (R * T)
    a = math.sqrt(GAMMA * R * T)
    return T, p, rho, a


def theta_of_beta(M, b):
    num = 2.0 / math.tan(b) * (M * M * math.sin(b) ** 2 - 1.0)
    den = M * M * (GAMMA + math.cos(2.0 * b)) + 2.0
    return math.atan(num / den)


def oblique_beta(M, theta_deg):
    th = math.radians(theta_deg)
    mu = math.asin(1.0 / M) + 1e-9
    a, b = mu, math.radians(89.0)
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a); d = a + gr * (b - a)
    for _ in range(120):
        if theta_of_beta(M, c) < theta_of_beta(M, d):
            a = c
        else:
            b = d
        c = b - gr * (b - a); d = a + gr * (b - a)
    bmax = 0.5 * (a + b)
    if th > theta_of_beta(M, bmax):
        raise ValueError("no weak oblique shock")
    lo, hi = mu, bmax
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if theta_of_beta(M, mid) < th:
            lo = mid
        else:
            hi = mid
    return math.degrees(0.5 * (lo + hi))


def oblique(M, beta_deg):
    b = math.radians(beta_deg)
    Mn1 = M * math.sin(b)
    Mn2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * Mn1 * Mn1) / (GAMMA * Mn1 * Mn1 - 0.5 * (GAMMA - 1.0)))
    M2 = Mn2 / math.sin(b - theta_of_beta(M, b))
    pr = (((GAMMA + 1.0) / 2.0 * Mn1 * Mn1) / (1.0 + 0.5 * (GAMMA - 1.0) * Mn1 * Mn1)) ** (GAMMA / (GAMMA - 1.0)) \
        * (1.0 / (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn1 * Mn1 - 1.0))) ** (1.0 / (GAMMA - 1.0))
    return M2, pr


def normal_shock(M):
    Mn1 = M
    M2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * Mn1 * Mn1) / (GAMMA * Mn1 * Mn1 - 0.5 * (GAMMA - 1.0)))
    p2p1 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn1 * Mn1 - 1.0)
    pr = (((GAMMA + 1.0) * Mn1 * Mn1) / ((GAMMA - 1.0) * Mn1 * Mn1 + 2.0)) ** (GAMMA / (GAMMA - 1.0)) \
        * ((GAMMA + 1.0) / (2.0 * GAMMA * Mn1 * Mn1 - (GAMMA - 1.0))) ** (1.0 / (GAMMA - 1.0))
    return M2, p2p1, pr


def oswatitsch_optimum(M, n_oblique):
    def march(k):
        m = M; pr_tot = 1.0
        for _ in range(n_oblique):
            s2 = (k - 1.0) * (GAMMA + 1.0) / (2.0 * GAMMA * m * m) + 1.0 / (m * m)
            if s2 >= 1.0:
                return None, 0.0, 0.0
            beta = math.asin(math.sqrt(s2))
            if beta <= math.asin(1.0 / m) or theta_of_beta(m, beta) <= 0:
                return None, 0.0, 0.0
            m2, prj = oblique(m, math.degrees(beta))
            pr_tot *= prj; m = m2
        mn = math.sqrt((k - 1.0) * (GAMMA + 1.0) / (2.0 * GAMMA) + 1.0)
        return m, mn, pr_tot
    lo, hi = 1.0 + 1e-9, normal_shock(M)[1]
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        out = march(mid)
        if out[0] is None:
            hi = mid; continue
        m_after, mn, pr_tot = out
        if mn > m_after:
            hi = mid
        else:
            lo = mid
    out = march(0.5 * (lo + hi))
    if out[0] is None:
        return None
    m_after, mn, pr_tot = out
    return pr_tot * normal_shock(m_after)[2]


def recovery(M):
    """SR-71 흡입구 총압 회복률 (대표 곡선).

    M 1.6→2.0은 스파이크 후퇴·시동 천이 구간으로 정규충격파(1.6)에서
    Oswatitsch 3경사 최적(2.0)까지 선형 보간한다.
    """
    if M <= 1.0:
        return 1.0
    if M <= 1.6:
        return normal_shock(M)[2]
    osw = oswatitsch_optimum(M, 3)
    if osw is None:
        osw = normal_shock(M)[2]
    hi = min(0.98, osw * 1.019)
    if M < 2.0:
        lo = normal_shock(1.6)[2]
        return lo + (hi - lo) * (M - 1.6) / (2.0 - 1.6)
    return hi


def spike_in(M):
    if M <= 1.6:
        return 26.0
    if M >= 3.2:
        return 0.0
    return 26.0 * (3.2 - M) / (3.2 - 1.6)


def bleed_fraction(M):
    if M <= 2.2:
        return 0.0
    if M >= 3.0:
        return 0.20
    return 0.20 * (M - 2.2) / (3.0 - 2.2)


def cycle_point(M):
    h = altitude_km(M)
    T, p, rho, a = ussa(h)
    V0 = M * a
    T0 = T * (1.0 + 0.5 * (GAMMA - 1.0) * M * M)
    pi_ram = (1.0 + 0.5 * (GAMMA - 1.0) * M * M) ** (GAMMA / (GAMMA - 1.0))
    eta_r = recovery(M)
    p_t2 = p * pi_ram * eta_r               # Pa
    T_t2 = T0
    # 스피드 인렛: 엔진이 요구하는 정정 유량(정지 136 kg/s)과 포획 유량 중 작은 쪽
    delta = p_t2 / 101325.0
    theta = T_t2 / 288.15
    mdot_dem = MDOT_REF * delta / math.sqrt(theta)
    mdot_cap = rho * V0 * AC
    if M < 1.6:
        mdot = mdot_dem                      # 아음속 입구: 유선관이 조절된다
        capture = mdot / mdot_cap if mdot_cap > 0 else 0.0
    else:
        mdot = min(mdot_dem, mdot_cap)       # 초음속: 포획 면적이 상한
        capture = mdot / mdot_cap if mdot_cap > 0 else 0.0
    # 압축기: 이륙 pi 8.8, T_t3 상한 950 K
    pi_c_max = 8.8
    if T_t2 > 0:
        t_ratio = TT3_MAX / T_t2
        if t_ratio > 1.0:
            pi_limit = (1.0 + (t_ratio - 1.0) * ETA_C) ** (GAMMA / (GAMMA - 1.0))
        else:
            pi_limit = 1.0
        pi_c = min(pi_c_max, pi_limit)
    else:
        pi_c = pi_c_max
    T_t3 = T_t2 * (1.0 + (pi_c ** ((GAMMA - 1.0) / GAMMA) - 1.0) / ETA_C)
    p_t3 = p_t2 * pi_c
    N_corr = min(7400.0, 7400.0 / math.sqrt(theta))
    # 블리드(4단 뒤 -> 6개 튜브): 4단 압력비는 전체의 4/9 지수로 근사
    b = bleed_fraction(M)
    pi_4 = pi_c ** (4.0 / 9.0)
    T_b = T_t2 * (1.0 + (pi_4 ** ((GAMMA - 1.0) / GAMMA) - 1.0) / ETA_C)
    # 압축기 일 (전 공기 기준): 코어(1-b)는 전 9단, 블리드는 4단
    w_c = CP_C * ((1.0 - b) * (T_t3 - T_t2) + b * (T_b - T_t2))   # kJ/kg(전 공기)
    # 연소기: 코어 공기를 T_t4로
    mdot_core = mdot * (1.0 - b)
    p_t4 = p_t3 * PI_B
    if TT4 > T_t3:
        mdot_f_main = mdot_core * CP_H * (TT4 - T_t3) / (ETA_B * LHV / 1000.0)   # kg/s (CP_H kJ/kgK, LHV kJ/kg)
    else:
        mdot_f_main = 0.0
    # 터빈: 압축기 일을 코어 공기로 공급
    T_t5 = TT4 - w_c / ((1.0 - b) * CP_H * ETA_T)
    if T_t5 < 300.0:
        T_t5 = 300.0
    expo = 1.0 - (TT4 - T_t5) / (ETA_T * TT4)
    if expo < 0.05:
        expo = 0.05
    pi_t = expo ** (-GAMMA / (GAMMA - 1.0))
    p_t5 = p_t4 / pi_t
    # 혼합(터빈 출구 코어 + 블리드)
    cp_mix = ((1.0 - b) * CP_H + b * CP_C)
    T_mix = ((1.0 - b) * CP_H * T_t5 + b * CP_C * T_b) / cp_mix
    p_t7 = p_t5 * PI_AB
    # 애프터버너: 습식 T_t7 = 2,000 K
    dT_ab = TT7_WET - T_mix
    if dT_ab < 0:
        dT_ab = 0.0
    mdot_f_ab = mdot * cp_mix * dT_ab / (ETA_B * LHV / 1000.0)
    T_t7 = TT7_WET if dT_ab > 0 else T_mix
    # 노즐: 이상 팽창 (exit pressure = ambient)
    pr_n = p_t7 / p
    V_e = math.sqrt(2.0 * ETA_N * cp_mix * 1000.0 * T_t7 * (1.0 - (1.0 / pr_n) ** ((GAMMA - 1.0) / GAMMA)))
    mdot_f = mdot_f_main + mdot_f_ab
    f_total = mdot_f / mdot
    F = mdot * (1.0 + f_total) * V_e - mdot * V0      # N, 기당 정미 추력
    TSFC = mdot_f / F * 35304.0 if F > 0 else float("inf")   # lb/(lbf·h)
    TSFC_kgNkh = mdot_f / F * 3600.0 * 1000.0 if F > 0 else float("inf")  # kg/(kN·h)
    return dict(M=M, h=h, T=T, p=p, rho=rho, a=a, V0=V0, T0=T0, p0=p * pi_ram,
                pi_ram=pi_ram, eta_r=eta_r, Xs=spike_in(M), mdot=mdot, mdot_cap=mdot_cap,
                mdot_dem=mdot_dem, capture=capture, b=b, pi_c=pi_c, T_t2=T_t2, p_t2=p_t2,
                T_t3=T_t3, p_t3=p_t3, N_corr=N_corr, T_b=T_b, T_t5=T_t5, T_mix=T_mix,
                p_t7=p_t7, T_t7=T_t7, pr_n=pr_n, V_e=V_e, mdot_f=mdot_f, mdot_f_main=mdot_f_main,
                mdot_f_ab=mdot_f_ab, F=F, TSFC=TSFC, TSFC_kgNkh=TSFC_kgNkh)


def main():
    rows = []

    def add(sec, name, val, unit, note=""):
        rows.append([sec, name, val, unit, note])

    pts = []
    n = 32
    for i in range(n + 1):
        M = round(i * 0.1, 2)
        pt = cycle_point(M)
        pts.append(pt)
        sec = "curve"
        add(sec, "h", round(pt["h"], 2), "km", f"M {M:.1f} 상승 스케줄")
        add(sec, "T0", round(pt["T0"], 1), "K", f"{pt['T0'] - 273.15:.1f} C")
        add(sec, "p0", round(pt["p0"] / 1000.0, 2), "kPa", f"p0/p={pt['pi_ram']:.2f}")
        add(sec, "eta_r", round(pt["eta_r"], 4), "-", "흡입구 총압 회복률")
        add(sec, "Xs", round(pt["Xs"], 2), "in", "스파이크 이동(전진 26 → 후퇴 0)")
        add(sec, "bleed", round(pt["b"], 3), "-", "4단 블리드 분기율")
        add(sec, "pi_c", round(pt["pi_c"], 2), "-", "실효 압력비")
        add(sec, "N_corr", round(pt["N_corr"], 0), "rpm", "정정 회전수")
        add(sec, "mdot", round(pt["mdot"], 2), "kg/s", "기당 공기 유량")
        add(sec, "F_n", round(pt["F"] / 1000.0, 2), "kN", f"{pt['F'] / 4.44822:.0f} lbf")
        add(sec, "mdot_f", round(pt["mdot_f"], 3), "kg/s", "기당 연료 유량")
        add(sec, "TSFC", round(pt["TSFC"], 3), "lb/(lbf·h)", "추력비연료소비율")
        print(f"M {M:3.1f} h {pt['h']:5.1f} km | T0 {pt['T0']:6.1f} K | eta_r {pt['eta_r']:.3f} | Xs {pt['Xs']:5.1f} in | "
              f"b {pt['b']*100:4.1f} % | pi_c {pt['pi_c']:4.2f} | N_c {pt['N_corr']:5.0f} | mdot {pt['mdot']:5.1f} | "
              f"F {pt['F']/1000:5.1f} kN ({pt['F']/4.44822:5.0f} lbf) | mf {pt['mdot_f']:.2f} kg/s | TSFC {pt['TSFC']:.2f}")

    # 대표 지점 요약
    for M in (0.0, 0.5, 1.2, 1.6, 2.0, 2.2, 2.5, 2.8, 3.0, 3.2):
        pt = cycle_point(M)
        add("summary", f"M{M:.1f}_T0", round(pt["T0"], 1), "K", f"h {pt['h']:.1f} km")
        add("summary", f"M{M:.1f}_p0", round(pt["p0"] / 1000.0, 2), "kPa", "")
        add("summary", f"M{M:.1f}_Xs", round(pt["Xs"], 2), "in", "")
        add("summary", f"M{M:.1f}_eta_r", round(pt["eta_r"], 4), "-", "")
        add("summary", f"M{M:.1f}_bleed", round(pt["b"], 3), "-", "")
        add("summary", f"M{M:.1f}_pi_c", round(pt["pi_c"], 2), "-", "")
        add("summary", f"M{M:.1f}_N_corr", round(pt["N_corr"], 0), "rpm", "")
        add("summary", f"M{M:.1f}_F_kN", round(pt["F"] / 1000.0, 2), "kN", f"{pt['F']/4.44822:.0f} lbf")
        add("summary", f"M{M:.1f}_TSFC", round(pt["TSFC"], 3), "lb/(lbf·h)", "")
        add("summary", f"M{M:.1f}_V_e", round(pt["V_e"], 0), "m/s", f"pr_n {pt['pr_n']:.1f}")

    # 1시간 비행 거리·연료 (M 3.2 순항)
    cr = cycle_point(3.2)
    add("cruise", "V_kmh", round(cr["V0"] * 3.6, 0), "km/h", "M 3.2 25.9 km")
    add("cruise", "F_kN", round(cr["F"] / 1000.0, 2), "kN", "기당")
    add("cruise", "fuel_1h_per_engine", round(cr["mdot_f"] * 3600.0, 0), "kg/h", "")
    add("cruise", "fuel_1h_both", round(cr["mdot_f"] * 7200.0, 0), "kg/h", "")
    add("cruise", "distance_1h", round(cr["V0"] * 3.6, 0), "km", "1시간 순항 거리")
    add("cruise", "kg_per_km_both", round(cr["mdot_f"] * 7200.0 / (cr["V0"] * 3.6), 2), "kg/km", "")
    add("cruise", "TSFC", round(cr["TSFC"], 3), "lb/(lbf·h)", "1D 모델")
    print(f"\n순항 M 3.2: V {cr['V0']*3.6:.0f} km/h, F {cr['F']/1000:.1f} kN/기, 연료 {cr['mdot_f']*3600:.0f} kg/h/기, "
          f"1시간 {cr['V0']*3.6:.0f} km, km당 {cr['mdot_f']*7200/(cr['V0']*3.6):.2f} kg, TSFC {cr['TSFC']:.2f}")

    # 추력 분배 기준점 (문헌값: M 2.2 = 13/73/14, M 3.2 = 54/17.6/28.4; 저속은 근사)
    split = [(0.0, 0.0, 100.0, 0.0), (0.5, 8.0, 85.0, 7.0), (2.2, 13.0, 73.0, 14.0), (3.2, 54.0, 17.6, 28.4)]
    for M, inlet, core, nozzle in split:
        add("thrust_split", f"M{M:.1f}_inlet", inlet, "%", "AEHS 2013 / Langston 2013 기준점(저속은 근사)")
        add("thrust_split", f"M{M:.1f}_engine", core, "%", "")
        add("thrust_split", f"M{M:.1f}_nozzle", nozzle, "%", "")

    out = os.path.join(HERE, "sr71_j58_cycle_1d.csv")
    with open(out, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["section", "name", "value", "unit", "note"])
        w.writerows(rows)
    print(f"\nwrote {os.path.basename(out)} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
