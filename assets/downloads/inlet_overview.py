#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
inlet_overview.py — 23편 「공기흡입구 총람」 1부(프롤로그·1~3장) 계산기
=====================================================================
표준 라이브러리만 쓴다.  python3 inlet_overview.py

계산하는 것
-----------
0) 표준대기(ISA) 0~32 km — T, p, ρ, 음속 a, 비행속도 V, 동압 q, 정체온도 T0, 정체압 p0.
1) 흡입구 핵심 지표 — 정체압 회복률 π_d, 왜곡도 DC60, 유출 항력(spillage drag),
   칸트로비츠(Kantrowitz) 시동 한계 수축비, 초음속 면적–마하 A/A*.
2) 경사 충격파 θ–β–M(약한 해)과 수직 충격파 — β, M2, p2/p1, p02/p01.
3) 2D 다단 램프 — 회전각 합 20°를 1·2·3단으로 나눌 때의 Oswatitsch 최적 분배와
   마하 2~6 스윕 (고정 분배 vs 마하별 최적 분배).
4) 아음속 확산 — 연속 방정식·면적비·압력 회복 예 (M 0.60 → 0.45).
5) 벨마우스·DC60·유출 항력 예제 숫자 (1장).
6) 가변 흡입구 포획 면적·유출 예 (2장), 부세만·절단 부세만·REST 초타원 (3장).
7) 웨이브라이더 포획 유량·연료 유량 예 (3장).

한계
  · 무점성·1차원 충격파 이론. 경계층·누설·바이패스·충격파열·연소기 배압은 뺐다.
  · 2D 램프 최종 수직충격파는 고전 비교 모델이다(실제 극초음속 흡입구는 격리부에서
    충격파열로 압축을 나눠 초음속을 유지한다).
  · 부세만은 등엔트로피 내부압축, 절단 부세만은 칸트로비츠 한계까지 수축비를 줄인 뒤
    목에서 수직충격파가 선다는 1차원 모델이다.
  · REST 형상은 17편 7장 design_inlet.py와 같은 공개 설계값(0.20×0.10 → 0.144×0.116 m,
    길이 0.60 m, 초타원 n 8→2)을 쓴다.

출력 CSV (이 스크립트와 같은 폴더)
  · inlet_overview.csv — section · name · value · unit · note
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
GAMMA = 1.4
R_AIR = 287.05
G0 = 9.80665

# ---------------------------------------------------------------------------
# 표준대기 (0~32 km)
# ---------------------------------------------------------------------------
def isa(h):
    """ISA(0~32 km) — h[m] → T[K], p[Pa], ρ[kg/m³], a[m/s]."""
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** (G0 / (R_AIR * 0.0065))
    elif h <= 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (R_AIR * T))
    else:
        T = 216.65 + 0.001 * (h - 20000.0)
        p = 5474.89 * (T / 216.65) ** (-G0 / (R_AIR * 0.001))
    rho = p / (R_AIR * T)
    a = math.sqrt(GAMMA * R_AIR * T)
    return T, p, rho, a


def isentropic_p0_over_p(M):
    return (1.0 + 0.5 * (GAMMA - 1.0) * M * M) ** (GAMMA / (GAMMA - 1.0))


def isentropic_T0_over_T(M):
    return 1.0 + 0.5 * (GAMMA - 1.0) * M * M


# ---------------------------------------------------------------------------
# 충격파
# ---------------------------------------------------------------------------
def shock_from_Mn(Mn):
    """수직 충격파(Mn = M sinβ) — p2/p1, ρ2/ρ1, M2n, p02/p01."""
    if Mn <= 1.0:
        return 1.0, 1.0, 1.0, 1.0
    p2p1 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn * Mn - 1.0)
    r2r1 = (GAMMA + 1.0) * Mn * Mn / ((GAMMA - 1.0) * Mn * Mn + 2.0)
    M2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * Mn * Mn) /
                   (GAMMA * Mn * Mn - 0.5 * (GAMMA - 1.0)))
    p02p01 = (((GAMMA + 1.0) * Mn * Mn / ((GAMMA - 1.0) * Mn * Mn + 2.0)) ** (GAMMA / (GAMMA - 1.0)) *
              ((GAMMA + 1.0) / (2.0 * GAMMA * Mn * Mn - (GAMMA - 1.0))) ** (1.0 / (GAMMA - 1.0)))
    return p2p1, r2r1, M2, p02p01


def p0_ratio_normal(M):
    return shock_from_Mn(M)[3]


def theta_of_beta(M, beta):
    """θ–β–M: tanθ = 2 cotβ (M² sin²β − 1) / (M²(γ + cos2β) + 2)."""
    sb = math.sin(beta)
    num = 2.0 / math.tan(beta) * (M * M * sb * sb - 1.0)
    den = M * M * (GAMMA + math.cos(2.0 * beta)) + 2.0
    return math.atan(num / den)


def beta_oblique(M, theta_deg, strong=False):
    """θ–β–M 약한 해(또는 강한 해) — 이분법."""
    th = math.radians(theta_deg)
    if theta_deg <= 0.0:
        return math.asin(min(1.0, 1.0 / M)) if M > 1.0 else math.pi / 2
    # 최대 회전각 탐색
    lo, hi = math.asin(1.0 / M), math.pi / 2
    best_beta = lo
    best_th = -1.0
    N = 400
    for i in range(N + 1):
        b = lo + (hi - lo) * i / N
        t = theta_of_beta(M, b)
        if t > best_th:
            best_th, best_beta = t, b
    if th > best_th:
        return None
    if strong:
        a, b = best_beta, math.pi / 2
    else:
        a, b = lo, best_beta
    for _ in range(80):
        m = 0.5 * (a + b)
        if theta_of_beta(M, m) < th:
            a = m
        else:
            b = m
    return 0.5 * (a + b)


def oblique_shock(M, theta_deg):
    b = beta_oblique(M, theta_deg)
    if b is None:
        return None
    Mn = M * math.sin(b)
    p2p1, r2r1, M2n, p0r = shock_from_Mn(Mn)
    M2 = M2n / math.sin(b - math.radians(theta_deg))
    return dict(beta=math.degrees(b), Mn=Mn, p2p1=p2p1, r2r1=r2r1, M2=M2, p0r=p0r)


# ---------------------------------------------------------------------------
# 면적–마하 · 칸트로비츠 · 부세만
# ---------------------------------------------------------------------------
def area_ratio(M):
    if abs(M - 1.0) < 1e-9:
        return 1.0
    k = (GAMMA + 1.0) / 2.0
    return (1.0 / M) * ((2.0 / (GAMMA + 1.0)) * (1.0 + 0.5 * (GAMMA - 1.0) * M * M)) ** ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def mach_from_area_sup(AR):
    lo, hi = 1.0000001, 20.0
    while area_ratio(hi) < AR:
        hi *= 1.5
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if area_ratio(m) < AR:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def mass_flux_fn(M):
    return M * (1.0 + 0.5 * (GAMMA - 1.0) * M * M) ** (-(GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def kantrowitz_cr(M):
    if M <= 1.0:
        return 1.0
    M2n = shock_from_Mn(M)[2]
    return mass_flux_fn(1.0) / mass_flux_fn(M2n)


def busemann_info(M):
    cr_ideal = area_ratio(M)
    cr_k = kantrowitz_cr(M)
    ar_t = cr_ideal / cr_k
    if ar_t <= 1.0:
        M_t, rec_t = 1.0, 1.0
    else:
        M_t = mach_from_area_sup(ar_t)
        rec_t = p0_ratio_normal(M_t)
    return dict(cr_ideal=cr_ideal, cr_k=cr_k, M_t=M_t, rec_trunc=rec_t)


# ---------------------------------------------------------------------------
# 2D 다단 램프 — Oswatitsch 최적(같은 충격파 강도로 나누기)
# ---------------------------------------------------------------------------
def ramp_series(M, thetas, terminal_shock=True):
    """램프 회전각 리스트 → 각 단 β, M, p2/p1, p02/p01, 합계."""
    stages = []
    Mk = M
    p0tot = 1.0
    prtot = 1.0
    for th in thetas:
        s = oblique_shock(Mk, th)
        if s is None:
            return None
        stages.append(dict(theta=th, beta=s["beta"], M_in=Mk, M_out=s["M2"], p2p1=s["p2p1"], p0r=s["p0r"]))
        Mk = s["M2"]
        p0tot *= s["p0r"]
        prtot *= s["p2p1"]
    rec_normal = 1.0
    if terminal_shock:
        rec_normal = p0_ratio_normal(Mk) if Mk > 1.0 else 1.0
    return dict(stages=stages, M_end=Mk, p0_comp=p0tot, p0_total=p0tot * rec_normal,
                p_ratio=prtot, p0_normal=rec_normal)


def opt_split(M, N, total):
    """회전각 합 total을 N단 최적 분배 — 격자 탐색 + 좌표 정밀화(17편 7장과 같은 방법)."""
    if N == 1:
        return [total]
    if N == 2:
        cands = [(total * i / 80.0, total * (80 - i) / 80.0) for i in range(1, 80)]
    else:
        cands = []
        step = total / 40.0
        for i in range(1, 40):
            for j in range(1, 40 - i):
                k = 40 - i - j
                cands.append((step * i, step * j, step * k))
    best, best_rec = None, -1.0
    for c in cands:
        r = ramp_series(M, c)
        if r and r["p0_total"] > best_rec:
            best, best_rec = c, r["p0_total"]
    splits = list(best)
    for _ in range(3):
        for i in range(N - 1):
            lo = max(0.05, splits[i] - 1.0)
            hi = splits[i] + 1.0
            for _ in range(30):
                d = (hi - lo) / 3.0
                x1, x2 = lo + d, hi - d
                c1 = list(splits); c1[i] = x1; c1[-1] = total - sum(c1[:-1])
                c2 = list(splits); c2[i] = x2; c2[-1] = total - sum(c2[:-1])
                if min(c1) <= 0.01 or min(c2) <= 0.01:
                    break
                r1, r2 = ramp_series(M, c1), ramp_series(M, c2)
                f1 = r1["p0_total"] if r1 else -1.0
                f2 = r2["p0_total"] if r2 else -1.0
                if f1 < f2:
                    lo = x1
                else:
                    hi = x2
            splits[i] = 0.5 * (lo + hi)
            splits[-1] = total - sum(splits[:-1])
    splits = [round(x, 2) for x in splits]
    splits[-1] = round(total - sum(splits[:-1]), 2)
    return splits


def superellipse_area(a, b, n):
    """초타원 |x/a|^n+|y/b|^n=1 넓이 = 4ab·Γ(1+1/n)²/Γ(1+2/n)."""
    return 4.0 * a * b * math.gamma(1.0 + 1.0 / n) ** 2 / math.gamma(1.0 + 2.0 / n)


# ---------------------------------------------------------------------------
# 본 계산
# ---------------------------------------------------------------------------
def main():
    rows = []

    def add(section, name, value, unit="", note=""):
        if isinstance(value, float):
            sval = f"{value:.6g}"
        else:
            sval = str(value)
        rows.append(dict(section=section, name=name, value=sval, unit=unit, note=note))

    # ---- 0) 대기 조건 ----
    cases = [
        ("M0.8_10.7km", 10700.0, 0.8),
        ("M0.9_10km", 10000.0, 0.9),
        ("M2.0_15km", 15000.0, 2.0),
        ("M3.2_25.9km", 25900.0, 3.2),
        ("M5.0_20km", 20000.0, 5.0),
        ("M5.1_18km", 18000.0, 5.1),
    ]
    atm = {}
    for key, h, M in cases:
        T, p, rho, a = isa(h)
        V = M * a
        q = 0.5 * rho * V * V
        T0 = T * isentropic_T0_over_T(M)
        p0 = p * isentropic_p0_over_p(M)
        atm[key] = dict(h=h, M=M, T=T, p=p, rho=rho, a=a, V=V, q=q, T0=T0, p0=p0)
        for nm, val, un in [("h", h, "m"), ("M", M, "-"), ("T", T, "K"), ("p", p / 1000.0, "kPa"),
                            ("rho", rho, "kg/m3"), ("a", a, "m/s"), ("V", V, "m/s"), ("q", q / 1000.0, "kPa"),
                            ("T0", T0, "K"), ("p0", p0 / 1000.0, "kPa"), ("p0_over_p", p0 / p, "-")]:
            add("atmos_" + key, nm, round(val, 4), un)

    # ---- 1) 프롤로그: 지표 ----
    # π_d 예시
    add("metrics", "pi_d_airliner_M0.8", 0.99, "-", "여객기 나셀 순항 대표값")
    add("metrics", "pi_d_fighter_M2.0", 0.90, "-", "초음속 전투기 대표값(기종·조건에 따라 0.85~0.93)")
    add("metrics", "pi_d_SR71_M3.2", 0.809, "-", "SR-71 40:1 (22편 1장)")
    add("metrics", "pi_d_3ramp_M5", 0.2205, "-", "2D 3단 램프 20° + 목 수직충격파 (17편 7장)")
    add("metrics", "pi_d_busemann_ideal_M5", 1.0, "-", "등엔트로피 내부압축 이론값")
    add("metrics", "pi_d_busemann_trunc_M5", busemann_info(5.0)["rec_trunc"], "-", "칸트로비츠 한계 절단형")
    # p0 손실 절대량 비교
    p0_loss_air = atm["M0.8_10.7km"]["p0"] * (1 - 0.99) / 1000.0
    p0_loss_sr = atm["M3.2_25.9km"]["p0"] * (1 - 0.809) / 1000.0
    add("metrics", "p0_loss_airliner_kPa", p0_loss_air, "kPa", "M0.8·10.7 km, π_d 0.99")
    add("metrics", "p0_loss_SR71_kPa", p0_loss_sr, "kPa", "M3.2·25.9 km, π_d 0.809")
    add("metrics", "p0_loss_ratio", p0_loss_sr / p0_loss_air, "-", "SR-71 ÷ 여객기 절대 손실압")

    # DC60 예제 (프롤로그): p̄60=92, p̄=100, q=25 → (92−100)/25
    dc_pro = (92.0 - 100.0) / 25.0
    add("metrics", "DC60_example_prologue", round(dc_pro, 4), "-", "p̄60 92 kPa, p̄ 100 kPa, q̄ 25 kPa")
    add("metrics", "DC60_abs_example_prologue", round(abs(dc_pro), 4), "-", "절댓값")

    # 유출 항력 예제 (프롤로그): M0.9 10 km, A_c 0.8 m², spill 10 %
    a9 = atm["M0.9_10km"]
    mdot_stream = a9["rho"] * a9["V"] * 0.8
    spill = 0.10 * mdot_stream
    d_spill = spill * a9["V"]
    add("metrics", "spill_example_mdot", round(mdot_stream, 3), "kg/s", "M0.9·10 km, Ac 0.8 m²")
    add("metrics", "spill_example_mdot_spilled", round(spill, 3), "kg/s", "10 % 유출")
    add("metrics", "spill_example_drag", round(d_spill, 1), "N", "ṁ_sp·V∞")
    add("metrics", "spill_example_drag_kN", round(d_spill / 1000.0, 3), "kN", "≈ 2.4 kN")

    # 칸트로비츠 한계 표
    for M in (2.0, 3.0, 4.0, 5.0, 6.0):
        add("kantrowitz", f"M{M:g}", round(kantrowitz_cr(M), 4), "-", "A_c/A_t 최대 수축비")
        add("kantrowitz", f"area_ratio_M{M:g}", round(area_ratio(M), 3), "-", "A/A* 등엔트로피 면적비")
        add("kantrowitz", f"p0_normal_M{M:g}", round(p0_ratio_normal(M), 5), "-", "수직충격파 총압력비")

    # ---- 4) 1장: 아음속 확산 예 ----
    M1, M2, pid = 0.60, 0.45, 0.99
    ar = (M1 / M2) * ((isentropic_T0_over_T(M2) / isentropic_T0_over_T(M1)) ** ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0))))
    pr = pid * (isentropic_T0_over_T(M1) / isentropic_T0_over_T(M2)) ** (GAMMA / (GAMMA - 1.0))
    add("ch01_diffuser", "M_in", M1, "-", "확산 입구(하이라이트) 마하")
    add("ch01_diffuser", "M_out", M2, "-", "확산 출구(팬 앞) 마하")
    add("ch01_diffuser", "area_ratio_A2_A1", round(ar, 4), "-", "연속·등엔트로피 면적비")
    add("ch01_diffuser", "p2_over_p1", round(pr, 4), "-", "π_d 0.99 포함 정압 상승비")
    add("ch01_diffuser", "p0_ratio", pid, "-", "π_d")

    # 벨마우스 시험 예제 (1장 예제 1): 지상 정지, 팬 앞 D 0.6 m, M 0.5, π_d 0.995
    h0 = 0.0
    T, p, rho, a = isa(h0)
    Mf = 0.5
    Af = math.pi / 4.0 * 0.6 ** 2
    Tf = T / isentropic_T0_over_T(Mf)
    Vf = Mf * math.sqrt(GAMMA * R_AIR * Tf)
    rhof = p / (R_AIR * Tf)
    mdot = rhof * Vf * Af
    p0amb = p
    p02 = 0.995 * p0amb
    p2 = p02 / isentropic_p0_over_p(Mf)
    qf = 0.5 * rhof * Vf * Vf
    add("ch01_bellmouth", "sea_level_T", T, "K")
    add("ch01_bellmouth", "sea_level_p", p / 1000.0, "kPa")
    add("ch01_bellmouth", "fan_D", 0.6, "m")
    add("ch01_bellmouth", "fan_area", round(Af, 4), "m2")
    add("ch01_bellmouth", "fan_M", Mf, "-")
    add("ch01_bellmouth", "fan_T", round(Tf, 2), "K")
    add("ch01_bellmouth", "fan_V", round(Vf, 2), "m/s")
    add("ch01_bellmouth", "fan_rho", round(rhof, 4), "kg/m3")
    add("ch01_bellmouth", "mdot", round(mdot, 3), "kg/s")
    add("ch01_bellmouth", "p02", round(p02 / 1000.0, 3), "kPa", "π_d 0.995")
    add("ch01_bellmouth", "p_static_fan", round(p2 / 1000.0, 3), "kPa")
    add("ch01_bellmouth", "q_fan", round(qf / 1000.0, 3), "kPa")
    add("ch01_bellmouth", "bellmouth_Di", round(2.13 * 0.6, 3), "m", "Blair 벨마우스 최적 Di/De ≈ 2.13")
    add("ch01_bellmouth", "bellmouth_CR", round((2.13) ** 2, 3), "-", "면적비 CR = Di²/De²")
    add("ch01_bellmouth_throat", "throatM_079_QCSEE_pi_d", 0.988, "-", "QCSEE 립 시험(목 M 0.79)")

    # DC60 예제 (1장 예제 2): p̄_face 100.8, p̄60 98.5, q̄ 15.8
    dc1 = (98.5 - 100.8) / 15.8
    add("ch01_dc60", "p_face_kPa", 100.8, "kPa")
    add("ch01_dc60", "p60_kPa", 98.5, "kPa")
    add("ch01_dc60", "q_kPa", 15.8, "kPa")
    add("ch01_dc60", "DC60", round(dc1, 4), "-", "음수; 절댓값 0.146")

    # ---- 2) 2장: 경사 충격파 예제 M2.0, θ 10° ----
    s = oblique_shock(2.0, 10.0)
    for k, v in s.items():
        add("ch02_oblique_M2_theta10", k, round(v, 4), "deg" if k == "beta" else "-")
    T15, p15, rho15, a15 = isa(15000.0)
    add("ch02_oblique_M2_theta10", "T2_K", round(T15 * (s["p2p1"] / s["r2r1"]), 2), "K")
    add("ch02_oblique_M2_theta10", "V2_m_s", round(s["M2"] * math.sqrt(GAMMA * R_AIR * T15 * (s["p2p1"] / s["r2r1"])), 2), "m/s")

    # 2D 램프 스윕
    for M in (2.0, 3.0, 4.0, 5.0, 6.0):
        add("ramp_sweep", f"normal_M{M:g}", round(p0_ratio_normal(M), 4), "-", "수직충격파 하나")
        for N in (1, 2, 3):
            splits = opt_split(M, N, 20.0)
            r = ramp_series(M, splits, terminal_shock=True)
            add("ramp_sweep", f"opt{N}_M{M:g}_p0_comp", round(r["p0_comp"], 4), "-", " / ".join(f"{x:g}°" for x in splits))
            add("ramp_sweep", f"opt{N}_M{M:g}_p0_total", round(r["p0_total"], 4), "-", "목 수직충격파 포함")
            if M == 5.0:
                for i, st in enumerate(r["stages"], 1):
                    add("ramp_M5_3stage", f"theta{i}", st["theta"], "deg")
                    add("ramp_M5_3stage", f"beta{i}", round(st["beta"], 2), "deg")
                    add("ramp_M5_3stage", f"M{i}_out", round(st["M_out"], 3), "-")
                    add("ramp_M5_3stage", f"p2p1_{i}", round(st["p2p1"], 3), "-")
                    add("ramp_M5_3stage", f"p0r_{i}", round(st["p0r"], 4), "-")
                add("ramp_M5_3stage", "M_end", round(r["M_end"], 3), "-")
                add("ramp_M5_3stage", "p_ratio_total", round(r["p_ratio"], 2), "-")
                add("ramp_M5_3stage", "p0_comp", round(r["p0_comp"], 4), "-")
                add("ramp_M5_3stage", "p0_normal", round(r["p0_normal"], 4), "-")
                add("ramp_M5_3stage", "p0_total", round(r["p0_total"], 4), "-")

    # 고정 3단 램프(마하 5 최적 분배)를 다른 마하에서 쓴 경우
    splits5 = opt_split(5.0, 3, 20.0)
    for M in (2.0, 3.0, 4.0, 5.0, 6.0):
        r = ramp_series(M, splits5, terminal_shock=True)
        add("ramp_fixed_M5opt", f"M{M:g}_p0_comp", round(r["p0_comp"], 4), "-", " / ".join(f"{x:g}°" for x in splits5))
        add("ramp_fixed_M5opt", f"M{M:g}_p0_total", round(r["p0_total"], 4), "-")

    # 2장 예제 2: 가변 흡입구 포획 면적·유출
    # M2.0 15 km, A_h 0.45 m², 엔진 요구 ṁ 45 kg/s
    Ah = 0.45
    mdot_req = 45.0
    mdot_cap = rho15 * (2.0 * a15) * Ah
    Ac = mdot_req / (rho15 * 2.0 * a15)
    spill_ratio = (mdot_cap - mdot_req) / mdot_cap
    d_sp = (mdot_cap - mdot_req) * (2.0 * a15)
    add("ch02_spill_example", "rho", round(rho15, 4), "kg/m3")
    add("ch02_spill_example", "V", round(2.0 * a15, 2), "m/s")
    add("ch02_spill_example", "A_highlight", Ah, "m2")
    add("ch02_spill_example", "mdot_capture_full", round(mdot_cap, 3), "kg/s", "A_h 기준")
    add("ch02_spill_example", "mdot_required", mdot_req, "kg/s")
    add("ch02_spill_example", "A_captured_needed", round(Ac, 4), "m2")
    add("ch02_spill_example", "spill_ratio", round(spill_ratio, 4), "-")
    add("ch02_spill_example", "spill_drag_N", round(d_sp, 1), "N", "ṁ_sp·V∞ (단순)")
    add("ch02_spill_example", "spill_drag_kN", round(d_sp / 1000.0, 3), "kN")

    # ---- 3) 3장: 부세만 ----
    for M in (3.0, 4.0, 5.0, 6.0, 8.0):
        bi = busemann_info(M)
        add("busemann", f"M{M:g}_cr_ideal", round(bi["cr_ideal"], 2), "-", "A/A* 등엔트로피 수축비")
        add("busemann", f"M{M:g}_cr_kantrowitz", round(bi["cr_k"], 3), "-")
        add("busemann", f"M{M:g}_throat_M_trunc", round(bi["M_t"], 3), "-", "절단 부세만 목 마하")
        add("busemann", f"M{M:g}_pi_d_trunc", round(bi["rec_trunc"], 4), "-", "목 수직충격파 뒤 회복률")

    # REST 초타원
    cap_rect = 0.20 * 0.10
    cap_super = superellipse_area(0.10, 0.05, 8.0)
    throat_ell = math.pi * 0.072 * 0.058
    cr_rest = cap_super / throat_ell
    add("rest", "capture_rect_area", round(cap_rect, 5), "m2", "0.20 × 0.10 m")
    add("rest", "capture_superellipse_n8_area", round(cap_super, 5), "m2")
    add("rest", "throat_ellipse_area", round(throat_ell, 5), "m2", "0.144 × 0.116 m")
    add("rest", "contraction_ratio_from_area", round(cr_rest, 4), "-", "≈ 1.49 (공개 설계값 1.49)")
    add("rest", "combustor_circle_r", 0.065, "m")
    add("rest", "combustor_area", round(math.pi * 0.065 ** 2, 5), "m2")
    add("rest", "transition_length", 0.60, "m")
    add("rest", "throat_M_at_M5_contraction", round(mach_from_area_sup(area_ratio(5.0) / cr_rest), 3), "-")

    # 웨이브라이더 포획 예 (M5.0 20 km, A_c 0.05 m²? X-51A-ish)
    a5 = atm["M5.0_20km"]
    for Ac_w in (0.02, 0.05, 0.10):
        md = a5["rho"] * a5["V"] * Ac_w
        add("waverider", f"Ac_{Ac_w:g}m2_mdot", round(md, 3), "kg/s", "M5.0·20 km")
        add("waverider", f"Ac_{Ac_w:g}m2_fuel_f0.034", round(md * 0.034, 3), "kg/s", "φ≈0.5 (f_st 0.068)")
    # 예제 2 (3장): M5, 20 km, Ac 0.01957 m² (REST) → ṁ
    md_rest = a5["rho"] * a5["V"] * cap_super
    add("rest", "mdot_M5_20km", round(md_rest, 3), "kg/s", "포획 면적 0.01957 m²")
    add("rest", "mdot_throat_M5_20km", round(md_rest, 3), "kg/s", "연속(같은 유량)")

    # ---- CSV 저장 ----
    out = os.path.join(HERE, "inlet_overview.csv")
    with open(out, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["section", "name", "value", "unit", "note"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("wrote", out, len(rows), "rows")

    # 요약 출력
    print("\n== 대기 ==")
    for key, d in atm.items():
        print(f"{key}: T {d['T']:.2f} K, p {d['p']/1000:.3f} kPa, rho {d['rho']:.4f}, a {d['a']:.1f}, V {d['V']:.1f}, q {d['q']/1000:.2f} kPa, T0 {d['T0']:.1f} K, p0 {d['p0']/1000:.2f} kPa, p0/p {d['p0']/d['p']:.3f}")
    print("\n== 지표 ==")
    print("p0 loss airliner kPa", round(p0_loss_air, 4), "SR71 kPa", round(p0_loss_sr, 3), "ratio", round(p0_loss_sr / p0_loss_air, 1))
    print("spill 0.9: mdot", round(mdot_stream, 2), "spill", round(spill, 2), "D", round(d_spill, 1), "N")
    print("DC60 prologue", dc_pro)
    print("\n== Kantrowitz ==")
    for M in (2, 3, 4, 5, 6):
        print(M, "CR_K", round(kantrowitz_cr(M), 4), "A/A*", round(area_ratio(M), 2), "p0n", round(p0_ratio_normal(M), 5))
    print("\n== 1장 확산 ==")
    print("A2/A1", round(ar, 4), "p2/p1", round(pr, 4))
    print("벨마우스: Af", round(Af, 4), "Tf", round(Tf, 2), "Vf", round(Vf, 2), "rhof", round(rhof, 4), "mdot", round(mdot, 3), "p02", round(p02 / 1000, 3), "p2", round(p2 / 1000, 3), "q", round(qf / 1000, 3))
    print("DC60 ch01", round(dc1, 4))
    print("\n== 2장 θ–β–M M2 θ10 ==")
    print(s)
    print("\n== 2D 램프 스윕 ==")
    for M in (2.0, 3.0, 4.0, 5.0, 6.0):
        line = f"M{M:g}: normal {p0_ratio_normal(M):.4f}"
        for N in (1, 2, 3):
            sp = opt_split(M, N, 20.0)
            r = ramp_series(M, sp, True)
            line += f" | {N}단 {sp} comp {r['p0_comp']:.4f} total {r['p0_total']:.4f}"
        print(line)
    print("M5 stages:")
    r = ramp_series(5.0, splits5, True)
    for st in r["stages"]:
        print("  ", st)
    print("M5 end M", r["M_end"], "p_ratio", r["p_ratio"], "p0_comp", r["p0_comp"], "normal", r["p0_normal"], "total", r["p0_total"])
    print("fixed M5opt splits", splits5)
    for M in (2.0, 3.0, 4.0, 5.0, 6.0):
        r2 = ramp_series(M, splits5, True)
        print("  M", M, "comp", round(r2["p0_comp"], 4), "total", round(r2["p0_total"], 4))
    print("\n== 2장 표(가변 예) ==")
    print("mdot_cap", round(mdot_cap, 2), "Ac", round(Ac, 4), "spill", round(spill_ratio, 4), "D", round(d_sp, 1), "N")
    print("\n== 3장 부세만 ==")
    for M in (3, 4, 5, 6, 8):
        print(M, busemann_info(M))
    print("\n== REST ==")
    print("cap_super", round(cap_super, 5), "throat", round(throat_ell, 5), "CR", round(cr_rest, 4), "combustor", round(math.pi * 0.065 ** 2, 5), "M_t M5", round(mach_from_area_sup(area_ratio(5.0) / cr_rest), 3))
    print("mdot rest M5 20km", round(md_rest, 3))
    print("waverider Ac 0.05: mdot", round(a5['rho'] * a5['V'] * 0.05, 3))


if __name__ == "__main__":
    main()
