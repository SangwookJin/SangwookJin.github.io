#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nozzle_thermal_stress.py — 20편 4장. 초음속 노즐의 열·구조 1D 계산 (Bartz + 1D 열저항 + 응력)
================================================================================
표준 라이브러리만으로 돌아간다(파이썬 3.8+). 실행하면 같은 폴더에 nozzle_thermal_stress.csv 를 쓴다.

  python3 nozzle_thermal_stress.py

계산 흐름
  1) 윤곽 r(x): 수렴부 5차 다항식(40 mm) → 목 원호(R_c = 2 r*) → 15° 원추(또는 원호+원추)
     A(x)/A* = (r/r*)^2 → 등엔트로피 면적-마하 관계로 각 단면 M(x) (수렴부는 아음속 가지)
  2) Bartz 식  h_g = (0.026/D*^0.2)(μ^0.2 cp / Pr^0.6)(P0/c*)^0.8 (A*/A)^0.9 σ
       σ = [0.5 (T_w/T0)(1 + (γ−1)/2 M^2) + 0.5]^(−0.68) · [1 + (γ−1)/2 M^2]^(−0.12)
     μ·cp·Pr 은 정체온도 T0 에서 평가한다(교과서 관례). T_w 는 기체 쪽 벽온도로 반복 수렴.
  3) 회복온도 T_r = T_e (1 + r (γ−1)/2 M^2),  r = Pr^(1/3) (난류, 0.72 → 0.896)
     필름냉각(Film cooling)을 쓰면 벽 근처 회복온도를 T_rf = T_r − η_f (T_r − T_f) 로 낮춘다.
  4) 1D 열저항: q = (T_rf − T_c)/(1/h_g + t/k + 1/h_c)
       T_wg(기체 쪽) = T_rf − q/h_g,  T_wc(냉각액 쪽) = T_c + q/h_c
     단열 벽(복사냉각)은  ε_rad σ_SB T_wg^4 = h_g (T_r − T_wg) 를 풀어 구한다.
  5) 응력(얇은 벽): 후프 σ_θ = p D/(2 t),  축 방향(닫힌 끝) σ_z = p D/(4 t)
     판 두께 방향 온도 구배의 탄성 열응력(양면 구속 평판): σ_th = E α ΔT / (2 (1−ν))
       벽 안쪽(뜨거운 면) −σ_th(압축), 바깥(차가운 면) +σ_th(인장)
     합성 후프 = σ_θ − σ_th, 합성 축 = σ_z − σ_th (뜨거운 면) → 폰 미제스
     σ_vm = sqrt(σ1^2 − σ1 σ2 + σ2^2), 안전율 SF = 항복강도(T_mean)/σ_vm,max
  6) 콜드플로: 상온 공기, 냉각 없음 — 벽은 회복온도(≈166~295 K) 근처, 열유속은 kW/m² 급.
     출구 온도 166.7 K → 결로·동상, 재료 저온 취성 주의(α-N 열팽창·저온 충격시험 별도).

가정과 한계
  · 1D(단면 평균) 벽 온도·응력이다. 3D 곡률·볼트 구속·용접부 피로·소성 이완은 다루지 않는다.
  · OFHC 구리 탄성 열응력은 항복을 넘을 수 있다. 그 경우 '탄성 불합격 → 소성 이완/저주기 피로
    또는 벽 두께·필름냉각 조정'으로 판단한다(4장 본문 7절). 이 스크립트는 그 판정의 출발점이다.
  · μ, cp, Pr 은 온도 상수 근사, k·E·α·항복강도는 소재 표 값(온도 의존은 표에 적은 대표값).
"""
import csv
import math
import os

# ----------------------------- 기체·소재 기본값 -----------------------------
R_AIR = 287.05
GAMMA1 = 1.4
MU0, T_MU0, S_SUTH = 1.716e-5, 273.15, 110.4
SIGMA_SB = 5.670374419e-8

MATERIALS = {
    # E [GPa], alpha [1/K], nu, k [W/mK], rho [kg/m3], cp [J/kgK], yield(대표, 사용온도)[MPa], Tmax [K], melting [K]
    "Al6061-T6":   dict(E=69.0, alpha=23.6e-6, nu=0.33, k=167.0, rho=2700, cp=896, fy=276, Tmax=430, Tm=855),
    "SUS316L":     dict(E=193.0, alpha=16.0e-6, nu=0.30, k=16.3, rho=7980, cp=500, fy=170, Tmax=1100, Tm=1700),
    "Inconel 718": dict(E=200.0, alpha=13.0e-6, nu=0.29, k=11.4, rho=8190, cp=435, fy=720, Tmax=980, Tm=1600),
    "OFHC Cu":     dict(E=110.0, alpha=17.5e-6, nu=0.34, k=380.0, rho=8960, cp=385, fy=120, Tmax=700, Tm=1358),
    "CuCrZr":      dict(E=128.0, alpha=17.0e-6, nu=0.34, k=320.0, rho=8890, cp=385, fy=300, Tmax=700, Tm=1300),
    "Graphite":    dict(E=10.0, alpha=4.5e-6, nu=0.20, k=120.0, rho=2250, cp=710, fy=40, Tmax=3000, Tm=3900),
    "C/C 복합재":  dict(E=60.0, alpha=1.0e-6, nu=0.20, k=40.0, rho=1800, cp=1500, fy=90, Tmax=3300, Tm=3900),
}

CASES = {
    "cold": dict(P0=782e3, T0=300.0, gamma=GAMMA1, R=R_AIR, Pr=0.72, r_t=0.010, r_c=0.020,
                 L_conv=0.040, Rc_ratio=2.0, half_deg=15.0, eps=1.6875,
                 wall="Al6061-T6", t_wall=0.0020, t_conv=0.0020,
                 cooling="adiabatic", T_c=293.0, h_c=10.0, eta_f=0.0, T_f=293.0, eps_rad=0.30),
    "hot":  dict(P0=7.0e6, T0=3500.0, gamma=1.15, R=380.0, Pr=0.72, r_t=0.010, r_c=0.020,
                 L_conv=0.040, Rc_ratio=2.0, half_deg=15.0, eps=10.0,
                 wall="OFHC Cu", t_wall=0.0010, t_conv=0.0015,
                 cooling="regen+film", T_c=300.0, h_c=100000.0, eta_f=0.30, T_f=300.0, eps_rad=0.80),
}


def suth(T):
    return MU0 * (T / T_MU0) ** 1.5 * (T_MU0 + S_SUTH) / (T + S_SUTH)


def gamma_fn(g):
    return math.sqrt(g) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def area_ratio(M, g):
    return (1.0 / M) * ((2.0 / (g + 1.0)) * (1.0 + (g - 1.0) / 2.0 * M * M)) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def mach_from_area(eps, g, supersonic=True):
    lo, hi = (1.0000001, 50.0) if supersonic else (1e-6, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (area_ratio(mid, g) < eps) == supersonic:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def contour(case):
    """윤곽점 (x, r, t) — x=0 목. 수렴부 5차 → 원호 → 15° 원추."""
    r_t, r_c, Lc = case["r_t"], case["r_c"], case["L_conv"]
    Rc = case["Rc_ratio"] * r_t
    half = math.radians(case["half_deg"])
    r_e = r_t * math.sqrt(case["eps"])
    # 목 원호: x = Rc sin φ, r = r_t + Rc (1 − cos φ), φ: 0 → half
    x_arc_end = Rc * math.sin(half)
    r_arc_end = r_t + Rc * (1.0 - math.cos(half))
    L_cone = (r_e - r_arc_end) / math.tan(half)
    x_e = x_arc_end + L_cone
    pts = []
    nconv = 24
    for i in range(nconv + 1):
        s = i / nconv
        f = 1 - 10 * s ** 3 + 15 * s ** 4 - 6 * s ** 5
        pts.append((-Lc * (1 - s), r_t + (r_c - r_t) * f))
    narc = 12
    for i in range(1, narc + 1):
        phi = half * i / narc
        pts.append((Rc * math.sin(phi), r_t + Rc * (1 - math.cos(phi))))
    ncone = 28
    for i in range(1, ncone + 1):
        x = x_arc_end + L_cone * i / ncone
        pts.append((x, r_arc_end + (r_e - r_arc_end) * i / ncone))
    out = []
    for x, r in pts:
        # 목(x=0)이 t_wall, 수렴부 쪽으로 갈수록 두꺼워진다(수렴부 = 연소실 벽)
        if x <= 0:
            t = case["t_wall"] + (case["t_conv"] - case["t_wall"]) * min(1.0, -x / Lc)
        else:
            t = case["t_wall"]
        out.append((x, r, t))
    return out, x_e, r_e


def solve_point(case, x, r, t, is_throat=False):
    g, R, T0, P0 = case["gamma"], case["R"], case["T0"], case["P0"]
    Pr = case["Pr"]
    mat = MATERIALS[case["wall"]]
    cstar = math.sqrt(R * T0) / gamma_fn(g)
    eps_local = (r / case["r_t"]) ** 2
    if abs(x) < 1e-12 or eps_local <= 1.0000001:
        M = 1.0
        eps_local = 1.0
    else:
        M = mach_from_area(eps_local, g, supersonic=(x > 0))
    cp = g * R / (g - 1.0)
    mu = suth(T0)
    T = T0 / (1.0 + (g - 1.0) / 2.0 * M * M)
    P = P0 * (1.0 + (g - 1.0) / 2.0 * M * M) ** (-g / (g - 1.0))
    rec = Pr ** (1.0 / 3.0)
    T_r = T * (1.0 + rec * (g - 1.0) / 2.0 * M * M)
    if case["cooling"] == "regen+film":
        T_rf = T_r - case["eta_f"] * (T_r - case["T_f"])
    else:
        T_rf = T_r
    base = (0.026 / (2 * case["r_t"]) ** 0.2) * (mu ** 0.2 * cp / Pr ** 0.6) * (P0 / cstar) ** 0.8 * (1.0 / eps_local) ** 0.9

    # Bartz σ 반복(T_wg)
    T_wg = 0.5 * (T_rf + case["T_c"])
    for _ in range(60):
        sigma_b = (0.5 * (T_wg / T0) * (1.0 + (g - 1.0) / 2.0 * M * M) + 0.5) ** (-0.68) * \
                  (1.0 + (g - 1.0) / 2.0 * M * M) ** (-0.12)
        h_g = base * sigma_b
        k = mat["k"]
        if case["cooling"] == "adiabatic":
            # 복사 평형: h_g (T_r − T_wg) = eps σ_SB (T_wg^4 − T_amb^4)
            T_amb = case["T_c"]
            lo, hi = 100.0, T_r + 1.0
            for _ in range(120):
                mid = 0.5 * (lo + hi)
                f = h_g * (T_r - mid) - case["eps_rad"] * SIGMA_SB * (mid ** 4 - T_amb ** 4)
                if f > 0:
                    lo = mid
                else:
                    hi = mid
            T_wg_new = 0.5 * (lo + hi)
            q = h_g * (T_r - T_wg_new)
            T_wc = T_wg_new
            T_wg = T_wg_new
        else:
            Rtot = 1.0 / h_g + t / k + 1.0 / case["h_c"]
            q = (T_rf - case["T_c"]) / Rtot
            T_wg_new = T_rf - q / h_g
            T_wc = case["T_c"] + q / case["h_c"]
            T_wg = 0.5 * T_wg + 0.5 * T_wg_new
    sigma_b = (0.5 * (T_wg / T0) * (1.0 + (g - 1.0) / 2.0 * M * M) + 0.5) ** (-0.68) * \
              (1.0 + (g - 1.0) / 2.0 * M * M) ** (-0.12)
    h_g = base * sigma_b

    # 응력
    D = 2.0 * r
    s_theta = P * D / (2.0 * t) / 1e6  # MPa
    s_z = P * D / (4.0 * t) / 1e6      # MPa
    T_mean = 0.5 * (T_wg + T_wc)
    dT = abs(T_wg - T_wc)
    s_th = mat["E"] * 1e9 * mat["alpha"] * dT / (2.0 * (1.0 - mat["nu"])) / 1e6  # MPa
    # 뜨거운 면(압축): hoop = s_theta − s_th, axial = s_z − s_th
    s1h, s2h = s_theta - s_th, s_z - s_th
    vm_hot = math.sqrt(s1h ** 2 - s1h * s2h + s2h ** 2)
    # 차가운 면(인장)
    s1c, s2c = s_theta + s_th, s_z + s_th
    vm_cold = math.sqrt(s1c ** 2 - s1c * s2c + s2c ** 2)
    vm = max(vm_hot, vm_cold)
    fy = mat["fy"]
    sf = fy / vm if vm > 1e-9 else float("inf")
    return dict(M=M, eps=eps_local, P_kPa=P / 1e3, T_K=T, T_r_K=T_r, T_rf_K=T_rf, h_g=h_g, q=q, T_wg=T_wg, T_wc=T_wc,
                s_theta=s_theta, s_z=s_z, s_th=s_th, vm=vm, vm_hot=vm_hot, vm_cold=vm_cold, SF=sf, T_mean=T_mean)


def run_case(name, case):
    pts, x_e, r_e = contour(case)
    rows = []
    for x, r, t in pts:
        d = solve_point(case, x, r, t)
        d.update(case=name, x_mm=x * 1e3, r_mm=r * 1e3, t_mm=t * 1e3)
        rows.append(d)
    # 목 정확히 추가(x=0 은 pts에 포함)
    return rows, x_e, r_e


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out_csv = os.path.join(here, "nozzle_thermal_stress.csv")
    allrows = []
    summary = {}
    for name, case in CASES.items():
        rows, x_e, r_e = run_case(name, case)
        allrows += rows
        throat = min(rows, key=lambda d: abs(d["x_mm"]))
        exitr = rows[-1]
        summary[name] = dict(rows=rows, x_e=x_e, r_e=r_e, throat=throat, exit=exitr, case=case)

    cols = ["case", "x_mm", "r_mm", "t_mm", "M", "A_over_Astar", "P_kPa", "T_K", "T_r_K", "T_rf_K",
            "h_g_W_m2K", "q_MW_m2", "T_wg_K", "T_wc_K", "sigma_hoop_MPa", "sigma_axial_MPa",
            "sigma_thermal_MPa", "sigma_vm_hot_MPa", "sigma_vm_cold_MPa", "sigma_vm_MPa", "SF_yield"]
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(cols)
        for d in allrows:
            w.writerow([d["case"], "%.3f" % d["x_mm"], "%.3f" % d["r_mm"], "%.3f" % d["t_mm"], "%.3f" % d["M"],
                        "%.4f" % d["eps"], "%.2f" % d["P_kPa"], "%.1f" % d["T_K"], "%.1f" % d["T_r_K"],
                        "%.1f" % d["T_rf_K"], "%.1f" % d["h_g"], "%.5f" % (d["q"] / 1e6), "%.1f" % d["T_wg"],
                        "%.1f" % d["T_wc"], "%.2f" % d["s_theta"], "%.2f" % d["s_z"], "%.2f" % d["s_th"],
                        "%.1f" % d["vm_hot"], "%.1f" % d["vm_cold"], "%.1f" % d["vm"], "%.2f" % d["SF"]])

    for name, s in summary.items():
        c = s["case"]
        m = MATERIALS[c["wall"]]
        th, ex = s["throat"], s["exit"]
        print("=" * 78)
        print("%-5s  T0 %.0f K  P0 %.1f kPa  gamma %.2f  R %.1f  D* %.0f mm  eps %.4f  D_e %.2f mm  L_e %.2f mm"
              % (name, c["T0"], c["P0"] / 1e3, c["gamma"], c["R"], 2 * c["r_t"] * 1e3, c["eps"], 2 * s["r_e"] * 1e3, s["x_e"] * 1e3))
        print("  재료 %-11s t_throat %.1f mm  t_conv %.1f mm  cooling %s  h_c %.1f kW/m2K  eta_f %.2f"
              % (c["wall"], c["t_wall"] * 1e3, c["t_conv"] * 1e3, c["cooling"], c["h_c"] / 1e3, c["eta_f"]))
        for lab, d in (("목  ", th), ("출구", ex)):
            qs = d["q"] / 1e6 if name == "hot" else d["q"] / 1e3
            qu = "MW/m2" if name == "hot" else "kW/m2"
            print("  %s x %7.2f mm  M %.3f  T %6.1f  Tr %6.1f  Trf %6.1f  h_g %9.1f  q %8.3f %s  Twg %7.1f  Twc %7.1f"
                  % (lab, d["x_mm"], d["M"], d["T_K"], d["T_r_K"], d["T_rf_K"], d["h_g"], qs, qu, d["T_wg"], d["T_wc"]))
            print("       hoop %6.2f  axial %6.2f  sigma_th %7.2f  vm_hot %7.1f  vm_cold %7.1f  vm %6.1f MPa  SF(yield %.0f) %.2f"
                  % (d["s_theta"], d["s_z"], d["s_th"], d["vm_hot"], d["vm_cold"], d["vm"], m["fy"], d["SF"]))
        # 최대 열유속
        pk = max(s["rows"], key=lambda d: d["q"])
        if name == "hot":
            print("  q 피크: x %.2f mm (r %.2f mm) M %.3f  q %.2f MW/m2  h_g %.0f  Twg %.0f K" % (pk["x_mm"], pk["r_mm"], pk["M"], pk["q"] / 1e6, pk["h_g"], pk["T_wg"]))
        else:
            print("  q 피크: x %.2f mm M %.3f  q %.3f kW/m2  h_g %.0f  Twg %.1f K" % (pk["x_mm"], pk["M"], pk["q"] / 1e3, pk["h_g"], pk["T_wg"]))
        if name == "hot":
            # 필름냉각 없음 비교
            c2 = dict(c); c2["eta_f"] = 0.0
            d0 = solve_point(c2, 0.0, c2["r_t"], c2["t_wall"], True)
            print("  [참고] 필름냉각 없음(eta 0): q %.1f MW/m2, Twg %.0f K, ΔT %.0f K, sigma_th %.0f MPa"
                  % (d0["q"] / 1e6, d0["T_wg"], abs(d0["T_wg"] - d0["T_wc"]), d0["s_th"]))
            # 냉각 없음(복사 평형) 비교
            c3 = dict(c); c3["cooling"] = "adiabatic"
            d3 = solve_point(c3, 0.0, c3["r_t"], c3["t_wall"], True)
            print("  [참고] 냉각 없음(복사 평형): Twg %.0f K, q %.2f MW/m2 (Cu 융점 1358 K)" % (d3["T_wg"], d3["q"] / 1e6))
            # 벽 두께 민감도
            for eta in (0.0, 0.15, 0.30, 0.45):
                c5 = dict(c); c5["eta_f"] = eta
                d5 = solve_point(c5, 0.0, c5["r_t"], c5["t_wall"], True)
                print("  [필름 효율 %.2f] q %.1f MW/m2  Twg %.0f K  ΔT %.0f K  sigma_th %.0f  vm %.0f MPa  SF %.2f"
                      % (eta, d5["q"] / 1e6, d5["T_wg"], abs(d5["T_wg"] - d5["T_wc"]), d5["s_th"], d5["vm"], d5["SF"]))
            for tw in (0.0006, 0.0008, 0.0010, 0.0015, 0.0020):
                c4 = dict(c); c4["t_wall"] = tw
                d4 = solve_point(c4, 0.0, c4["r_t"], tw, True)
                print("  [벽 두께 %.1f mm] q %.1f MW/m2  Twg %.0f K  Twc %.0f K  ΔT %.0f K  hoops %.1f  sigma_th %.0f  vm %.0f MPa  SF %.2f"
                      % (tw * 1e3, d4["q"] / 1e6, d4["T_wg"], d4["T_wc"], abs(d4["T_wg"] - d4["T_wc"]), d4["s_theta"], d4["s_th"], d4["vm"], d4["SF"]))
        if name == "cold":
            print("  출구 냉각 점검: Tw %.1f K (배기 T %.1f K, Tr %.1f K)" % (ex["T_wg"], ex["T_K"], ex["T_r_K"]))

    # 소재 비교표(목 조건: q_ref 로 각 소재의 직선 벽 온도·열응력)
    print("=" * 78)
    hot = summary["hot"]["case"]
    thr = summary["hot"]["throat"]
    T_rf = thr["T_rf_K"]
    print("소재 비교 — 같은 목 조건(Trf %.0f K, h_g %.0f, h_c %.0f kW/m2K, t 1.0 mm, p %.2f MPa, D 20 mm)에서 벽 온도와 탄성 열응력"
          % (T_rf, thr["h_g"], hot["h_c"] / 1e3, thr["P_kPa"] / 1e3))
    for nm, m in MATERIALS.items():
        t = 0.0010
        hg = thr["h_g"]
        hc = hot["h_c"]
        Rtot = 1.0 / hg + t / m["k"] + 1.0 / hc
        q = (T_rf - 300.0) / Rtot
        Twg = T_rf - q / hg
        Twc = 300.0 + q / hc
        dT = Twg - Twc
        s_th = m["E"] * 1e9 * m["alpha"] * dT / (2.0 * (1.0 - m["nu"])) / 1e6
        sh = 4.02e6 * 0.02 / (2 * t) / 1e6
        sz = sh / 2
        a1, a2 = sh - s_th, sz - s_th
        vmh = math.sqrt(a1 * a1 - a1 * a2 + a2 * a2)
        b1, b2 = sh + s_th, sz + s_th
        vmc = math.sqrt(b1 * b1 - b1 * b2 + b2 * b2)
        vm = max(vmh, vmc)
        print("  %-11s q %6.2f MW/m2  Twg %7.1f  Twc %7.1f  dT %7.1f  sigma_th %7.1f  vm %7.1f MPa  fy %4.0f  SF %5.2f  Tmax %5.0f Tm %5.0f"
              % (nm, q / 1e6, Twg, Twc, dT, s_th, vm, m["fy"], m["fy"] / vm, m["Tmax"], m["Tm"]))
    # 설계 선택지 비교 (같은 목 조건)
    print("=" * 78)
    print("설계 선택지 — 목 조건에서 벽 두께·필름 효율·소재 바꿔 가며")
    opts = [
        ("OFHC 1.0 mm, eta 0.30 (기준)", 0.0010, 0.30, "OFHC Cu"),
        ("OFHC 1.0 mm, eta 0.45", 0.0010, 0.45, "OFHC Cu"),
        ("OFHC 0.6 mm, eta 0.30", 0.0006, 0.30, "OFHC Cu"),
        ("OFHC 0.6 mm, eta 0.45", 0.0006, 0.45, "OFHC Cu"),
        ("CuCrZr 0.8 mm, eta 0.30", 0.0008, 0.30, "CuCrZr"),
        ("CuCrZr 0.8 mm, eta 0.45", 0.0008, 0.45, "CuCrZr"),
    ]
    for lab, tw, eta, wn in opts:
        c6 = dict(hot); c6["t_wall"] = tw; c6["eta_f"] = eta; c6["wall"] = wn
        d6 = solve_point(c6, 0.0, c6["r_t"], tw, True)
        m6 = MATERIALS[wn]
        print("  %-30s q %5.1f MW/m2  Twg %4.0f  Twc %4.0f  ΔT %3.0f  sigma_th %3.0f  vm %3.0f MPa  fy %3.0f  SF %.2f"
              % (lab, d6["q"] / 1e6, d6["T_wg"], d6["T_wc"], abs(d6["T_wg"] - d6["T_wc"]), d6["s_th"], d6["vm"], m6["fy"], d6["SF"]))
    # 탄소계 복사냉각(냉각 없음) — 흑연·C/C
    for nm in ("Graphite", "C/C 복합재"):
        c7 = dict(hot); c7["wall"] = nm; c7["cooling"] = "adiabatic"; c7["eps_rad"] = 0.85; c7["t_wall"] = 0.010
        d7 = solve_point(c7, 0.0, c7["r_t"], 0.010, True)
        print("  %-10s 복사냉각(두께 10 mm, eps 0.85): Twg %.0f K  q %.2f MW/m2  sigma_th %.0f MPa (Tmax %.0f K)"
              % (nm, d7["T_wg"], d7["q"] / 1e6, d7["s_th"], MATERIALS[nm]["Tmax"]))
    print("wrote", out_csv, len(allrows), "rows")


if __name__ == "__main__":
    main()
