#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nozzle_test_reduction.py — 20편 6장. 콜드플로 노즐 시험 데이터 후처리와 불확도 예산
==========================================================================================
표준 라이브러리만으로 돌아간다. 같은 폴더의 nozzle_test_sample.csv (100 Hz, 6 s 가상 시험 기록)를
읽어 정상 구간 평균 → 질량유량·추력·c*·C_F·Isp → 1차원 이론과 비교 → 불확도 예산(RSS) → 벽면 압력으로
마하 수·슐리렌 마하각 검산까지 수행한다.

  python3 nozzle_test_reduction.py
  python3 nozzle_test_reduction.py 다른파일.csv

정상 구간(window)은 P0 가 최대값의 99 % 이상인 연속 구간으로 자동 선택한다.
불확도는 1σ 표준불확도로 계산하고, 마지막에 확장불확도 U = k·u_c (k = 2, 약 95 %)를 함께 적는다.

기준 노즐(1장): 마하 2.0 공기, P0 782 kPa, T0 300 K, D* 20 mm(원추 15°, λ 0.983), Pe 100 kPa
이론값: c* = sqrt(R T0)/Gamma = 428.6 m/s, mdot = P0 A*/c* = 0.5732 kg/s, F_1D = 296.7 N,
        C_F = 1.2076 (1D), 원추 발산손실만 반영하면 F = 291.6 N.
"""
import csv
import math
import os
import sys

GAMMA = 1.4
R_AIR = 287.05
G0 = 9.80665
D_STAR_MM = 20.0
D_STAR_TOL_MM = 0.010          # 목 직경 측정 표준불확도 (마이크로미터 3점, ±0.01 mm)
HALF_ANGLE_DEG = 15.0
P_ATM_KPA = 101.3

# ---- 센서 사양(1σ 표준불확도로 환산) ----
UNC = {
    "P0":  dict(abs_kpa=0.8,  rel_cal=0.0015, label="정체압 트랜스듀서 (0~1.6 MPa, 0.1 % FS = 1.6 kPa → 보정 후 1σ 0.8 kPa)"),
    "T0":  dict(abs_k=1.2,    rel_unif=0.003,  label="정체온도 열전대 (K형 ±1.1 K + 전실 불균일 0.3 % → 1σ 1.2 K)"),
    "mdot": dict(rel=0.008,   label="질량유량 (벤투리 차압식, 보정곡선 1σ 0.8 %)"),
    "F":   dict(abs_n=0.6,    rel_zero=0.0015, label="추력 로드셀 (1 kN, 0.1 % FS = 1 N → 1σ 0.6 N + 영점 드리프트 0.15 %)"),
    "D":   dict(abs_mm=0.010, label="목 직경 (마이크로미터 3점 측정, 1σ 0.010 mm)"),
    "mu":  dict(abs_deg=0.4,  label="슐리렌 마하각 (영상 눈금 판독, 1σ 0.4°)"),
}


def gamma_fn(g):
    return math.sqrt(g) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def mach_from_area(eps, g, supersonic=True):
    lo, hi = (1.0000001, 50.0) if supersonic else (1e-6, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        a = (1.0 / mid) * ((2.0 / (g + 1.0)) * (1.0 + (g - 1.0) / 2.0 * mid * mid)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
        if (a < eps) == supersonic:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def load(path):
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            rows.append({k: float(v) for k, v in r.items()})
    return rows


def mean(xs):
    return sum(xs) / len(xs)


def stdev(xs):
    m = mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1)) if len(xs) > 1 else 0.0


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "nozzle_test_sample.csv")
    rows = load(path)
    n = len(rows)
    dt = rows[1]["t_s"] - rows[0]["t_s"]
    P0max = max(r["P0_kPa"] for r in rows)
    win = [r for r in rows if r["P0_kPa"] >= 0.995 * P0max]
    print("파일 %s — %d행, 샘플링 %.0f Hz (%.2f s), P0 최대 %.1f kPa" % (os.path.basename(path), n, 1.0 / dt, rows[-1]["t_s"], P0max))
    print("정상 구간 자동 선택: %.2f ~ %.2f s (%d행, P0 ≥ 99.5 %% 최대)" % (win[0]["t_s"], win[-1]["t_s"], len(win)))

    keys = ["P0_kPa", "T0_K", "mdot_kg_s", "F_N", "P_w1_kPa", "P_w2_kPa", "P_w3_kPa", "P_w4_kPa", "T_w1_K"]
    m = {k: mean([r[k] for r in win]) for k in keys}
    sd = {k: stdev([r[k] for r in win]) for k in keys}
    for k in keys:
        print("  %-10s 평균 %10.3f  표준편차 %8.3f  (n %d)" % (k, m[k], sd[k], len(win)))

    P0 = m["P0_kPa"] * 1e3
    T0 = m["T0_K"]
    mdot = m["mdot_kg_s"]
    F = m["F_N"]
    D = D_STAR_MM * 1e-3
    A_star = math.pi * D * D / 4.0
    cstar_th = math.sqrt(R_AIR * T0) / gamma_fn(GAMMA)
    mdot_th = P0 * A_star / math.sqrt(R_AIR * T0) * gamma_fn(GAMMA)
    cstar = P0 * A_star / mdot
    CF = F / (P0 * A_star)
    CF_1D = 1.2076
    lam = 0.983
    F_1D = mdot_th * cstar_th * CF_1D
    isp = F / (mdot * G0)
    print("\n=== 정상 구간 평균으로 계산한 실측 성능 ===")
    print("  A*        = %.3f mm²  (D* %.2f mm)" % (A_star * 1e6, D * 1e3))
    print("  c*        = P0 A*/mdot = %.1f m/s   (이론 %.1f, 차이 %+.2f %%)" % (cstar, cstar_th, (cstar / cstar_th - 1) * 100))
    print("  mdot      = %.4f kg/s  (이론 %.4f, 차이 %+.2f %%)" % (mdot, mdot_th, (mdot / mdot_th - 1) * 100))
    print("  C_F       = F/(P0 A*)  = %.4f   (1D 이론 %.4f, 차이 %+.2f %%)" % (CF, CF_1D, (CF / CF_1D - 1) * 100))
    print("  F         = %.2f N    (1D %.2f N, λ=0.983 적용 %.1f N, 차이 %+.2f %%)" % (F, F_1D, F_1D * lam, (F / F_1D - 1) * 100))
    print("  Isp       = F/(mdot g0) = %.2f s" % isp)
    print("  추력 손실 분해(추정): 발산 λ 0.983 → 1.7 %%, 나머지 %.2f %% 가 벽 마찰·경계층 배제·열손실 몫"
          % ((1 - (F / F_1D) / lam) * 100))
    print("  T_w1 (출구 외벽 열전대) = %.1f K — 회복온도 286 K 근처(배기 정온도 166.7 K가 아니다)" % m["T_w1_K"])

    # ---- 벽면 정압 탭 → 마하 수 ----
    print("\n=== 벽면 정압 탭 (원추 15° 윤곽, 목 x=0, 출구 x=11.16 mm) ===")
    print("  탭   x_mm   A/A*    M(면적)  p/P0(등엔트로피)  p_measured  M(압력)  차이")
    taps_x = [2.0, 4.5, 7.5, 10.5]
    Mexit = None
    for i, x in enumerate(taps_x, start=1):
        r = 10.0 + x * math.tan(math.radians(HALF_ANGLE_DEG))
        eps = (r / 10.0) ** 2
        Ma = mach_from_area(eps, GAMMA)
        pth = P0 * (1 + 0.2 * Ma * Ma) ** (-3.5)
        pm = m["P_w%d_kPa" % i] * 1e3
        M_from_p = math.sqrt(5.0 * ((P0 / pm) ** (2.0 / 7.0) - 1.0))
        print("  w%d  %6.2f  %6.3f   %6.3f     %8.1f kPa      %8.1f kPa  %6.3f   %+5.2f %%"
              % (i, x, eps, Ma, pth / 1e3, pm / 1e3, M_from_p, (M_from_p / Ma - 1) * 100))
    # 출구 마하(끝 탭에서 원추 직선 외삽)
    r_e = 10.0 + 11.16 * math.tan(math.radians(HALF_ANGLE_DEG))
    eps_e = (r_e / 10.0) ** 2
    Me = mach_from_area(eps_e, GAMMA)
    print("  출구: r_e %.2f mm (A/A* %.3f) → M_e %.3f (정압 %.1f kPa)" % (r_e, eps_e, Me, P0 * (1 + 0.2 * Me * Me) ** -3.5 / 1e3))

    # ---- 슐리렌 마하각 ----
    mu_deg = 30.6
    mu = math.radians(mu_deg)
    M_mu = 1.0 / math.sin(mu)
    dmu = math.radians(UNC["mu"]["abs_deg"])
    dM_mu = M_mu / math.tan(mu) * dmu
    print("\n=== 슐리렌 마하각 (출구 유동 방향 15° 기준, 화면상 축과의 각 45.6° → μ = 30.6°) ===")
    print("  sin μ = 1/M:  μ 30.6° → M = %.3f ± %.3f   (이론 M_e %.3f)" % (M_mu, dM_mu, Me))

    # ---- 불확도 예산 (RSS) ----
    print("\n=== 불확도 예산 (1σ 표준불확도, RSS 전파) ===")
    u_P0 = math.sqrt(UNC["P0"]["abs_kpa"] ** 2 + (UNC["P0"]["rel_cal"] * P0 / 1e3) ** 2) / (P0 / 1e3)
    u_T0 = math.sqrt(UNC["T0"]["abs_k"] ** 2 + (UNC["T0"]["rel_unif"] * T0) ** 2) / T0
    u_D = UNC["D"]["abs_mm"] / D_STAR_MM
    u_A = 2.0 * u_D
    u_mdot = UNC["mdot"]["rel"]
    u_F = math.sqrt(UNC["F"]["abs_n"] ** 2 + (UNC["F"]["rel_zero"] * F) ** 2) / F
    # 정상 구간 내 소음(평균의 표준불확도) — 상관된 드리프트가 아니므로 평균 A형 불확도로 추가
    u_P0_A = sd["P0_kPa"] / m["P0_kPa"] / math.sqrt(len(win))
    u_F_A = sd["F_N"] / m["F_N"] / math.sqrt(len(win))
    u_mdot_A = sd["mdot_kg_s"] / m["mdot_kg_s"] / math.sqrt(len(win))

    def rss(*xs):
        return math.sqrt(sum(x * x for x in xs))

    c_components = [("P0 정체압 (계기·보정)", u_P0), ("A* 목 면적 (D* 2배)", u_A), ("mdot 질량유량", u_mdot)]
    u_cstar = rss(u_P0, u_A, u_mdot)
    cf_components = [("F 추력", u_F), ("P0 정체압", u_P0), ("A* 목 면적", u_A)]
    u_CF = rss(u_F, u_P0, u_A)
    print("  c* = P0 A* / mdot →  u_c/c* = sqrt( (u_P0/P0)² + (u_A*/A*)² + (u_mdot/mdot)² )")
    for lab, u in c_components:
        print("     %-26s %6.3f %%  (분산 몫 %3.0f %%)" % (lab, u * 100, (u / u_cstar) ** 2 * 100))
    print("     합성 1σ: %.3f %%   → U(k=2) = %.3f %%" % (u_cstar * 100, 2 * u_cstar * 100))
    print("  C_F = F / (P0 A*) →  u_CF/C_F = sqrt( (u_F/F)² + (u_P0/P0)² + (u_A*/A*)² )")
    for lab, u in cf_components:
        print("     %-26s %6.3f %%  (분산 몫 %3.0f %%)" % (lab, u * 100, (u / u_CF) ** 2 * 100))
    print("     합성 1σ: %.3f %%   → U(k=2) = %.3f %%" % (u_CF * 100, 2 * u_CF * 100))
    u_mdot_th = rss(u_P0, 0.5 * u_T0, u_A)
    print("  이론 질량유량 mdot ∝ P0 A*/sqrt(T0): 1σ %.3f %%  (P0 %.3f, T0의 절반 %.3f, A* %.3f)"
          % (u_mdot_th * 100, u_P0 * 100, 0.5 * u_T0 * 100, u_A * 100))
    print("  A형(평균 소음) 성분: P0 %.4f %%, F %.4f %%, mdot %.4f %% — 계통 성분보다 작다"
          % (u_P0_A * 100, u_F_A * 100, u_mdot_A * 100))
    print("\n  표 — c* 불확도 기여:")
    print("  | 성분 | 1σ | 기여(분산 몫) |")
    for lab, u in c_components:
        print("  | %s | %.2f %% | %.0f %% |" % (lab, u * 100, (u / u_cstar) ** 2 * 100))

    # 합격 판정
    print("\n=== 판정 ===")
    d_cstar = (cstar / cstar_th - 1) * 100
    d_CF = (CF / CF_1D - 1) * 100
    d_F = (F / F_1D - 1) * 100
    u_diff_c = rss(u_cstar, 0.5 * u_T0)
    print("  c* 차이 %+.2f %% — 차이의 불확도 U(k=2) = %.2f %% (실측 %.2f %% + 이론 T0 %.2f %%) → %s"
          % (d_cstar, 2 * u_diff_c * 100, u_cstar * 100, 0.5 * u_T0 * 100, "이론과 일치" if abs(d_cstar) < 2 * u_diff_c * 100 else "확인 필요"))
    print("  C_F 차이 %+.2f %% (U %.2f %%, k=2) → %s" % (d_CF, 2 * u_CF * 100, "이론과 일치" if abs(d_CF) < 2 * u_CF * 100 else "손실의 출처를 따진다(발산 λ 0.983 = −1.7 %, 점성 1 % 내외)"))
    print("  F 차이 %+.2f %% — 1D 296.7 N 대비. 원추 λ 0.983(291.6 N) 대비 %+.2f %%" % (d_F, (F / (F_1D * lam) - 1) * 100))

    # 결과 CSV
    out = os.path.join(here, "nozzle_test_reduction_results.csv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["quantity", "symbol", "unit", "measured", "theory_1D", "diff_pct", "u_1sigma_pct", "U_k2_pct", "note"])
        w.writerow(["정체압", "P0", "kPa", "%.2f" % m["P0_kPa"], "782.0", "%.2f" % ((m["P0_kPa"] / 782 - 1) * 100), "%.3f" % (u_P0 * 100), "%.3f" % (2 * u_P0 * 100), "정상 구간 평균"])
        w.writerow(["정체온도", "T0", "K", "%.2f" % T0, "300.0", "%.2f" % ((T0 / 300 - 1) * 100), "%.3f" % (u_T0 * 100), "%.3f" % (2 * u_T0 * 100), "정상 구간 평균"])
        w.writerow(["질량유량", "mdot", "kg/s", "%.4f" % mdot, "%.4f" % mdot_th, "%.2f" % ((mdot / mdot_th - 1) * 100), "%.3f" % (u_mdot * 100), "%.3f" % (2 * u_mdot * 100), "벤투리"])
        w.writerow(["추력", "F", "N", "%.2f" % F, "%.2f" % F_1D, "%.2f" % d_F, "%.3f" % (u_F * 100), "%.3f" % (2 * u_F * 100), "λ 0.983 적용 시 %.1f N" % (F_1D * lam)])
        w.writerow(["특성속도", "c*", "m/s", "%.1f" % cstar, "%.1f" % cstar_th, "%.2f" % d_cstar, "%.3f" % (u_cstar * 100), "%.3f" % (2 * u_cstar * 100), "P0 A*/mdot"])
        w.writerow(["추력계수", "C_F", "-", "%.4f" % CF, "%.4f" % CF_1D, "%.2f" % d_CF, "%.3f" % (u_CF * 100), "%.3f" % (2 * u_CF * 100), "F/(P0 A*)"])
        w.writerow(["비추력", "Isp", "s", "%.2f" % isp, "-", "-", "-", "-", "F/(mdot g0)"])
        w.writerow(["출구 마하수(면적)", "M_e", "-", "%.3f" % Me, "2.000", "%.2f" % ((Me / 2.0 - 1) * 100), "-", "-", "원추 15° 출구 반지름 12.99 mm"])
        w.writerow(["출구 마하수(슐리렌)", "M_mu", "-", "%.3f" % M_mu, "%.3f" % Me, "%.2f" % ((M_mu / Me - 1) * 100), "%.2f" % (dM_mu / M_mu * 100), "%.2f" % (2 * dM_mu / M_mu * 100), "μ 30.6° ± 0.4°"])
    print("wrote", out)


if __name__ == "__main__":
    main()
