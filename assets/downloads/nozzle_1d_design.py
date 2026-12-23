#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nozzle_1d_design.py — 20편 1장 「초음속 노즐 1차원 설계 계산」 스크립트
========================================================================

마하 2.0 콜드플로(cold-flow) 공기 라발 노즐의 1차원 등엔트로피 설계를 손으로
검산할 수 있게 전 과정을 계산한다. 표준 라이브러리만 쓴다.
    python3 nozzle_1d_design.py

설계 기준 (20편 1~3장 공통 예시)
--------------------------------
  작동 기체 : 공기(이상기체)  γ = 1.4,  R = 287.05 J/(kg·K),  cp = 1004.7 J/(kg·K)
  전압 P0   : 782 kPa (정체실 절대압)
  전온도 T0 : 300 K
  목 직경 D*: 20 mm  →  목 면적 A* = π D*²/4 = 314.16 mm²
  설계 마하 : M_e = 2.0
  설계 출구압: P_e = P0 / (1 + 0.2 M_e²)^3.5 = 99.95 kPa  (≈ 대기압 100 kPa, 완전팽창)

계산하는 것
-----------
1) 등엔트로피 관계 (전압·전온도 대비)
      T/T0 = 1 / (1 + (γ−1)/2 · M²)
      P/P0 = (T/T0)^(γ/(γ−1))
      ρ/ρ0 = (T/T0)^(1/(γ−1)),      ρ0 = P0/(R T0)
      a = √(γ R T),   V = M a
2) 면적비 (목 대비)
      A/A* = (1/M) · [ (2/(γ+1)) · (1 + (γ−1)/2 · M²) ]^((γ+1)/(2(γ−1)))
      D/D* = √(A/A*)          (원형 단면)
3) 목(임계) 상태 — M = 1
      T*/T0 = 2/(γ+1) = 0.8333,  P*/P0 = (2/(γ+1))^(γ/(γ−1)) = 0.5283,
      ρ*/ρ0 = (2/(γ+1))^(1/(γ−1)) = 0.6339,  V* = a* = √(γ R T*)
4) 질량유량
      ṁ = P0 A* / √T0 · √(γ/R) · (2/(γ+1))^((γ+1)/(2(γ−1)))
      (같은 값: ṁ = ρ* V* A*)
5) 추력·특성속도·추력계수
      F        = ṁ V_e + (P_e − P_a) A_e
      F_진공   = ṁ V_e + P_e A_e
      c*       = P0 A* / ṁ            (특성 속도, m/s)
      C_F      = F / (P0 A*),   C_F,진공 = F_진공 / (P0 A*)
6) 완전팽창·과팽창·부족팽창 판정
      설계 압력비 NPR_설계 = P0 / P_e,설계
      운전 압력비 NPR = P0 / P_a
        NPR == NPR_설계 → 완전팽창,  NPR < 설계 → 부족팽창(출구압 > 대기압)
        NPR > 설계 → 과팽창(출구압 < 대기압, 배기 쪽 충격파·박리 위험)
      목 질식 조건: P0/Pa > ((γ+1)/2)^(γ/(γ−1)) = 1.893
7) 마하 1.0~4.0 스윕 (0.1 간격) — P0·T0·D* 고정, 마하만 바꿔 목·출구 치수와
   질량유량·추력을 본다.  M < 2 에서는 출구압 > 대기압(부족팽창), M > 2 에서는
   출구압 < 대기압(과팽창). 과팽창 칸은 충격·박리가 없다는 1차원 등엔트로피 가정값.

한계
----
  · 1차원 등엔트로피(마찰·열전달·경계층·충격 없음) 가정. 실제 노즐은 경계층
    배제두께 δ* 때문에 유효 면적비가 1~2 % 커진다(2장).
  · 과팽창 운전에서는 노즐 안·밖에 경사충격파가 생겨 1차원 값과 달라진다(3장).
  · 공기 γ = 1.4 상수 가정(160~300 K 범위에서 실제 γ는 0.004 안팎 변한다).

출력 CSV (이 스크립트와 같은 폴더)
  · nozzle_1d_design_results.csv — case(design/sweep)·Mach·면적비·치수·상태량·
    질량유량·추력·c*·C_F·NPR·팽창 판정 (32행: 설계 1행 + 스윕 31행)
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

GAMMA = 1.4
R = 287.05            # J/(kg·K)
CP = GAMMA * R / (GAMMA - 1.0)   # 1004.7 J/(kg·K)
G0 = 9.80665

P0 = 782.0e3          # Pa
T0 = 300.0            # K
D_STAR = 20.0e-3      # m
PA = 100.0e3          # Pa — 설계 환경(대기) 절대압
M_DESIGN = 2.0


def area_ratio(M):
    """A/A* — 등엔트로피 1차원 면적비 (M ≥ 1 가지)."""
    return (1.0 / M) * ((2.0 / (GAMMA + 1.0)) * (1.0 + (GAMMA - 1.0) / 2.0 * M * M)) ** (
        (GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def temp_ratio(M):        # T/T0
    return 1.0 / (1.0 + (GAMMA - 1.0) / 2.0 * M * M)


def press_ratio(M):       # P/P0
    return temp_ratio(M) ** (GAMMA / (GAMMA - 1.0))


def dens_ratio(M):        # ρ/ρ0
    return temp_ratio(M) ** (1.0 / (GAMMA - 1.0))


def solve_state(M, p0=P0, t0=T0, pa=PA, d_star=D_STAR):
    """마하 M에서 노즐의 1차원 상태를 모두 계산한다."""
    A_star = math.pi * d_star ** 2 / 4.0
    ar = area_ratio(M)
    A_e = ar * A_star
    d_e = math.sqrt(4.0 * A_e / math.pi)
    tr = temp_ratio(M)
    pr = press_ratio(M)
    dr = dens_ratio(M)
    rho0 = p0 / (R * t0)
    T_e = t0 * tr
    p_e = p0 * pr
    rho_e = rho0 * dr
    a_e = math.sqrt(GAMMA * R * T_e)
    V_e = M * a_e
    # 목 상태
    T_s = t0 * 2.0 / (GAMMA + 1.0)
    p_s = p0 * (2.0 / (GAMMA + 1.0)) ** (GAMMA / (GAMMA - 1.0))
    rho_s = rho0 * (2.0 / (GAMMA + 1.0)) ** (1.0 / (GAMMA - 1.0))
    a_s = math.sqrt(GAMMA * R * T_s)
    mdot = rho_s * a_s * A_star
    F = mdot * V_e + (p_e - pa) * A_e
    F_vac = mdot * V_e + p_e * A_e
    c_star = p0 * A_star / mdot
    CF = F / (p0 * A_star)
    CF_vac = F_vac / (p0 * A_star)
    npr = p0 / pa
    npr_design = p0 / p_e
    if abs(p_e - pa) / pa < 0.002:
        regime = "완전팽창"
    elif p_e > pa:
        regime = "부족팽창"
    else:
        regime = "과팽창"
    return {
        "M": M, "A_over_Astar": ar, "A_star_mm2": A_star * 1e6, "A_e_mm2": A_e * 1e6,
        "D_star_mm": d_star * 1e3, "D_e_mm": d_e * 1e3, "T_e_K": T_e, "p_e_kPa": p_e / 1e3,
        "rho_e": rho_e, "a_e": a_e, "V_e": V_e, "mdot": mdot, "F_N": F, "F_vac_N": F_vac,
        "c_star": c_star, "CF": CF, "CF_vac": CF_vac, "NPR": npr, "NPR_design": npr_design,
        "T_s": T_s, "p_s_kPa": p_s / 1e3, "rho_s": rho_s, "a_s": a_s, "rho0": rho0,
        "regime": regime, "p0": p0, "t0": t0, "pa": pa,
    }


def critical_pressure_ratio():
    """목 질식이 시작되는 전압/배압 비 ((γ+1)/2)^(γ/(γ−1))."""
    return ((GAMMA + 1.0) / 2.0) ** (GAMMA / (GAMMA - 1.0))


def main():
    d = solve_state(M_DESIGN)
    print("=== 설계 기준: M_e %.1f, P0 %.0f kPa, T0 %.0f K, D* %.0f mm ===" %
          (M_DESIGN, P0 / 1e3, T0, D_STAR * 1e3))
    print("ρ0 %.3f kg/m³, A* %.2f mm²" % (d["rho0"], d["A_star_mm2"]))
    print("면적비 A/A* %.4f → A_e %.2f mm², D_e %.2f mm" % (d["A_over_Astar"], d["A_e_mm2"], d["D_e_mm"]))
    print("목: T* %.1f K, P* %.1f kPa, ρ* %.3f kg/m³, a* %.1f m/s" %
          (d["T_s"], d["p_s_kPa"], d["rho_s"], d["a_s"]))
    print("출구: T_e %.2f K, P_e %.2f kPa, ρ_e %.3f kg/m³, a_e %.1f m/s, V_e %.1f m/s" %
          (d["T_e_K"], d["p_e_kPa"], d["rho_e"], d["a_e"], d["V_e"]))
    print("질량유량 %.4f kg/s, 추력 %.1f N (진공 %.1f N)" % (d["mdot"], d["F_N"], d["F_vac_N"]))
    print("c* %.1f m/s, C_F %.4f (진공 %.4f), Isp(등가) %.1f s" %
          (d["c_star"], d["CF"], d["CF_vac"], d["F_N"] / (d["mdot"] * G0)))
    print("설계 압력비 NPR %.3f, 운전 NPR %.1f (%s), 질식 한계 %.3f" %
          (d["NPR_design"], d["NPR"], d["regime"], critical_pressure_ratio()))
    print("과팽창: P0/Pa > %.3f, 부족팽창: P0/Pa < %.3f" % (d["NPR_design"], d["NPR_design"]))

    rows = []
    rows.append(["design", M_DESIGN, d["A_over_Astar"], d["D_e_mm"], d["A_e_mm2"],
                 d["p_e_kPa"], d["T_e_K"], d["rho_e"], d["a_e"], d["V_e"], d["mdot"],
                 d["F_N"], d["F_vac_N"], d["c_star"], d["CF"], d["CF_vac"], d["NPR"], d["regime"]])
    M = 1.0
    while M <= 4.0 + 1e-9:
        s = solve_state(round(M, 1))
        rows.append(["sweep", s["M"], s["A_over_Astar"], s["D_e_mm"], s["A_e_mm2"],
                     s["p_e_kPa"], s["T_e_K"], s["rho_e"], s["a_e"], s["V_e"], s["mdot"],
                     s["F_N"], s["F_vac_N"], s["c_star"], s["CF"], s["CF_vac"], s["NPR"], s["regime"]])
        M += 0.1

    out = os.path.join(HERE, "nozzle_1d_design_results.csv")
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["case", "Mach", "A_over_Astar", "D_e_mm", "A_e_mm2", "p_e_kPa", "T_e_K",
                    "rho_e_kg_m3", "a_e_m_s", "V_e_m_s", "mdot_kg_s", "F_N", "F_vac_N",
                    "c_star_m_s", "C_F", "C_F_vac", "P0_over_Pa", "expansion_regime"])
        for r in rows:
            w.writerow([r[0], round(r[1], 2), round(r[2], 4), round(r[3], 3), round(r[4], 2),
                        round(r[5], 2), round(r[6], 2), round(r[7], 4), round(r[8], 2),
                        round(r[9], 2), round(r[10], 4), round(r[11], 2), round(r[12], 2),
                        round(r[13], 1), round(r[14], 4), round(r[15], 4), round(r[16], 2), r[17]])
    print("CSV 작성: nozzle_1d_design_results.csv (%d행)" % len(rows))
    for s in (solve_state(1.5), solve_state(3.0)):
        print("  M %.1f: A/A* %.4f, D_e %.2f mm, p_e %.2f kPa, V_e %.1f m/s, F %.1f N (%s)" %
              (s["M"], s["A_over_Astar"], s["D_e_mm"], s["p_e_kPa"], s["V_e"], s["F_N"], s["regime"]))


if __name__ == "__main__":
    main()
