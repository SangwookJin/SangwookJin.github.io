#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cycle_ram_scram.py — 16편 5장: 램제트·스크램제트 — 흡입구 회복률·레일리 열부가·열적 폐색
==============================================================================================

16편 · 5장 「램제트·스크램제트 — 브레이튼의 날개 없는 변형」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 cycle_ram_scram.py
출력:  cycle_ram_scram_sweep.csv (같은 폴더) 와 대표점 요약 표

무엇을 푸나
-----------
  압축기도 터빈도 없이, 속도로 들어온 공기의 운동에너지를 스스로 압축으로 바꾸는 엔진이다.
  비행 마하수 M 1.5~8.0, 고도 25 km 에서 1차원 사이클을 계산한다.

  (1) 흡입구 회복률 (MIL-E-5007D 형 경험식)
        π_d = 0.98 (M ≤ 1)
        π_d = max[ 1 − 0.075 (M − 1)^1.35 , 0.05 ]  (M > 1)
      비교용으로 '정상충격파 하나만 썼을 때'의 회복률도 계산한다.
        π_d,NS(M) = [ (γ+1)M² / ((γ−1)M²+2) ]^(γ/(γ−1)) · [ (γ+1)/(2γM²−(γ−1)) ]^(1/(γ−1))
      전온도 T_t2 = T∞ (1 + (γ_c−1)/2 M²), 전압력 p_t2 = π_d p∞ (1 + (γ_c−1)/2 M²)^(γ_c/(γ_c−1)).

  (2) 연소기 입구 마하수 Mc
        램 모드(아음속 연소):   Mc = 0.25   — 디퓨저가 유동을 아음속까지 감속한다.
        스크램 모드(초음속 연소): Mc = 0.55 M  — 격리부가 속도를 일부만 줄이고 초음속으로 태운다.
        (M 4 이상에서만 스크램으로 성립. 램 모드는 실무 한계 M 5.4 — T_t2 ≈ 1,500 K — 까지 본다.)
        전온도 T_t2 = 1,300 K 는 M 5.0, 1,500 K 는 M 5.4, 1,600 K 는 M 5.65다.

  (3) 레일리 열부가 (등단면, 일정 γ_h = 1.30, cp_h = 1,243.9 J/(kg·K))
      등단면 덕트에서 열을 더하면 전온도는 오르고 전압력은 준다.
        T0/T0* = [ 2(γ+1)M² / (1+γM²)² ] · [ 1 + (γ−1)/2 M² ]
        p0/p0* = [ (1+γ)/(1+γM²) ] · [ 2(1+(γ−1)/2 M²)/(γ+1) ]^(γ/(γ−1))
      ('*' 는 M = 1 인 목 상태.) 연소기 입구 Mc 에서 T0(Mc)/T0* 를 읽으면, M = 1 로 조여지기 전까지
      넣을 수 있는 최대 전온도는  T_t3,choke = T_t2 / [T0(Mc)/T0*]  이다(열적 폐색 한계).
      이를 넘기면 열을 더 넣을 수 없다 — λ-충격파·언스타트의 1차원 표현이다.
  (4) 연료와 온도 상한
        연료 f (연료-공기 질량비):  JP-7 f_st = 0.0675 · CH4 0.0580 · H2 0.0293 (화학양론)
        ΔT_t = f η_b h_PR / ((1+f) cp_h),  η_b = 0.90
        챔버 전온도 상한 T_cap = 2,800 K (재생냉각 금속 벽·연소 안정 대표값)
        각 점에서 연료는 'φ ≤ 1, T_t3 ≤ T_cap, T_t3 ≤ T_t3,choke' 세 상한 중 가장 낮은 데서 멈춘다.
        열적 폐색이 먼저 걸리면 choked = 1 로 표시한다(온도 상한만 걸리면 choked = 0).
  (5) 추력·비추력
        노즐을 주위 압력 p∞ 까지 등엔트로피 팽창(노즐 효율 η_n = 0.95):
          T_e = T_t3 (p∞/p_t3)^((γ_h−1)/γ_h),  V_e = η_n √[ 2 cp_h (T_t3 − T_e) ]
        F (흡입 공기 1 kg/s 당) = (1+f) V_e − V0,   TSFC = f·3600/F,   Isp = F/(f g0).

  (6) 스윕
        · inlet       : M 1.5~8.0 — π_d(MIL) · 정상충격파 회복률 · T_t2 · p_t2
        · mach_sweep  : M 1.5~8.0 (0.25 간격), 25 km, JP-7 — 램·스크램 두 모드의 f·F·TSFC·Isp·π_b
                        (+ 열적 폐색 한계 T_t3,choke, 실무 창 feasible)
        · fuel_compare: M 2~7.5, 25 km — JP-7·CH4·H2 세 연료의 램/스크램 Isp
        · altitude    : M 5.1, 15~30 km — 스크램·램의 고도 영향 (4편 11장 X-51A 18.3 km 와 견주기)

한계
----
  * 이상 1D 사이클 상한이다 — 마찰·혼합 제한·유한 화학반응·해리·벽면 열손실이 없다.
    실제 스크램제트(X-51A 등)의 순추력·Isp 는 이 상한의 40~70 % 수준이다(4편 10·11장 참고).
  * 비열은 일정(γ_h = 1.30), 연료 질량 추가에 따른 조성 변화·비열 변화는 ΔT 식에만 반영했다.
  * 램 모드 실무 한계 M 5.4 는 대표 경험값(T_t2 ≈ 1,500 K)이다 — 모델이 정한 물리 상한이 아니다.
  * 고도는 이상 사이클의 Isp 에 영향을 주지 않는다(완전팽창 가정). 그래서 흡입 공기 1 m² 당 추력
    F_A = F · ρ∞ V0 [kN/m²] 를 함께 출력해 고도에 따른 '크기' 변화를 보인다.
  * 노즐은 완전팽창(출구 정압 = p∞)을 가정했다. 고정 면적비 노즐의 과팽창·부족팽창은 넣지 않았다.
"""

import csv
import math
import os

R = 287.05
G0 = 9.80665
GAMMA_C = 1.40
CP_C = GAMMA_C * R / (GAMMA_C - 1.0)
GAMMA_H = 1.30
CP_H = GAMMA_H * R / (GAMMA_H - 1.0)

ETA_B = 0.90
ETA_N = 0.95
T_CAP = 2800.0          # 챔버 전온도 상한, K
RAM_MC = 0.25
SCRAM_MC_FACTOR = 0.55  # Mc = 0.55 M
RAM_M_MAX = 5.4         # 램 모드 실무 한계 마하수 (T_t2 ≈ 1,500 K, 문헌의 M 5~6 구간 안)
SCRAM_M_MIN = 4.0       # 스크램 모드 실무 하한
ALT_KM = 25.0           # 기본 순항 고도

FUELS = [
    dict(key="JP-7", name="JP-7", h_pr=43.1e6, f_st=0.0675),
    dict(key="CH4", name="CH4", h_pr=50.0e6, f_st=0.0580),
    dict(key="H2", name="H2", h_pr=120.0e6, f_st=0.0293),
]


def isa(h_m):
    """표준대기 ISA: 고도 h(m)의 정온도 T(K)·정압 p(Pa). 0~32 km."""
    h = float(h_m)
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    elif h <= 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (R * T))
    else:
        T = 216.65
        p = 5474.89 * math.exp(-G0 * (h - 20000.0) / (R * T))
    return T, p


def intake_recovery(M):
    """MIL-E-5007D 형 흡입구 총압력 회복률."""
    if M <= 1.0:
        return 0.98
    return max(1.0 - 0.075 * (M - 1.0) ** 1.35, 0.05)


def normal_shock_recovery(M, gamma=GAMMA_C):
    """정상충격파 하나만 통과했을 때의 총압력비 (비교용)."""
    if M <= 1.0:
        return 1.0
    return ((gamma + 1.0) * M * M / ((gamma - 1.0) * M * M + 2.0)) ** (gamma / (gamma - 1.0)) * \
           ((gamma + 1.0) / (2.0 * gamma * M * M - (gamma - 1.0))) ** (1.0 / (gamma - 1.0))


def rayleigh_T0_ratio(M, gamma):
    """레일리 유동 T0/T0* (M=1 에서 1)."""
    return 2.0 * (gamma + 1.0) * M * M * (1.0 + 0.5 * (gamma - 1.0) * M * M) / (1.0 + gamma * M * M) ** 2


def rayleigh_p0_ratio(M, gamma):
    """레일리 유동 p0/p0* (M=1 에서 1)."""
    return ((1.0 + gamma) / (1.0 + gamma * M * M)) * \
           (2.0 * (1.0 + 0.5 * (gamma - 1.0) * M * M) / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


def rayleigh_M3(mc, target_T0_ratio, gamma):
    """T0(M3)/T0* = target 이 되는 M3 를 같은 가지(아음속/초음속)에서 이분법으로 찾는다."""
    if target_T0_ratio >= 1.0 - 1e-12:
        return 1.0
    if mc < 1.0:
        lo, hi = mc, 1.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if rayleigh_T0_ratio(mid, gamma) < target_T0_ratio:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    else:
        lo, hi = 1.0, mc
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if rayleigh_T0_ratio(mid, gamma) > target_T0_ratio:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)


def f_for_dT(dT, fuel):
    """전온도 ΔT 를 내는 연료-공기비 f: ΔT = f η_b h_PR / ((1+f) cp_h)."""
    if dT <= 0.0:
        return 0.0
    q = CP_H * dT  # J per kg mixture
    denom = ETA_B * fuel["h_pr"] - q
    if denom <= 0.0:
        return float("inf")
    return q / denom


def dT_for_f(f, fuel):
    return f * ETA_B * fuel["h_pr"] / ((1.0 + f) * CP_H)


def cycle_point(M0, h_m, mode, fuel, phi_max=1.0, T_cap=T_CAP, eta_n=ETA_N):
    """램/스크램 1점. phi 상한·T_cap·열적 폐색 중 가장 낮은 곳에서 멈춘다."""
    Ta, pa = isa(h_m)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    Tt2 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    pi_d = intake_recovery(M0)
    pt2 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d

    if mode == "ram":
        mc = RAM_MC
    else:
        mc = max(SCRAM_MC_FACTOR * M0, 1.05)

    T0r_in = rayleigh_T0_ratio(mc, GAMMA_H)
    # 열적 폐색 한계 전온도 (Mc 에서 M=1 까지 더할 수 있는 몫)
    Tt3_choke = Tt2 / T0r_in if T0r_in > 0 else float("inf")

    # 연료 상한: φ ≤ phi_max, T_t3 ≤ T_cap, T_t3 ≤ Tt3_choke
    f_stoich = phi_max * fuel["f_st"]
    dT_stoich = dT_for_f(f_stoich, fuel)
    dT_cap = T_cap - Tt2
    dT_choke = Tt3_choke - Tt2
    dT = min(dT_stoich, dT_cap, dT_choke)
    choked = 0
    if dT <= 0.0:
        f = 0.0
        Tt3 = Tt2
        valid = 0
    else:
        f = f_for_dT(dT, fuel)
        Tt3 = Tt2 + dT_for_f(f, fuel)
        valid = 1
        if abs(dT - dT_choke) < 1e-6 and dT_choke < dT_cap and dT_choke <= dT_stoich:
            choked = 1   # 열적 폐색(레이리 목)이 먼저 걸린 경우만 choked = 1

    target = T0r_in * Tt3 / Tt2
    M3 = rayleigh_M3(mc, target, GAMMA_H)
    pi_b = rayleigh_p0_ratio(M3, GAMMA_H) / rayleigh_p0_ratio(mc, GAMMA_H)
    pt3 = pt2 * pi_b

    if pt3 > pa:
        Te = Tt3 * (pa / pt3) ** ((GAMMA_H - 1.0) / GAMMA_H)
        Ve = eta_n * math.sqrt(max(2.0 * CP_H * (Tt3 - Te), 0.0))
    else:
        Te = Tt3
        Ve = 0.0
    F = (1.0 + f) * Ve - V0
    TSFC = f * 3600.0 / F if (F > 0 and f > 0) else float("nan")
    Isp = F / (f * G0) if f > 0 else float("nan")
    phi = f / fuel["f_st"]

    feasible = 1
    if mode == "ram" and M0 > RAM_M_MAX:
        feasible = 0
    if mode == "scram" and M0 < SCRAM_M_MIN:
        feasible = 0
    if F <= 0:
        feasible = 0

    rho = pa / (R * Ta)
    F_area = F * rho * V0 / 1000.0   # kN per m² capture area
    return dict(M0=M0, h_m=h_m, mode=mode, fuel=fuel["key"], Ta=Ta, pa=pa, V0=V0, F_area=F_area,
                Tt2=Tt2, pt2=pt2, pi_d=pi_d, mc=mc, Tt3=Tt3, Tt3_choke=Tt3_choke,
                pi_b=pi_b, pi_tot=pi_d * pi_b, M3=M3, Te=Te, Ve=Ve, f=f, phi=phi,
                F=F, TSFC=TSFC, Isp=Isp, choked=choked, feasible=feasible, valid=valid)


FIELDS = ["group", "mode", "mach", "altitude_km", "fuel", "Mc", "pi_d", "pi_normal_shock",
          "Tt2_K", "pt2_kPa", "Tt3_K", "Tt3_choke_K", "Tt3_cap_K", "M3", "phi", "f",
          "F_N_per_kgs", "TSFC_kg_N_h", "Isp_s", "pi_b", "pi_tot", "Ve_m_s",
          "choked", "feasible", "valid", "F_per_m2_kN"]


def row_of(group, r, pi_ns=""):
    return [group, r["mode"], "%.3f" % r["M0"], "%.1f" % (r["h_m"] / 1000.0), r["fuel"],
            "%.3f" % r["mc"], "%.4f" % r["pi_d"],
            ("%.4f" % pi_ns) if pi_ns != "" else "",
            "%.1f" % r["Tt2"], "%.2f" % (r["pt2"] / 1000.0), "%.1f" % r["Tt3"],
            "%.1f" % r["Tt3_choke"] if r["Tt3_choke"] < 1e6 else "", "%.0f" % T_CAP,
            "%.3f" % r["M3"], "%.4f" % r["phi"], "%.6f" % r["f"],
            "%.2f" % r["F"], ("%.5f" % r["TSFC"]) if r["TSFC"] == r["TSFC"] else "",
            ("%.1f" % r["Isp"]) if r["Isp"] == r["Isp"] else "",
            "%.4f" % r["pi_b"], "%.4f" % r["pi_tot"], "%.2f" % r["Ve"],
            str(r["choked"]), str(r["feasible"]), str(r["valid"]), "%.2f" % r["F_area"]]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "cycle_ram_scram_sweep.csv")
    rows = []
    jp7 = FUELS[0]
    h = ALT_KM * 1000.0

    # 1) inlet 그룹: M 1.5~8.0 (0.25)
    for i in range(27):
        M = 1.5 + 0.25 * i
        Ta, pa = isa(h)
        Tt2 = Ta * (1.0 + 0.2 * M * M)
        pi_d = intake_recovery(M)
        pt2 = pa * (1.0 + 0.2 * M * M) ** 3.5 * pi_d
        r = cycle_point(M, h, "ram", jp7)
        rows.append(row_of("inlet", r, normal_shock_recovery(M)))

    # 2) mach_sweep: 램·스크램 두 모드 × M 1.5~8.0, JP-7
    for i in range(27):
        M = 1.5 + 0.25 * i
        for mode in ("ram", "scram"):
            r = cycle_point(M, h, mode, jp7)
            rows.append(row_of("mach_sweep", r))

    # 3) fuel_compare: M 2~7.5, 세 연료 × 두 모드
    for M in (2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5):
        for mode in ("ram", "scram"):
            for fu in FUELS:
                r = cycle_point(M, h, mode, fu)
                rows.append(row_of("fuel_compare", r))

    # 4) altitude: M 5.1, 15~30 km (2.5 km 간격)
    for i in range(7):
        alt = 15.0 + 2.5 * i
        for mode in ("ram", "scram"):
            r = cycle_point(5.1, alt * 1000.0, mode, jp7)
            rows.append(row_of("altitude", r))

    with open(out, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out, len(rows)))
    print()

    print("== 흡입구 회복률과 전온도 (25 km) ==")
    print("%5s %7s %7s %7s %8s %9s" % ("M", "pi_d", "pi_NS", "비", "Tt2[K]", "pt2[kPa]"))
    for M in (2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0):
        Ta, pa = isa(h)
        Tt2 = Ta * (1.0 + 0.2 * M * M)
        pd = intake_recovery(M)
        pt2 = pa * (1.0 + 0.2 * M * M) ** 3.5 * pd
        pns = normal_shock_recovery(M)
        print("%5.1f %7.4f %7.4f %7.2f %8.0f %9.1f" % (M, pd, pns, pd / pns, Tt2, pt2 / 1000.0))
    print()

    print("== M 스윕 (25 km, JP-7) — 램 vs 스크램 ==")
    print("%4s | %5s %6s %6s %6s %6s %5s %5s | %5s %6s %6s %6s %6s %5s %5s" % (
        "M", "Mc", "Tt2", "Tt3", "phi", "Isp", "pi_b", "feas",
        "Mc", "Tt2", "Tt3", "phi", "Isp", "pi_b", "feas"))
    for M in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0):
        rr = cycle_point(M, h, "ram", jp7)
        rs = cycle_point(M, h, "scram", jp7)
        def fmt(r):
            return "%5.2f %6.0f %6.0f %6.3f %6.0f %5.3f %5d" % (
                r["mc"], r["Tt2"], r["Tt3"], r["phi"], r["Isp"] if r["Isp"] == r["Isp"] else 0.0,
                r["pi_b"], r["feasible"])
        print("%4.1f | %s | %s" % (M, fmt(rr), fmt(rs)))
    print()

    print("== 연료 3종 Isp (25 km, 상한까지) ==")
    print("%4s %4s | %8s %8s %8s | %8s %8s %8s" % (
        "M", "mode", "JP-7", "CH4", "H2", "phi_J", "phi_C", "phi_H"))
    for M in (2.0, 3.0, 4.0, 5.0, 5.5, 6.0, 7.0):
        for mode in ("ram", "scram"):
            vals = [cycle_point(M, h, mode, fu) for fu in FUELS]
            print("%4.1f %4s | %8.0f %8.0f %8.0f | %8.3f %8.3f %8.3f" % (
                M, mode, vals[0]["Isp"] if vals[0]["Isp"] == vals[0]["Isp"] else 0.0,
                vals[1]["Isp"] if vals[1]["Isp"] == vals[1]["Isp"] else 0.0,
                vals[2]["Isp"] if vals[2]["Isp"] == vals[2]["Isp"] else 0.0,
                vals[0]["phi"], vals[1]["phi"], vals[2]["phi"]))
    print()

    print("== 고도 영향 (M 5.1, JP-7) ==")
    for i in range(7):
        alt = 15.0 + 2.5 * i
        rr = cycle_point(5.1, alt * 1000.0, "ram", jp7)
        rs = cycle_point(5.1, alt * 1000.0, "scram", jp7)
        print("%5.1f km | ram Isp %6.0f F %6.1f F_A %6.1f phi %.3f choked %d | scram Isp %6.0f F %6.1f F_A %6.1f phi %.3f choked %d" % (
            alt, rr["Isp"], rr["F"], rr["F_area"], rr["phi"], rr["choked"],
            rs["Isp"], rs["F"], rs["F_area"], rs["phi"], rs["choked"]))
    return rows


if __name__ == "__main__":
    main()
