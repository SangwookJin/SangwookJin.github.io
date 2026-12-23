#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cycle_turbofan.py — 16편 2장: 터보팬 사이클 — 바이패스비(BPR)·팬 압력비(FPR)·분리/혼합 배기
=============================================================================================

16편 · 2장 「터보팬(Turbofan) — 바이패스비(BPR)·팬 압력비(FPR)·분리 vs 혼합 배기」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 cycle_turbofan.py
출력:  cycle_turbofan_sweep.csv (같은 폴더) 와 대표점 요약 표

무엇을 푸나
-----------
  순항 조건(M 0.85, 11 km)에서 바이패스비 BPR(0 → 12)을 쓸어가며,
  각 BPR마다 TSFC(비연료소비율)가 최소가 되는 팬 압력비 FPR을 찾고,
  추력(단위 코어 공기유량당 F/ṁ_core), 코어·바이패스 추력 분담, 효율,
  분리 배기(separate) vs 혼합 배기(mixed)를 비교한다.
  BPR 0 은 팬이 없는 터보제트와 같아지므로 1장의 터보제트와 직접 이어진다.

사이클 (터보팬 2스트림, 코어 공기 1 kg/s 기준)
---------------------------------------------
  (1) 흡입구: T02 = T∞[1 + (γ_c−1)/2 M0²],  p02 = π_d p∞[1 + (γ_c−1)/2 M0²]^(γ_c/(γ_c−1))
      아음속 π_d = 0.98
  (2) 팬(전체 공기 통과): p013 = FPR · p02,
      T013 = T02 [1 + (FPR^((γ_c−1)/γ_c) − 1)/η_f],   w_fan = cp_c (T013 − T02)
  (3) 고압 압축기(코어만): OPR_core = OPR_total / FPR,
      p03 = OPR_core · p013,  T03 = T013 [1 + (OPR_core^((γ_c−1)/γ_c) − 1)/η_c],
      w_hpc = cp_c (T03 − T013)
  (4) 연소기: T04 = TIT,  p04 = π_b p03,  f = cp_h (T04 − T03)/(η_b h_PR)   [코어 공기 1 kg당]
  (5) 터빈: w_t = [w_hpc + (1 + BPR) w_fan] / η_m
      T05 = T04 − w_t/cp_h,  T05s = T04 − (T04−T05)/η_t,
      π_t = (T04/T05s)^(γ_h/(γ_h−1)),  p05 = p04/π_t
  (6a) 분리 배기(separate):
      코어 노즐: p07 = π_n p05,  T_e,c = T05 (p∞/p07)^((γ_h−1)/γ_h),
                 V_c = √(2 cp_h (T05 − T_e,c))
      바이패스 노즐: p07b = π_nb p013,  T_e,b = T013 (p∞/p07b)^((γ_c−1)/γ_c),
                     V_b = √(2 cp_c (T013 − T_e,b))
      (애프터버너 ON: 코어 흐름만 T_ab로 가열 — f_ab 추가, π_ab p05)
      F/ṁ_core = (1 + f + f_ab) V_c + BPR·V_b − (1 + BPR) V0
  (6b) 혼합 배기(mixed):
      두 흐름을 대기 정압까지 팽창시킨 속도 V_c,m·V_b,m로 운동량 보존 혼합
        V_mix = [(1+f) V_c,m + BPR·V_b,m] / (1 + f + BPR)
      혼합 가스 cp_mix = [(1+f) cp_h + BPR cp_c]/(1+f+BPR),  γ_mix = cp_mix/(cp_mix − R)
      혼합 전온도 T0_mix = [(1+f) cp_h T05 + BPR cp_c T013] / [(1+f) cp_h + BPR cp_c]
      혼합 후 총압력 p0_mix = π_mix · p∞ [1 + (γ_mix−1)/2 M_mix²]^(γ_mix/(γ_mix−1))
        (M_mix = V_mix/√(γ_mix R T_mix), T_mix = T0_mix − V_mix²/(2 cp_mix); π_mix = 0.98)
      공통 노즐: T_e = T0_mix (p∞/(π_n p0_mix))^((γ_mix−1)/γ_mix),
                 V_e = √(2 cp_mix (T0_mix − T_e))
      (혼합 애프터버너 ON: 혼합 흐름 전체를 T_ab로 가열 — 바이패스 공기까지 함께 탄다)
        f_ab = (1+f+BPR) cp_mix (T_ab − T0_mix)/(η_b h_PR),  p0_ab = π_ab p0_mix
      F/ṁ_core = (1 + f + f_ab + BPR) V_e − (1 + BPR) V0

  효율(코어 공기 1 kg/s당):
      KE = ½[(1+f+f_ab) V_c² + BPR V_b² − (1+BPR) V0²]   (분리) /
           ½[(1+f+f_ab+BPR) V_e² − (1+BPR) V0²]           (혼합)
      η_th = KE/(f_tot h_PR),  η_p = (F/ṁ_core) V0/KE,  η_o = (F/ṁ_core) V0/(f_tot h_PR)
      TSFC = f_tot · 3600 / (F/ṁ_core)   [kg/(N·h)],   Isp = (F/ṁ_core)/(f_tot g0) [s]

상수(대표 공학값, 인자로 바꿀 수 있다)
------------------------------------
  γ_c=1.40(cp_c=1004.7), γ_h=1.33(cp_h=1157.3) J/(kg·K), R=287.05 J/(kg·K), h_PR=43.0 MJ/kg
  η_f(팬)=0.88, η_c=0.88, η_t=0.90, η_b=0.98, η_m=0.99
  π_d=0.98(아음속), π_b=0.96, π_ab=0.95, π_n=π_nb=0.98, π_mix=0.98

한계
----
  * 각 스트림은 완전팽창 이상 노즐로 계산하고, 혼합 배기는 정압(대기압) 완전혼합 +
    총압 손실 π_mix 모델이다. 실제 혼합기는 길이·무게·압력 불일치 손실이 더 있다.
  * 냉각 공기 추출·팬 후 스태이터 손실·덕트 손실 등은 π·η로 뭉쳐 반영했다.
  * 대표 실례(F100·CFM56·LEAP급)의 BPR·OPR·TIT는 공개 제원 기반 근사값이다.
  * FPR 탐색 범위는 1.05~3.5다(저바이패스 3~4단 팬의 현실 상한). 모델에 팬 효율의
    FPR 의존성을 넣지 않아 BPR 0.5~1 부근에서는 최적 FPR이 상한 3.5에 닿는다.
"""

import csv
import math
import os

R = 287.05
G0 = 9.80665
GAMMA_C = 1.40
CP_C = GAMMA_C * R / (GAMMA_C - 1.0)
GAMMA_H = 1.33
CP_H = GAMMA_H * R / (GAMMA_H - 1.0)
H_PR = 43.0e6

ETA_F = 0.88      # 팬 효율
ETA_C = 0.88      # 고압 압축기 효율
ETA_T = 0.90      # 터빈 효율
ETA_B = 0.98      # 연소기 효율
ETA_M = 0.99      # 기계 효율
PI_D = 0.98       # 아음속 흡입구 총압력 회복률
PI_B = 0.96       # 연소기 총압력비
PI_AB = 0.95      # 애프터버너 총압력비
PI_N = 0.98       # 노즐 총압력비
PI_MIX = 0.98     # 혼합기 총압력 회복률
T_AB_DEFAULT = 2000.0

CRUISE_M0 = 0.85
CRUISE_H = 11000.0


def isa(h_m):
    """표준대기(ISA): 고도 h(m)의 정온도 T(K)·정압 p(Pa). 0~20 km."""
    h = float(h_m)
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    elif h <= 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (R * T))
    else:
        raise ValueError("ISA model valid for 0 <= h <= 20 km")
    return T, p


def cycle(M0=CRUISE_M0, h=CRUISE_H, BPR=5.0, FPR=1.6, OPR_total=30.0, TIT=1600.0,
          exhaust="separate", ab=False, T_ab=T_AB_DEFAULT,
          eta_f=ETA_F, eta_c=ETA_C, eta_t=ETA_T, eta_b=ETA_B, eta_m=ETA_M,
          pi_b=PI_B, pi_ab=PI_AB, pi_n=PI_N, pi_mix=PI_MIX, pi_d=PI_D):
    """터보팬 사이클 한 점. 반환: dict (코어 공기 1 kg/s 기준)."""
    if BPR < 0:
        raise ValueError("BPR must be >= 0")
    Ta, pa = isa(h)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d

    # 팬
    p013 = FPR * p02
    T013 = T02 + T02 * (FPR ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / eta_f
    w_fan = CP_C * (T013 - T02)

    # 고압 압축기
    OPR_core = OPR_total / FPR
    p03 = OPR_core * p013
    T03 = T013 + T013 * (OPR_core ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / eta_c
    w_hpc = CP_C * (T03 - T013)

    # 연소기
    T04 = TIT
    p04 = pi_b * p03
    f = CP_H * (T04 - T03) / (eta_b * H_PR)

    # 터빈
    w_t = (w_hpc + (1.0 + BPR) * w_fan) / eta_m
    T05 = T04 - w_t / CP_H
    T05s = T04 - (T04 - T05) / eta_t
    if T05s <= 0 or T05 <= T03:
        return dict(valid=False, M0=M0, h=h, BPR=BPR, FPR=FPR, TIT=TIT,
                    exhaust=exhaust, ab=int(bool(ab)), T_ab=(T_ab if ab else 0.0),
                    OPR_total=OPR_total, OPR_core=OPR_core,
                    F_per_mdot_core=0.0, TSFC=float("inf"), Isp=float("inf"),
                    eta_th=0.0, eta_p=0.0, eta_o=0.0, core_share=0.0,
                    V_core=0.0, V_bypass=0.0, f=0.0, f_ab=0.0,
                    T03=T03, T013=T013, T05=T05, p05=0.0)
    pi_t = (T04 / T05s) ** (GAMMA_H / (GAMMA_H - 1.0))
    p05 = p04 / pi_t

    f_ab = 0.0
    if exhaust == "mixed":
        # 대기 정압까지 팽창한 각 흐름의 속도
        Te_c0 = T05 * (pa / p05) ** ((GAMMA_H - 1.0) / GAMMA_H)
        Vc0 = math.sqrt(max(2.0 * CP_H * (T05 - Te_c0), 0.0))
        Te_b0 = T013 * (pa / p013) ** ((GAMMA_C - 1.0) / GAMMA_C)
        Vb0 = math.sqrt(max(2.0 * CP_C * (T013 - Te_b0), 0.0))
        m_c = 1.0 + f
        m_tot = m_c + BPR
        V_mix = (m_c * Vc0 + BPR * Vb0) / m_tot
        cp_mix = (m_c * CP_H + BPR * CP_C) / m_tot
        gam_mix = cp_mix / (cp_mix - R)
        T0_mix = (m_c * CP_H * T05 + BPR * CP_C * T013) / (m_c * CP_H + BPR * CP_C)
        Ts_mix = max(T0_mix - V_mix * V_mix / (2.0 * cp_mix), 1.0)
        M_mix = V_mix / math.sqrt(gam_mix * R * Ts_mix)
        p0_ideal = pa * (1.0 + 0.5 * (gam_mix - 1.0) * M_mix * M_mix) ** (gam_mix / (gam_mix - 1.0))
        p0_mix = pi_mix * p0_ideal
        T0_exit = T0_mix
        if ab:
            T0_exit = T_ab
            f_ab = m_tot * cp_mix * (T0_exit - T0_mix) / (eta_b * H_PR)
            p0_mix = pi_ab * p0_mix
        p0_exit = pi_n * p0_mix
        Te_mix = T0_exit * (pa / p0_exit) ** ((gam_mix - 1.0) / gam_mix)
        Ve_mix = math.sqrt(max(2.0 * cp_mix * (T0_exit - Te_mix), 0.0))
        mdot_e = m_tot + f_ab
        F = mdot_e * Ve_mix - (1.0 + BPR) * V0
        KE = 0.5 * (mdot_e * Ve_mix * Ve_mix - (1.0 + BPR) * V0 * V0)
        V_core = Ve_mix
        V_bypass = Ve_mix
        core_share = (1.0 + f + f_ab) / mdot_e   # 혼합 후에는 질량비로만 나눠진다
    else:
        # 분리 배기 — 코어
        T05c = T05
        p05c = p05
        if ab:
            T05c = T_ab
            f_ab = CP_H * (T05c - T05) / (eta_b * H_PR)
            p05c = pi_ab * p05
        p07c = pi_n * p05c
        Te_c = T05c * (pa / p07c) ** ((GAMMA_H - 1.0) / GAMMA_H)
        V_core = math.sqrt(max(2.0 * CP_H * (T05c - Te_c), 0.0))
        # 바이패스
        p07b = pi_n * p013
        Te_b = T013 * (pa / p07b) ** ((GAMMA_C - 1.0) / GAMMA_C)
        V_bypass = math.sqrt(max(2.0 * CP_C * (T013 - Te_b), 0.0))
        mdot_e = 1.0 + f + f_ab + BPR
        F_core = (1.0 + f + f_ab) * V_core - (1.0 + f + f_ab) * V0
        F_bypass = BPR * (V_bypass - V0)
        F = F_core + F_bypass
        KE = 0.5 * ((1.0 + f + f_ab) * V_core * V_core + BPR * V_bypass * V_bypass
                    - (1.0 + BPR) * V0 * V0)
        core_share = F_core / F if F != 0 else 0.0

    f_tot = f + f_ab
    TSFC = f_tot * 3600.0 / F if F > 0 else float("inf")
    Isp = F / (f_tot * G0) if f_tot > 0 else float("inf")
    eta_th = KE / (f_tot * H_PR) if f_tot > 0 else 0.0
    eta_p = F * V0 / KE if (KE > 0 and V0 > 0) else 0.0
    eta_o = F * V0 / (f_tot * H_PR) if f_tot > 0 else 0.0

    return dict(valid=True, M0=M0, h=h, BPR=BPR, FPR=FPR, TIT=TIT,
                exhaust=exhaust, ab=int(bool(ab)), T_ab=(T_ab if ab else 0.0),
                OPR_total=OPR_total, OPR_core=OPR_core,
                F_per_mdot_core=F, TSFC=TSFC, Isp=Isp,
                eta_th=eta_th, eta_p=eta_p, eta_o=eta_o, core_share=core_share,
                V_core=V_core, V_bypass=V_bypass, f=f, f_ab=f_ab,
                T03=T03, T013=T013, T05=T05, p05=p05)


def best_fpr(BPR, OPR_total=30.0, TIT=1600.0, exhaust="separate", M0=CRUISE_M0, h=CRUISE_H,
             fpr_min=1.05, fpr_max=3.5, step=0.01):
    """주어진 BPR에서 TSFC가 최소가 되는 FPR을 찾는다(거친 격자 탐색)."""
    if BPR <= 0:
        r = cycle(M0=M0, h=h, BPR=0.0, FPR=1.0, OPR_total=OPR_total, TIT=TIT, exhaust=exhaust)
        return 1.0, r
    best = None
    f = fpr_min
    while f <= fpr_max + 1e-9:
        r = cycle(M0=M0, h=h, BPR=BPR, FPR=f, OPR_total=OPR_total, TIT=TIT, exhaust=exhaust)
        if r["valid"] and r["F_per_mdot_core"] > 0 and r["TSFC"] > 0:
            if best is None or r["TSFC"] < best["TSFC"]:
                best = r
        f += step
    if best is None:
        r = cycle(M0=M0, h=h, BPR=BPR, FPR=1.0, OPR_total=OPR_total, TIT=TIT, exhaust=exhaust)
        return 1.0, r
    return best["FPR"], best


BPR_LIST = [0.0, 0.5, 0.8, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0]
FPR_CURVE_BPRS = [0.8, 2.0, 5.0, 8.0, 12.0]

# 대표 실례 (공개 제원 기반 근사값 — 2026-12 기준)
EXAMPLES = [
    # 이름, BPR, OPR_total, TIT[K], T_ab_K(0이면 AB 없음), 비고
    ("turbofan_lowBPR_F100like", 0.8, 25.0, 1600.0, 2000.0),
    ("turbofan_highBPR_CFM56like", 5.3, 32.8, 1600.0, 0.0),
    ("turbofan_highBPR_LEAPlike", 11.0, 40.0, 1900.0, 0.0),
]

FIELDS = ["group", "exhaust", "BPR", "FPR", "OPR_core", "OPR_total", "TIT_K", "AB", "T_ab_K",
          "f_total", "F_per_mdot_core_Ns_kg", "TSFC_kg_N_h", "Isp_s",
          "eta_th", "eta_p", "eta_o", "core_share", "V_core_m_s", "V_bypass_m_s",
          "T03_K", "T013_K", "T05_K", "valid"]


def row_of(group, r):
    return [group, r["exhaust"], "%.2f" % r["BPR"], "%.3f" % r["FPR"],
            "%.2f" % r["OPR_core"], "%.1f" % r["OPR_total"], "%.0f" % r["TIT"],
            str(r["ab"]), "%.0f" % r["T_ab"], "%.6f" % (r["f"] + r["f_ab"]),
            "%.2f" % r["F_per_mdot_core"], "%.5f" % r["TSFC"], "%.1f" % r["Isp"],
            "%.4f" % r["eta_th"], "%.4f" % r["eta_p"], "%.4f" % r["eta_o"],
            "%.4f" % r["core_share"], "%.1f" % r["V_core"], "%.1f" % r["V_bypass"],
            "%.1f" % r["T03"], "%.1f" % r["T013"], "%.1f" % r["T05"], str(int(r["valid"]))]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "cycle_turbofan_sweep.csv")
    rows = []

    # 1) BPR 스윕 (분리·혼합 각각 FPR 최적)
    opt_sep = {}
    opt_mix = {}
    for ex in ("separate", "mixed"):
        for BPR in BPR_LIST:
            fpr, r = best_fpr(BPR, exhaust=ex)
            (opt_sep if ex == "separate" else opt_mix)[BPR] = r
            rows.append(row_of("bpr_sweep_" + ("sep" if ex == "separate" else "mix"), r))

    # 2) FPR 곡선 (BPR별, 분리 배기) — 저바이패스는 탐색 상한 3.5까지
    for BPR in FPR_CURVE_BPRS:
        fpr_top = 3.5 if BPR <= 2.0 else 2.5
        fpr = 1.1
        while fpr <= fpr_top + 1e-9:
            r = cycle(BPR=BPR, FPR=fpr, exhaust="separate")
            rows.append(row_of("fpr_curve_sep", r))
            fpr += 0.1

    # 3) 대표 실례 (분리/혼합, AB 유무)
    ex_results = []
    for name, BPR, OPR_total, TIT, T_ab in EXAMPLES:
        fpr_opt, r_sep = best_fpr(BPR, OPR_total=OPR_total, TIT=TIT, exhaust="separate")
        r_sep = cycle(BPR=BPR, FPR=fpr_opt, OPR_total=OPR_total, TIT=TIT, exhaust="separate")
        rows.append(row_of("example_sep", r_sep))
        r_mix = cycle(BPR=BPR, FPR=fpr_opt, OPR_total=OPR_total, TIT=TIT, exhaust="mixed")
        rows.append(row_of("example_mix", r_mix))
        ex_results.append((name, r_sep, r_mix, fpr_opt))
        if T_ab > 0:
            # 코어만 재열(분리) vs 혼합 흐름 전체 재열(혼합)
            r_sep_ab = cycle(BPR=BPR, FPR=fpr_opt, OPR_total=OPR_total, TIT=TIT,
                             exhaust="separate", ab=True, T_ab=T_ab)
            r_mix_ab = cycle(BPR=BPR, FPR=fpr_opt, OPR_total=OPR_total, TIT=TIT,
                             exhaust="mixed", ab=True, T_ab=T_ab)
            rows.append(row_of("example_sep_ab", r_sep_ab))
            rows.append(row_of("example_mix_ab", r_mix_ab))
            ex_results.append((name + "_AB", r_sep_ab, r_mix_ab, fpr_opt))

    with open(out_path, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out_path, len(rows)))
    print()

    print("== BPR 스윕 (M 0.85, 11 km, OPR_total 30, TIT 1600 K, 분리 배기) ==")
    print("%5s %6s %6s | %8s %8s %6s %6s %6s %6s %6s" % (
        "BPR", "FPR*", "OPR_c", "F/ṁcore", "TSFC", "η_p", "η_o", "core%", "V_c", "V_b"))
    for BPR in BPR_LIST:
        r = opt_sep[BPR]
        print("%5.1f %6.2f %6.1f | %8.1f %8.4f %6.3f %6.3f %6.1f %6.0f %6.0f" % (
            BPR, r["FPR"], r["OPR_core"], r["F_per_mdot_core"], r["TSFC"],
            r["eta_p"], r["eta_o"], 100.0 * r["core_share"], r["V_core"], r["V_bypass"]))
    print()
    print("== 분리 vs 혼합 (최적 FPR, 드라이) ==")
    print("%5s | %10s %10s | %10s %10s" % ("BPR", "TSFC sep", "TSFC mix", "F/m sep", "F/m mix"))
    for BPR in BPR_LIST:
        a, b = opt_sep[BPR], opt_mix[BPR]
        print("%5.1f | %10.4f %10.4f | %10.1f %10.1f" % (
            BPR, a["TSFC"], b["TSFC"], a["F_per_mdot_core"], b["F_per_mdot_core"]))
    print()
    print("== 대표 실례 (근사) ==")
    for name, rs, rm, fpr in ex_results:
        print("%-30s FPR %.2f | sep TSFC %.4f F/ṁ %7.1f η_p %.3f η_o %.3f | mix TSFC %.4f F/ṁ %7.1f η_p %.3f η_o %.3f | core %4.1f%%" % (
            name, fpr, rs["TSFC"], rs["F_per_mdot_core"], rs["eta_p"], rs["eta_o"],
            rm["TSFC"], rm["F_per_mdot_core"], rm["eta_p"], rm["eta_o"], 100.0 * rs["core_share"]))
    print()
    print("== 대표 실례 AB 비교 (같은 T_ab 2000 K) ==")
    for name, rs, rm, fpr in ex_results:
        if name.endswith("_AB"):
            print("%-30s sep(core AB) F/ṁ %7.1f TSFC %.4f | mix(all AB) F/ṁ %7.1f TSFC %.4f" % (
                name, rs["F_per_mdot_core"], rs["TSFC"], rm["F_per_mdot_core"], rm["TSFC"]))
    print()
    print("== 최적 FPR 경향 (분리 배기): BPR 0→0.8→2→5→8→12 ==")
    for BPR in (0.0, 0.8, 2.0, 5.0, 8.0, 12.0):
        r = opt_sep[BPR]
        print("BPR %4.1f: FPR* %.2f, OPR_core %.1f, TSFC %.4f, η_o %.3f" % (
            BPR, r["FPR"], r["OPR_core"], r["TSFC"], r["eta_o"]))
    return rows


if __name__ == "__main__":
    main()
