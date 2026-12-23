#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cycle_combined.py — 16편 6장: 복합엔진 사이클 — TBCC · RBCC · 예냉각 터보로켓(SABRE 개념)
================================================================================================

16편 · 6장 「복합엔진 사이클 (TBCC·RBCC·예냉각 SABRE)」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 cycle_combined.py
출력:  cycle_combined_sweep.csv (같은 폴더) 와 대표점 요약 표

무엇을 푸나
-----------
  한 엔진으로 마하 0에서 마하 8까지 가려면 속도 영역마다 다른 사이클을 켜고 끈다.
  같은 상승 궤적(표준대기 ISA: M 0→0.8 에서 0→11 km, 0.8~2 에서 11 km, 2~4 에서 11→25 km,
  4 이상 25 km) 위에서 세 가지 복합엔진의 1차원 성능을 계산한다.

  1) TBCC (터보제트 기반 복합 사이클)
     · 터보제트 모드: 1장과 같은 식(OPR·TIT·애프터버너). 단, 압축기 출구 온도 T03 이
       재료 한계 T03_LIMIT = 1,100 K 를 넘지 않도록 OPR 을 낮춘다
         OPR_max = [ 1 + ((T03_LIMIT/T02) − 1) η_c ]^(γ_c/(γ_c−1)),  OPR = min(15, OPR_max)
       OPR 이 2 아래로 내려가거나 T03 한계를 넘으면 터보제트 모드는 끝난다(M 3 부근).
     · 램/스크램 모드: 5장과 같은 레일리 열부가 식(흡입구 MIL-E-5007D, T_cap 2,800 K,
       θ·f 한계). 낮은 마하에서의 불완전 연소를 대표 곡선으로 반영했다:
         η_b(M) = 0.90 · clamp((M − 1.5)/1.5, 0.05, 1)^0.8   (M 2 → 0.42, M 2.5 → 0.72, M 3 → 1)
     · 천이 손실: 가변 흡입구·모드 전환의 설치 손실을 대표 곡선으로 얹는다(모든 TBCC 모드).
         η_tr(M) = 1 − 0.12 · exp[ −((M − 3.1)/0.35)² ]   (M 3.1 에서 최대 12 %)
     · TBCC 포락선: 각 마하에서 '단위 공기유량당 추력 F'가 가장 큰 유효 모드를 고른다.
       터보제트가 끝나고 램/스크램이 아직 약한 M 2.5~3.5 에서 추력이 움푹 꺼진다 — 추력 골짜기(pinch).
  2) RBCC (로켓 기반 복합 사이클) — 4모드
     · 이젝터 로켓 모드(M 0~2.5): 로켓 1차 유동이 공기를 끌어들여 함께 내보낸다.
       대표 모델 Isp(M) = 330 + 110 M  [s]  (정지 330 s → M 2.5 605 s)
     · 램 모드(M 2.0~5.4) · 스크램 모드(M 4.0~8.0): TBCC 와 같은 레일리 사이클(JP-7).
     · 로켓 모드(M 7.0 이상): 공기 흡입을 닫고 LOX/RP-1 로켓 — Isp 340 s.
  3) 예냉각 터보로켓(SABRE 개념)
     · 흡입 공기를 예냉각기로 T_pc = 160 K 까지 식혀 압축기 입구 온도를 '되돌린다'
       (M ≥ 2.0 에서 T02 > T_pc 이면 T02_eff = T_pc). 수소 연료(h_PR = 120 MJ/kg), OPR 15,
       TIT 1,800 K, 애프터버너 없음. M 0~5.4 공기흡입, M 5.4 이상은 LOX/LH2 로켓 모드(450 s).
     · 비교용으로 '예냉각 없음' 행(OPR 15 고정, T03 그대로)도 출력 — M 3 에서 T03 이 한계를 넘는다.
  4) CSV 그룹
     · tbcc_turbojet / tbcc_ram / tbcc_scram / tbcc_envelope
     · rbcc_ejector / rbcc_ram / rbcc_scram / rbcc_rocket / rbcc_envelope
     · sabre_airbreathing / sabre_rocket / sabre_no_precool
     · compare — 세 복합엔진의 모드별 포락선 Isp·F (7장 통합 비교가 읽어 간다)

한계
----
  * 이벽터 모드·연소효율 램프·전환 스케줄은 문헌 경향을 단순화한 '대표 모델'이다(본문 표 6-1).
  * 이상 1D 사이클 상한이며 마찰·혼합·해리·열손실이 없다(5장과 같은 한계).
  * 터보제트 모드의 T03 한계 1,100 K, SABRE 예냉각 160 K, RBCC 로켓 Isp 340 s 는 대표값이다.
  * 추력 F 는 단위 공기유량당(N/(kg/s))이고, F_per_m2 는 흡입 면적 1 m² 당 kN 이다.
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

# 터보제트 상수 (1장과 같은 값)
ETA_C = 0.88
ETA_T = 0.90
ETA_B_JT = 0.98
ETA_M = 0.99
PI_B = 0.96
PI_AB = 0.95
PI_N = 0.98
H_PR_JET = 43.0e6

# 램/스크램 상수 (5장과 같은 값)
GAMMA_HOT = 1.30
CP_HOT = GAMMA_HOT * R / (GAMMA_HOT - 1.0)
ETA_B_RAM = 0.90
ETA_N_RAM = 0.95
T_CAP = 2800.0
RAM_MC = 0.25
SCRAM_MC_FACTOR = 0.55
RAM_M_MAX = 5.4
SCRAM_M_MIN = 4.0

T03_LIMIT = 1100.0      # 터보제트 압축기 출구 온도 한계, K
OPR_TJ = 15.0
TIT_TJ = 1800.0
T_AB_TJ = 2200.0

# SABRE 개념
T_PRECOOL = 160.0       # 예냉각기 출구 공기 온도, K
H_PR_H2 = 120.0e6
TIT_SABRE = 1800.0
OPR_SABRE = 15.0
SABRE_M_MAX = 5.4
SABRE_ROCKET_ISP = 450.0

RBCC_ROCKET_ISP = 340.0
RBCC_M_ROCKET_MIN = 7.0

FUEL_JP7 = dict(key="JP-7", h_pr=43.1e6, f_st=0.0675)
FUEL_H2 = dict(key="H2", h_pr=H_PR_H2, f_st=0.0293)


def isa(h_m):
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


def corridor_alt_km(M):
    """대표 상승 궤적: M 0→0.8 에서 0→11 km, 0.8~2 에서 11 km, 2~4 에서 11→25 km, 4 이상 25 km."""
    if M <= 0.8:
        return 11.0 * (M / 0.8)
    if M <= 2.0:
        return 11.0
    if M <= 4.0:
        return 11.0 + (25.0 - 11.0) * (M - 2.0) / 2.0
    return 25.0


def intake_recovery(M):
    if M <= 1.0:
        return 0.98
    return max(1.0 - 0.075 * (M - 1.0) ** 1.35, 0.05)


def ramp_eta(M):
    """낮은 마하의 불완전 연소 대표 곡선 (M 3 이상에서 1)."""
    r = max(0.05, min(1.0, (M - 1.5) / 1.5))
    return r ** 0.8


def transition_eta(M):
    """TBCC 천이 구간(M 2.4~3.8) 가변 흡입구·모드 전환 설치 손실의 대표 모델.
    M 3.1 에서 12 % 최대 손실, 폭 0.35 마하 — 문헌의 '추력 골짜기'를 만든다."""
    return 1.0 - 0.12 * math.exp(-((M - 3.1) / 0.35) ** 2)


# ------------------------------------------------------------------ 터보제트(예냉각 포함)
def turbojet_point(M0, h_m, OPR=OPR_TJ, TIT=TIT_TJ, ab=False, T_ab=T_AB_TJ,
                   fuel_h=H_PR_JET, T_precool=None, opr_ceiling=None):
    Ta, pa = isa(h_m)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02_ram = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    pi_d = intake_recovery(M0)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d
    T02 = T02_ram
    precooled = 0
    if T_precool is not None and T02_ram > T_precool:
        T02 = T_precool
        precooled = 1

    if opr_ceiling is not None:
        if T02 < T03_LIMIT:
            opr_max = (1.0 + ((T03_LIMIT / T02) - 1.0) * ETA_C) ** (GAMMA_C / (GAMMA_C - 1.0))
        else:
            opr_max = 1.0
        OPR = min(OPR, opr_max)

    p03 = OPR * p02
    T03s = T02 * OPR ** ((GAMMA_C - 1.0) / GAMMA_C)
    T03 = T02 + (T03s - T02) / ETA_C
    w_c = CP_C * (T03 - T02)
    T04 = TIT
    p04 = PI_B * p03
    f = CP_HOT * (T04 - T03) / (ETA_B_JT * fuel_h) if T04 > T03 else 0.0
    w_t = w_c / ETA_M
    T05 = T04 - w_t / CP_HOT
    valid = (T05 > T03 + 1.0) and (T03 <= T03_LIMIT + 0.5) and (OPR >= 2.0) and (T04 > T03)
    T05s = T04 - (T04 - T05) / ETA_T if T05 < T04 else T04
    pi_t = (T04 / T05s) ** (GAMMA_HOT / (GAMMA_HOT - 1.0)) if T05s < T04 else 1.0
    p05 = p04 / pi_t
    T06 = T05
    p06 = p05
    f_ab = 0.0
    if ab and T05 < T_ab:
        T06 = T_ab
        f_ab = CP_HOT * (T06 - T05) / (ETA_B_JT * fuel_h)
        p06 = PI_AB * p05
    p07 = PI_N * p06
    Te = T06 * (pa / p07) ** ((GAMMA_HOT - 1.0) / GAMMA_HOT)
    Ve = math.sqrt(max(2.0 * CP_HOT * (T06 - Te), 0.0))
    mdot_e = 1.0 + f + f_ab
    F = mdot_e * Ve - V0
    f_tot = f + f_ab
    Isp = F / (f_tot * G0) if f_tot > 0 else float("nan")
    TSFC = f_tot * 3600.0 / F if F > 0 else float("nan")
    rho = pa / (R * Ta)
    F_area = F * rho * V0 / 1000.0
    if F <= 0:
        valid = False
    return dict(M0=M0, h_m=h_m, OPR=OPR, T02=T02, T03=T03, Tt3=TIT, f=f + f_ab,
                F_spec=F, F_area=F_area, Isp=Isp, TSFC=TSFC, Ve=Ve, T05=T05,
                valid=1 if valid else 0, precooled=precooled)


# ------------------------------------------------------------------ 램/스크램 (5장 축약판)
def rayleigh_T0_ratio(M, gamma):
    return 2.0 * (gamma + 1.0) * M * M * (1.0 + 0.5 * (gamma - 1.0) * M * M) / (1.0 + gamma * M * M) ** 2


def rayleigh_p0_ratio(M, gamma):
    return ((1.0 + gamma) / (1.0 + gamma * M * M)) * \
           (2.0 * (1.0 + 0.5 * (gamma - 1.0) * M * M) / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


def rayleigh_M3(mc, target, gamma):
    if target >= 1.0 - 1e-12:
        return 1.0
    if mc < 1.0:
        lo, hi = mc, 1.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if rayleigh_T0_ratio(mid, gamma) < target:
                lo = mid
            else:
                hi = mid
    else:
        lo, hi = 1.0, mc
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if rayleigh_T0_ratio(mid, gamma) > target:
                lo = mid
            else:
                hi = mid
    return 0.5 * (lo + hi)


def ramjet_point(M0, h_m, mode, fuel, phi_max=1.0, eta_ramp=True):
    """5장 cycle_ram_scram.py 와 같은 식 + 낮은 마하 연소효율 램프."""
    Ta, pa = isa(h_m)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    Tt2 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    pi_d = intake_recovery(M0)
    pt2 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d
    mc = RAM_MC if mode == "ram" else max(SCRAM_MC_FACTOR * M0, 1.05)
    eta_b = ETA_B_RAM * (ramp_eta(M0) if eta_ramp else 1.0)

    T0r_in = rayleigh_T0_ratio(mc, GAMMA_HOT)
    Tt3_choke = Tt2 / T0r_in
    f_stoich = phi_max * fuel["f_st"]

    def dT_of_f(fq):
        return fq * eta_b * fuel["h_pr"] / ((1.0 + fq) * CP_HOT)

    def f_of_dT(dT):
        q = CP_HOT * dT
        den = eta_b * fuel["h_pr"] - q
        return q / den if den > 0 else float("inf")

    dT = min(dT_of_f(f_stoich), T_CAP - Tt2, Tt3_choke - Tt2)
    valid = 1
    choked = 0
    if dT <= 0:
        f = 0.0
        Tt3 = Tt2
        valid = 0
    else:
        f = f_of_dT(dT)
        Tt3 = Tt2 + dT_of_f(f)
        if abs(dT - (Tt3_choke - Tt2)) < 1e-6 and (Tt3_choke - Tt2) < (T_CAP - Tt2) and (Tt3_choke - Tt2) <= dT_of_f(f_stoich):
            choked = 1
    target = T0r_in * Tt3 / Tt2
    M3 = rayleigh_M3(mc, target, GAMMA_HOT)
    pi_b = rayleigh_p0_ratio(M3, GAMMA_HOT) / rayleigh_p0_ratio(mc, GAMMA_HOT)
    pt3 = pt2 * pi_b
    if pt3 > pa:
        Te = Tt3 * (pa / pt3) ** ((GAMMA_HOT - 1.0) / GAMMA_HOT)
        Ve = ETA_N_RAM * math.sqrt(max(2.0 * CP_HOT * (Tt3 - Te), 0.0))
    else:
        Te = Tt3
        Ve = 0.0
    F = (1.0 + f) * Ve - V0
    Isp = F / (f * G0) if f > 0 else float("nan")
    TSFC = f * 3600.0 / F if (F > 0 and f > 0) else float("nan")
    rho = pa / (R * Ta)
    F_area = F * rho * V0 / 1000.0
    feasible = 1
    if mode == "ram" and M0 > RAM_M_MAX:
        feasible = 0
    if mode == "scram" and M0 < SCRAM_M_MIN:
        feasible = 0
    if F <= 0:
        feasible = 0
    return dict(M0=M0, h_m=h_m, mode=mode, Tt2=Tt2, Tt3=Tt3, Tt3_choke=Tt3_choke, f=f,
                phi=f / fuel["f_st"], F_spec=F, F_area=F_area, Isp=Isp, TSFC=TSFC,
                choked=choked, feasible=feasible, valid=valid, eta_b=eta_b, Mc=mc)


FIELDS = ["group", "engine", "mode", "mach", "altitude_km", "fuel", "OPR",
          "T02_K", "T03_K", "Tt3_K", "Mc", "f", "F_spec_N_per_kgs", "F_per_m2_kN",
          "Isp_s", "TSFC_kg_N_h", "choked", "valid", "note"]


def row(group, engine, mode, M0, alt_km, fuel, OPR, T02, T03, Tt3, Mc, f, F, F_area,
        Isp, TSFC, choked, valid, note=""):
    return [group, engine, mode, "%.2f" % M0, "%.1f" % alt_km, fuel,
            ("%.2f" % OPR) if OPR == OPR and OPR != "" else "",
            ("%.1f" % T02) if T02 != "" else "", ("%.1f" % T03) if T03 != "" else "",
            ("%.1f" % Tt3) if Tt3 != "" else "", ("%.3f" % Mc) if Mc != "" else "",
            ("%.5f" % f) if f != "" else "",
            ("%.2f" % F) if F == F and F != "" else "",
            ("%.2f" % F_area) if F_area == F_area and F_area != "" else "",
            ("%.1f" % Isp) if Isp == Isp and Isp != "" else "",
            ("%.5f" % TSFC) if TSFC == TSFC and TSFC != "" else "",
            str(choked), str(valid), note]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "cycle_combined_sweep.csv")
    rows = []
    M_list = [round(0.25 * i, 2) for i in range(0, 33)]   # 0 ~ 8.0

    # ---------------- TBCC ----------------
    tj, ram, scr = {}, {}, {}
    for M in M_list:
        h = corridor_alt_km(M) * 1000.0
        r = turbojet_point(M, h, OPR=OPR_TJ, TIT=TIT_TJ, ab=(M >= 0.9), opr_ceiling=True)
        et = transition_eta(M)
        r["F_spec"] *= et; r["F_area"] *= et; r["Isp"] *= et; r["TSFC"] /= et
        tj[M] = r
        rows.append(row("tbcc_turbojet", "TBCC", "turbojet", M, h / 1000.0, "JP-7", r["OPR"],
                        r["T02"], r["T03"], r["Tt3"], "", r["f"], r["F_spec"], r["F_area"],
                        r["Isp"], r["TSFC"], 0, r["valid"],
                        ("AB ON" if M >= 0.9 else "AB OFF") + (" · 천이손실 %.0f%%" % (100 * (1 - et)) if et < 0.999 else "")))
        if 2.0 <= M <= RAM_M_MAX:
            rr = ramjet_point(M, h, "ram", FUEL_JP7)
            rr["F_spec"] *= et; rr["F_area"] *= et; rr["Isp"] *= et
            ram[M] = rr
            rows.append(row("tbcc_ram", "TBCC", "ram", M, h / 1000.0, "JP-7", "", rr["Tt2"], "",
                            rr["Tt3"], rr["Mc"], rr["f"], rr["F_spec"], rr["F_area"], rr["Isp"],
                            rr["TSFC"], rr["choked"], rr["feasible"],
                            "천이손실 %.0f%%" % (100 * (1 - et)) if et < 0.999 else ""))
        if M >= SCRAM_M_MIN:
            rs = ramjet_point(M, h, "scram", FUEL_JP7)
            rs["F_spec"] *= et; rs["F_area"] *= et; rs["Isp"] *= et
            scr[M] = rs
            rows.append(row("tbcc_scram", "TBCC", "scram", M, h / 1000.0, "JP-7", "", rs["Tt2"], "",
                            rs["Tt3"], rs["Mc"], rs["f"], rs["F_spec"], rs["F_area"], rs["Isp"],
                            rs["TSFC"], rs["choked"], rs["feasible"],
                            "천이손실 %.0f%%" % (100 * (1 - et)) if et < 0.999 else ""))
    # TBCC 포락선: 유효 모드 중 F_spec 최대
    tbcc_env = {}
    for M in M_list:
        h_km = corridor_alt_km(M)
        cands = []
        if tj[M]["valid"]:
            cands.append(("turbojet", tj[M]["F_spec"], tj[M]["Isp"], tj[M]["F_area"], tj[M]["T03"], tj[M]["f"]))
        if M in ram and ram[M]["feasible"]:
            cands.append(("ram", ram[M]["F_spec"], ram[M]["Isp"], ram[M]["F_area"], "", ram[M]["f"]))
        if M in scr and scr[M]["feasible"]:
            cands.append(("scram", scr[M]["F_spec"], scr[M]["Isp"], scr[M]["F_area"], "", scr[M]["f"]))
        if not cands:
            continue
        best = max(cands, key=lambda c: c[1])
        tbcc_env[M] = best
        rows.append(row("tbcc_envelope", "TBCC", best[0], M, h_km, "JP-7", "", "", best[4], "",
                        "", best[5], best[1], best[3], best[2], "", "", 1, "best F_spec 모드"))

    # ---------------- RBCC ----------------
    rbcc_env = {}
    for M in M_list:
        h = corridor_alt_km(M) * 1000.0
        h_km = h / 1000.0
        cands = []
        if M <= 2.5:
            isp = 330.0 + 110.0 * M
            rows.append(row("rbcc_ejector", "RBCC", "ejector", M, h_km, "JP-7", "", "", "", "", "",
                            "", "", "", isp, "", 0, 1, "대표 모델 Isp = 330 + 110 M"))
            cands.append(("ejector", isp))
        if 2.0 <= M <= RAM_M_MAX:
            rr = ramjet_point(M, h, "ram", FUEL_JP7)
            rows.append(row("rbcc_ram", "RBCC", "ram", M, h_km, "JP-7", "", rr["Tt2"], "", rr["Tt3"],
                            rr["Mc"], rr["f"], rr["F_spec"], rr["F_area"], rr["Isp"], rr["TSFC"],
                            rr["choked"], rr["feasible"]))
            if rr["feasible"]:
                cands.append(("ram", rr["Isp"]))
        if M >= SCRAM_M_MIN:
            rs = ramjet_point(M, h, "scram", FUEL_JP7)
            rows.append(row("rbcc_scram", "RBCC", "scram", M, h_km, "JP-7", "", rs["Tt2"], "", rs["Tt3"],
                            rs["Mc"], rs["f"], rs["F_spec"], rs["F_area"], rs["Isp"], rs["TSFC"],
                            rs["choked"], rs["feasible"]))
            if rs["feasible"]:
                cands.append(("scram", rs["Isp"]))
        if M >= RBCC_M_ROCKET_MIN:
            rows.append(row("rbcc_rocket", "RBCC", "rocket", M, h_km, "LOX/RP-1", "", "", "", "", "",
                            "", "", "", RBCC_ROCKET_ISP, "", 0, 1, "공기흡입 닫음"))
            cands.append(("rocket", RBCC_ROCKET_ISP))
        if cands:
            best = max(cands, key=lambda c: c[1])
            rbcc_env[M] = best
            rows.append(row("rbcc_envelope", "RBCC", best[0], M, h_km, "JP-7", "", "", "", "", "",
                            "", "", "", best[1], "", 0, 1, "포락선"))

    # ---------------- SABRE (예냉각 터보로켓) ----------------
    sabre_env = {}
    for M in M_list:
        h = corridor_alt_km(M) * 1000.0
        h_km = h / 1000.0
        if M <= SABRE_M_MAX:
            ra = turbojet_point(M, h, OPR=OPR_SABRE, TIT=TIT_SABRE, ab=False,
                                fuel_h=H_PR_H2, T_precool=(T_PRECOOL if M >= 2.0 else None))
            sabre_env[M] = ("precooled_turbojet", ra["Isp"], ra["F_spec"])
            rows.append(row("sabre_airbreathing", "SABRE", "precooled_turbojet", M, h_km, "H2",
                            ra["OPR"], ra["T02"], ra["T03"], ra["Tt3"], "", ra["f"], ra["F_spec"],
                            ra["F_area"], ra["Isp"], ra["TSFC"], 0, ra["valid"],
                            "예냉각 T02 %.0f K" % ra["T02"]))
            rn = turbojet_point(M, h, OPR=OPR_SABRE, TIT=TIT_SABRE, ab=False, fuel_h=H_PR_H2,
                                T_precool=None)
            rows.append(row("sabre_no_precool", "SABRE(예냉각 없음)", "turbojet", M, h_km, "H2",
                            OPR_SABRE, rn["T02"], rn["T03"], rn["Tt3"], "", rn["f"], rn["F_spec"],
                            rn["F_area"], rn["Isp"], rn["TSFC"], 0, rn["valid"],
                            "T03 한계 1,100 K 검사용"))
        else:
            sabre_env[M] = ("rocket", SABRE_ROCKET_ISP, "")
            rows.append(row("sabre_rocket", "SABRE", "rocket", M, h_km, "LOX/LH2", "", "", "", "", "",
                            "", "", "", SABRE_ROCKET_ISP, "", 0, 1, "공기흡입 닫음"))

    # ---------------- 통합 비교(7장용) ----------------
    for M in M_list:
        h_km = corridor_alt_km(M)
        if M in tbcc_env:
            b = tbcc_env[M]
            rows.append(row("compare", "TBCC", b[0], M, h_km, "JP-7", "", "", "", "", "", "",
                            b[1], b[3], b[2], "", "", 1, "포락선"))
        if M in rbcc_env:
            b = rbcc_env[M]
            rows.append(row("compare", "RBCC", b[0], M, h_km, "JP-7", "", "", "", "", "", "",
                            "", "", b[1], "", "", 1, "포락선"))
        if M in sabre_env:
            b = sabre_env[M]
            rows.append(row("compare", "SABRE", b[0], M, h_km, "H2", "", "", "", "", "", "",
                            b[2], "", b[1], "", "", 1, "포락선"))

    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out, len(rows)))
    print()

    print("== TBCC 모드별 대표점 (F_spec N/(kg/s), Isp s, T03 K) ==")
    print("%4s %8s %8s %8s %8s | %8s %8s | %8s %8s" % (
        "M", "TJ F", "TJ Isp", "TJ T03", "TJ OPR", "ram F", "ram Isp", "scram F", "scram Isp"))
    for M in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0):
        r = tj[M]
        r2 = ram.get(M)
        r3 = scr.get(M)
        print("%4.1f %8.1f %8.0f %8.0f %8.1f | %8s %8s | %8s %8s" % (
            M, r["F_spec"] if r["valid"] else float("nan"), r["Isp"] if r["valid"] else float("nan"),
            r["T03"], r["OPR"],
            ("%.1f" % r2["F_spec"]) if r2 else "-", ("%.0f" % r2["Isp"]) if r2 else "-",
            ("%.1f" % r3["F_spec"]) if r3 else "-", ("%.0f" % r3["Isp"]) if r3 else "-"))
    print()
    print("== TBCC 포락선 (최대 F_spec 모드) ==")
    prev = None
    for M in M_list:
        if M in tbcc_env:
            b = tbcc_env[M]
            if prev != b[0]:
                print("  M %.2f → %s (F %.1f, Isp %.0f)" % (M, b[0], b[1], b[2]))
                prev = b[0]
    for M in (1.0, 2.0, 2.5, 2.75, 3.0, 3.25, 3.5, 4.0, 5.0, 6.0, 7.0):
        if M in tbcc_env:
            b = tbcc_env[M]
            print("  M %.2f %-9s F_spec %7.1f  Isp %6.0f  F/m2 %7.1f" % (M, b[0], b[1], b[2], b[3]))
    print()
    print("== RBCC 4모드 전환 ==")
    for M in (0.0, 1.0, 2.0, 2.5, 3.0, 4.0, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0):
        if M in rbcc_env:
            print("  M %.1f → %-8s Isp %6.0f" % (M, rbcc_env[M][0], rbcc_env[M][1]))
    print()
    print("== SABRE 예냉각 유무 — 압축기 출구 온도 T03 ==")
    for M in (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 5.4, 6.0):
        h = corridor_alt_km(M) * 1000.0
        if M <= SABRE_M_MAX:
            ra = turbojet_point(M, h, OPR=OPR_SABRE, TIT=TIT_SABRE, ab=False, fuel_h=H_PR_H2, T_precool=(T_PRECOOL if M >= 2.0 else None))
            rn = turbojet_point(M, h, OPR=OPR_SABRE, TIT=TIT_SABRE, ab=False, fuel_h=H_PR_H2)
            print("  M %.1f | 예냉각 T02 %.0f → T03 %.0f K, F %.1f, Isp %.0f (%s) | 없음 T02 %.0f → T03 %.0f K (%s)" % (
                M, ra["T02"], ra["T03"], ra["F_spec"], ra["Isp"], "OK" if ra["valid"] else "NG",
                rn["T02"], rn["T03"], "OK" if rn["valid"] else "한계 초과"))
        else:
            print("  M %.1f | 로켓 모드 Isp %.0f s" % (M, SABRE_ROCKET_ISP))
    print()
    print("== 세 복합엔진 포락선 Isp ==")
    print("%4s %8s %8s %8s" % ("M", "TBCC", "RBCC", "SABRE"))
    for M in (0.0, 0.5, 1.0, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 5.5, 6.0, 7.0, 8.0):
        a = ("%.0f (%s)" % (tbcc_env[M][2], tbcc_env[M][0])) if M in tbcc_env else "-"
        b = ("%.0f (%s)" % (rbcc_env[M][1], rbcc_env[M][0])) if M in rbcc_env else "-"
        c = ("%.0f (%s)" % (sabre_env[M][1], sabre_env[M][0])) if M in sabre_env else "-"
        print("%4.1f %8s %8s %8s" % (M, a, b, c))
    return rows


if __name__ == "__main__":
    main()
