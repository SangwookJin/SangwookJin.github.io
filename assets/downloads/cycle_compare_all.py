#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cycle_compare_all.py — 16편 7장: 전 엔진 통합 비교 — 비추력(Isp) 대 마하수 포락선과 요약표
==============================================================================================

16편 · 7장 「전 엔진 통합 비교 — 어떤 임무에 어떤 엔진을 고를까」의 통합 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 cycle_compare_all.py
입력:  같은 폴더의 앞선 6개 스윕 CSV
         cycle_turboprop_sweep.csv · cycle_turbofan_sweep.csv · cycle_turbojet_sweep.csv
         cycle_rocket_sweep.csv · cycle_ram_scram_sweep.csv · cycle_combined_sweep.csv
출력:  cycle_compare_summary.csv (통합 포락선 데이터) + 콘솔 요약 표

무엇을 하나
-----------
  1) 앞선 스크립트의 실제 CSV 결과를 읽는다
     · 터보프롭·터보팬(BPR 8)·터보제트(M 0.1~0.9, 8 km) — cycle_turboprop_sweep.csv 의 speed_compare
     · 램제트·스크램제트(JP-7, M 1.5~8, 25 km) — cycle_ram_scram_sweep.csv 의 mach_sweep
     · 로켓(LOX/LH2·LOX/RP-1, 진공) — cycle_rocket_sweep.csv 의 propellant_vac
     · TBCC·RBCC·SABRE — cycle_combined_sweep.csv 의 compare
  2) CSV 에 없는 두 곡선만 같은 식으로 내장 계산한다
     · 고바이패스 터보팬(BPR 9, FPR 1.6, OPR 40, TIT 1,800 K, 11 km, M 0.2~0.9)
     · 저바이패스 터보팬(BPR 0.8, FPR 3.5, OPR 25, TIT 1,650 K, 애프터버너 T_ab 2,000 K, M 0.4~2.2)
     · 터보제트 애프터버너(M 0.8~3.0, 15 km) — 1장 식과 같은 상수
  3) 통합 지표
     · TSFC [kg/(N·h)] ↔ Isp [s]:   Isp = 3600 / (TSFC · g0)   (g0 = 9.80665 m/s²)
     · 로켓은 연료만의 질량유량 기준 Isp — 공기흡입 엔진과 같은 뜻의 '추력 ÷ (연료무게유량)'.
     · 임무 선택 매트릭스의 근거 수치도 콘솔에 출력한다.

한계
----
  · 엔진마다 기준 고도·연료가 다르다(공기흡입 JP-7, SABRE·일부 로켓 H2). 같은 Isp 축에서
    읽되 '연료 질량 기준'이라는 정의를 잊지 않는다.
  · 각 스크립트의 한계를 그대로 물려받는다(이상 1D 사이클, 대표 곡선 모델).
"""

import csv
import math
import os

G0 = 9.80665
R = 287.05
GAMMA_C = 1.40
CP_C = GAMMA_C * R / (GAMMA_C - 1.0)
GAMMA_H = 1.33
CP_H = GAMMA_H * R / (GAMMA_H - 1.0)
H_PR = 43.0e6
ETA_C = 0.88
ETA_T = 0.90
ETA_B = 0.98
ETA_M = 0.99
ETA_F = 0.88
PI_B = 0.96
PI_AB = 0.95
PI_N = 0.98

FIELDS = ["engine", "category", "mach", "altitude_km", "fuel", "Isp_s", "TSFC_kg_N_h",
          "F_spec_N_per_kgs", "source", "note"]


def isa(h):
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
    if M <= 1.0:
        return 0.98
    return max(1.0 - 0.075 * (M - 1.0) ** 1.35, 0.05)


def turbojet(M0, h, OPR, TIT, ab=False, T_ab=2000.0):
    Ta, pa = isa(h)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * intake_recovery(M0)
    p03 = OPR * p02
    T03 = T02 + T02 * (OPR ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_C
    w_c = CP_C * (T03 - T02)
    T04 = TIT
    p04 = PI_B * p03
    if T03 >= T04:
        return None
    f = CP_H * (T04 - T03) / (ETA_B * H_PR)
    w_t = w_c / ETA_M
    T05 = T04 - w_t / CP_H
    if T05 <= T03:
        return None
    T05s = T04 - (T04 - T05) / ETA_T
    pi_t = (T04 / T05s) ** (GAMMA_H / (GAMMA_H - 1.0))
    p05 = p04 / pi_t
    T06, p06, f_ab = T05, p05, 0.0
    if ab and T_ab > T05:
        T06 = T_ab
        f_ab = CP_H * (T06 - T05) / (ETA_B * H_PR)
        p06 = PI_AB * p05
    p07 = PI_N * p06
    Te = T06 * (pa / p07) ** ((GAMMA_H - 1.0) / GAMMA_H)
    Ve = math.sqrt(max(2.0 * CP_H * (T06 - Te), 0.0))
    F = (1.0 + f + f_ab) * Ve - V0
    if F <= 0:
        return None
    return F, f + f_ab, 3600.0 * (f + f_ab) / F, F / ((f + f_ab) * G0), T03


def turbofan(M0, h, BPR, FPR, OPR_total, TIT, ab=False, T_ab=2000.0):
    Ta, pa = isa(h)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * intake_recovery(M0)
    p013 = FPR * p02
    T013 = T02 + T02 * (FPR ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_F
    w_fan = CP_C * (T013 - T02)
    OPR_core = OPR_total / FPR
    p03 = OPR_core * p013
    T03 = T013 + T013 * (OPR_core ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_C
    w_hpc = CP_C * (T03 - T013)
    T04 = TIT
    p04 = PI_B * p03
    if T03 >= T04:
        return None
    f = CP_H * (T04 - T03) / (ETA_B * H_PR)
    w_t = (w_hpc + (1.0 + BPR) * w_fan) / ETA_M
    T05 = T04 - w_t / CP_H
    if T05 <= T03:
        return None
    T05s = T04 - (T04 - T05) / ETA_T
    pi_t = (T04 / T05s) ** (GAMMA_H / (GAMMA_H - 1.0))
    p05 = p04 / pi_t
    T05c, p05c, f_ab = T05, p05, 0.0
    if ab and T_ab > T05:
        T05c = T_ab
        f_ab = CP_H * (T05c - T05) / (ETA_B * H_PR)
        p05c = PI_AB * p05
    p07c = PI_N * p05c
    Te_c = T05c * (pa / p07c) ** ((GAMMA_H - 1.0) / GAMMA_H)
    V_core = math.sqrt(max(2.0 * CP_H * (T05c - Te_c), 0.0))
    p07b = PI_N * p013
    Te_b = T013 * (pa / p07b) ** ((GAMMA_C - 1.0) / GAMMA_C)
    V_b = math.sqrt(max(2.0 * CP_C * (T013 - Te_b), 0.0))
    F_core = (1.0 + f + f_ab) * (V_core - V0)
    F_byp = BPR * (V_b - V0)
    F = F_core + F_byp
    if F <= 0:
        return None
    f_tot = f + f_ab
    return F, f_tot, 3600.0 * f_tot / F, F / (f_tot * G0), T03


def num(s, default=float("nan")):
    try:
        return float(s)
    except Exception:
        return default


def main():
    here = os.path.dirname(os.path.abspath(__file__))

    def read(name):
        with open(os.path.join(here, name), encoding="utf-8") as fp:
            return list(csv.DictReader(fp))

    tp = read("cycle_turboprop_sweep.csv")
    tf = read("cycle_turbofan_sweep.csv")
    tj = read("cycle_turbojet_sweep.csv")
    rk = read("cycle_rocket_sweep.csv")
    rs = read("cycle_ram_scram_sweep.csv")
    cb = read("cycle_combined_sweep.csv")

    rows = []

    def add(engine, category, mach, alt, fuel, Isp, TSFC, F, source, note=""):
        rows.append([engine, category, "%.2f" % mach, "%.1f" % alt, fuel,
                     ("%.1f" % Isp) if Isp == Isp else "", ("%.5f" % TSFC) if TSFC == TSFC else "",
                     ("%.2f" % F) if F == F else "", source, note])

    # 1-a) 터보프롭 (3장 speed_compare, TSFC_net = 실제 순추력 기준)
    for r in tp:
        if r["group"] == "speed_compare" and r["engine"] == "turboprop" and r["valid"] == "1":
            tsfc = num(r["TSFC_net_kg_N_h"])
            add("turboprop", "공기흡입", num(r["M"]), num(r["altitude_m"]) / 1000.0, "항공유",
                3600.0 / (tsfc * G0), tsfc, num(r["F_N_per_kgs"]),
                "cycle_turboprop_sweep.csv:speed_compare", "TSFC_net 기준")
    # 1-b) 터보팬 (3장 speed_compare, BPR 8, FPR 1.8, OPR 30) — 중간 바이패스
    for r in tp:
        if r["group"] == "speed_compare" and r["engine"] == "turbofan" and r["valid"] == "1":
            tsfc = num(r["TSFC_net_kg_N_h"])
            add("turbofan_mid", "공기흡입", num(r["M"]), num(r["altitude_m"]) / 1000.0, "항공유",
                3600.0 / (tsfc * G0), tsfc, num(r["F_N_per_kgs"]),
                "cycle_turboprop_sweep.csv:speed_compare", "BPR 8 · FPR 1.8 · OPR 30")
    # 1-c) 터보제트 (3장 speed_compare, OPR 25, TIT 1600)
    for r in tp:
        if r["group"] == "speed_compare" and r["engine"] == "turbojet" and r["valid"] == "1":
            tsfc = num(r["TSFC_net_kg_N_h"])
            add("turbojet", "공기흡입", num(r["M"]), num(r["altitude_m"]) / 1000.0, "항공유",
                3600.0 / (tsfc * G0), tsfc, num(r["F_N_per_kgs"]),
                "cycle_turboprop_sweep.csv:speed_compare", "OPR 25 · TIT 1,600 K · AB OFF")

    # 2) 내장 계산 — 고바이패스 · 저바이패스 터보팬, 애프터버너 터보제트
    for i in range(8):
        M = 0.2 + 0.1 * i
        r = turbofan(M, 11000.0, 9.0, 1.6, 40.0, 1800.0)
        if r:
            add("turbofan_high", "공기흡입", M, 11.0, "항공유", r[3], r[2], r[0],
                "cycle_compare_all.py 내장(2장 식)", "BPR 9 · FPR 1.6 · OPR 40 · TIT 1,800 K")
    for i in range(10):
        M = 0.4 + 0.2 * i
        r = turbofan(M, 11000.0, 0.8, 3.5, 25.0, 1650.0, ab=(M >= 0.9), T_ab=2000.0)
        if r:
            add("turbofan_low", "공기흡입", M, 11.0, "항공유", r[3], r[2], r[0],
                "cycle_compare_all.py 내장(2장 식)", "BPR 0.8 · FPR 3.5 · OPR 25 · AB ON")
    for i in range(10):
        M = 0.8 + 0.25 * i
        r = turbojet(M, 15000.0, 15.0, 1650.0, ab=True, T_ab=2000.0)
        if r:
            add("turbojet_AB", "공기흡입", M, 15.0, "항공유", r[3], r[2], r[0],
                "cycle_compare_all.py 내장(1장 식)", "OPR 15 · TIT 1,650 K · AB 2,000 K")

    # 1-d) 램제트·스크램제트 (5장 mach_sweep, JP-7)
    for r in rs:
        if r["group"] == "mach_sweep" and r["fuel"] == "JP-7" and r["valid"] == "1" and r["feasible"] == "1":
            isp = num(r["Isp_s"])
            if isp > 0:
                add("ramjet" if r["mode"] == "ram" else "scramjet", "공기흡입",
                    num(r["mach"]), num(r["altitude_km"]), "JP-7", isp, num(r["TSFC_kg_N_h"]),
                    num(r["F_N_per_kgs"]), "cycle_ram_scram_sweep.csv:mach_sweep",
                    "이상 1D · 램 실무한계 M 5.4" if r["mode"] == "ram" else "이상 1D · 레일리 초음속 연소")
    # 1-e) 로켓 (4장 propellant_vac, ε 40, Pc 10 MPa) — 마하수 무관
    for prop, eng in (("LOX/LH2", "rocket_lh2"), ("LOX/RP-1", "rocket_rp1")):
        for r in rk:
            if r["group"] == "propellant_vac" and r["propellant"] == prop:
                isp = num(r["Isp_vac_s"])
                tsfc_eq = 3600.0 / (isp * G0)
                for i in range(9):
                    add(eng, "로켓", float(i), 0.0, prop, isp, tsfc_eq, float("nan"),
                        "cycle_rocket_sweep.csv:propellant_vac",
                        "Pc 10 MPa · ε 40 진공 · TSFC는 3600/(Isp·g0) 환산값")
    # 1-f) 복합엔진 (6장 compare)
    for r in cb:
        if r["group"] == "compare":
            isp = num(r["Isp_s"])
            if isp == isp and isp > 0:
                add("combined_" + r["engine"].lower(), "복합", num(r["mach"]), num(r["altitude_km"]),
                    r["fuel"], isp, num(r["TSFC_kg_N_h"]) if r["TSFC_kg_N_h"] else float("nan"),
                    num(r["F_spec_N_per_kgs"]) if r["F_spec_N_per_kgs"] else float("nan"),
                    "cycle_combined_sweep.csv:compare", "포락선 모드 " + r["mode"])

    out = os.path.join(here, "cycle_compare_summary.csv")
    with open(out, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out, len(rows)))
    print()

    # 콘솔 요약: 마하수별 대표 Isp
    engines = ["turboprop", "turbofan_high", "turbofan_mid", "turbofan_low", "turbojet", "turbojet_AB",
               "ramjet", "scramjet", "combined_tbcc", "combined_rbcc", "combined_sabre",
               "rocket_lh2", "rocket_rp1"]
    table = {e: {} for e in engines}
    for r in rows:
        table.setdefault(r[0], {})[round(float(r[2]), 2)] = float(r[5]) if r[5] else float("nan")
    print("== 마하수별 비추력 Isp [s] (CSV 실측 행, 없으면 '-') ==")
    print("%-16s %7s %7s %7s %7s %7s %7s %7s %7s" % ("engine", "M0.4", "M0.85", "M1.5", "M2.0", "M3.0", "M4.0", "M5.0", "M6.0"))
    for e in engines:
        cells = []
        for M in (0.4, 0.85, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0):
            v = table[e].get(round(M, 2))
            cells.append(("%7.0f" % v) if (v is not None and v == v) else "      -")
        print("%-16s %s" % (e, " ".join(cells)))
    print()
    print("== 엔진별 최고 Isp (요약) ==")
    for e in engines:
        vals = [v for v in table[e].values() if v == v]
        if vals:
            print("  %-16s 최고 %6.0f s · 최저 %6.0f s" % (e, max(vals), min(vals)))
    print()
    print("== 환산 확인: TSFC 0.06 kg/(N·h) → Isp %.0f s · Isp 450 s → TSFC %.3f kg/(N·h) ==" % (
        3600.0 / (0.06 * G0), 3600.0 / (450.0 * G0)))
    return rows


if __name__ == "__main__":
    main()
