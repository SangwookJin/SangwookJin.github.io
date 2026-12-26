#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fuel_regen_cooling_compare_jp7.py — ★ 축소형 챌린지 4장(구 2장, 초안) 연료 전략 계산기 — JP-7 기준 (2026-12-26): 재생냉각 · 코킹 · 탱크 · 동압
=====================================================================================================
목적
  · 같은 연소기 열부하 Qdot = 1.0 MW를 JP-7/Jet-A1(등유), GCH4(기체 메탄), LCH4(초임계 액체 메탄),
    C2H4(에틸렌), LH2(액체 수소)로 식힐 때의 1차 비교를 계산한다.
      - 필요한 최소 냉각 연료 유량 mdot = Qdot / dH
      - 코킹 한계 대비 여유(%) = (dH_limit - dH_design) / dH_limit
      - 30 s 런에 드는 냉각 연료 질량, 100 kg 저장 탱크 체적, 탱크 사용률
      - 400 N급 CH4/GOX 펄스 로켓(O/F 3.4, Isp 300 s)의 연료 유량으로 1 MW를 식히면 필요한 dH와 부족 배수
  · 25 km vs 60 km, 마하 10 비행의 동압 q = ½ ρ V² = (γ/2) p M² 비교(USSA1976 표준대기, 기하 고도)를
    검산한다.

가정 (모두 1차 계산용 — 실제 설계 전 확정 필요)
  1) 열부하 Qdot = 1.0 MW — 21편 1장의 비티에이티드 히터 마하 5 열부하(0.87 MW)와 같은 규모.
  2) dH_design[MJ/kg]: 채널에서 실제로 쓰는 열침전(설계값).
       · JP-7       3.0   — 촉매 흡열 분해 포함(X-51A급, ~3.0~3.5)
       · Jet-A1     0.7   — 벽온 600 K 이하 보수 운용: cp 2.2 kJ/(kg·K) × (600-300) K = 0.66 → 0.7
       · GCH4       1.5   — 300 → ~900 K 기체 현열(평균 cp ~2.5)
       · LCH4       1.8   — 111.7 K → ~900 K, 5 MPa+ 초임계(유사임계 비열 피크 포함)
       · C2H4       1.6   — 고압 기체 현열(중합·코킹 주의)
       · LH2        12.0  — ~20 → 800 K (액체→기체, 코킹 없음)
  3) dH_limit[MJ/kg]: 코킹(또는 재료) 한계에 닿기 전까지 깨끗하게 흡수할 수 있는 열침전(문헌 대표값).
       · JP-7 3.5 · Jet-A1(벽온 600 K) 0.8 · GCH4 1.8 · LCH4 2.2 · C2H4 1.8 · LH2 15(재료 한계)
     코킹 임계 벽온: Jet-A1/RP-1 600~700 K, JP-7(고정제) ~1,000 K, GCH4 900 K, LCH4 900~1,000 K,
     C2H4 700~750 K(중합), LH2 해당 없음(탄소 0).
  4) 저장 밀도(상온 액체·고압 기체 환산): RP-1 810 kg/m³(JP-7은 779), Jet-A1/JP-8 800, GCH4 200 bar 160,
     LCH4 111.7 K 포화액 423, C2H4 200 bar 환산 225, LH2 20 K 71.
  5) 100 kg 저장 탱크: V = 100 kg / rho [L]. 30 s 런 냉각 질량 = mdot × 30 s.
  6) 400 N CH4/GOX 펄스 로켓: Isp 300 s, g0 9.80665 m/s², O/F 3.4 → 총 유량 F/(Isp g0) = 0.136 kg/s,
     연료 몫 = 1/(1+O/F) = 22.7 % → CH4 0.0309 kg/s.
  7) 표준대기: USSA1976, 기하 고도(geometric) → 지오포텐셜 고도로 환산(r = 6356.766 km).
     γ = 1.4, R = 287.05287 J/(kg·K). q = ½ ρ V² = (γ/2) p M² (이상기체).
  8) 마하 10 동압 비교: 25 km vs 60 km. V = M · a, a = sqrt(γ R T).

출력
  · fuel_regen_cooling_compare.csv — 연료 6행 + 고도 8행(record_type 열로 구분)
  · 콘솔 요약표.

실행: python3 fuel_regen_cooling_compare.py
(표준 라이브러리만 사용, numpy 불필요)
"""
import math
import csv
import os

G0 = 9.80665
GAMMA = 1.4
R_AIR = 287.05287        # J/(kg·K)
R_EARTH = 6356.766       # km  USSA1976 지구 반지름(지오포텐셜 환산)
Q_DOT = 1.0e6            # W  기준 열부하 1.0 MW
RUN_S = 30.0             # s  30초 런
TANK_KG = 100.0          # kg 100 kg 저장 탱크
ROCKET_F = 400.0         # N  CH4/GOX 펄스 로켓
ROCKET_ISP = 300.0       # s
ROCKET_OF = 2.6          # kg O2 / kg JP-7 (케로신 과잉 운용점, 정량 3.4)
M_FLIGHT = 10.0
ALT_REF = 60.0           # km  동압 비 기준 고도

# 연료 데이터: key, 이름, LHV[MJ/kg], 저장밀도[kg/m³], 저장온도[°C], dH_design, dH_limit, 벽온한계[K], 메모
FUELS = [
    dict(key="JP7", name="JP-7 (액체 케로신 · 챌린지 기준 연료)", lhv=43.9, rho=793.0, tst=15.0,
         dh=3.0, dh_lim=3.5, twall=700.0, note="기준 연료 — 단일 케로신. ρ 793 kg/m³(15 °C) · 끓는 범위 182~288 °C · 어는점 ≤ −43 °C · 코킹 벽온 600~700 K(촉매 흡열 시 ~1,000 K)"),
    dict(key="JETA1", name="Jet-A1 / JP-8 (일반 등유, 벽온 600 K)", lhv=43.0, rho=800.0, tst=20.0,
         dh=0.7, dh_lim=0.8, twall=600.0, note="비교용 — JP-7을 촉매 흡열 없이 벽온 600 K 이하 현열만 쓸 때(JP-7도 같은 0.7)"),
    dict(key="GCH4", name="GCH₄ (200 bar 기체 메탄)", lhv=50.0, rho=160.0, tst=20.0,
         dh=1.5, dh_lim=1.8, twall=900.0, note="이전 검토 비교용 — 2026-12-26 JP-7 전환으로 백업(p21-backup-ch02)"),
    dict(key="LCH4", name="LCH₄ (초임계 5 MPa+, 액체 메탄)", lhv=50.0, rho=423.0, tst=-161.0,
         dh=1.8, dh_lim=2.2, twall=1000.0, note="이전 검토 비교용 — 임계압 4.6 MPa 이상 · 100 kg 탱크 236.4 L(vs JP-7 126.1 L, −46.7 %)"),
    dict(key="C2H4", name="C₂H₄ (200 bar 기체 에틸렌)", lhv=47.0, rho=225.0, tst=20.0,
         dh=1.6, dh_lim=1.8, twall=750.0, note="이전 검토 비교용 — DMRJ 점화 파일럿(중합·코킹 주의)"),
    dict(key="LH2", name="LH₂ (액체 수소)", lhv=120.0, rho=71.0, tst=-253.0,
         dh=12.0, dh_lim=15.0, twall=1200.0, note="이전 검토 비교용 — 코킹 0, 재료 한계가 상한"),
]

ALTS_KM = (15.0, 18.0, 20.0, 25.0, 30.0, 40.0, 45.0, 60.0)


def ussa(alt_km):
    """USSA1976 표준대기 — 기하 고도(km) → (T[K], p[Pa], rho[kg/m³])."""
    h = alt_km * R_EARTH / (R_EARTH + alt_km)   # 지오포텐셜 고도 [km]
    T = 288.15
    p = 101325.0
    layers = [(0.0, 11.0, -0.0065), (11.0, 20.0, 0.0), (20.0, 32.0, 0.001),
              (32.0, 47.0, 0.0028), (47.0, 51.0, 0.0), (51.0, 71.0, -0.0028),
              (71.0, 84.852, 0.0)]
    for hb, ht, L in layers:
        dh = (min(h, ht) - hb) * 1000.0
        Tb = T
        if L == 0.0:
            p = p * math.exp(-G0 * dh / (R_AIR * Tb))
        else:
            T = Tb + L * dh
            p = p * (T / Tb) ** (-G0 / (R_AIR * L))
        if h <= ht:
            break
    rho = p / (R_AIR * T)
    return T, p, rho


def q_dyn(alt_km, M):
    """동압 q [Pa]: ½ ρ (M a)² = (γ/2) p M² (이상기체)."""
    T, p, rho = ussa(alt_km)
    a = math.sqrt(GAMMA * R_AIR * T)
    V = M * a
    return 0.5 * rho * V * V


def fuel_rows():
    rows = []
    rocket_total = ROCKET_F / (ROCKET_ISP * G0)          # kg/s
    fuel_frac = 1.0 / (1.0 + ROCKET_OF)
    rocket_fuel = rocket_total * fuel_frac              # kg/s (CH4/GOX 기준)
    for f in FUELS:
        dh = f["dh"] * 1e6
        dhl = f["dh_lim"] * 1e6
        mdot = Q_DOT / dh
        margin = (dhl - dh) / dhl * 100.0
        mass30 = mdot * RUN_S
        tank_L = TANK_KG / f["rho"] * 1000.0
        used = mass30 / TANK_KG * 100.0
        is_methane = f["key"] in ("JP7", "GCH4", "LCH4")
        rows.append(dict(
            record_type="fuel", name=f["name"],
            LHV_MJkg=f["lhv"], rho_storage_kgm3=f["rho"], T_storage_C=f["tst"],
            dH_design_MJkg=f["dh"], dH_limit_MJkg=f["dh_lim"], T_wall_limit_K=f["twall"],
            Qdot_MW=Q_DOT / 1e6, mdot_cool_kgs=mdot, coke_margin_pct=margin,
            mass_30s_kg=mass30, tank_L_per_100kg=tank_L, tank_used_pct_30s=used,
            rocket_mdot_fuel_400N_kgs=(rocket_fuel if is_methane else ""),
            rocket_cool_kW_400N=((rocket_fuel * dh / 1e3) if is_methane else ""),
            dH_needed_1MW_400N_MJkg=((Q_DOT / rocket_fuel / 1e6) if is_methane else ""),
            deficit_vs_limit_x=(((Q_DOT / rocket_fuel) / dhl) if is_methane else ""),
            note=f["note"], altitude_km="", T_K="", p_kPa="", rho_kgm3="", a_ms="",
            V_M10_ms="", q_M10_kPa="", q_ratio_vs_60km="",
        ))
    return rows


def altitude_rows():
    out = []
    q60 = q_dyn(ALT_REF, M_FLIGHT)
    for h in ALTS_KM:
        T, p, rho = ussa(h)
        a = math.sqrt(GAMMA * R_AIR * T)
        V = M_FLIGHT * a
        q = 0.5 * rho * V * V
        out.append(dict(
            record_type="altitude_M10", name="M %.0f @ %.0f km" % (M_FLIGHT, h),
            LHV_MJkg="", rho_storage_kgm3="", T_storage_C="", dH_design_MJkg="", dH_limit_MJkg="",
            T_wall_limit_K="", Qdot_MW="", mdot_cool_kgs="", coke_margin_pct="", mass_30s_kg="",
            tank_L_per_100kg="", tank_used_pct_30s="", rocket_mdot_fuel_400N_kgs="",
            rocket_cool_kW_400N="", dH_needed_1MW_400N_MJkg="", deficit_vs_limit_x="",
            note="USSA1976 기하 고도", altitude_km=h, T_K=T, p_kPa=p / 1e3, rho_kgm3=rho,
            a_ms=a, V_M10_ms=V, q_M10_kPa=q / 1e3, q_ratio_vs_60km=q / q60,
        ))
    return out


CSV_NAME = "fuel_regen_cooling_compare_jp7.csv"
FIELDS = ["record_type", "name", "LHV_MJkg", "rho_storage_kgm3", "T_storage_C",
          "dH_design_MJkg", "dH_limit_MJkg", "T_wall_limit_K", "Qdot_MW", "mdot_cool_kgs",
          "coke_margin_pct", "mass_30s_kg", "tank_L_per_100kg", "tank_used_pct_30s",
          "rocket_mdot_fuel_400N_kgs", "rocket_cool_kW_400N", "dH_needed_1MW_400N_MJkg",
          "deficit_vs_limit_x", "note",
          "altitude_km", "T_K", "p_kPa", "rho_kgm3", "a_ms", "V_M10_ms", "q_M10_kPa",
          "q_ratio_vs_60km"]


def _round(v):
    if isinstance(v, float):
        return round(v, 4)
    return v


def main(outdir=None):
    rows = fuel_rows() + altitude_rows()
    outdir = outdir or os.path.dirname(os.path.abspath(__file__))
    csv_path = os.path.join(outdir, CSV_NAME)
    with open(csv_path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: _round(r.get(k, "")) for k in FIELDS})

    print("=== ★ 축소형 챌린지 4장(구 2장) 연료 전략 (JP-7 기준) — 기준 열부하 %.1f MW · 저장 탱크 %.0f kg · %g s 런 ===" % (
        Q_DOT / 1e6, TANK_KG, RUN_S))
    print("  연료                               LHV  rho   dH    한계   여유    유량    30s질량  100kg탱크  사용률")
    print("                                     MJ/kg kg/m³ MJ/kg MJ/kg  %     kg/s     kg       L        %")
    for r in rows[:len(FUELS)]:
        print("  %-32s %5.1f %5.0f  %4.1f  %4.1f  %5.1f%%  %6.3f   %6.2f   %7.1f   %5.1f" % (
            r["name"][:32], r["LHV_MJkg"], r["rho_storage_kgm3"], r["dH_design_MJkg"],
            r["dH_limit_MJkg"], r["coke_margin_pct"], r["mdot_cool_kgs"], r["mass_30s_kg"],
            r["tank_L_per_100kg"], r["tank_used_pct_30s"]))
    print("\n=== 400 N JP-7/GOX 펄스 로켓(Isp %.0f s, O/F %.1f)의 연료 유량으로 1 MW를 식히면 ===" % (
        ROCKET_ISP, ROCKET_OF))
    for r in rows[:len(FUELS)]:
        if r["rocket_mdot_fuel_400N_kgs"] != "":
            print("  %-32s 연료 %.4f kg/s → 냉각 능력 %.1f kW · 1 MW에 필요한 dH %.1f MJ/kg (한계의 %.1f배)" % (
                r["name"][:32], r["rocket_mdot_fuel_400N_kgs"], r["rocket_cool_kW_400N"],
                r["dH_needed_1MW_400N_MJkg"], r["deficit_vs_limit_x"]))
    print("\n=== 마하 %.0f 비행 동압 — USSA1976 기하 고도 (q = ½ρV² = 0.7 p M²) ===" % M_FLIGHT)
    print("  고도[km]  T[K]   p[kPa]    rho[kg/m³]  a[m/s]  V[m/s]  q[kPa]  q/q60")
    for r in rows[len(FUELS):]:
        print("   %5.0f  %6.2f  %9.4f  %11.5g  %6.1f  %6.0f  %8.3f  %6.1f" % (
            r["altitude_km"], r["T_K"], r["p_kPa"], r["rho_kgm3"], r["a_ms"], r["V_M10_ms"],
            r["q_M10_kPa"], r["q_ratio_vs_60km"]))
    r25 = [r for r in rows if r["record_type"] == "altitude_M10" and r["altitude_km"] == 25.0][0]
    r60 = [r for r in rows if r["record_type"] == "altitude_M10" and r["altitude_km"] == 60.0][0]
    print("\n  25 km → 60 km: 밀도비 %.1f배 · 음속비 %.3f · 동압비 %.1f배 (%.1f → %.3f kPa)" % (
        r25["rho_kgm3"] / r60["rho_kgm3"], r60["a_ms"] / r25["a_ms"],
        r25["q_M10_kPa"] / r60["q_M10_kPa"], r25["q_M10_kPa"], r60["q_M10_kPa"]))
    print("\nCSV 저장:", csv_path)
    return rows


if __name__ == "__main__":
    main()
