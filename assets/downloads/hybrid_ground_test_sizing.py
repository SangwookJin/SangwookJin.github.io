#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
hybrid_ground_test_sizing.py — 21편 1장(초안) 직접연결식(Direct-Connect) 지상연소 시험 셀 1차 설계 계산기
=====================================================================================================
목적
  · 200~300 N급 RC 터보제트(공기 유량 0.5 kg/s 기준)를 흉내 내는 다중복합 사이클(TBCC: 터보+램+로켓+DMRJ)
    지상연소 시험 셀의 1차 설계 수치를 계산한다.
  · 직접연결식(Direct-Connect) 기본: 시험 기체를 비티에이티드 히터(Vitiated Heater: CH4/O2 연소로
    정체 온도 T0까지 가열하고, O2를 보충해 시험 기체의 O2 몰분율을 21 %로 되돌림)로 만들고,
    직접연결 노즐로 마하수 M을 흉내 낸다.
  · 확장: 준자유류(Semi-Freejet) — 노즐 출구 면적이 흡입구 면적의 2~4배 → 유량 3~5배(1.5~3.0 kg/s).

가정 (모두 1차 계산용, 실제 설계 전 확정 필요)
  1) 흡입 유량(건조 공기 기준) mdot_air = 0.5 kg/s (250 N급 RC 터보제트 대표값 0.4~0.6 kg/s의 중앙값).
  2) 자유류 온도 기준 T_ref = 300 K → 전온도 T0 = T_ref * (1 + 0.2 M^2)  (보수적: 실제 10~25 km의
     자유류 223/217/222 K보다 높아 히터 부하를 크게 잡는다).
  3) 전압 P0 = p_alt * (1 + 0.2 M^2)^3.5 — 등엔트로피 램 압축, 흡입구 전압 회복률 1.0(이상).
  4) 공기 cp(T): NASA 7계수 다항식(200~6000 K) — 300 K → T0 엔탈피 차 Δh = ∫cp dT로 열부하 계산.
  5) 비티에이티드 히터: CH4 + 2 O2 → CO2 + 2 H2O, 연소효율 eta_b 0.95, LHV_CH4 50.0 MJ/kg.
     CH4 대비 산소 질량비 4.0(화학양론). 시험 기체 O2 몰분율 21 % 복원을 위한 보충 O2는
     CH4 1 kg당 6.64 kg(몰비로 CH4 1 mol당 O2 3.33 mol) — 아래 유도 참고.
       · 공기 1 kg(34.66 mol: O2 7.28 mol, N2 27.38 mol)에 CH4 n mol 연소 시
         O2 잔량 = 7.28 - 2n, 전체 몰수 = 34.66 + 3n (CH4+2O2 → CO2+2H2O: 3 mol → 3 mol).
         O2 몰분율 0.21 복원: (7.28-2n+x)/(34.66+3n+x)=0.21 → x = 3.33n mol O2.
       · CH4 1 kg(62.33 mol)당 보충 O2 = 207.6 mol = 6.64 kg.  (연소용 4.0 kg + 보충 6.64 kg = 10.64 kg/kg-CH4)
  6) 시험 기체 유량 mdot_test = mdot_air + mdot_CH4 + mdot_O2,total (히터가 더한 질량).
  7) 공기 뱅크: 200 bar, 300 K 이상기체. V_200 = m_air R T / P (정격 200 bar 기준).
     블로다운 200 → 40 bar(사용 가능 질량 80 %)이면 V_bd = V_200 / 0.8.
  8) 준자유류 확장은 유량에 선형 비례: Qdot, mdot_CH4, mdot_O2, 공기 뱅크 체적 모두 mdot에 비례.

출력
  · hybrid_ground_test_matrix.csv — M 1.0~5.0 × 고도 10/18/25 km 전압, T0, 히터 열부하, CH4/O2 유량,
    10 s/30 s 공기 뱅크 체적.
  · 콘솔 요약표.

실행: python3 hybrid_ground_test_sizing.py
(표준 라이브러리만 사용, numpy 불필요)
"""
import math
import csv
import os

# ----------------------------------------------------------------------------- 기초 상수
GAMMA = 1.4
R_AIR = 287.05          # J/(kg·K)
G0 = 9.80665
P_SEA = 101325.0        # Pa
T_SEA = 288.15          # K
T_REF = 300.0           # K  자유류 기준 온도(전온도 계산용)
T_HIT_IN = 300.0        # K  히터 입구 공기 온도(공기 뱅크 300 K)
MDOT_AIR = 0.5          # kg/s 흡입 유량(250 N급 RC 터보 기준)
LHV_CH4 = 50.0e6        # J/kg
ETA_B = 0.95            # 연소효율
OF_STOICH = 4.0         # kg O2 / kg CH4 (CH4 + 2 O2)
O2_MAKEUP_PER_CH4 = 6.64  # kg O2 / kg CH4 (O2 21 % 복원, 위 머리말 유도)
MW_O2 = 31.998e-3     # kg/mol
MW_CH4 = 16.043e-3    # kg/mol
BANK_P = 200.0e5        # Pa  공기 뱅크 정격
BANK_T = 300.0          # K
BANK_P_MIN = 40.0e5     # Pa  블로다운 하한
ALTS_KM = (10.0, 18.0, 25.0)
MACHS = (1.0, 2.0, 3.0, 4.0, 4.5, 5.0)
RUN_TIMES = (10.0, 30.0)  # s

# ----------------------------------------------------------------------------- 공기 cp(T) : NASA 7계수 (200~6000 K)
# NASA Glenn 계수 (200~1000 K / 1000~6000 K), cp/R = a1 + a2 T + a3 T² + a4 T³ + a5 T⁴
_NASA_AIR_LO = (3.65376671, -1.33781752e-3, 3.29409409e-6, -1.91323465e-9, 2.76565115e-13, -1.23837942e3, 3.90452048)
_NASA_AIR_HI = (2.89633777, 1.51300161e-3, -5.72525309e-7, 9.98249655e-11, -6.51435425e-15, -8.87679477e2, 5.61160356)
_M_AIR = 28.96546e-3   # kg/mol
_RUA = 8.314462618    # J/(mol·K)
_R_SPEC = _RUA / _M_AIR   # 287.05 J/(kg·K)


def _coeffs(T):
    return _NASA_AIR_LO if T < 1000.0 else _NASA_AIR_HI


def cp_air(T):
    """공기 비열 cp(T) [J/(kg·K)]."""
    a1, a2, a3, a4, a5, a6, a7 = _coeffs(T)
    return _R_SPEC * (a1 + a2 * T + a3 * T**2 + a4 * T**3 + a5 * T**4)


def h_air(T):
    """공기 비엔탈피 h(T) [J/kg] — NASA 7계수 다항식 (h = R T (a1 + a2 T/2 + ... + a6/T))."""
    a1, a2, a3, a4, a5, a6, a7 = _coeffs(T)
    return _R_SPEC * T * (a1 + a2 * T / 2.0 + a3 * T**2 / 3.0 + a4 * T**3 / 4.0 + a5 * T**4 / 5.0 + a6 / T)


# ----------------------------------------------------------------------------- 표준대기 (USSA / ICAO 0~32 km)
def atmosphere(h_m):
    """표준대기: (T [K], p [Pa]) 반환. h_m: 고도 [m]."""
    h = h_m
    if h < 11000.0:
        T = T_SEA - 0.0065 * h
        p = P_SEA * (T / T_SEA) ** (G0 / (R_AIR * 0.0065))
    elif h < 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (R_AIR * T))
    else:
        T = 216.65 + 0.001 * (h - 20000.0)
        p = 5474.89 * (T / 216.65) ** (-G0 / (R_AIR * 0.001))
    return T, p


# ----------------------------------------------------------------------------- 1차 설계 계산
def total_ratio(M):
    """(T0/T∞, P0/p∞) — 등엔트로피 총·정 관계."""
    tt = 1.0 + 0.5 * (GAMMA - 1.0) * M * M
    return tt, tt ** (GAMMA / (GAMMA - 1.0))


def heater_load(M, mdot_air=MDOT_AIR):
    """마하 M 모사의 히터 열부하와 CH4/O2 유량, 시험 기체 유량."""
    tt, _ = total_ratio(M)
    T0 = T_REF * tt
    dh = h_air(T0) - h_air(T_HIT_IN)          # J/kg
    Qdot = mdot_air * dh                      # W
    cp_avg = dh / (T0 - T_HIT_IN)             # J/(kg·K) 평균 비열
    mdot_ch4 = Qdot / (LHV_CH4 * ETA_B)       # kg/s
    mdot_o2_st = OF_STOICH * mdot_ch4         # kg/s
    mdot_o2_mk = O2_MAKEUP_PER_CH4 * mdot_ch4  # kg/s
    mdot_o2_tot = mdot_o2_st + mdot_o2_mk
    mdot_test = mdot_air + mdot_ch4 + mdot_o2_tot
    # 시험 기체 조성(몰분율) — 공기 1 kg = 34.66 mol (O2 21 %, N2 79 % 단순화), CH4 n mol/kg-air 연소
    n_ch4 = mdot_ch4 / MW_CH4 / mdot_air           # mol CH4 / kg 공기
    x_o2 = 3.3288 * n_ch4                          # 몰분율 21 % 복원 보충 O2 [mol/kg 공기]
    tot = 34.66 + 3.0 * n_ch4 + x_o2               # CH4+2O2→CO2+2H2O: 3 mol → 3 mol
    y_o2 = (7.279 - 2.0 * n_ch4 + x_o2) / tot
    y_co2 = n_ch4 / tot
    y_h2o = 2.0 * n_ch4 / tot
    y_n2 = 27.38 / tot
    return dict(M=M, T0=T0, dT=T0 - T_HIT_IN, dh=dh, cp_avg=cp_avg, Qdot=Qdot,
                mdot_ch4=mdot_ch4, mdot_o2_st=mdot_o2_st, mdot_o2_mk=mdot_o2_mk,
                mdot_o2_tot=mdot_o2_tot, mdot_test=mdot_test,
                y_O2=y_o2, y_CO2=y_co2, y_H2O=y_h2o, y_N2=y_n2)


def plenum_pressure(M, alt_km):
    """전압 P0 [Pa] — 고도 alt_km 표준대기 정압 p × (1+0.2 M²)^3.5."""
    _, p = atmosphere(alt_km * 1000.0)
    _, pr = total_ratio(M)
    return p * pr


def dc_throat_area(M, P0, mdot=MDOT_AIR, T0=None):
    """직접연결 노즐 목 면적 A* [m²] — 질식 유량식 ṁ = P0 A* /√T0 × √(γ/R) × (2/(γ+1))^((γ+1)/(2(γ-1)))."""
    if T0 is None:
        T0 = T_REF * total_ratio(M)[0]
    C = math.sqrt(GAMMA / R_AIR) * (2.0 / (GAMMA + 1.0)) ** ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))
    return mdot * math.sqrt(T0) / (P0 * C)


def tank_volume(mdot, t_run, P_bank=BANK_P, T_bank=BANK_T, P_min=None):
    """공기 뱅크 체적 [m³]. P_min=None이면 200 bar 정격 이상 기체 체적, 아니면 블로다운 사용 체적."""
    m = mdot * t_run
    V = m * R_AIR * T_bank / P_bank
    if P_min is not None:
        V = V / (1.0 - P_min / P_bank)
    return V


def build_rows():
    rows = []
    for M in MACHS:
        h = heater_load(M)
        row = dict(M=M, T0_K=h["T0"], dT_K=h["dT"], cp_avg_kJkgK=h["cp_avg"] / 1000.0,
                   Qdot_MW=h["Qdot"] / 1e6, mdot_CH4_kgs=h["mdot_ch4"],
                   mdot_O2_stoich_kgs=h["mdot_o2_st"], mdot_O2_makeup_kgs=h["mdot_o2_mk"],
                   mdot_O2_total_kgs=h["mdot_o2_tot"], mdot_test_kgs=h["mdot_test"],
                   y_O2=h["y_O2"], y_CO2=h["y_CO2"], y_H2O=h["y_H2O"], y_N2=h["y_N2"])
        for a in ALTS_KM:
            row["P0_%dkm_kPa" % int(a)] = plenum_pressure(M, a) / 1e3
        P0_18 = plenum_pressure(M, 18.0)
        Astar = dc_throat_area(M, P0_18, mdot=h["mdot_test"])
        row["Dstar_18km_mm"] = math.sqrt(4.0 * Astar / math.pi) * 1e3
        for t in RUN_TIMES:
            row["V_bank_%ds_L_200bar" % int(t)] = tank_volume(MDOT_AIR, t) * 1e3
            row["V_bank_%ds_L_blowdown_40bar" % int(t)] = tank_volume(MDOT_AIR, t, P_min=BANK_P_MIN) * 1e3
        rows.append(row)
    return rows


def scale_rows(flow_ratio):
    """준자유류 확장: 유량 배수(flow_ratio)에 대한 열부하·유량·탱크 체적 (0.5 kg/s 기준 × 배수)."""
    out = []
    for M in MACHS:
        h = heater_load(M, MDOT_AIR * flow_ratio)
        out.append(dict(M=M, mdot_air=MDOT_AIR * flow_ratio, Qdot_MW=h["Qdot"] / 1e6,
                        mdot_CH4_kgs=h["mdot_ch4"], mdot_O2_total_kgs=h["mdot_o2_tot"],
                        V_bank_30s_L_200bar=tank_volume(MDOT_AIR * flow_ratio, 30.0) * 1e3,
                        V_bank_30s_L_blowdown_40bar=tank_volume(MDOT_AIR * flow_ratio, 30.0, P_min=BANK_P_MIN) * 1e3))
    return out


CSV_NAME = "hybrid_ground_test_matrix.csv"
FIELDS = ["M", "T0_K", "dT_K", "cp_avg_kJkgK", "Qdot_MW", "mdot_CH4_kgs", "mdot_O2_stoich_kgs",
          "mdot_O2_makeup_kgs", "mdot_O2_total_kgs", "mdot_test_kgs",
          "y_O2", "y_N2", "y_CO2", "y_H2O",
          "P0_10km_kPa", "P0_18km_kPa", "P0_25km_kPa", "Dstar_18km_mm",
          "V_bank_10s_L_200bar", "V_bank_30s_L_200bar",
          "V_bank_10s_L_blowdown_40bar", "V_bank_30s_L_blowdown_40bar"]


def main(outdir=None):
    rows = build_rows()
    outdir = outdir or os.path.dirname(os.path.abspath(__file__))
    csv_path = os.path.join(outdir, CSV_NAME)
    with open(csv_path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(r[k], 4) if isinstance(r[k], float) else r[k]) for k in FIELDS})

    print("=== 21편 1장 직접연결식 지상연소 시험 셀 — 기준 유량 %.2f kg/s ===" % MDOT_AIR)
    hdr = ("  M   T0[K]   dT[K]  cp[kJ/kgK]  Qdot[MW]  CH4[g/s]  O2_st[g/s]  O2_mk[g/s]  mdot_test  "
           "P0_10  P0_18  P0_25 [kPa]  D*18[mm]  V10[L]  V30[L]  V30bd[L]")
    print(hdr)
    for r in rows:
        print(" %4.1f  %6.0f  %6.0f   %6.3f      %6.3f     %6.1f      %6.1f      %6.1f     %6.3f   "
              "%7.0f %6.0f %6.0f       %5.1f    %5.1f  %5.1f   %5.1f" % (
                  r["M"], r["T0_K"], r["dT_K"], r["cp_avg_kJkgK"], r["Qdot_MW"],
                  r["mdot_CH4_kgs"] * 1e3, r["mdot_O2_stoich_kgs"] * 1e3, r["mdot_O2_makeup_kgs"] * 1e3,
                  r["mdot_test_kgs"], r["P0_10km_kPa"], r["P0_18km_kPa"], r["P0_25km_kPa"],
                  r["Dstar_18km_mm"], r["V_bank_10s_L_200bar"], r["V_bank_30s_L_200bar"],
                  r["V_bank_30s_L_blowdown_40bar"]))
    print("\n=== 시험 기체 조성 (몰분율, M 4.0 예) ===")
    for r in rows:
        print("  M %.1f: O2 %.3f N2 %.3f CO2 %.4f H2O %.4f  | D*18 %.1f mm" % (
            r["M"], r["y_O2"], r["y_N2"], r["y_CO2"], r["y_H2O"], r["Dstar_18km_mm"]))
    print("\n=== 준자유류 확장 (유량 배수) — 30 s 블로다운(200→40 bar) 기준 ===")
    for ratio in (1.0, 3.0, 4.0, 5.0, 6.0):
        sr = scale_rows(ratio)
        print("  유량 ×%.0f (%.2f kg/s): M5 Qdot %.2f MW, CH4 %.1f g/s, V30_bd %.0f L | M4 Qdot %.2f MW, V30_bd %.0f L" % (
            ratio, MDOT_AIR * ratio, sr[-1]["Qdot_MW"], sr[-1]["mdot_CH4_kgs"] * 1e3,
            sr[-1]["V_bank_30s_L_blowdown_40bar"], sr[3]["Qdot_MW"], sr[3]["V_bank_30s_L_blowdown_40bar"]))
    print("\nCSV 저장:", csv_path)
    return rows


if __name__ == "__main__":
    main()
