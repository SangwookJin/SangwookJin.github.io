#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""27편 「연료와 추진제 총람」 1부(프롤로그 + 1~3장) 통합 계산기 — 표준 라이브러리만 사용.

계산 항목
  · 연료별 질량 발열량(LHV)·밀도·부피당 에너지 밀도(MJ/L), 알루미늄 금속 연료
  · 화학양론 공기연료비(AFR), 화학양론 체적비, 가연 한계(LFL/UFL)의 당량비 φ
  · 랩터 2 엔진 질량 유량·O/F 분배·총 추진제·열출력(손계산 예제)
  · 가스 1 kg의 부피(이상 기체), 700 bar 수소 저장 밀도
  · 제트 엔진 TSFC·열/총 효율, 100 kN·10 h 순항 연료량
  · JP-7 재생냉각 열침전(477 kJ/kg·2.53 MW, p22-ch03과 동일)과 흡열 분해 추가 냉각
  · SAF 30 % 블렌드의 밀도·발열량·CO2 저감
  · 고체 추진제 APCP 조성(셔틀 RSRM), r = a·p^n, 평형 연소실 압력, 추력·총임펄스
  · 균열(연소 면적 +20 %)이 압력에 주는 영향, 온도 민감도

실행:  python3 fuels_overview.py  →  fuels_overview.csv
"""
import csv
import math

G0 = 9.80665          # 표준 중력가속도 [m/s²]
R_U = 8.314462618     # 기체상수 [J/(mol·K)]
M_AIR = 28.965        # 공기 몰질량 [g/mol]
P_ATM = 101325.0      # 1 atm [Pa]

rows = []


def add(section, name, value, unit, note=""):
    rows.append(dict(section=section, name=name, value=value, unit=unit, note=note))


def r1(v):
    return round(v, 1)


def r2(v):
    return round(v, 2)


def r3(v):
    return round(v, 3)


# ════════════════════════════════════════════════════════════════
# 0. 프롤로그 — 연료 물성 지도: 질량(LHV)·부피 에너지 밀도
# ════════════════════════════════════════════════════════════════
# (이름, LHV MJ/kg, 저장 밀도 kg/m³, 저장 온도·압력 메모)
FUELS = [
    ("LH2", 119.96, 70.8, "20 K 액체"),
    ("LCH4", 50.0, 422.4, "112 K 액체"),
    ("C3H8", 46.35, 493.0, "25 °C 액체(8.3 bar)"),
    ("C2H4", 47.2, 568.0, "169 K 액체"),
    ("C2H2", 48.2, 618.0, "아세톤 용해·15~25 bar"),
    ("가솔린", 44.4, 745.0, "15 °C 액체"),
    ("Jet A-1", 43.1, 800.0, "15 °C 액체"),
    ("JP-7", 43.5, 790.0, "15 °C 액체"),
    ("RP-1", 43.0, 810.0, "15 °C 액체"),
    ("SAF-HEFA", 44.1, 760.0, "15 °C 액체"),
    ("디젤", 42.6, 850.0, "15 °C 액체"),
    ("알루미늄(Al)", 31.0, 2700.0, "고체 금속 연료"),
]
for name, lhv, rho, memo in FUELS:
    add("p0_prop", name + "_LHV", lhv, "MJ/kg")
    add("p0_prop", name + "_rho", rho, "kg/m3", memo)
    add("p0_prop", name + "_Evol", r1(lhv * rho / 1000.0), "MJ/L", memo)

# 화학양론: CxHy + (x + y/4) O2 → x CO2 + (y/2) H2O
STOICH = [("H2", 0, 2, 2.016), ("CH4", 1, 4, 16.043), ("C3H8", 3, 8, 44.097),
          ("C2H4", 2, 4, 28.054), ("C2H2", 2, 2, 26.038)]
for name, x, y, m in STOICH:
    o2_mol = x + y / 4.0
    afr = o2_mol * (31.998 + 3.76 * 28.0134) / m
    xst = 100.0 / (1.0 + o2_mol * 4.76)
    add("p0_stoich", name + "_AFR", r1(afr), "kg air/kg fuel", "O2 %.2f mol" % o2_mol)
    add("p0_stoich", name + "_Xst", r1(xst), "vol % in air", "화학양론 체적비")

# 메탄 연소열 검산: CH4 + 2 O2 → CO2 + 2 H2O(g)
# ΔHc(LHV) = [ΔHf(CO2) + 2ΔHf(H2O,g)] − ΔHf(CH4)  (표준 생성엔탈피, kJ/mol)
dH_CH4 = (-393.51 + 2 * (-241.826) - (-74.87)) / 16.043 * -1.0  # kJ/g → MJ/kg
add("p0_stoich", "CH4_LHV_check", r1(dH_CH4), "MJ/kg", "생성엔탈피 합산 −802.29 kJ/mol")

# 랩터 2 예제: F 2,300 kN, Isp 327 s, O/F 3.6, 160 s
F_R = 2_300_000.0
ISP_R = 327.0
OF_R = 3.6
TB_R = 160.0
mdot_r = F_R / (ISP_R * G0)
mf_r = mdot_r / (1.0 + OF_R)
mo_r = mdot_r - mf_r
prop_r = mdot_r * TB_R
add("p0_ex2", "raptor_mdot", r1(mdot_r), "kg/s", "F/(Isp·g0)")
add("p0_ex2", "raptor_CH4_mdot", r1(mf_r), "kg/s", "1/(1+O/F)")
add("p0_ex2", "raptor_LOX_mdot", r1(mo_r), "kg/s")
add("p0_ex2", "raptor_prop_160s", r1(prop_r / 1000.0), "t")
add("p0_ex2", "raptor_CH4_160s", r1(mf_r * TB_R / 1000.0), "t")
add("p0_ex2", "raptor_LOX_160s", r1(mo_r * TB_R / 1000.0), "t")
add("p0_ex2", "raptor_thermal_MW", r1(mf_r * 50.0), "MW", "CH4 LHV 50 MJ/kg")
add("p0_ex2", "raptor_Isp_check", r2(F_R / (mdot_r * G0)), "s")

# 손계산 예제 1: 같은 에너지 10 GJ를 LH2와 Jet A-1로
E_NEED = 10_000.0  # MJ
for name, lhv, rho in [("LH2", 119.96, 70.8), ("JetA1", 43.1, 800.0)]:
    mass = E_NEED / lhv
    vol = mass / rho * 1000.0  # L
    add("p0_ex1", name + "_mass_10GJ", r1(mass), "kg")
    add("p0_ex1", name + "_vol_10GJ", r1(vol), "L")
add("p0_ex1", "vol_ratio_LH2_over_Jet", r2((E_NEED / 119.96 / 70.8) / (E_NEED / 43.1 / 800.0)), "–", "LH2/Jet 부피비")

# TSFC·총효율: 100 kN, TSFC 0.55 lb/(lbf·h), V 250 m/s
TSFC_LB = 0.55  # lb/(lbf·h)
tsfc_si = TSFC_LB * 0.45359237 / (4.4482216 * 3600.0)  # kg/(N·s)
mdot_tf = tsfc_si * 100_000.0
add("p0_tsfc", "TSFC_SI", float("%.4e" % tsfc_si), "kg/(N·s)", "0.55 lb/(lbf·h)")
add("p0_tsfc", "mdot_100kN", r2(mdot_tf), "kg/s")
add("p0_tsfc", "Isp_airbreather", int(round(100_000.0 / (mdot_tf * G0))), "s", "정의값 F/(ṁ·g0)")
eta_o = 100_000.0 * 250.0 / (mdot_tf * 43.1e6)
add("p0_tsfc", "eta_overall", r1(eta_o * 100.0), "%", "V 250 m/s · LHV 43.1 MJ/kg")

# ════════════════════════════════════════════════════════════════
# 1장 — 기체 연료: 가연 한계·점화 에너지·소염 거리·당량비
# ════════════════════════════════════════════════════════════════
# (이름, LFL vol%, UFL vol%, Xst vol%, MIE mJ, AIT °C, S_L m/s, d_q mm)
GASES = [
    ("H2", 4.0, 75.0, 29.6, 0.017, 585.0, 2.80, 0.64),
    ("C2H2", 2.5, 100.0, 7.75, 0.017, 305.0, 1.60, 0.65),
    ("C2H4", 2.7, 36.0, 6.54, 0.070, 450.0, 0.70, 1.30),
    ("C3H8", 2.1, 9.5, 4.03, 0.250, 470.0, 0.43, 1.80),
    ("CH4", 5.0, 15.0, 9.51, 0.280, 580.0, 0.37, 2.00),
]
for name, lfl, ufl, xst, mie, ait, sl, dq in GASES:
    def phi_vol(X):
        if X >= 100.0:
            return float("inf")
        return (X / (100.0 - X)) / (xst / (100.0 - xst))
    add("ch01_gas", name + "_LFL", lfl, "vol %")
    add("ch01_gas", name + "_UFL", ufl, "vol %")
    add("ch01_gas", name + "_phi_LFL", r2(phi_vol(lfl)), "–")
    add("ch01_gas", name + "_phi_UFL", ("inf" if ufl >= 100.0 else r2(phi_vol(ufl))), "–")
    add("ch01_gas", name + "_MIE", mie, "mJ")
    add("ch01_gas", name + "_AIT", ait, "°C")
    add("ch01_gas", name + "_SL", sl, "m/s")
    add("ch01_gas", name + "_dq", dq, "mm")

# 가스 1 kg의 부피 (25 °C, 1 atm): V = nRT/P
for name, M in [("H2", 2.016), ("CH4", 16.043), ("C3H8", 44.097)]:
    v = 1000.0 / M * R_U * 298.15 / P_ATM  # m³ per kg
    add("ch01_vol", name + "_m3_per_kg_25C", r2(v), "m3/kg", "이상 기체 25 °C·1 atm")

# 700 bar 수소 저장 밀도 (NIST 근사: 288 K, 70 MPa ≈ 39.4 kg/m³)
rho_h2_700 = 39.4
add("ch01_vol", "H2_700bar_rho", rho_h2_700, "kg/m3", "288 K·70 MPa 근사")
add("ch01_vol", "H2_700bar_Evol", r1(119.96 * rho_h2_700 / 1000.0), "MJ/L")
add("ch01_vol", "H2_700bar_L_per_kg", r1(1000.0 / rho_h2_700), "L/kg")
# 350 bar ≈ 23.7 kg/m³
add("ch01_vol", "H2_350bar_rho", 23.7, "kg/m3")

# 손계산 예제 1: 100 kg LH2 vs Jet A-1
for name, lhv, rho in [("LH2", 119.96, 70.8), ("JetA1", 43.1, 800.0)]:
    add("ch01_ex1", name + "_100kg_vol", r1(100.0 / rho * 1000.0), "L")
    add("ch01_ex1", name + "_100kg_energy", r2(100.0 * lhv / 1000.0), "GJ")

# 손계산 예제 2: CH4 버너 — 공기 22 kg/kg CH4
afr_ch4 = 2 * (31.998 + 3.76 * 28.0134) / 16.043
phi_b = (1.0 / 22.0) / (1.0 / afr_ch4)
excess = (22.0 - afr_ch4) / afr_ch4 * 100.0
add("ch01_ex2", "CH4_AFR_st", r2(afr_ch4), "kg air/kg fuel")
add("ch01_ex2", "burner_phi", r3(phi_b), "–", "AFR 22")
add("ch01_ex2", "burner_excess_air", r1(excess), "%")
add("ch01_ex2", "CH4_AIT_F", r1(580.0 * 9 / 5 + 32), "°F", "580 °C 참고")
# H2 5 vol% = φ?
xst_h2 = 29.6
add("ch01_ex2", "H2_4vol_phi", r2((4.0 / 96.0) / (xst_h2 / (100.0 - xst_h2))), "–", "LFL 4 %")
add("ch01_ex2", "H2_5vol_phi", r2((5.0 / 95.0) / (xst_h2 / (100.0 - xst_h2))), "–", "5 vol %")

# ════════════════════════════════════════════════════════════════
# 2장 — 액체 탄화수소와 항공유
# ════════════════════════════════════════════════════════════════
# (이름, LHV MJ/kg, 밀도 kg/m³, 인화점 °C, 빙점 °C, 황 wt%, 방향족 vol%)
LIQUIDS = [
    ("가솔린", 44.4, 745.0, -43.0, -60.0, 0.0010, 25.0),
    ("Jet A-1", 43.1, 800.0, 38.0, -47.0, 0.30, 25.0),
    ("JP-8", 43.1, 800.0, 38.0, -47.0, 0.30, 25.0),
    ("JP-7", 43.5, 790.0, 60.0, -43.3, 0.10, 5.0),
    ("RP-1", 43.0, 810.0, 60.0, -51.0, 0.0030, 5.0),
    ("SAF-HEFA", 44.1, 760.0, 42.0, -50.0, 0.0, 0.0),
    ("디젤", 42.6, 850.0, 52.0, -12.0, 0.0010, 20.0),
]
for name, lhv, rho, fp, frz, s, arom in LIQUIDS:
    add("ch02_jet", name + "_LHV", lhv, "MJ/kg")
    add("ch02_jet", name + "_rho", rho, "kg/m3")
    add("ch02_jet", name + "_Evol", r1(lhv * rho / 1000.0), "MJ/L")
    add("ch02_jet", name + "_flash", fp, "°C")
    add("ch02_jet", name + "_freeze", frz, "°C")
    add("ch02_jet", name + "_sulfur", s, "wt %")
    add("ch02_jet", name + "_aromatics", arom, "vol %")

# JP-7 재생냉각: −40 → 177 °C, 477 kJ/kg (p22-ch03과 동일), 순항 유량 5.29 kg/s
cp_jp7 = 477.0 / (177.0 - (-40.0))
add("ch02_cool", "JP7_cp_eff", r2(cp_jp7), "kJ/(kg·K)", "477 kJ/kg / 217 K")
add("ch02_cool", "JP7_sensible_40_177", 477.0, "kJ/kg")
add("ch02_cool", "JP7_cruise_mdot", 5.29, "kg/s", "p22-ch03")
add("ch02_cool", "JP7_cool_power", r2(5.29 * 477.0 / 1000.0), "MW", "5.29 kg/s × 477 kJ/kg (p22-ch03 2.53 MW)")
# 흡열 분해 예시: 30 → 500 °C 감열 + 20 % 분해 × 2.5 MJ/kg
sens = cp_jp7 * (500.0 - 30.0) / 1000.0  # MJ/kg
chem = 0.20 * 2.5
add("ch02_cool", "JP7_sensible_30_500", r2(sens), "MJ/kg")
add("ch02_cool", "JP7_chem_20pct", r2(chem), "MJ/kg", "분해 20 % × 2.5 MJ/kg")
add("ch02_cool", "JP7_total_heat_sink", r2(sens + chem), "MJ/kg")
add("ch02_cool", "JP7_total_power_5.29", r2(5.29 * (sens + chem)), "MW")
add("ch02_cool", "JP7_gain_vs_sensible", r2((sens + chem) / sens), "–")

# SAF 30 % HEFA 블렌드
frac = 0.30
rho_b = frac * 760.0 + (1 - frac) * 800.0
lhv_b = frac * 44.1 + (1 - frac) * 43.1
evol_b = frac * (44.1 * 760.0 / 1000.0) + (1 - frac) * (43.1 * 800.0 / 1000.0)
add("ch02_saf", "blend30_rho", r1(rho_b), "kg/m3")
add("ch02_saf", "blend30_LHV", r2(lhv_b), "MJ/kg")
add("ch02_saf", "blend30_Evol", r2(evol_b), "MJ/L")
add("ch02_saf", "blend30_CO2_cut", r1(frac * 70.0), "%", "HEFA 수명주기 −70 % 가정")

# 손계산 예제 1: 100 kN·TSFC 0.55·10 h
fuel_10h = mdot_tf * 36_000.0
add("ch02_ex1", "fuel_10h_t", r1(fuel_10h / 1000.0), "t")
add("ch02_ex1", "energy_10h_TJ", r2(fuel_10h * 43.1e6 / 1e12), "TJ")
add("ch02_ex1", "CO2_10h_t", r1(fuel_10h * 3.16 / 1000.0), "t", "3.16 kg CO2/kg Jet A-1")
# 손계산 예제 2: 정압 비열로 500 °C 냉각 + 분해 20 %
add("ch02_ex2", "sens_1kg_30_500", r2(sens * 1000.0), "kJ/kg")
add("ch02_ex2", "total_1kg", r2((sens + chem) * 1000.0), "kJ/kg")
add("ch02_ex2", "mdot_for_1MW_sensible", r2(1.0 / sens), "kg/s", "1 MW(=1 MJ/s)를 감열만으로")
add("ch02_ex2", "mdot_for_1MW_total", r2(1.0 / (sens + chem)), "kg/s", "흡열 분해까지")
add("ch02_ex2", "mdot_5p29MW_total", r2(5.29), "kg/s", "5.29 kg/s × 1.533 = 8.11 MW")
add("ch02_cool", "mdot_for_1MW_sensible", r2(1.0 / sens), "kg/s")
add("ch02_cool", "mdot_for_1MW_total", r2(1.0 / (sens + chem)), "kg/s")

# ════════════════════════════════════════════════════════════════
# 3장 — 고체 추진제: 조성·연소 속도·그레인·균열
# ════════════════════════════════════════════════════════════════
RSRM = [("AP", 69.6), ("Al", 16.0), ("PBAN", 12.04), ("에폭시 경화제", 1.96), ("Fe2O3", 0.4)]
for name, pct in RSRM:
    add("ch03_comp", "RSRM_" + name, pct, "wt %")
add("ch03_comp", "RSRM_sum", r2(sum(p for _, p in RSRM)), "wt %")
HTPB = [("AP", 68.0), ("Al", 18.0), ("HTPB", 14.0)]
for name, pct in HTPB:
    add("ch03_comp", "HTPB_" + name, pct, "wt %")
add("ch03_comp", "Al_heat", 31.0, "MJ/kg", "2Al + 1.5 O2 → Al2O3 (−1675.7 kJ/mol)")
add("ch03_comp", "APCP_rho", 1820.0, "kg/m3", "AP 68/Al 18/HTPB 14")
add("ch03_comp", "DB_rho", 1660.0, "kg/m3", "더블베이스")
add("ch03_comp", "APCP_Isp_th", 265.0, "s", "70:1 이론(손실 ~20 s)")
add("ch03_comp", "DB_Isp_th", 230.0, "s", "70:1 이론(손실 ~10 s)")
add("ch03_comp", "APCP_Tf", 3400.0, "K", "알루미늄 APCP 화염 온도 어림(문헌 3,200~3,600 K)")

# 연소 속도 법칙 r = a·p^n (p: MPa, r: mm/s) — a 4.5 mm/s, n 0.35
A_RATE, N_RATE = 4.5, 0.35
for p in [3.0, 5.0, 7.0, 10.0, 15.0]:
    add("ch03_rate", "r_at_%gMPa" % p, r2(A_RATE * p ** N_RATE), "mm/s", "a 4.5·n 0.35")
add("ch03_rate", "r_ratio_10_7", r3((10.0 / 7.0) ** N_RATE), "–")
add("ch03_rate", "n_value", N_RATE, "–")

# 평형 연소실 압력: p_c = [ρ_p·a·K·c*]^(1/(1−n))  (a를 Pa·s 단위로)
def p_chamber(rho_p, a_mm, n, K, cstar):
    a_pa = (a_mm / 1000.0) / (1e6 ** n)  # m/s / Pa^n
    return (rho_p * a_pa * K * cstar) ** (1.0 / (1.0 - n)) / 1e6  # MPa

pc_300 = p_chamber(1750.0, A_RATE, N_RATE, 300.0, 1580.0)
pc_200 = p_chamber(1750.0, A_RATE, N_RATE, 200.0, 1580.0)
pc_crack = p_chamber(1750.0, A_RATE, N_RATE, 360.0, 1580.0)
add("ch03_motor", "pc_K300", r2(pc_300), "MPa", "ρp 1750·a 4.5·c* 1580")
add("ch03_motor", "pc_K200", r2(pc_200), "MPa")
add("ch03_motor", "pc_K360", r2(pc_crack), "MPa", "면적 +20 %(균열)")
add("ch03_motor", "pc_ratio_crack", r2(pc_crack / pc_300), "–")
add("ch03_motor", "r_at_pc", r2(A_RATE * pc_300 ** N_RATE), "mm/s")
# web 80 mm (별형) → 연소 시간
for w in [60.0, 80.0, 120.0]:
    add("ch03_motor", "tb_web_%gmm" % w, r1(w / (A_RATE * pc_300 ** N_RATE)), "s")
# 추력: A_t (지름 40 mm), C_F 1.55
At = math.pi * (0.040 / 2.0) ** 2
F_th = 1.55 * pc_300 * 1e6 * At
add("ch03_motor", "At_D40", float("%.4e" % At), "m2")
add("ch03_motor", "thrust_D40_CF155", r1(F_th / 1000.0), "kN")
add("ch03_motor", "total_impulse_9s", r1(F_th * 9.0 / 1000.0), "kN·s", "연소 9 s 가정")
add("ch03_motor", "cstar", 1580.0, "m/s", "APCP 대표값")
add("ch03_motor", "C_F", 1.55, "–", "최적 팽창 어림")

# 온도 민감도: r(T) = r_ref·exp(σ(T−Tref)), σ 0.2 %/K, ΔT 25 K
sigma = 0.002
dT = 25.0
r_ratio = math.exp(sigma * dT)
add("ch03_temp", "sigma_per_K", 0.2, "%/K")
add("ch03_temp", "r_ratio_25K", r3(r_ratio), "–")
add("ch03_temp", "pc_ratio_25K", r3(r_ratio ** (1.0 / (1.0 - N_RATE))), "–")

# 손계산 예제 1: r(7 MPa), r(10 MPa), t_b(80 mm)
add("ch03_ex1", "r_7MPa", r2(A_RATE * 7.0 ** N_RATE), "mm/s")
add("ch03_ex1", "r_10MPa", r2(A_RATE * 10.0 ** N_RATE), "mm/s")
add("ch03_ex1", "tb_80mm_at_pc", r1(80.0 / (A_RATE * pc_300 ** N_RATE)), "s")
# 손계산 예제 2: p_c(K 300), K 360(+20 %), 온도 +25 K
add("ch03_ex2", "pc_K300", r2(pc_300), "MPa")
add("ch03_ex2", "pc_K360", r2(pc_crack), "MPa")
add("ch03_ex2", "pc_ratio_K360", r2(pc_crack / pc_300), "–")
add("ch03_ex2", "pc_ratio_hot25K", r3(r_ratio ** (1.0 / (1.0 - N_RATE))), "–")

with open("/workspace/tmp-p27/fuels_overview.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["section", "name", "value", "unit", "note"])
    w.writeheader()
    for row in rows:
        w.writerow(row)

print("rows:", len(rows))
for r in rows:
    if r["section"] in ("p0_ex1", "p0_ex2", "p0_tsfc", "ch01_ex1", "ch01_ex2", "ch02_ex1", "ch02_ex2",
                        "ch03_ex1", "ch03_ex2", "ch03_motor", "ch03_temp", "ch03_rate", "ch02_cool", "ch02_saf"):
        print(r["section"], r["name"], r["value"], r["unit"], r["note"])
