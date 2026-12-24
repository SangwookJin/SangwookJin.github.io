#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
propellant_compare_1d.py — 27편 2부(4~6장) 통합 1D 비교 계산기
연료와 추진제 총람 · 하이퍼골릭(4장) · 극저온 산화제/단일/하이브리드/그린(5장) ·
극초음속 흡열 연료와 전 연료·추진제 1D 통합 비교(6장)

표준 라이브러리만 사용한다. 실행하면 콘솔 요약을 찍고, 같은 폴더에
propellant_compare_1d.csv (section, name, value, unit, note)를 쓴다.

    python3 propellant_compare_1d.py
    python3 propellant_compare_1d.py --csv out.csv

수치의 기준: LHV는 액체(또는 상온) 기준 문헌값, 밀도는 20 °C(극저온 유체는 비점)
부근, I_sp는 진공·평형 팽창 문헌값의 어림이다. 손계산 예제(4~6장)의 검산도 이 스크립트로 한다.
"""

import csv
import math
import os
import sys

G0 = 9.80665          # 표준 중력 가속도 [m/s²]
R_U = 8.314462618     # 보편 기체 상수 [J/(mol·K)]
P_ATM = 101325.0      # 표준 대기압 [Pa]

# ============================================================================
#  4장 — 하이퍼골릭 추진제 (닿으면 타는 두 액체)
# ============================================================================
# 분자량 [g/mol], 밀도 [kg/L], LHV [MJ/kg] (연료만)
HYPER_FUELS = {
    "N2H4": dict(kor="하이드라진", formula="N₂H₄", M=32.05, rho=1.004, lhv=19.4),
    "MMH":  dict(kor="메틸히드라진(MMH)", formula="CH₃NHNH₂", M=46.07, rho=0.874, lhv=28.3),
    "UDMH": dict(kor="비대칭 디메틸히드라진(UDMH)", formula="(CH₃)₂NNH₂", M=60.10, rho=0.793, lhv=32.9),
    "A50":  dict(kor="에어로진-50 (N₂H₄/UDMH 50:50)", formula="N₂H₄+UDMH", M=44.0, rho=0.900, lhv=26.1),
    "TEA":  dict(kor="트라이에틸알루미늄(TEA)", formula="Al(C₂H₅)₃", M=114.17, rho=0.837, lhv=0.0),
}
HYPER_OX = {
    "N2O4": dict(kor="사산화이질소(NTO)", formula="N₂O₄", M=92.01, rho=1.443, bp=21.15, mp=-11.2),
    "MON3": dict(kor="혼합 산화질소 MON-3 (N₂O₄+3 wt% NO)", formula="N₂O₄·NO", M=92.0, rho=1.446, bp=20.0, mp=-11.0),
    "IRFNA": dict(kor="적발연질산(IRFNA)", formula="HNO₃+NO₂+HF", M=63.0, rho=1.59, bp=86.0, mp=-42.0),
    "H2O2_95": dict(kor="과산화수소 95 %", formula="H₂O₂", M=34.02, rho=1.41, bp=150.0, mp=-11.0),
}

# 대표 조합: (이름, 연료키, 산화제키, 운용 O/F, 이론 진공 Isp [s], 점화 지연 [ms], 용도)
HYPER_COMBOS = [
    dict(name="MMH / NTO", fuel="MMH", ox="N2O4", OF=2.16, isp=320, idt=1.45, idt_range="1~3 ms",
         use="셔틀 OMS·RCS, 드래곤, 오리온 ESM"),
    dict(name="UDMH / NTO", fuel="UDMH", ox="N2O4", OF=2.10, isp=318, idt=4.0, idt_range="수 ms",
         use="프로톤-M (RD-253/275), 롱마치 2F~4"),
    dict(name="에어로진-50 / NTO", fuel="A50", ox="N2O4", OF=2.00, isp=318, idt=3.0, idt_range="수 ms",
         use="아폴로 LM·기타, 타이탄 II"),
    dict(name="N₂H₄ / NTO", fuel="N2H4", ox="N2O4", OF=1.30, isp=325, idt=2.5, idt_range="1~3 ms",
         use="시험·우주발사체 상단"),
    dict(name="MMH / IRFNA", fuel="MMH", ox="IRFNA", OF=2.70, isp=300, idt=5.0, idt_range="2.5~10.5 ms",
         use="구형 전술 미사일"),
    dict(name="TEA-TEB / LOX (점화 보조)", fuel="TEA", ox="N2O4", OF=0.05, isp=0, idt=0.01, idt_range="~µs",
         use="팰컨 9·새턴 F-1 점화 플러그"),
]

# 4장 손계산 — 반응식·혼합물 밀도·점화 지연 동안 쌓이는 양
def ch04_reactants():
    rows = []
    # 2 N2H4 + N2O4 → 3 N2 + 4 H2O
    lhs = 2 * HYPER_FUELS["N2H4"]["M"] + HYPER_OX["N2O4"]["M"]
    rhs = 3 * 28.014 + 4 * 18.015
    rows.append(("ch04/eq/hydrazine_NTO_lhs", round(lhs, 2), "g", "2 N2H4 + N2O4 좌변 질량"))
    rows.append(("ch04/eq/hydrazine_NTO_rhs", round(rhs, 2), "g", "3 N2 + 4 H2O 우변 질량"))
    rows.append(("ch04/eq/hydrazine_NTO_OF", round(HYPER_OX["N2O4"]["M"] / (2 * HYPER_FUELS["N2H4"]["M"]), 3), "–", "화학양론 O/F (N2H4)"))
    # MMH + 1.25 N2O4 → CO2 + 3 H2O + 2.25 N2
    rows.append(("ch04/eq/MMH_stoich_OF", round(1.25 * HYPER_OX["N2O4"]["M"] / HYPER_FUELS["MMH"]["M"], 3), "–", "MMH 화학양론 O/F (1.25 mol N2O4)"))
    rows.append(("ch04/eq/MMH_operating_OF", 2.16, "–", "MMH/NTO 운용 O/F (연료 과잉)"))
    return rows


def bulk_density(fuel_rho, ox_rho, OF):
    """1 kg 연료 + OF kg 산화제 혼합물의 부피 밀도 [kg/L]."""
    return (1.0 + OF) / (1.0 / fuel_rho + OF / ox_rho)


def ch04_mix_and_delay():
    rows = []
    for c in HYPER_COMBOS[:4]:
        f = HYPER_FUELS[c["fuel"]]; o = HYPER_OX[c["ox"]]
        rb = bulk_density(f["rho"], o["rho"], c["OF"])
        rows.append(("ch04/mix/%s/bulk_density" % c["fuel"] + "_" + c["ox"], round(rb, 3), "kg/L",
                     "%s O/F %.2f → 1 L에 %.2f kg" % (c["name"], c["OF"], rb)))
        rows.append(("ch04/mix/%s/mix_LHV" % c["fuel"] + "_" + c["ox"], round(f["lhv"] / (1 + c["OF"]), 2), "MJ/kg",
                     "연료 LHV ÷ (1+O/F) — 산화제 질량 포함"))
    # LOX/RP-1 비교
    rb_rp1 = bulk_density(0.810, 1.141, 2.56)
    rows.append(("ch04/mix/RP1_LOX/bulk_density", round(rb_rp1, 3), "kg/L", "비교: LOX/RP-1 O/F 2.56"))
    # 100 kg 추진제 부피
    rb_mmh = bulk_density(HYPER_FUELS["MMH"]["rho"], HYPER_OX["N2O4"]["rho"], 2.16)
    rows.append(("ch04/ex1/MMH_kg_in_100kg", round(100 / (1 + 2.16), 2), "kg", "O/F 2.16, 100 kg 중 MMH"))
    rows.append(("ch04/ex1/NTO_kg_in_100kg", round(100 * 2.16 / (1 + 2.16), 2), "kg", "100 kg 중 NTO"))
    rows.append(("ch04/ex1/MMH_NTO_volume_100kg", round(100 / rb_mmh, 2), "L", "100 kg ÷ 1.196 kg/L"))
    rows.append(("ch04/ex1/RP1_LOX_volume_100kg", round(100 / rb_rp1, 2), "L", "비교: 100 kg ÷ 1.024 kg/L"))
    rows.append(("ch04/ex1/volume_ratio", round((100 / rb_mmh) / (100 / rb_rp1), 2), "–", "MMH/NTO 부피 ÷ RP-1/LOX 부피"))
    # 점화 지연 동안 쌓이는 추진제
    for mdot in (12.0, 50.0):
        for tau in (1.0, 3.0, 10.0):
            rows.append(("ch04/ex2/delay_pool_%gkgps_%gms" % (mdot, tau), round(mdot * tau, 1), "g",
                         "ṁ·τ — 점화 지연 %.0f ms, 유량 %.0f kg/s" % (tau, mdot)))
    # 1 L N2O4 → NO2 기체
    n_n2o4 = HYPER_OX["N2O4"]["rho"] / (HYPER_OX["N2O4"]["M"] / 1000.0)   # mol/L
    rows.append(("ch04/ex2/N2O4_mol_per_L", round(n_n2o4, 2), "mol/L", "1.443 kg/L ÷ 0.09201 kg/mol"))
    for T in (298.15, 400.0):
        v_no2 = 2 * n_n2o4 * R_U * T / P_ATM * 1000.0   # L
        rows.append(("ch04/ex2/NO2_gas_L_per_L_N2O4_%dK" % int(T), round(v_no2, 1), "L/L",
                     "완전 해리 N2O4 → 2 NO2, %d K, 1 atm" % int(T)))
    # 평형 해리도: N2O4 ⇌ 2 NO2, 298 K Kp ≈ 0.14 atm (1 atm 기준) → alpha = sqrt(Kp/(4+Kp))
    kp = 0.14
    alpha = math.sqrt(kp / (4.0 + kp))
    n_tot = n_n2o4 * (1.0 + alpha)
    v_eq = n_tot * R_U * 298.15 / P_ATM * 1000.0
    rows.append(("ch04/ex2/N2O4_alpha_298K", round(alpha, 3), "–", "평형 해리도 α (Kp 0.14 atm, 1 atm)"))
    rows.append(("ch04/ex2/NO2_gas_L_per_L_N2O4_298K_eq", round(v_eq, 1), "L/L",
                 "평형 N2O4 ⇌ 2 NO2 (298 K, 1 atm) — n0(1+α)RT/P"))
    return rows


# ============================================================================
#  5장 — 극저온 산화제 · 단일 · 하이브리드 · 그린 추진제
# ============================================================================
OXIDIZERS = [
    # 이름, 화학식, 분자량, 액체 밀도 kg/L, 비점 °C, 특징, 취급 등급
    ("LOX", "O₂", 32.00, 1.141, -183.0, "무독·강산화제·극저온", "D"),
    ("F2", "F₂", 38.00, 1.505, -188.0, "최강 산화제·맹독·HF 배기", "E"),
    ("ClF3", "ClF₃", 92.45, 1.770, 11.8, "불소계·거의 모든 것을 태움", "E"),
    ("N2O4", "N₂O₄", 92.01, 1.443, 21.15, "상온 저장·맹독·발암", "E"),
    ("H2O2_98", "H₂O₂ 98 %", 34.02, 1.43, 150.2, "분해 폭발·피부 화상", "D"),
    ("H2O2_87", "H₂O₂ 87.5 %", 34.02, 1.37, 147.0, "고농도 과산화수소(HTP) 기준", "C"),
    ("N2O", "N₂O", 44.01, 1.23, -88.5, "20 °C 포화 증기압 50 bar·자기 가압", "C"),
]

# 단일 추진제: 이름, 조성/반응, 밀도 kg/L, 이론 Isp [s], 특징
MONOPROPS = [
    ("히드라진 N₂H₄ (Shell 405)", "N₂H₄ → N₂ + 2H₂ / NH₃", 1.004, 236, "발암·맹독, SCAPE 취급, 1960년대~ 운용"),
    ("LMP-103S (ADN)", "ADN 63.0 · MeOH 18.4 · NH₃ 4.6 · H₂O 14.0 wt%", 1.24, 253, "ECAPS, PRISMA·SkySat 비행"),
    ("AF-M315E / ASCENT (HAN)", "HAN + 물 + 수용성 연료(조성 비공개)", 1.47, 266, "AFRL·NASA, GPIM 2019 비행"),
    ("SHP-163 (HAN)", "HAN 73.6 · MeOH 16.3 · AN 3.9 · H₂O 6.2 wt%", 1.40, 276, "일본 HAN계, 70 bar 기준"),
    ("과산화수소 87.5 %", "2 H₂O₂ → 2 H₂O + O₂", 1.37, 166, "은 촉매 분해, 무독(고농도는 위험)"),
]

# 하이브리드 회귀율: r [m/s] = a · G^n (G [kg/m²s]); 표기는 mm/s용으로 ×1000
HYBRID = [
    dict(name="LOX / HTPB", a_mm=9.29e-3, n=0.852, rho_f=0.930, OF=2.30, isp=310,
         note="고전적 하이브리드 — 고무(HTPB) 연료"),
    dict(name="LOX / 파라핀 왁스", a_mm=9.10e-2, n=0.690, rho_f=0.900, OF=2.30, isp=315,
         note="스탠퍼드 SP-1a — 액체층 비산(entrainment)으로 3~4배"),
    dict(name="N₂O / HTPB", a_mm=1.87e-1, n=0.347, rho_f=0.930, OF=7.00, isp=295,
         note="SpaceShipOne·Two — 자기 가압 N₂O"),
    dict(name="N₂O / PE", a_mm=1.04e-1, n=0.352, rho_f=0.950, OF=6.50, isp=290,
         note="폴리에틸렌 연료"),
]


def ch05_rows():
    rows = []
    # 극저온 산화제
    for nm, f, M, rho, bp, note, grade in OXIDIZERS:
        rows.append(("ch05/ox/%s/density" % nm, rho, "kg/L", note))
        rows.append(("ch05/ox/%s/nbp" % nm, bp, "°C", note))
        rows.append(("ch05/ox/%s/grade" % nm, grade, "A~E", "취급 안전 등급(낮을수록 안전)"))
    # LOX의 산소 밀도: 1 L 액체 O2 → 기체 부피 (20 °C)
    n_o2 = 1.141 / 0.032
    rows.append(("ch05/ox/LOX_gas_L_per_L", round(n_o2 * R_U * 293.15 / P_ATM * 1000.0, 1), "L/L", "1 L LOX → 20 °C 기체 O₂"))
    # 산화제 별 이론 O/F 예시
    rows.append(("ch05/ox/LOX_RP1_OF", 2.56, "–", "LOX/RP-1 (액체 로켓 대표)"))
    rows.append(("ch05/ox/LOX_LH2_OF", 6.00, "–", "LOX/LH₂ (랩터 2·RS-25 계열)"))
    rows.append(("ch05/ox/LOX_CH4_OF", 3.60, "–", "LOX/CH₄ (랩터 2)"))
    # 단일 추진제
    for nm, comp, rho, isp, note in MONOPROPS:
        key = nm.split()[0].replace("(", "").replace(")", "").replace("N₂H₄", "N2H4")
        rows.append(("ch05/mono/%s/density" % key, rho, "kg/L", note))
        rows.append(("ch05/mono/%s/isp_vac" % key, isp, "s", note))
        rows.append(("ch05/mono/%s/density_impulse" % key, round(rho * isp, 1), "s·g/cm³", "ρ·Isp (부피당 임펄스)"))
    # 히드라진 분해 에너지
    # N2H4(l) ΔHf = +50.63 kJ/mol; NH3(g) = -46.1 kJ/mol
    dh_n2h4 = 50.63
    dh_n2h4_to_n2h2 = dh_n2h4  # N2H4(l) → N2 + 2H2 : +50.63 kJ/mol 방출
    dh_nh3 = -(4 * (-46.11) - 3 * dh_n2h4) / 3.0  # 3 N2H4 → 4 NH3 + N2 (kJ/mol N2H4)
    rows.append(("ch05/mono/N2H4/decomp_to_N2_H2_MJ_kg", round(dh_n2h4_to_n2h2 * 1000 / 32.05 / 1000, 3), "MJ/kg", "N₂H₄(l) → N₂ + 2H₂ · ΔH = −50.63 kJ/mol"))
    rows.append(("ch05/mono/N2H4/decomp_to_NH3_MJ_kg", round(dh_nh3 * 1000 / 32.05 / 1000, 3), "MJ/kg", "3 N₂H₄ → 4 NH₃ + N₂ · ΔH = −336.2 kJ / 3 mol"))
    rows.append(("ch05/mono/N2H4/N2_mass_per_kg", round(28.014 / 32.05, 3), "kg/kg", "1 kg 히드라진 → N₂"))
    rows.append(("ch05/mono/N2H4/H2_mass_per_kg", round(4.032 / 32.05, 3), "kg/kg", "1 kg 히드라진 → H₂ (2 mol)"))
    # 히드라진 모노프로펠런트: 10 N, Isp 220 s → ṁ, 100 s 분사량
    for F in (1.0, 10.0, 22.0):
        mdot = F / (G0 * 220.0)
        rows.append(("ch05/ex1/mdot_%gN" % F, round(mdot * 1000, 2), "g/s", "F/(g0·Isp), Isp 220 s"))
    rows.append(("ch05/ex1/prop_500kg_500ms", round(500 * (1 - math.exp(-500 / (G0 * 220.0))), 1), "kg",
                 "500 kg 위성 Δv 500 m/s, Isp 220 s"))
    rows.append(("ch05/ex1/prop_500kg_500ms_green252", round(500 * (1 - math.exp(-500 / (G0 * 252.0))), 1), "kg",
                 "같은 Δv, LMP-103S Isp 252 s (질량만)"))
    rows.append(("ch05/ex1/tank_vol_hydrazine", round(500 * (1 - math.exp(-500 / (G0 * 220.0))) / 1.004, 1), "L", "Isp 220 s · rho 1.004 kg/L"))
    rows.append(("ch05/ex1/tank_vol_LMP103S", round(500 * (1 - math.exp(-500 / (G0 * 252.0))) / 1.24, 1), "L", "Isp 252 s · rho 1.24 kg/L"))
    # 과산화수소 분해열: 2 H2O2(l) → 2 H2O(l) + O2; ΔH = -196.0 kJ / 2 mol
    dh_h2o2 = 196.0
    rows.append(("ch05/ox/H2O2_decomp_MJ_kg", round(dh_h2o2 / (2 * 34.02), 2), "MJ/kg", "2 H₂O₂(l) → 2 H₂O(l) + O₂ · 98 kJ/mol H₂O₂ (100 % 기준)"))
    rows.append(("ch05/ox/H2O2_87p5_decomp_MJ_kg", round(dh_h2o2 / (2 * 34.02) * 0.875, 2), "MJ/kg", "87.5 wt% H₂O₂ 1 kg당 (물 12.5 %는 가열에 쓰임)"))
    # 하이브리드 회귀율
    for h in HYBRID:
        for G in (100.0, 300.0, 600.0):
            rd = h["a_mm"] * (G ** h["n"])
            rows.append(("ch05/hybrid/%s/r_at_%d" % (h["name"].replace(" / ", "_").replace("₂", "2").replace(" ", "_"), G),
                         round(rd, 2), "mm/s", "r = a·G^n, G %d kg/m²s" % G))
        rb = bulk_density(h["rho_f"], 1.141 if h["name"].startswith("LOX") else 1.23, h["OF"])
        rows.append(("ch05/hybrid/%s/bulk_density" % h["name"].replace(" / ", "_").replace("₂", "2").replace(" ", "_"),
                     round(rb, 3), "kg/L", "O/F %.1f" % h["OF"]))
    # 예제: LOX/HTPB 포트 G 300, 웹 15 mm
    rd300 = 9.29e-3 * 300 ** 0.852
    rows.append(("ch05/ex2/LOX_HTPB_r_300", round(rd300, 2), "mm/s", "r = 0.00929·300^0.852"))
    rows.append(("ch05/ex2/LOX_HTPB_tburn_15mm", round(15.0 / rd300, 1), "s", "웹 15 mm ÷ r"))
    rows.append(("ch05/ex2/LOX_HTPB_r_ratio_600_300", round((600 / 300) ** 0.852, 2), "–", "G 두 배 → 회귀율 배수"))
    rows.append(("ch05/ex2/paraffin_r_300", round(9.10e-2 * 300 ** 0.690, 2), "mm/s", "LOX/파라핀 SP-1a"))
    # 하이브리드 질량 유량: 포트 D 100 mm, L 500 mm, G_ox 300 kg/m²s, ρ_f 900 kg/m³
    rd_p = 9.10e-2 * 300 ** 0.690          # mm/s
    A_port = math.pi * (0.05 ** 2)          # m²
    m_ox = 300.0 * A_port                   # kg/s
    m_f = 900.0 * (rd_p / 1000.0) * math.pi * 0.10 * 0.50
    rows.append(("ch05/ex2/port_area_D100", round(A_port, 5), "m²", "π(0.05)²"))
    rows.append(("ch05/ex2/mdot_ox_G300", round(m_ox, 2), "kg/s", "G_ox·A_port = 300×0.00785"))
    rows.append(("ch05/ex2/mdot_f_paraffin", round(m_f, 2), "kg/s", "ρ_f·r·πDL = 900×0.00466×π×0.1×0.5"))
    rows.append(("ch05/ex2/OF_paraffin_300", round(m_ox / m_f, 2), "–", "ṁ_ox/ṁ_f (G 300, D 100 mm, L 500 mm)"))
    rows.append(("ch05/ex2/tburn_paraffin_15mm", round(15.0 / rd_p, 1), "s", "웹 15 mm ÷ 4.66 mm/s"))
    return rows


# ============================================================================
#  6장 — 극초음속 흡열 연료 · 고밀도 연료 · 통합 1D 비교
# ============================================================================
# 공기흡입 연료 8종 — LHV [MJ/kg], 액체 밀도 [kg/L], 화학양론 AFR [kg 공기/kg 연료], 취급 등급
AIR = [
    dict(key="H2", name="수소 H₂", lhv=120.0, rho=0.0708, afr=34.3, grade="E", note="질량 최강, 부피·누설 최악"),
    dict(key="CH4", name="메탄 CH₄", lhv=50.0, rho=0.4225, afr=17.1, grade="D", note="LNG·랩터, 코킹 적음"),
    dict(key="C3H8", name="프로판 C₃H₈ (LPG)", lhv=46.4, rho=0.493, afr=15.6, grade="C", note="상온 8.3 bar"),
    dict(key="C2H4", name="에틸렌 C₂H₄", lhv=47.2, rho=0.568, afr=14.7, grade="D", note="극초음속 점화 파일럿"),
    dict(key="C2H2", name="아세틸렌 C₂H₂", lhv=48.2, rho=0.618, afr=13.2, grade="E", note="2.5~100 % 가연·분해 폭발"),
    dict(key="JETA1", name="Jet A-1 (등유)", lhv=43.0, rho=0.800, afr=15.0, grade="B", note="여객기 표준"),
    dict(key="JP7", name="JP-7", lhv=43.3, rho=0.790, afr=15.0, grade="B", note="SR-71·X-51A, 인화점 60 °C"),
    dict(key="JP10", name="JP-10", lhv=42.1, rho=0.940, afr=14.1, grade="B", note="고밀도 미사일 연료"),
]

# 로켓 조합 8종 — O/F, 이론 진공 Isp [s], 밀도 [kg/L], 취급 등급
ROCKET = [
    dict(key="LOX_LH2", name="LOX / LH₂", fuel="LH₂", rho_f=0.0708, ox="LOX", rho_ox=1.141, OF=6.00, isp=455, lhv_f=120.0, grade="D", note="질량 최강, 부피 큼"),
    dict(key="LOX_CH4", name="LOX / CH₄", fuel="CH₄", rho_f=0.4225, ox="LOX", rho_ox=1.141, OF=3.60, isp=369, lhv_f=50.0, grade="D", note="랩터 2·스타십"),
    dict(key="LOX_RP1", name="LOX / RP-1", fuel="RP-1", rho_f=0.810, ox="LOX", rho_ox=1.141, OF=2.56, isp=353, lhv_f=43.0, grade="C", note="누리호·새턴"),
    dict(key="H2O2_RP1", name="H₂O₂(90 %) / RP-1", fuel="RP-1", rho_f=0.810, ox="H₂O₂", rho_ox=1.390, OF=7.80, isp=330, lhv_f=43.0, grade="C", note="블랙 애로우"),
    dict(key="NTO_MMH", name="NTO / MMH", fuel="MMH", rho_f=0.874, ox="NTO", rho_ox=1.443, OF=2.16, isp=320, lhv_f=28.3, grade="E", note="하이퍼골릭·발암"),
    dict(key="NTO_UDMH", name="NTO / UDMH", fuel="UDMH", rho_f=0.793, ox="NTO", rho_ox=1.443, OF=2.10, isp=318, lhv_f=32.9, grade="E", note="프로톤·롱마치"),
    dict(key="LOX_HTPB", name="LOX / HTPB (하이브리드)", fuel="HTPB", rho_f=0.930, ox="LOX", rho_ox=1.141, OF=2.30, isp=310, lhv_f=43.0, grade="C", note="고체 연료+액체 산화제"),
    dict(key="N2O_HTPB", name="N₂O / HTPB (하이브리드)", fuel="HTPB", rho_f=0.930, ox="N₂O", rho_ox=1.230, OF=7.00, isp=295, lhv_f=43.0, grade="C", note="SpaceShipOne·Two"),
]

# 등급 점수: A=1(가장 안전) ~ E=5(맹독·발암·자연발화)
GRADE_SCORE = {"A": 1, "B": 2, "C": 3, "D": 4, "E": 5}
GRADE_LABEL = {"A": "A · 안전", "B": "B · 보통", "C": "C · 주의",
               "D": "D · 극저온/고압 폭발", "E": "E · 맹독·자연발화"}

# 극초음속 흡열 연료 — JP-7·JP-10·Norpar-12
ENDOTHERMIC = [
    dict(key="JP7", name="JP-7", lhv=43.3, rho=0.790, flash=60.0, freeze=-43.3,
         sensible=1033.0, endo=500.0, note="SR-71·X-51A, 열분해(크래킹) 흡열"),
    dict(key="JP10", name="JP-10 (exo-THDCPD)", lhv=42.1, rho=0.940, flash=54.0, freeze=-79.0,
         sensible=940.0, endo=300.0, note="미사일용 고밀도 연료 (C₁₀H₁₆)"),
    dict(key="Norpar12", name="Norpar-12 (n-도데칸 계열)", lhv=44.1, rho=0.750, flash=71.0, freeze=-9.6,
         sensible=1090.0, endo=450.0, note="모델 흡열 연료 연구 표준"),
    dict(key="RJ4", name="RJ-4", lhv=41.5, rho=0.940, flash=60.0, freeze=-40.0,
         sensible=900.0, endo=250.0, note="램제트용 합성 고밀도 연료"),
    dict(key="RJ5", name="RJ-5", lhv=41.0, rho=1.080, flash=93.0, freeze=-29.0,
         sensible=850.0, endo=250.0, note="부피당 에너지 최고급 (밀도 1.08)"),
    dict(key="Quadricyclane", name="쿼드리사이클란", lhv=43.0, rho=0.985, flash=49.0, freeze=-3.0,
         sensible=880.0, endo=200.0, note="고장력 고리 분자, 실험 단계"),
]


def air_metrics(f, eta=0.30):
    vol = f["lhv"] * f["rho"]                  # MJ/L
    q_air = f["lhv"] / f["afr"]                # MJ per kg air
    dv = math.sqrt(2.0 * eta * q_air * 1e6)    # m/s (이상 램제트, η 0.30)
    return vol, q_air, dv


def rocket_metrics(r):
    rb = bulk_density(r["rho_f"], r["rho_ox"], r["OF"])
    mix_lhv = r["lhv_f"] / (1.0 + r["OF"])     # MJ per kg propellant (연료 연소열만)
    vol_imp = rb * r["isp"] * G0 / 1000.0      # N·s/L → kN·s/L
    v1 = (math.exp(1000.0 / (G0 * r["isp"])) - 1.0) / rb * 1000.0 / 1000.0   # L/kg (Δv 1 km/s)
    v3 = (math.exp(3000.0 / (G0 * r["isp"])) - 1.0) / rb * 1000.0 / 1000.0   # L/kg (Δv 3 km/s)
    return rb, mix_lhv, vol_imp, v1, v3


def ch06_rows():
    rows = []
    for f in AIR:
        vol, q_air, dv = air_metrics(f)
        rows.append(("ch06/air/%s/LHV" % f["key"], f["lhv"], "MJ/kg", f["note"]))
        rows.append(("ch06/air/%s/density" % f["key"], f["rho"], "kg/L", "액체(비점) 기준" if f["rho"] < 0.7 else "상온·비점 부근"))
        rows.append(("ch06/air/%s/vol_LHV" % f["key"], round(vol, 2), "MJ/L", "LHV × 밀도"))
        rows.append(("ch06/air/%s/AFR_stoich" % f["key"], f["afr"], "kg/kg", "화학양론 공기/연료 질량비"))
        rows.append(("ch06/air/%s/Q_air" % f["key"], round(q_air, 3), "MJ/kg 공기", "LHV ÷ AFR"))
        rows.append(("ch06/air/%s/dV_ideal_eta30" % f["key"], round(dv, 0), "m/s", "sqrt(2·0.30·Q_air)"))
        rows.append(("ch06/air/%s/grade" % f["key"], f["grade"], "A~E", GRADE_LABEL[f["grade"]]))
    for r in ROCKET:
        rb, mix_lhv, vol_imp, v1, v3 = rocket_metrics(r)
        rows.append(("ch06/rocket/%s/OF" % r["key"], r["OF"], "–", "질량 혼합비 O/F"))
        rows.append(("ch06/rocket/%s/bulk_density" % r["key"], round(rb, 3), "kg/L", "1 kg 연료 + OF kg 산화제"))
        rows.append(("ch06/rocket/%s/mix_LHV" % r["key"], round(mix_lhv, 2), "MJ/kg", "연료 LHV ÷ (1+O/F)"))
        rows.append(("ch06/rocket/%s/isp_vac" % r["key"], r["isp"], "s", "이론 진공(문헌 어림)"))
        rows.append(("ch06/rocket/%s/vol_impulse" % r["key"], round(vol_imp, 2), "kN·s/L", "ρ_bulk·Isp·g0"))
        rows.append(("ch06/rocket/%s/Vtank_dv1" % r["key"], round(v1, 3), "L/kg", "Δv 1 km/s 탱크 부피 / 최종 1 kg당"))
        rows.append(("ch06/rocket/%s/Vtank_dv3" % r["key"], round(v3, 3), "L/kg", "Δv 3 km/s 탱크 부피 / 최종 1 kg당"))
        rows.append(("ch06/rocket/%s/grade" % r["key"], r["grade"], "A~E", GRADE_LABEL[r["grade"]]))
    # 흡열 연료
    for e in ENDOTHERMIC:
        rows.append(("ch06/endo/%s/LHV" % e["key"], e["lhv"], "MJ/kg", e["note"]))
        rows.append(("ch06/endo/%s/vol_LHV" % e["key"], round(e["lhv"] * e["rho"], 1), "MJ/L", "LHV × 밀도"))
        rows.append(("ch06/endo/%s/total_heat_sink" % e["key"], round(e["sensible"] + e["endo"], 0), "kJ/kg", "현열 + 화학 흡열"))
        rows.append(("ch06/endo/%s/chem_share" % e["key"], round(100 * e["endo"] / (e["sensible"] + e["endo"]), 1), "%", "화학 흡열 비중"))
        rows.append(("ch06/endo/%s/flash" % e["key"], e["flash"], "°C", "인화점"))
        rows.append(("ch06/endo/%s/freeze" % e["key"], e["freeze"], "°C", "빙점"))
    # 6장 손계산 1 — 흡열 냉각 1 MW 열부하
    for q in (1000.0,):
        rows.append(("ch06/ex1/JP7_sensible_flow", round(q / 1033.0, 3), "kg/s", "1 MW 열부하 ÷ 1,033 kJ/kg (현열만)"))
        rows.append(("ch06/ex1/JP7_total_flow", round(q / 1533.0, 3), "kg/s", "1 MW ÷ 1,533 kJ/kg (현열+흡열)"))
        rows.append(("ch06/ex1/flow_reduction_pct", round(100 * (1 - 1033.0 / 1533.0), 1), "%", "흡열 반응으로 줄어든 연료 유량"))
    # 열분해: 1 kg JP-7 30→500 °C
    rows.append(("ch06/ex1/JP7_sensible_30_500", 1033.0, "kJ/kg", "ΔT 470 K × cp 2.20 kJ/(kg·K)"))
    rows.append(("ch06/ex1/JP7_endo_500", 500.0, "kJ/kg", "열분해·크래킹 화학 흡열"))
    rows.append(("ch06/ex1/JP7_total_30_500", 1533.0, "kJ/kg", "합계"))
    # 6장 손계산 2 — JP-10 vs Jet A-1 1,000 L
    e_jp10 = 42.1 * 0.940 * 1000.0      # MJ
    e_jet = 43.0 * 0.800 * 1000.0
    rows.append(("ch06/ex2/JP10_1000L", round(e_jp10 / 1000.0, 1), "GJ", "1,000 L × 0.94 kg/L × 42.1 MJ/kg"))
    rows.append(("ch06/ex2/JetA1_1000L", round(e_jet / 1000.0, 1), "GJ", "1,000 L × 0.80 kg/L × 43.0 MJ/kg"))
    rows.append(("ch06/ex2/gain_pct", round(100 * (e_jp10 / e_jet - 1), 1), "%", "같은 1,000 L에서 JP-10 에너지 증가"))
    # 탱크 부피 페널티 비교
    _, _, _, v1_lh2, v3_lh2 = rocket_metrics(ROCKET[0])
    _, _, _, v1_mmh, v3_mmh = rocket_metrics(ROCKET[4])
    rows.append(("ch06/ex2/LH2_to_MMH_ratio_dv1", round(v1_lh2 / v1_mmh, 2), "배", "Δv 1 km/s에서 LH₂ 탱크 ÷ MMH 탱크"))
    rows.append(("ch06/ex2/LH2_to_MMH_ratio_dv3", round(v3_lh2 / v3_mmh, 2), "배", "Δv 3 km/s에서 LH₂ 탱크 ÷ MMH 탱크"))
    # 요약
    rows.append(("ch06/summary/n_air", len(AIR), "개", "공기흡입 연료"))
    rows.append(("ch06/summary/n_rocket", len(ROCKET), "개", "로켓 조합"))
    rows.append(("ch06/summary/best_air_vol", "JP-10", "–", "부피당 39.6 MJ/L"))
    rows.append(("ch06/summary/best_rocket_vol_impulse", "H2O2/RP-1", "–", "4.16 kN·s/L (NTO/MMH 3.75)"))
    return rows


# ============================================================================
#  CSV·콘솔 출력
# ============================================================================
def all_rows():
    rows = []
    rows += ch04_reactants()
    rows += ch04_mix_and_delay()
    rows += ch05_rows()
    rows += ch06_rows()
    return rows


def build():
    return all_rows()


def write_csv(rows, path):
    with open(path, "w", newline="", encoding="utf-8-sig") as fp:
        w = csv.writer(fp)
        w.writerow(["section", "name", "value", "unit", "note"])
        for name, value, unit, note in rows:
            sec, _, nm = name.partition("/")
            w.writerow([sec, nm, value, unit, note])
    return len(rows)


def report(rows):
    d = {n: v for n, v, _u, _t in rows}
    print("=" * 74)
    print("27편 2부 통합 1D 비교 — propellant_compare_1d.py")
    print("=" * 74)
    print("\n[4장] 하이퍼골릭 — 대표 조합의 O/F·혼합 밀도·점화 지연")
    for c in HYPER_COMBOS[:4]:
        f = HYPER_FUELS[c["fuel"]]; o = HYPER_OX[c["ox"]]
        rb = bulk_density(f["rho"], o["rho"], c["OF"])
        print("  %-18s O/F %.2f · rho_bulk %.3f kg/L · Isp %d s · 지연 %s" % (
            c["name"], c["OF"], rb, c["isp"], c["idt_range"]))
    print("  1 L N2O4 → NO2 기체(298 K, 1 atm, 완전 해리): %.1f L" % d["ch04/ex2/NO2_gas_L_per_L_N2O4_298K"])
    print("  점화 지연 3 ms · 12 kg/s → 미연소 풀 %.1f g" % d["ch04/ex2/delay_pool_12kgps_3ms"])

    print("\n[5장] 단일 추진제 — 밀도·이론 Isp·부피당 임펄스")
    for nm, comp, rho, isp, note in MONOPROPS:
        print("  %-28s rho %.2f kg/L · Isp %d s · rho·Isp %.0f" % (nm, rho, isp, rho * isp))
    print("  LOX/HTPB  G 300 → r %.2f mm/s · 파라핀 %.2f mm/s" % (
        9.29e-3 * 300 ** 0.852, 9.10e-2 * 300 ** 0.690))

    print("\n[6장] 공기흡입 연료 8종 — LHV · 부피 · 공기 kg당 열 · 이상 Δv")
    for f in AIR:
        vol, q_air, dv = air_metrics(f)
        print("  %-22s %5.1f MJ/kg · %4.1f MJ/L · %.2f MJ/kg air · %4.0f m/s · %s" % (
            f["name"], f["lhv"], vol, q_air, dv, f["grade"]))
    print("\n[6장] 로켓 조합 8종 — Isp · 혼합 밀도 · 부피당 임펄스 · Δv 탱크 부피")
    for r in ROCKET:
        rb, mix_lhv, vol_imp, v1, v3 = rocket_metrics(r)
        print("  %-26s %3d s · %.3f kg/L · %.2f kN·s/L · V(1 km/s) %.2f L/kg · V(3 km/s) %.2f L/kg · %s" % (
            r["name"], r["isp"], rb, vol_imp, v1, v3, r["grade"]))
    print("\n[6장] 손계산 — JP-10 1,000 L %.1f GJ vs Jet A-1 %.1f GJ (+%.1f %%)" % (
        d["ch06/ex2/JP10_1000L"], d["ch06/ex2/JetA1_1000L"], d["ch06/ex2/gain_pct"]))
    print("  흡열 냉각 1 MW: 현열만 %.2f kg/s → 흡열 포함 %.2f kg/s (-%.1f %%)" % (
        d["ch06/ex1/JP7_sensible_flow"], d["ch06/ex1/JP7_total_flow"], d["ch06/ex1/flow_reduction_pct"]))
    print("\nCSV 행 수: %d" % len(rows))


def main():
    out = None
    args = sys.argv[1:]
    if "--csv" in args:
        out = args[args.index("--csv") + 1]
    if out is None:
        out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "propellant_compare_1d.csv")
    rows = build()
    report(rows)
    n = write_csv(rows, out)
    print("wrote %s (%d data rows)" % (out, n))


if __name__ == "__main__":
    main()
