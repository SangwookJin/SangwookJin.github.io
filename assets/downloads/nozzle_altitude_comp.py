#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
25편 「노즐 총람 — 아음속 · 가변 C-D · TVC · 고도보상 노즐까지」 2부(3~5장) 계산 스크립트.
  · 3장: 추력편향(TVC) — 편향각에 따른 횡력·축방향 손실·모멘트, 짐벌/제트 베인/유체식
  · 4장: 고도보상 — 고정 벨(ε 8·12·20·40·80)의 설계점·박리, 듀얼벨 두 모드, 이상 고도보상
  · 5장: 냉각·소재·분리 — 복사 냉각, 재생냉각 열량, Summerfield 박리점
  · 0~100 km 고도 스윕: 고정 벨(ε 8, ε 40) vs 이상 고도보상(에어로스파이크 근사)의 C_F / Isp

실행: python3 nozzle_altitude_comp.py   →  nozzle_altitude_comp.csv (UTF-8-BOM, 스크립트와 같은 폴더)
표준 라이브러리만 사용한다.
"""
import csv
import math
import os

GAMMA = 1.20          # 로켓 배기 가스 어림 (전형 1.15~1.25)
R_GAS = 287.05        # J/(kg K) 어림 (배기 가스 평균 분자량 기준)
G0 = 9.80665          # m/s²
CSTAR = 1800.0        # m/s — c* 어림 (예제·비교용 고정값)
PC = 7.0e6            # Pa — 연소실 압력 7 MPa (F-1급 어림)
P_SL = 101325.0       # Pa
SIGMA = 5.670374419e-8  # W/(m² K⁴) 슈테판–볼츠만 상수

rows = []


def add(section, name, value, unit="", note=""):
    rows.append(dict(section=section, name=name, value=value, unit=unit, note=note))


def num(v, nd=6):
    return round(float(v), nd)


# ------------------------------------------------------------------ 열역학 도우미
def m_from_over_p(g, ratio):
    """p0/pexit = ratio → 등엔트로피 마하수."""
    return math.sqrt(2.0 / (g - 1.0) * (ratio ** ((g - 1.0) / g) - 1.0))


def area_ratio_from_m(g, M):
    if M <= 0:
        return float("nan")
    return (1.0 / M) * ((2.0 / (g + 1.0)) * (1.0 + (g - 1.0) / 2.0 * M * M)) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def m_supersonic_from_area(g, eps):
    lo, hi = 1.0000001, 20.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if area_ratio_from_m(g, mid) < eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def p_over_p0(g, M):
    return (1.0 + (g - 1.0) / 2.0 * M * M) ** (-g / (g - 1.0))


def cf_momentum(g, eps):
    """면적비 ε의 이상 모멘텀(분사) 항 C_F. (완전팽창이 아니어도 출구 wetted 면적은 ε)"""
    Me = m_supersonic_from_area(g, eps)
    pe_pc = p_over_p0(g, Me)
    term = math.sqrt(2.0 * g * g / (g - 1.0) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (g - 1.0))
                     * (1.0 - pe_pc ** ((g - 1.0) / g)))
    return term, Me, pe_pc


def bell_state(eps, pc, pa, g=GAMMA, sep_ratio=0.40):
    """고정 벨: 이론 C_F(부착 시, 압력 항 포함)와 Summerfield 박리 시 절단 C_F 어림."""
    cf_th, Me, pe_pc = cf_momentum(g, eps)
    pe = pe_pc * pc
    pe_pa = pe / pa
    attached = pe_pa >= sep_ratio
    if attached:
        cf = cf_th + eps * (pe - pa) / pc
        return dict(attached=True, M_e=Me, p_e_over_pc=pe_pc, p_e_over_pa=pe_pa,
                    eps_eff=eps, CF=cf, CF_th=cf_th)
    # Summerfield: 벽압 p_w = sep_ratio·pa 에서 분리 → 그 단면까지가 ‘유효 노즐’
    p_sep_over_pc = sep_ratio * pa / pc
    ratio = 1.0 / p_sep_over_pc
    if ratio <= 1.0:
        M_sep = 1.0
    else:
        M_sep = m_from_over_p(g, ratio)
        if M_sep < 1.0:
            M_sep = 1.0
    eps_sep = area_ratio_from_m(g, M_sep)
    cf_th_s, _, _ = cf_momentum(g, max(eps_sep, 1.0))
    cf_sep = cf_th_s + eps_sep * (sep_ratio * pa - pa) / pc
    cf_attach_ghost = cf_th + eps * (pe - pa) / pc
    return dict(attached=False, M_e=Me, p_e_over_pc=pe_pc, p_e_over_pa=pe_pa,
                M_sep=M_sep, eps_sep=eps_sep, CF=cf_sep, CF_th=cf_th,
                CF_if_attached=cf_attach_ghost)


def ideal_ac_state(pc, pa, g=GAMMA):
    """이상 고도보상(에어로스파이크 근사) — 매 고도에서 pe = pa로 완전팽창. NPR ≤ 1 이면 수렴 근사."""
    npr = pc / pa if pa > 0 else float("inf")
    npr_crit = ((g + 1.0) / 2.0) ** (g / (g - 1.0))
    if npr <= npr_crit:
        M = min(m_from_over_p(g, max(npr, 1.0000001)), 1.0)
        eps = 1.0
    else:
        M = m_from_over_p(g, npr)
        eps = area_ratio_from_m(g, M)
    cf_th, _, pe_pc = cf_momentum(g, max(eps, 1.0))
    return dict(NPR=npr, M_e=M, eps_opt=eps, CF=cf_th, p_e_over_pc=pe_pc)


def isa_p(z_km):
    """ISA 1976 근사 (지오포텐셜 고도 0~100 km), Pa."""
    layers = [
        (0.0, 288.15, -0.0065, 101325.0),
        (11.0, 216.65, 0.0, 22632.06),
        (20.0, 216.65, 0.001, 5474.89),
        (32.0, 228.65, 0.0028, 868.02),
        (47.0, 270.65, 0.0, 110.91),
        (51.0, 270.65, -0.0028, 66.94),
        (71.0, 214.65, -0.002, 3.9564),
        (84.852, 186.946, 0.0, 0.3734),
    ]
    if z_km >= 100.0:
        return 0.3734 * math.exp(-(100000.0 - 84852.0) / (R_GAS * 186.946 / 9.5))
    for i, (h0, T0, L, p0) in enumerate(layers):
        h1 = layers[i + 1][0] if i + 1 < len(layers) else 100.0
        if h0 <= z_km < h1:
            dh = (z_km - h0) * 1000.0
            if L == 0.0:
                return p0 * math.exp(-dh * G0 / (R_GAS * T0))
            T = T0 + L * dh
            return p0 * (T / T0) ** (-G0 / (R_GAS * L))
    return 0.0


# =====================================================================
# 상수
# =====================================================================
add("const", "gamma_gas", GAMMA, "-", "로켓 배기 가스 비열비 어림")
add("const", "R_gas", R_GAS, "J/(kg K)", "배기 가스 기체상수 어림")
add("const", "g0", G0, "m/s²", "표준 중력")
add("const", "cstar", CSTAR, "m/s", "특성 속도 c* 고정 어림값")
add("const", "p_c", PC / 1e6, "MPa", "연소실 압력 7 MPa (F-1급 어림)")
add("const", "sigma_SB", SIGMA, "W/(m² K⁴)", "슈테판–볼츠만 상수")
add("const", "NPR_crit_g1.2", num(((GAMMA + 1) / 2.0) ** (GAMMA / (GAMMA - 1.0)), 4), "-", "초킹 임계 압력비")

# =====================================================================
# 3장 — 추력편향(TVC)
# =====================================================================
F_REF = 130e3  # N
L_ARM = 2.0    # m
for d in [5.0, 8.0, 10.5, 15.0, 20.0]:
    r = math.radians(d)
    add("ch03_tvc", f"delta_{d:g}/sin", num(math.sin(r), 5), "-", "횡력 성분 F sin δ")
    add("ch03_tvc", f"delta_{d:g}/cos", num(math.cos(r), 5), "-", "축방향 성분 F cos δ")
    add("ch03_tvc", f"delta_{d:g}/axial_loss_frac", num(1.0 - math.cos(r), 5), "-", "1 − cos δ")
    add("ch03_tvc", f"delta_{d:g}/loss_small_angle", num(0.5 * r * r, 5), "-", "δ²/2 (rad) 근사")
    add("ch03_tvc", f"delta_{d:g}/lateral_force_130kN", num(F_REF * math.sin(r) / 1000.0, 2), "kN", "F 130 kN")
    add("ch03_tvc", f"delta_{d:g}/axial_loss_130kN", num(F_REF * (1.0 - math.cos(r)) / 1000.0, 2), "kN", "F 130 kN")
    add("ch03_tvc", f"delta_{d:g}/moment_2m", num(F_REF * math.sin(r) * L_ARM / 1000.0, 1), "kN·m", "횡력 × 지레 2 m")

# 실제 기종의 짐벌 범위
for name, d in [("RS25", 10.5), ("F1", 5.16), ("Merlin1D", 5.0), ("RD180", 8.0)]:
    r = math.radians(d)
    add("ch03_gimbal", f"{name}/gimbal_deg", d, "°", "문헌 공개값(기종별 대표)")
    add("ch03_gimbal", f"{name}/lateral_fraction", num(math.sin(r), 4), "-", "sin δ")
    add("ch03_gimbal", f"{name}/axial_loss_fraction", num(1 - math.cos(r), 4), "-", "1 − cos δ")

# 제트 베인 / 패들 (NACA RM L52F12: 4베인 ±12.5° 펄스 → 3.63 % 손실; 0°에서 ~3 %, 최대 <4.5 %)
add("ch03_vane", "impulse_loss_pulsed_4vanes", 0.0363, "-", "NACA RM L52F12, 4베인 ±12.5° 펄스 시험")
add("ch03_vane", "impulse_loss_zero_deflection_est", 0.0313, "-", "같은 시험, 0° 고정 추정")
add("ch03_vane", "impulse_loss_max_est", 0.0440, "-", "4베인 최대 편향 지속 시 추정 상한")
add("ch03_vane", "side_force_max_fraction", 0.06, "-", "제트 베인 측력 상한 어림(추력의 ~6 %)")
add("ch03_vane", "X31_paddle_max_deg", 35.0, "°", "탄소-탄소 패들 최대 편입각")
add("ch03_vane", "X31_plume_deflection_max_deg", 16.0, "°", "패들 35° → 제트 편향 ~15~16°")
add("ch03_vane", "X31_paddle_to_plume_ratio", 1.5, "-", "패들 편입각/제트 편향각 ≈ 1.5")
add("ch03_vane", "X31_paddle_mass_total_lb", 103.0, "lb", "탄소-탄소 패들 3개 합계")

# 유체식 TVC: LITVC (Titan 5-seg N2O4 곡선: Ws/Wa 0.02 → θ ~10°, 0.04 → ~18°; NASA CR-72727: 최대 1.2°, 제어 임펄스 0.727 %)
for ratio, theta in [(0.02, 10.0), (0.04, 18.0), (0.06, 26.0)]:
    add("ch03_litvc", f"injectant_ratio_{ratio:g}/theta_deg", theta, "°", "분사액/배기유량, SRM 시험 곡선(θ=atan(Fs/Fa))")
add("ch03_litvc", "Titan_max_required_deflection_deg", 1.2, "°", "NASA CR-72727, 피치·요 각")
add("ch03_litvc", "control_impulse_fraction", 0.00727, "-", "제어 추력 임펄스/전체 임펄스")
add("ch03_litvc", "injectant_share_of_exhaust_interference", 0.80, "-", "측력 중 압력 불균형 몫 80~90 %, 반작용은 나머지")

# =====================================================================
# 4장 — 고도보상: 고정 벨 설계점
# =====================================================================
for eps in [4.0, 8.0, 12.0, 16.0, 20.0, 40.0, 80.0]:
    cf_th, Me, pe_pc = cf_momentum(GAMMA, eps)
    npr_d = 1.0 / pe_pc
    pa_d = PC / npr_d
    # 설계 고도: ISA 대기압이 pa_d가 되는 고도(2분법, 0~100 km)
    lo, hi = 0.0, 100.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if isa_p(mid) > pa_d:
            lo = mid
        else:
            hi = mid
    z_design = 0.5 * (lo + hi)
    add("ch04_bell", f"eps_{eps:g}/M_exit", num(Me, 4), "-")
    add("ch04_bell", f"eps_{eps:g}/p_e_over_pc", num(pe_pc, 6), "-")
    add("ch04_bell", f"eps_{eps:g}/design_NPR", num(npr_d, 2), "-")
    add("ch04_bell", f"eps_{eps:g}/design_altitude_km", num(z_design, 2), "km", "pc 7 MPa에서 pe=pa가 되는 ISA 고도")
    add("ch04_bell", f"eps_{eps:g}/CF_at_design", num(cf_th, 4), "-", "완전팽창 C_F")
    add("ch04_bell", f"eps_{eps:g}/CF_vacuum", num(cf_th + eps * pe_pc, 4), "-", "진공(pa 0) C_F")
    add("ch04_bell", f"eps_{eps:g}/Isp_vacuum", num((cf_th + eps * pe_pc) * CSTAR / G0, 1), "s", "c* 1800 m/s 가정")

# 해수면(0 km) 상태
pa_sl = isa_p(0.0)
npr_sl = PC / pa_sl
add("ch04_sea", "p_a_Pa", pa_sl, "Pa")
add("ch04_sea", "NPR_sea_level", num(npr_sl, 2), "-")
for eps in [8.0, 40.0]:
    st = bell_state(eps, PC, pa_sl)
    add("ch04_sea", f"eps_{eps:g}/p_e_over_pa", num(st["p_e_over_pa"], 5), "-")
    add("ch04_sea", f"eps_{eps:g}/attached", 1 if st["attached"] else 0, "-", "1 부착 · 0 Summerfield 박리")
    add("ch04_sea", f"eps_{eps:g}/CF_bell", num(st["CF"], 4), "-")
    add("ch04_sea", f"eps_{eps:g}/Isp_bell", num(st["CF"] * CSTAR / G0, 1), "s")
    if not st["attached"]:
        add("ch04_sea", f"eps_{eps:g}/M_sep", num(st["M_sep"], 4), "-", "박리 단면 마하수")
        add("ch04_sea", f"eps_{eps:g}/eps_sep", num(st["eps_sep"], 3), "-", "박리 단면의 유효 면적비")
        add("ch04_sea", f"eps_{eps:g}/CF_if_attached", num(st["CF_if_attached"], 4), "-", "박리 없다고 가정(참고)")
ac_sl = ideal_ac_state(PC, pa_sl)
add("ch04_sea", "ideal_AC/eps_opt", num(ac_sl["eps_opt"], 3), "-", "pe=pa로 펴는 면적비")
add("ch04_sea", "ideal_AC/CF", num(ac_sl["CF"], 4), "-")
add("ch04_sea", "ideal_AC/Isp", num(ac_sl["CF"] * CSTAR / G0, 1), "s")

# 고도별 몇 점 (0·10·20·30·50·100 km)
for z in [0.0, 10.0, 20.0, 30.0, 50.0, 100.0]:
    pa = isa_p(z)
    npr = PC / pa
    s8 = bell_state(8.0, PC, pa)
    s40 = bell_state(40.0, PC, pa)
    ac = ideal_ac_state(PC, pa)
    add("ch04_altitude", f"z_{z:g}km/p_a", num(pa, 4), "Pa")
    add("ch04_altitude", f"z_{z:g}km/NPR", num(npr, 1), "-")
    add("ch04_altitude", f"z_{z:g}km/eps8_CF", num(s8["CF"], 4), "-", "부착" if s8["attached"] else "박리 절단")
    add("ch04_altitude", f"z_{z:g}km/eps40_CF", num(s40["CF"], 4), "-", "부착" if s40["attached"] else "박리 절단")
    add("ch04_altitude", f"z_{z:g}km/ideal_AC_CF", num(ac["CF"], 4), "-")
    add("ch04_altitude", f"z_{z:g}km/eps8_Isp", num(s8["CF"] * CSTAR / G0, 1), "s")
    add("ch04_altitude", f"z_{z:g}km/eps40_Isp", num(s40["CF"] * CSTAR / G0, 1), "s")
    add("ch04_altitude", f"z_{z:g}km/ideal_AC_Isp", num(ac["CF"] * CSTAR / G0, 1), "s")
    add("ch04_altitude", f"z_{z:g}km/ideal_AC_eps_opt", num(ac["eps_opt"], 2), "-")

# 듀얼벨: 저고도 모드 eps 12(기저), 고고도 모드 eps 40(확장), 전이 NPR 100
for z in [0.0, 20.0, 30.0]:
    pa = isa_p(z)
    npr = PC / pa
    base = bell_state(12.0, PC, pa)
    ext = bell_state(40.0, PC, pa)
    mode = "high" if npr >= 100.0 else "low"
    cf_dual = ext["CF"] if mode == "high" else base["CF"]
    add("ch04_dualbell", f"z_{z:g}km/NPR", num(npr, 1), "-")
    add("ch04_dualbell", f"z_{z:g}km/mode", mode, "-", "전이 NPR 100 가정")
    add("ch04_dualbell", f"z_{z:g}km/CF_base_eps12", num(base["CF"], 4), "-")
    add("ch04_dualbell", f"z_{z:g}km/CF_ext_eps40", num(ext["CF"], 4), "-")
    add("ch04_dualbell", f"z_{z:g}km/CF_dualbell", num(cf_dual, 4), "-")

# =====================================================================
# 0~100 km 고도 스윕 — 그래프용
# =====================================================================
sweep = []
z = 0.0
while z <= 100.0001:
    pa = isa_p(z)
    npr = PC / pa
    s8 = bell_state(8.0, PC, pa)
    s40 = bell_state(40.0, PC, pa)
    ac = ideal_ac_state(PC, pa)
    sweep.append(dict(
        z=round(z, 2), pa=pa, NPR=npr,
        cf8=s8["CF"], cf40=s40["CF"], cfac=ac["CF"],
        isp8=s8["CF"] * CSTAR / G0, isp40=s40["CF"] * CSTAR / G0, ispac=ac["CF"] * CSTAR / G0,
        att8=1 if s8["attached"] else 0, att40=1 if s40["attached"] else 0,
        eps_opt=ac["eps_opt"],
    ))
    add("altitude_sweep", f"z_{z:.0f}km/p_a", num(pa, 6), "Pa")
    add("altitude_sweep", f"z_{z:.0f}km/NPR", num(npr, 2), "-")
    add("altitude_sweep", f"z_{z:.0f}km/CF_eps8", num(s8["CF"], 5), "-")
    add("altitude_sweep", f"z_{z:.0f}km/CF_eps40", num(s40["CF"], 5), "-")
    add("altitude_sweep", f"z_{z:.0f}km/CF_ideal_AC", num(ac["CF"], 5), "-")
    add("altitude_sweep", f"z_{z:.0f}km/Isp_eps8", num(s8["CF"] * CSTAR / G0, 2), "s")
    add("altitude_sweep", f"z_{z:.0f}km/Isp_eps40", num(s40["CF"] * CSTAR / G0, 2), "s")
    add("altitude_sweep", f"z_{z:.0f}km/Isp_ideal_AC", num(ac["CF"] * CSTAR / G0, 2), "s")
    add("altitude_sweep", f"z_{z:.0f}km/eps8_attached", 1 if s8["attached"] else 0, "-")
    add("altitude_sweep", f"z_{z:.0f}km/eps40_attached", 1 if s40["attached"] else 0, "-")
    add("altitude_sweep", f"z_{z:.0f}km/ideal_AC_eps_opt", num(ac["eps_opt"], 2), "-")
    z += 1.0

# 핵심 대역 평균 이득 (0~100 km, 5 km 간격) — 4장·5장 문장용
def band_avg(lo, hi, key):
    vals = [r[key] for r in sweep if lo <= r["z"] <= hi]
    return sum(vals) / len(vals)


for lo, hi in [(0, 30), (30, 100), (0, 100)]:
    a8 = band_avg(lo, hi, "cf8"); a40 = band_avg(lo, hi, "cf40"); aac = band_avg(lo, hi, "cfac")
    add("ch04_summary", f"z_{lo}_{hi}km/avg_CF_eps8", num(a8, 4), "-")
    add("ch04_summary", f"z_{lo}_{hi}km/avg_CF_eps40", num(a40, 4), "-")
    add("ch04_summary", f"z_{lo}_{hi}km/avg_CF_ideal_AC", num(aac, 4), "-")
    add("ch04_summary", f"z_{lo}_{hi}km/avg_gain_AC_over_eps8_pct", num((aac / a8 - 1.0) * 100.0, 2), "%")
    add("ch04_summary", f"z_{lo}_{hi}km/avg_gain_AC_over_eps40_pct", num((aac / a40 - 1.0) * 100.0, 2), "%")

# =====================================================================
# 5장 — 냉각·소재·분리
# =====================================================================
# 복사 냉각: q = ε σ (T⁴ − T∞⁴) [W/m²], ε 0.85
EPS_RAD = 0.85
for T in [1200.0, 1400.0, 1600.0, 1800.0, 2000.0]:
    q = EPS_RAD * SIGMA * (T ** 4 - 250.0 ** 4)
    add("ch05_radiation", f"T_{T:g}K/q_rad_kW_m2", num(q / 1000.0, 1), "kW/m²", "ε 0.85, 주위 250 K")
for q_kw in [300.0, 500.0, 800.0]:
    T_eq = (q_kw * 1000.0 / (EPS_RAD * SIGMA) + 250.0 ** 4) ** 0.25
    add("ch05_radiation", f"q_{q_kw:g}kW_m2/T_eq_K", num(T_eq, 1), "K", "ε 0.85 복사 평형 온도")

# 재생냉각: 냉각제 온도 상승 ΔT = Q/(mdot·cp)
for name, mdot, cp in [("LH2", 10.0, 14300.0), ("CH4", 20.0, 3480.0), ("RP1", 20.0, 2000.0)]:
    for Q_MW in [5.0, 10.0]:
        dT = Q_MW * 1e6 / (mdot * cp)
        add("ch05_regen", f"{name}/Q_{Q_MW:g}MW/dT_K", num(dT, 1), "K", f"냉각제 {mdot:g} kg/s, cp {cp:g} J/(kg K)")

# 소재 사용 온도 한계(어림)
for name, Tmax, note in [
    ("CuCrZr", 800.0, "열전도·강도 균형 — 재생냉각 벽 내열 한계 어림"),
    ("Inconel718", 973.0, "700 °C급 강도 한계 어림"),
    ("Nb_C103", 1673.0, "1,400 °C급, 알루미나이드 코팅 필요"),
    ("C_C", 2000.0, "산소 없는 복사냉각 확장부, 1,650~2,000 K"),
    ("CarbonPhenolic", 3000.0, "삭마(탄화) — 표면은 희생된다"),
]:
    add("ch05_material", f"{name}/T_use_max_K", Tmax, "K", note)
    add("ch05_material", f"{name}/T_use_max_C", num(Tmax - 273.15, 1), "°C")

# Summerfield 분리점 (pc 7 MPa, pa 해수면, 기준 0.40)
pa = isa_p(0.0)
p_sep_pc = 0.40 * pa / PC
M_sep = m_from_over_p(GAMMA, 1.0 / p_sep_pc)
eps_sep = area_ratio_from_m(GAMMA, M_sep)
add("ch05_separation", "summerfield_ratio_low", 0.35, "-")
add("ch05_separation", "summerfield_ratio_high", 0.40, "-")
add("ch05_separation", "sea_level/p_w_over_pc_at_sep", num(p_sep_pc, 6), "-", "0.4·pa/pc")
add("ch05_separation", "sea_level/M_sep", num(M_sep, 3), "-")
add("ch05_separation", "sea_level/eps_sep", num(eps_sep, 2), "-", "박리가 시작되는 단면 면적비")
add("ch05_separation", "vulcain1_exit_wall_pressure_bar", 0.4, "bar", "설계 시 벽 출구압 — Summerfield 기준과 일치")
add("ch05_separation", "vulcain1_adapted_altitude_km", 15.0, "km", "주위 0.18 bar 부근")
add("ch05_separation", "vulcain1_off_design_loss_max_pct", 15.0, "%", "과소·과대 팽창 손실 상한(문헌)")
add("ch05_separation", "fss_rss_transition_NPR_parabolic", 16.0, "NPR", "요철(포물선) 노즐에서 FSS→RSS 전이 시작 어림(NASA)")
add("ch05_separation", "rss_reattach_NPR", 21.0, "NPR", "RSS 재부착(NASA Nozzle Side Load Technology 예시)")

# =====================================================================
# CSV 저장
# =====================================================================
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nozzle_altitude_comp.csv")
with open(out, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["section", "name", "value", "unit", "note"])
    w.writeheader()
    w.writerows(rows)

print("rows:", len(rows))
for r in rows:
    if any(k in r["name"] for k in [
        "delta_15/sin", "delta_15/cos", "delta_15/lateral_force", "delta_15/axial_loss",
        "RS25/gimbal", "eps_8/design_NPR", "eps_40/design_NPR", "eps_40/design_altitude",
        "eps_8/CF_vacuum", "eps_40/CF_vacuum", "eps_40/eps_sep", "eps_40/CF_bell", "eps_8/CF_bell",
        "ideal_AC/CF", "z_20km/", "z_30km/", "z_100km/NPR", "z_100km/CF", "z_0_30km/avg", "z_0_100km/avg",
        "T_1600K", "T_1800K", "sea_level/M_sep", "sea_level/eps_sep",
    ]):
        print(r["section"], r["name"], r["value"], r["unit"], "|", r["note"])
