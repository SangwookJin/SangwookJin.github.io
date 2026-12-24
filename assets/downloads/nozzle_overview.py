#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
25편 「노즐 총람 — 아음속 · 가변 C-D · TVC · 고도보상 노즐까지」
프롤로그·1장·2장의 모든 수치를 재현하는 계산 스크립트.

실행: python3 nozzle_overview.py   →  nozzle_overview.csv (UTF-8-BOM)
"""
import csv
import math

GAMMA_A = 1.4          # 공기 (아음속 여객기 노즐)
R_A = 287.05           # J/(kg K)
CP_A = 1005.0          # J/(kg K)
T0_STD = 288.15        # K
P0_STD = 101325.0      # Pa
P_AMB_SL = 101325.0    # Pa
GAMMA_J = 1.30         # 애프터버너를 건 가스 (전투기 노즐 어림)
GAMMA_G = 1.20         # 로켓 배기 가스 (어림)
R_G = 287.05


def mass_flow_fn(g=GAMMA_A):
    """목 질량 유량 함수: ṁ √T0 / (A_t p0)."""
    return math.sqrt(g / R_A) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def m_from_over_p(g, ratio):
    """p0/p_exit = ratio → 등엔트로피 마하수."""
    return math.sqrt(2.0 / (g - 1.0) * (ratio ** ((g - 1.0) / g) - 1.0))


def area_ratio_from_m(g, M):
    if M <= 0:
        return float("nan")
    return (1.0 / M) * ((2.0 / (g + 1.0)) * (1.0 + (g - 1.0) / 2.0 * M * M)) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def m_supersonic_from_area(g, eps):
    """주어진 면적비 ε = A_e/A_t (>1)에서 초음속 해 M_e (이분법)."""
    lo, hi = 1.0000001, 12.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if area_ratio_from_m(g, mid) < eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def cf_ideal(g, eps):
    """면적비 ε에서 완전팽창(pe = pa)될 때의 이상 추력계수 C_F."""
    if eps <= 1.0:
        Me = 1.0
        pe_p0 = (2.0 / (g + 1.0)) ** (g / (g - 1.0))
    else:
        Me = m_supersonic_from_area(g, eps)
        pe_p0 = (1.0 + (g - 1.0) / 2.0 * Me * Me) ** (-g / (g - 1.0))
    term = math.sqrt(2.0 * g * g / (g - 1.0) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (g - 1.0))
                     * (1.0 - pe_p0 ** ((g - 1.0) / g)))
    return term, Me, pe_p0


rows = []


def add(section, name, value, unit="", note=""):
    rows.append(dict(section=section, name=name, value=value, unit=unit, note=note))


def num(v, nd=6):
    return round(float(v), nd)


# =====================================================================
# 프롤로그 — ① 아음속 수렴 노즐의 NPR · C_F · 속도
# =====================================================================
add("const", "gamma_air", GAMMA_A, "-", "공기 비열비")
add("const", "R_air", R_A, "J/(kg K)", "공기 기체상수")
add("const", "cp_air", CP_A, "J/(kg K)", "공기 정압비열")
add("const", "T0_std", T0_STD, "K", "표준 대기 정온도")
add("const", "p_amb_sl", P_AMB_SL, "Pa", "해수면 대기압")
add("const", "mf_fn_g1.4", num(mass_flow_fn(1.4)), "√(K)·s/m", "목 질량유량 함수 (γ 1.4)")
add("const", "mf_fn_g1.3", num(mass_flow_fn(1.3)), "√(K)·s/m", "목 질량유량 함수 (γ 1.3)")
add("const", "mf_fn_g1.2", num(mass_flow_fn(1.2)), "√(K)·s/m", "목 질량유량 함수 (γ 1.2)")
add("const", "NPR_crit_g1.4", num(((1.4 + 1.0) / 2.0) ** (1.4 / (1.4 - 1.0))), "-", "임계 압력비 (=(γ+1)/2)^(γ/(γ-1)) → 1.8929")
add("const", "pstar_over_p0_g1.4", num((2.0 / 2.4) ** (1.4 / 0.4)), "-", "목 정압/정압 (임계)")

npr_list = [1.2, 1.5, 1.8929, 2.0, 3.0, 4.0, 5.0]
for npr in npr_list:
    g = GAMMA_A
    p0 = P0_STD
    pa = p0 / npr
    choked = npr >= ((g + 1.0) / 2.0) ** (g / (g - 1.0)) - 1e-9
    if choked:
        Me = 1.0
        pe = p0 * (2.0 / (g + 1.0)) ** (g / (g - 1.0))
        Te = T0_STD * 2.0 / (g + 1.0)
    else:
        Me = m_from_over_p(g, npr)
        pe = pa
        Te = T0_STD / (1.0 + (g - 1.0) / 2.0 * Me * Me)
    ve = Me * math.sqrt(g * R_A * Te)
    ve_ideal = math.sqrt(2.0 * CP_A * T0_STD * (1.0 - (pa / p0) ** ((g - 1.0) / g)))
    mflux = p0 / math.sqrt(T0_STD) * mass_flow_fn(g)   # kg/(m² s)
    # 수렴 노즐: F/A = ṁv/A + (pe - pa)
    f_over_a = mflux * ve + (pe - pa)
    cf_conv = f_over_a / p0
    # 완전팽창(발산 노즐) 이상 C_F
    cf_id, Me_id, pe_id = cf_ideal(g, area_ratio_from_m(g, Me) if Me > 1 else 1.0)
    sec = "prologue_npr"
    add(sec, f"NPR_{npr:g}/choked", 1 if choked else 0, "-")
    add(sec, f"NPR_{npr:g}/M_exit_convergent", num(Me, 4), "-")
    add(sec, f"NPR_{npr:g}/v_exit", num(ve, 2), "m/s")
    add(sec, f"NPR_{npr:g}/v_ideal_full_expansion", num(ve_ideal, 2), "m/s")
    add(sec, f"NPR_{npr:g}/p_exit_over_p0", num(pe / p0, 4), "-")
    add(sec, f"NPR_{npr:g}/CF_convergent", num(cf_conv, 4), "-", "수렴 노즐 추력계수 F/(p0·A_t), 대기 반력 포함")

# 완전팽창 발산 노즐 C_F vs NPR (γ 1.4)
for npr in [2.0, 3.0, 4.0, 5.0, 8.0, 10.0]:
    Me = m_from_over_p(GAMMA_A, npr)
    eps = area_ratio_from_m(GAMMA_A, Me)
    cf, _, _ = cf_ideal(GAMMA_A, eps)
    add("prologue_diverging", f"NPR_{npr:g}/area_ratio", num(eps, 4), "-")
    add("prologue_diverging", f"NPR_{npr:g}/CF_ideal", num(cf, 4), "-")
    v_id = math.sqrt(2 * CP_A * T0_STD * (1 - (1 / npr) ** ((GAMMA_A - 1) / GAMMA_A)))
    add("prologue_jet_velocity", f"NPR_{npr:g}/v_full_expansion_288K", num(v_id, 2), "m/s")

# =====================================================================
# 프롤로그 — ② 로켓 노즐: C_F · v_eff (γ 1.2)
# =====================================================================
for label, pc, eps, cstar, pa in [
    ("RL10급_진공", 3.1e6, 84.0, 2200.0, 0.0),
    ("Merlin1D급_해수면", 9.7e6, 16.0, 1800.0, P_AMB_SL),
    ("Merlin1D급_진공", 9.7e6, 16.0, 1800.0, 0.0),
    ("F1급_해수면", 7.0e6, 16.0, 1750.0, P_AMB_SL),
    ("RS25급_해수면", 20.64e6, 77.5, 2361.0, P_AMB_SL),
    ("RS25급_진공", 20.64e6, 77.5, 2361.0, 0.0),
]:
    g = GAMMA_G
    cf_th, Me, pe_pc = cf_ideal(g, eps)
    pe = pe_pc * pc
    cf = cf_th + eps * (pe - pa) / pc
    veff = cf * cstar
    Isp = veff / 9.80665
    add("prologue_rocket", f"{label}/M_exit", num(Me, 3), "-")
    add("prologue_rocket", f"{label}/p_e", num(pe / 1000.0, 3), "kPa")
    add("prologue_rocket", f"{label}/eps", eps, "-")
    add("prologue_rocket", f"{label}/CF", num(cf, 4), "-")
    add("prologue_rocket", f"{label}/v_eff", num(veff, 1), "m/s")
    add("prologue_rocket", f"{label}/Isp", num(Isp, 1), "s")

# 예제 2용: p_c 7.0 MPa, ε 16, γ 1.2, c* 1750
add("prologue_ex2", "pc_MPa", 7.0, "MPa")
add("prologue_ex2", "eps", 16.0, "-")
cf_th, Me, pe_pc = cf_ideal(GAMMA_G, 16.0)
add("prologue_ex2", "p_e", num(pe_pc * 7.0e6 / 1000, 3), "kPa")
add("prologue_ex2", "p_e_over_pc", num(pe_pc, 5), "-")
add("prologue_ex2", "M_exit", num(Me, 4), "-")
cf_sl = cf_th + 16.0 * (pe_pc * 7.0e6 - P_AMB_SL) / 7.0e6
cf_vac = cf_th + 16.0 * (pe_pc * 7.0e6) / 7.0e6
add("prologue_ex2", "CF_ideal_at_design", num(cf_th, 4), "-")
add("prologue_ex2", "CF_sea_level", num(cf_sl, 4), "-")
add("prologue_ex2", "CF_vacuum", num(cf_vac, 4), "-")
add("prologue_ex2", "v_eff_SL", num(cf_sl * 1750, 1), "m/s")
add("prologue_ex2", "v_eff_vac", num(cf_vac * 1750, 1), "m/s")
# 설계점(완전팽창) 압력비 NPR_design = pc/pe
add("prologue_ex2", "NPR_design", num(1.0 / pe_pc, 1), "-")
add("prologue_ex2", "altitude_where_pe_equals_pa_km", num(math.log(pe_pc * 7.0e6 / P_AMB_SL) / -0.0001185 / 1000.0, 2), "km", "p ≈ p_SL·exp(-z/8.44 km) 어림")

# 예제 1용: 수렴 노즐 p0=200 kPa, T0=900 K, pa=100 kPa
p0e, T0e, pae = 200e3, 900.0, 100e3
npre = p0e / pae
Me = 1.0
Te = T0e * 2.0 / 2.4
ve = Me * math.sqrt(1.4 * R_A * Te)
v_id = math.sqrt(2 * CP_A * T0e * (1 - (pae / p0e) ** (2.0 / 7.0)))
add("prologue_ex1", "NPR", npre, "-")
add("prologue_ex1", "T_exit_K", num(Te, 2), "K")
add("prologue_ex1", "v_ideal", num(v_id, 2), "m/s")
add("prologue_ex1", "v_exit_choked", num(ve, 2), "m/s")
add("prologue_ex1", "a_star", num(math.sqrt(1.4 * R_A * Te), 2), "m/s")

# =====================================================================
# 1장 — 바이패스 비 · 팬/코어 제트 속도 · U^8 소음 · 로브드 믹서
# =====================================================================
for bpr in [1.7, 5.0, 9.0, 10.0, 12.0]:
    add("ch01_bpr", f"BPR_{bpr:g}/fan_fraction", num(bpr / (1 + bpr), 4), "-")
    add("ch01_bpr", f"BPR_{bpr:g}/core_fraction", num(1.0 / (1 + bpr), 4), "-")

# 팬 노즐: FPR → 이상 제트 속도 (T0 288.15 K, η 0.98)
for fpr in [1.4, 1.5, 1.6, 1.65, 1.7, 1.8]:
    g = GAMMA_A
    v = math.sqrt(2 * CP_A * T0_STD * 0.98 * (fpr ** ((g - 1) / g) - 1.0))
    add("ch01_fan", f"FPR_{fpr:g}/v_fan", num(v, 1), "m/s")
    add("ch01_fan", f"FPR_{fpr:g}/dt_ideal", num(T0_STD * (fpr ** ((g - 1) / g) - 1.0), 2), "K")
    add("ch01_fan", f"FPR_{fpr:g}/NPR", num(fpr, 2), "p0/pa (팬 노즐 압력비 = FPR 어림)")

# 코어 노즐: T_t9 850 K, γ 1.33, cp 1150 → NPR 1.4~2.0
for npr in [1.4, 1.5, 1.6, 1.7, 1.8, 2.0]:
    g = 1.33
    cp = 1150.0
    T0c = 850.0
    v = math.sqrt(2 * cp * T0c * (1 - (1.0 / npr) ** ((g - 1) / g)))
    add("ch01_core", f"NPR_{npr:g}/v_core", num(v, 1), "m/s")
    add("ch01_core", f"NPR_{npr:g}/T_exit", num(T0c / (npr ** ((g - 1) / g)), 1), "K")

# U^8: 고정 추력·고정 코어 유량 가정, BPR → (1+BPR)에 반비례하는 속도
for b1, b2 in [(5.0, 9.0), (5.0, 10.0), (9.0, 12.0), (1.7, 5.0)]:
    vr = (1 + b1) / (1 + b2)
    pr = vr ** 8
    add("ch01_noise", f"BPR_{b1:g}_to_{b2:g}/v_ratio", num(vr, 4), "-")
    add("ch01_noise", f"BPR_{b1:g}_to_{b2:g}/P_ratio_U8", num(pr, 6), "-", "추력·코어 유량 고정 가정")
    add("ch01_noise", f"BPR_{b1:g}_to_{b2:g}/dBA_U8", num(10 * math.log10(pr), 2), "dB", "10 log10(전력비)")

# 로브드 믹서 예: BPR 1.7, 코어 T 850 K · v 500 m/s, 팬 T 320 K · v 270 m/s
bpr = 1.7
fc = 1.0 / (1 + bpr)
ff = bpr / (1 + bpr)
Tc, Tf = 850.0, 320.0
vc, vf = 500.0, 270.0
Tm = fc * Tc + ff * Tf
vm = fc * vc + ff * vf
add("ch01_mixer", "BPR", bpr, "-")
add("ch01_mixer", "core_fraction", num(fc, 4), "-")
add("ch01_mixer", "T_mixed", num(Tm, 1), "K")
add("ch01_mixer", "v_mixed_momentum", num(vm, 1), "m/s")
add("ch01_mixer", "v_ratio_mixed_to_core", num(vm / vc, 4), "-")
add("ch01_mixer", "P_ratio_U8_mixed_to_core", num((vm / vc) ** 8, 5), "-")
add("ch01_mixer", "dBA_U8_ideal", num(10 * math.log10((vm / vc) ** 8), 2), "dB")

# 쉐브론: 추력 손실 0.25 %, 소음 2.5~3 EPNdB (NASA), 기하: 각도 θ, 세그먼트 간격
for th in [5.0, 8.0, 10.0, 12.0]:
    add("ch01_chevron", f"theta_{th:g}/sin", num(math.sin(math.radians(th)), 4), "-")
    add("ch01_chevron", f"theta_{th:g}/w_over_U", num(math.sin(math.radians(th)), 4), "-", "유도 횡유동 w ≈ U·sinθ")
add("ch01_chevron", "dT_250N_on_100kN", 0.0025, "-", "NASA 0.25 % 추력 손실")
add("ch01_chevron", "thrust_loss_kN_120kN_engine", 0.3, "kN")
add("ch01_chevron", "EPNdB_reduction_BPR5", 3.4, "EPNdB", "NASA 모형 시험 상한")
add("ch01_chevron", "EPNdB_reduction_BPR8", 1.5, "EPNdB", "BPR 8에서 줄어든 값")
add("ch01_chevron", "EPNdB_reduction_achieved", 2.5, "EPNdB", "추력 손실 <0.25 %와 함께 얻은 값")
# 300 N × 60 m/s? 대신 0.25 %에 해당하는 연료: 120 kN 엔진 TSFC 0.35 lb/lbf/h → kg/s
f_flow = 120e3 * 0.35 * 0.4536 / 9.80665 / 3600.0  # kg/s (0.35 lb/lbf/h)
add("ch01_chevron", "fuel_flow_120kN_TSFC0.35", num(f_flow, 4), "kg/s")
add("ch01_chevron", "fuel_penalty_0.25pct", num(f_flow * 0.0025, 5), "kg/s")
add("ch01_chevron", "fuel_penalty_per_hour", num(f_flow * 0.0025 * 3600, 2), "kg/h")

# 콩코드 천음속/초음속 가변 노즐: M 2.02 순항, p0/pa 등 어림
add("ch01_concorde", "M_cruise", 2.02, "-")
add("ch01_concorde", "NPR_ideal_shock_free_at_M2.02", num((1 + 0.2 * 2.02 ** 2) ** 3.5, 1), "-", "ram 정압비 어림(충격파 손실 무시)")

# =====================================================================
# 2장 — 드라이 ↔ AB 목 면적, 팽창 상태, 꽃잎형 노즐
# =====================================================================
mdot = 70.0
pt = 300e3
for mode, T0, m_scale in [("dry", 900.0, 1.0), ("AB", 1900.0, 1.06)]:
    m = mdot * m_scale
    At = m * math.sqrt(T0) / (pt * mass_flow_fn(GAMMA_A))
    Dt = math.sqrt(4 * At / math.pi)
    add("ch02_area", f"{mode}/T0", T0, "K")
    add("ch02_area", f"{mode}/mdot", num(m, 2), "kg/s")
    add("ch02_area", f"{mode}/A_t", num(At, 4), "m²")
    add("ch02_area", f"{mode}/D_t", num(Dt, 4), "m")
At_dry = mdot * math.sqrt(900.0) / (pt * mass_flow_fn(GAMMA_A))
At_ab = mdot * 1.06 * math.sqrt(1900.0) / (pt * mass_flow_fn(GAMMA_A))
add("ch02_area", "ratio_AB_to_dry", num(At_ab / At_dry, 4), "-")
add("ch02_area", "D_ratio_AB_to_dry", num(math.sqrt(At_ab / At_dry), 4), "-")

# 완전팽창 면적비 vs NPR (γ 1.3)
for npr in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0]:
    g = GAMMA_J
    Me = m_from_over_p(g, npr)
    eps = area_ratio_from_m(g, Me)
    add("ch02_schedule", f"NPR_{npr:g}/M_exit", num(Me, 3), "-")
    add("ch02_schedule", f"NPR_{npr:g}/A_e_over_A_t", num(eps, 4), "-")

# 고정 면적비 ε=1.3에서 NPR에 따른 pe/pa 와 C_F (γ 1.3)
eps_fixed = 1.3
Me_f = m_supersonic_from_area(GAMMA_J, eps_fixed)
pe_p0_f = (1 + 0.15 * Me_f ** 2) ** (-GAMMA_J / (GAMMA_J - 1))
for npr in [3.0, 4.0, 5.0, 6.0, 8.0, 12.0]:
    pe_pa = pe_p0_f * npr
    # 이상 C_F(완전팽창)와 고정 면적비의 C_F
    cf_id, _, _ = cf_ideal(GAMMA_J, area_ratio_from_m(GAMMA_J, m_from_over_p(GAMMA_J, npr)))
    cf_fix, _, _ = cf_ideal(GAMMA_J, eps_fixed)
    # 고정 ε에서 추력계수: 모멘텀 항(설계 완전팽창 c_f_th 동일) + (pe - pa)/pc·ε
    cf_fixed_here = cf_fix + eps_fixed * (pe_pa - 1.0) / npr
    add("ch02_expansion", f"NPR_{npr:g}/p_e_over_p_a_fixed_eps1.3", num(pe_pa, 4), "-")
    add("ch02_expansion", f"NPR_{npr:g}/CF_ideal", num(cf_id, 4), "-")
    add("ch02_expansion", f"NPR_{npr:g}/CF_fixed_eps1.3", num(cf_fixed_here, 4), "-")
    add("ch02_expansion", f"NPR_{npr:g}/state", "under" if pe_pa > 1.0 else "over", "-")
add("ch02_expansion", "M_exit_fixed_eps1.3", num(Me_f, 4), "-")
add("ch02_expansion", "p_e_over_p0_fixed_eps1.3", num(pe_p0_f, 5), "-")
add("ch02_expansion", "design_NPR_fixed_eps1.3", num(1.0 / pe_p0_f, 3), "-")

# 예제 1용 값(드라이/AB A8) — 위와 같은 수치
add("ch02_ex1", "mdot_dry", 70.0, "kg/s")
add("ch02_ex1", "p_t9", 300.0, "kPa")
add("ch02_ex1", "A8_dry", num(At_dry, 4), "m²")
add("ch02_ex1", "D8_dry", num(math.sqrt(4 * At_dry / math.pi), 4), "m")
add("ch02_ex1", "A8_AB", num(At_ab, 4), "m²")
add("ch02_ex1", "D8_AB", num(math.sqrt(4 * At_ab / math.pi), 4), "m")
add("ch02_ex1", "A8_ratio", num(At_ab / At_dry, 4), "-")

# 예제 2: NPR 4와 12의 완전팽창 면적비
for npr in [4.0, 12.0]:
    Me = m_from_over_p(GAMMA_J, npr)
    eps = area_ratio_from_m(GAMMA_J, Me)
    add("ch02_ex2", f"NPR_{npr:g}/M_e", num(Me, 3), "-")
    add("ch02_ex2", f"NPR_{npr:g}/A9_over_A8", num(eps, 4), "-")
# 팽창 상태 판정: ε=1.3에서 NPR 8
npr = 8.0
pe_pa = pe_p0_f * npr
add("ch02_ex2", "eps1.3_at_NPR8/p_e_over_p_a", num(pe_pa, 4), "-")
add("ch02_ex2", "eps1.3_at_NPR8/p_a_over_p_e", num(1.0 / pe_pa, 4), "-")

# TVC: 20도 편향의 축방향 손실과 횡방향 성분
for d in [15.0, 20.0]:
    add("ch02_tvc", f"delta_{d:g}/lateral_fraction", num(math.sin(math.radians(d)), 4), "-")
    add("ch02_tvc", f"delta_{d:g}/axial_fraction", num(math.cos(math.radians(d)), 4), "-")
    add("ch02_tvc", f"delta_{d:g}/axial_loss_fraction", num(1 - math.cos(math.radians(d)), 4), "-")
F = 130e3
for d in [15.0, 20.0]:
    add("ch02_tvc", f"delta_{d:g}/lateral_force_130kN", num(F * math.sin(math.radians(d)) / 1000, 2), "kN")
add("ch02_tvc", "F_ref", 130.0, "kN", "F110급 애프터버너 추력 어림")

# F100 꽃잎형: 플랩 수 · 구동기 (문헌: F100 16개 수렴·확산 플랩, 5개 볼스크루 구동기; P/YBBN 16 플랩·3 확산 구동기)
add("ch02_mech", "F100_flaps", 16, "개", "P/YBBN 기준 16 플랩")
add("ch02_mech", "F100_actuators", 5, "개", "F100 주 노즐 볼스크루 구동기 5개")
add("ch02_mech", "F100_stroke", 18.5, "cm", "볼스크루 구동기 행정")
add("ch02_mech", "PYYBN_vector_deg", 20, "°", "F-15 ACTIVE P/YBBN 축대칭 편향")

# 3차 공기 / 이젝터: SR-71 J58 추력 분배(22편 4장 값 인용)
add("ch02_ejector", "J58_inlet_share", 0.54, "-", "22편 4장 값")
add("ch02_ejector", "J58_engine_share", 0.176, "-", "22편 4장 값")
add("ch02_ejector", "J58_ejector_share", 0.284, "-", "22편 4장 값")

# 로켓 노즐 분리(Side load): Summerfield 기준 p_w/p_a ≈ 0.4 (γ 1.4 어림)
add("ch02_side_load", "summerfield_pw_over_pa", 0.40, "-", "여름필드 분리 기준 어림")

with open("/workspace/tmp-p25/nozzle_overview.csv", "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=["section", "name", "value", "unit", "note"])
    w.writeheader()
    w.writerows(rows)

print("rows:", len(rows))
for r in rows:
    if any(k in r["name"] for k in ["NPR_4/", "NPR_2/", "CF_sea_level", "CF_vacuum", "v_eff", "ratio_AB", "eps1.3", "delta_20", "P_ratio_U8", "A_e_over_A_t", "A9_over_A8"]):
        print(r["section"], r["name"], r["value"], r["unit"])
