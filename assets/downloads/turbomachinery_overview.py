#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""26편 「터보머시너리 총람」 1부(프롤로그 + 1~3장) 통합 계산기 — 표준 라이브러리만 사용.

계산 항목
  · 오일러 터보기계 방정식 Δh0 = U2·Cθ2 − U1·Cθ1, 속도 삼각형(φ, ψ, β1, β2)
  · GE90-115B 팬 팁 속도·상대 마하수, 날개 비틀림(루트→팁)
  · 축류 1단 vs 원심 1단의 압력비·단 수, 유량/정면 면적
  · 압축기 맵 서지 마진(SM, 두 정의), 블리드 20 %가 첫 단 유동각에 주는 영향
  · 회전 실속 셀 전파 속도(로터의 20~50 %), 서지 주기 어림
  · 터빈 속도 삼각형 — 충동(R=0) vs 50 % 반동(R=0.5)
  · TIT 100 K 인상이 브레이튼 사이클 효율·비일·제트 속도에 주는 효과(OPR 40)
  · 필름 냉각 효능 η와 TBC 온도 강하, 냉각 공기 비율
  · 크리프 — Larson–Miller 파라미터와 Arrhenius 수명 감소
  · ACM(부트스트랩)·터보익스팬더 팽창 냉각

실행:  python3 turbomachinery_overview.py  →  turbomachinery_overview.csv
"""
import csv
import math

# ── 상수 ────────────────────────────────────────────────────────────────
GAMMA_A = 1.4          # 공기 비열비
R_A = 287.05           # 공기 기체상수 [J/(kg·K)]
CP_A = 1005.0          # 공기 정압비열 [J/(kg·K)]
GAMMA_G = 1.33         # 연소 가스(터빈) 비열비
CP_G = 1150.0          # 연소 가스 정압비열 [J/(kg·K)]
T_AMB = 288.15         # ISA 해수면 온도 [K]
A_SOUND = math.sqrt(GAMMA_A * R_A * T_AMB)   # 340.3 m/s

rows = []


def add(section, name, value, unit, note=""):
    rows.append(dict(section=section, name=name, value=value, unit=unit, note=note))


def fmt(v, nd=3):
    if isinstance(v, float):
        if abs(v) >= 1000:
            return round(v, 1)
        return round(v, nd)
    return v


# ── 공통 함수 ────────────────────────────────────────────────────────────
def pr_from_dT0(dT0, T0, eta, gamma=GAMMA_A):
    """이상 압력비 = (1 + η·ΔT0/T0)^(γ/(γ−1))."""
    return (1.0 + eta * dT0 / T0) ** (gamma / (gamma - 1.0))


def dT0_from_pr(pr, T0, eta, gamma=GAMMA_A):
    return T0 / eta * (pr ** ((gamma - 1.0) / gamma) - 1.0)


def cycle(tit, opr=40.0, eta_c=0.88, eta_t=0.90, t0=T_AMB):
    """단순 브레이튼 사이클 — 1 kg 공기 기준. 반환: (η_th, w_net, w_t, w_c, q_in, T2)."""
    t2s = t0 * opr ** ((GAMMA_A - 1.0) / GAMMA_A)
    t2 = t0 + (t2s - t0) / eta_c
    w_c = CP_A * (t2 - t0) / 1000.0                                   # kJ/kg
    w_t = eta_t * CP_G * tit * (1.0 - opr ** (-(GAMMA_G - 1.0) / GAMMA_G)) / 1000.0
    q_in = (CP_G * tit - CP_A * t2) / 1000.0
    w_net = w_t - w_c
    return w_net / q_in, w_net, w_t, w_c, q_in, t2


# ======================================================================
#  프롤로그 — 오일러 방정식 · 속도 삼각형 · 터보머시너리 지도
# ======================================================================
def prologue():
    sec = "prologue_euler"
    # 팬 로터 한 단: U 380 m/s, Cx 150 m/s, 축방향 입구(Cθ1=0), 출구 Cθ2 122 m/s
    U, Cx, ct1, ct2 = 380.0, 150.0, 0.0, 122.0
    dh0 = U * ct2 - U * ct1
    dT0 = dh0 / CP_A
    phi = Cx / U
    psi = dh0 / U ** 2
    pr = pr_from_dT0(dT0, T_AMB, 0.89)
    b1 = math.degrees(math.atan2(U - ct1, Cx))
    b2 = math.degrees(math.atan2(U - ct2, Cx))
    c1 = math.hypot(Cx, ct1)
    c2 = math.hypot(Cx, ct2)
    w1 = math.hypot(Cx, U - ct1)
    w2 = math.hypot(Cx, U - ct2)
    add(sec, "fan_U", U, "m/s", "팬 로터 날개 속도 U=ωr")
    add(sec, "fan_Cx", Cx, "m/s", "축방향 속도")
    add(sec, "fan_Ctheta1", ct1, "m/s", "입구 선회 속도(IGV 없음)")
    add(sec, "fan_Ctheta2", ct2, "m/s", "출구 선회 속도")
    add(sec, "fan_dh0", fmt(dh0, 0), "J/kg", "Δh0 = U·Cθ2")
    add(sec, "fan_dT0", fmt(dT0, 1), "K", "Δh0/cp")
    add(sec, "fan_phi", fmt(phi), "–", "유량 계수 φ=Cx/U")
    add(sec, "fan_psi", fmt(psi), "–", "부하 계수 ψ=Δh0/U²")
    add(sec, "fan_PR_ideal", fmt(pr), "–", "η 0.89, T01 288.15 K")
    add(sec, "fan_beta1_deg", fmt(b1, 1), "deg", "상대 유동 입구각(축방향 기준)")
    add(sec, "fan_beta2_deg", fmt(b2, 1), "deg", "상대 유동 출구각")
    add(sec, "fan_C1", fmt(c1, 1), "m/s", "절대 속도 입구")
    add(sec, "fan_C2", fmt(c2, 1), "m/s", "절대 속도 출구")
    add(sec, "fan_W1", fmt(w1, 1), "m/s", "상대 속도 입구")
    add(sec, "fan_W2", fmt(w2, 1), "m/s", "상대 속도 출구")

    # 터빈 한 단: U 350, ΔCθ 440
    Ut, dct = 350.0, 440.0
    dh0t = Ut * dct
    dT0t = dh0t / CP_G
    add(sec, "turbine_U", Ut, "m/s", "터빈 평균 반경 날개 속도")
    add(sec, "turbine_dCtheta", dct, "m/s", "단 선회 속도 차")
    add(sec, "turbine_dh0", fmt(dh0t, 0), "J/kg", "Δh0 = U·ΔCθ")
    add(sec, "turbine_dT0", fmt(dT0t, 1), "K", "Δh0/cp,g")
    add(sec, "turbine_psi", fmt(dh0t / Ut ** 2), "–", "부하 계수 ψ=Δh0/U²")

    # GE90-115B 팬 팁: 지름 3.25 m(128 in), LP 2,355 rpm (GE/MTU 공표)
    D, N = 3.25, 2355.0
    omega = 2 * math.pi * N / 60.0
    Utop = omega * D / 2.0
    Cx_fan = 150.0
    M_tip = Utop / A_SOUND
    M_rel = math.hypot(Utop, Cx_fan) / A_SOUND
    add(sec, "GE90_fan_D", D, "m", "GE90-115B 팬 지름 128 in")
    add(sec, "GE90_N1", N, "rpm", "LP 로터 공표 회전수")
    add(sec, "GE90_omega", fmt(omega, 1), "rad/s", "2πN/60")
    add(sec, "GE90_U_tip", fmt(Utop, 1), "m/s", "팁 날개 속도")
    add(sec, "GE90_M_tip", fmt(M_tip), "–", "팁 원주 마하수 (a=340.3 m/s)")
    add(sec, "GE90_M_rel", fmt(M_rel), "–", "상대 마하수 (Cx=150 m/s 가정)")

    # 날개 비틀림: 허브-팁 비 0.30, 반경별 상대 입구각
    hub_tip = 0.30
    for frac, tag in [(hub_tip, "hub"), (0.65, "mid"), (1.0, "tip")]:
        r = frac * D / 2.0
        u = omega * r
        beta = math.degrees(math.atan2(u, Cx_fan))
        add(sec, "GE90_twist_" + tag + "_U", fmt(u, 1), "m/s", "r=%.3f m" % r)
        add(sec, "GE90_twist_" + tag + "_beta1", fmt(beta, 1), "deg", "상대 입구각 atan(U/Cx)")
    add(sec, "GE90_twist_span", fmt(math.degrees(math.atan2(omega * D / 2.0, Cx_fan))
                                    - math.degrees(math.atan2(omega * hub_tip * D / 2.0, Cx_fan)), 1),
        "deg", "허브→팁 입구각 차이(비틀림)")

    # 압축기 전체 일 — OPR 40, η 0.88
    T2 = T_AMB + dT0_from_pr(40.0, T_AMB, 0.88)
    w_c = CP_A * (T2 - T_AMB) / 1000.0
    add(sec, "OPR40_T2", fmt(T2, 1), "K", "OPR 40, η_c 0.88")
    add(sec, "OPR40_w_c", fmt(w_c, 1), "kJ/kg", "압축기 일 cp(T2−T0)")

    # ACM(부트스트랩) — A320 AMM 예시 값
    Tin, pin, pout = 403.15, 1.7, 2.3   # K, bar
    prc = pout / pin
    Tout_s = Tin * prc ** ((GAMMA_A - 1.0) / GAMMA_A)
    Tout = Tin + (Tout_s - Tin) / 0.78
    add("prologue_acm", "ACM_comp_PR", fmt(prc), "–", "1.7→2.3 bar")
    add("prologue_acm", "ACM_comp_Tout", fmt(Tout, 1), "K", "η_c 0.78, 입구 130 °C")
    add("prologue_acm", "ACM_comp_Tout_C", fmt(Tout - 273.15, 1), "degC", "")
    Tt_in, pt_in, pt_out = 283.15, 2.15, 0.8
    prt = pt_in / pt_out
    Tt_s = Tt_in / prt ** ((GAMMA_A - 1.0) / GAMMA_A)
    Tt_out = Tt_in - 0.80 * (Tt_in - Tt_s)
    w_t = 0.80 * CP_A * (Tt_in - Tt_s) / 1000.0
    add("prologue_acm", "ACM_turb_PR", fmt(prt), "–", "2.15→0.8 bar")
    add("prologue_acm", "ACM_turb_Tout", fmt(Tt_out, 1), "K", "η_t 0.80, 입구 +10 °C")
    add("prologue_acm", "ACM_turb_Tout_C", fmt(Tt_out - 273.15, 1), "degC", "약 −50 °C")
    add("prologue_acm", "ACM_turb_work", fmt(w_t, 1), "kJ/kg", "팽창 일")

    # 터보익스팬더: 300 K, 5→1 bar
    Te_in, pe_in, pe_out = 300.0, 5.0, 1.0
    Te_s = Te_in * (pe_out / pe_in) ** ((GAMMA_A - 1.0) / GAMMA_A)
    Te_out = Te_in - 0.80 * (Te_in - Te_s)
    we = 0.80 * CP_A * (Te_in - Te_s) / 1000.0
    add("prologue_expander", "TE_PR", fmt(pe_in / pe_out), "–", "5→1 bar")
    add("prologue_expander", "TE_T_ideal", fmt(Te_s, 1), "K", "등엔트로피")
    add("prologue_expander", "TE_T_actual", fmt(Te_out, 1), "K", "η 0.80")
    add("prologue_expander", "TE_T_actual_C", fmt(Te_out - 273.15, 1), "degC", "")
    add("prologue_expander", "TE_work", fmt(we, 1), "kJ/kg", "")
    add("prologue_expander", "TE_power_2kgs", fmt(we * 2.0, 1), "kW", "ṁ=2 kg/s")

    # 예제 1 — 팬 한 단 (U 380, Cx 150, Cθ2 122, η 0.89), ṁ 1,500 kg/s
    add("prologue_ex1", "dh0", fmt(dh0, 0), "J/kg", "")
    add("prologue_ex1", "dT0", fmt(dT0, 2), "K", "")
    add("prologue_ex1", "PR", fmt(pr), "–", "")
    add("prologue_ex1", "beta1", fmt(b1, 2), "deg", "")
    add("prologue_ex1", "beta2", fmt(b2, 2), "deg", "")
    add("prologue_ex1", "power_1500", fmt(dh0 * 1500.0 / 1e6, 2), "MW", "ṁ=1,500 kg/s")

    # 예제 2 — 터보익스팬더 300 K 5→1 bar
    add("prologue_ex2", "T_ideal", fmt(Te_s, 2), "K", "")
    add("prologue_ex2", "T_actual", fmt(Te_out, 2), "K", "")
    add("prologue_ex2", "work", fmt(we, 2), "kJ/kg", "")
    add("prologue_ex2", "power_2kgs", fmt(we * 2.0, 1), "kW", "")


# ======================================================================
#  1장 — 팬 · 축류 · 원심 압축기
# ======================================================================
def ch01():
    sec = "ch01_axial_centrifugal"
    # 축류 한 단
    U, Cx, psi, eta, T0 = 300.0, 150.0, 0.35, 0.88, 288.15
    dT0 = psi * U ** 2 / CP_A
    pr_ax = pr_from_dT0(dT0, T0, eta)
    add(sec, "axial_U", U, "m/s", "평균 반경 날개 속도")
    add(sec, "axial_psi", psi, "–", "부하 계수")
    add(sec, "axial_phi", fmt(Cx / U), "–", "φ=Cx/U")
    add(sec, "axial_dT0", fmt(dT0, 1), "K", "ψU²/cp")
    add(sec, "axial_PR", fmt(pr_ax), "–", "η 0.88, T0 288.15 K")

    # 원심 한 단: U2 450, 슬립 계수 0.85
    U2, sigma, eta_c = 450.0, 0.85, 0.80
    ct2 = sigma * U2
    dh0 = U2 * ct2
    dT0c = dh0 / CP_A
    pr_c = pr_from_dT0(dT0c, T0, eta_c)
    add(sec, "cent_U2", U2, "m/s", "임펠러 출구 날개 속도")
    add(sec, "cent_slip", sigma, "–", "슬립 계수 σ")
    add(sec, "cent_Ctheta2", fmt(ct2, 1), "m/s", "σU2")
    add(sec, "cent_dh0", fmt(dh0, 0), "J/kg", "U2·Cθ2")
    add(sec, "cent_dT0", fmt(dT0c, 1), "K", "")
    add(sec, "cent_PR", fmt(pr_c), "–", "η 0.80")
    # 뒤로 젖힌 날개(backsweep): Cθ2 300
    ct2b = 300.0
    dh0b = U2 * ct2b
    dT0b = dh0b / CP_A
    pr_cb = pr_from_dT0(dT0b, T0, eta_c)
    add(sec, "cent_back_Ctheta2", ct2b, "m/s", "뒤로 젖힘 β2'=−30° 상당")
    add(sec, "cent_back_dT0", fmt(dT0b, 1), "K", "")
    add(sec, "cent_back_PR", fmt(pr_cb), "–", "")

    # 같은 원심 한 단을 축류 단으로: ln(PR)/ln(PR_ax)
    n_stage = math.log(pr_c) / math.log(pr_ax)
    add(sec, "cent_equal_axial_stages", fmt(n_stage, 2), "단", "원심 1단 = 축류 %.1f단" % n_stage)
    add(sec, "OPR40_axial_stages", fmt(math.log(40.0) / math.log(pr_ax), 1), "단", "OPR 40을 1.376단으로")
    add(sec, "OPR40_centrifugal_stages", fmt(math.log(40.0) / math.log(pr_c), 2), "단", "원심 3.90단으로")

    # 유량 / 정면 면적: CFM56-7B 공표 (팬 61 in, 공기 677~782 lb/s)
    D = 0.0254 * 61.0
    area = math.pi / 4.0 * D ** 2
    for lb, tag in [(677.0, "low"), (782.0, "high")]:
        mdot = lb * 0.45359237
        add(sec, "CFM56_mdot_" + tag, fmt(mdot, 1), "kg/s", "%d lb/s" % lb)
        add(sec, "CFM56_flow_density_" + tag, fmt(mdot / area, 1), "kg/(s·m²)", "팬 지름 61 in, 면적 %.3f m²" % area)
    add(sec, "CFM56_fan_area", fmt(area, 3), "m²", "")

    # 예제 1 — 축류 팬 한 단 U 340, Cx 160, Cθ2 110, η 0.90
    Ue, Cxe, ct2e, etae = 340.0, 160.0, 110.0, 0.90
    dh = Ue * ct2e
    dT = dh / CP_A
    pre = pr_from_dT0(dT, T0, etae)
    b1e = math.degrees(math.atan2(Ue, Cxe))
    b2e = math.degrees(math.atan2(Ue - ct2e, Cxe))
    add("ch01_ex1", "dh0", fmt(dh, 0), "J/kg", "")
    add("ch01_ex1", "dT0", fmt(dT, 2), "K", "")
    add("ch01_ex1", "PR", fmt(pre), "–", "η 0.90")
    add("ch01_ex1", "phi", fmt(Cxe / Ue), "–", "")
    add("ch01_ex1", "psi", fmt(dh / Ue ** 2), "–", "")
    add("ch01_ex1", "beta1", fmt(b1e, 2), "deg", "")
    add("ch01_ex1", "beta2", fmt(b2e, 2), "deg", "")
    add("ch01_ex1", "power_400", fmt(dh * 400.0 / 1e6, 2), "MW", "ṁ=400 kg/s")

    # 예제 2 — 원심 임펠러 U2 430, σ 0.85, η 0.82
    U2e, sige, etae2 = 430.0, 0.85, 0.82
    cte = sige * U2e
    dhe = U2e * cte
    dTe = dhe / CP_A
    pre2 = pr_from_dT0(dTe, T0, etae2)
    add("ch01_ex2", "Ctheta2", fmt(cte, 1), "m/s", "")
    add("ch01_ex2", "dh0", fmt(dhe, 0), "J/kg", "")
    add("ch01_ex2", "dT0", fmt(dTe, 2), "K", "")
    add("ch01_ex2", "PR", fmt(pre2), "–", "η 0.82")
    add("ch01_ex2", "equal_axial_stages_1_35", fmt(math.log(pre2) / math.log(1.35), 2), "단", "축류 1.35단씩")


# ======================================================================
#  2장 — 서지 · 실속 · 압축기 맵
# ======================================================================
def ch02():
    sec = "ch02_surge_margin"
    # 서지 마진 두 정의
    def sm(pr_op, mdot_op, pr_s, mdot_s):
        return ((mdot_op / mdot_s) * (pr_s / pr_op) - 1.0) * 100.0

    add(sec, "op_PR", 12.0, "–", "작동점")
    add(sec, "op_mdot", 30.0, "kg/s", "")
    add(sec, "surge_PR", 14.5, "–", "같은 정정 회전수 서지선")
    add(sec, "surge_mdot", 27.5, "kg/s", "")
    add(sec, "SM_percent", fmt(sm(12.0, 30.0, 14.5, 27.5), 1), "%", "(ṁ_op/ṁ_s)(PR_s/PR_op)−1")
    add(sec, "SM_PRonly_percent", fmt((14.5 - 12.0) / 12.0 * 100.0, 1), "%", "(PR_s−PR_op)/PR_op")
    # 90 % 정정 회전수
    add(sec, "op90_PR", 9.5, "–", "")
    add(sec, "op90_mdot", 25.0, "kg/s", "")
    add(sec, "surge90_PR", 11.2, "–", "")
    add(sec, "surge90_mdot", 22.5, "kg/s", "")
    add(sec, "SM90_percent", fmt(sm(9.5, 25.0, 11.2, 22.5), 1), "%", "")

    # 블리드 — 첫 단 유동 계수와 입사각
    U, Cx0 = 300.0, 150.0
    for bleed, tag in [(0.0, "0"), (0.20, "20"), (0.25, "25")]:
        cx = Cx0 * (1.0 - bleed)
        beta = math.degrees(math.atan2(U, cx))
        add("ch02_bleed", "Cx_" + tag, fmt(cx, 1), "m/s", "블리드 %d %%" % round(bleed * 100))
        add("ch02_bleed", "phi_" + tag, fmt(cx / U), "–", "")
        add("ch02_bleed", "beta1_" + tag, fmt(beta, 2), "deg", "상대 입구각")
    add("ch02_bleed", "d_beta_20", fmt(math.degrees(math.atan2(300.0, 120.0)) - math.degrees(math.atan2(300.0, 150.0)), 2),
        "deg", "블리드 20 %로 입사각 증가")
    add("ch02_bleed", "d_beta_25", fmt(math.degrees(math.atan2(300.0, 112.5)) - math.degrees(math.atan2(300.0, 150.0)), 2),
        "deg", "블리드 25 %")
    add("ch02_bleed", "HPC_mdot_after_20", fmt(30.0 * 0.8, 1), "kg/s", "HPC 30 kg/s의 20 %를 뽑으면")

    # 회전 실속 셀 — 로터 회전수의 20~50 %
    N = 6000.0
    for frac, tag in [(0.20, "20"), (0.35, "35"), (0.50, "50"), (0.70, "70")]:
        add("ch02_stall", "cell_rpm_" + tag, fmt(N * frac, 0), "rpm", "N=%d rpm의 %d %%" % (N, round(frac * 100)))
    add("ch02_stall", "spike_range_low", 3600.0, "rpm", "스파이크 시작 60 %")
    add("ch02_stall", "spike_range_high", 4800.0, "rpm", "80 %")
    # 셀 1개가 한 바퀴 도는 시간 (35 % 전파)
    add("ch02_stall", "cell_rev_s", fmt(1.0 / (N * 0.35 / 60.0), 2), "s", "35 % 전파 셀 1회전")
    # 서지 주기 어림: 5~20 Hz → 0.05~0.2 s
    add("ch02_stall", "surge_period_low", 0.20, "s", "5 Hz 가정")
    add("ch02_stall", "surge_period_high", 0.05, "s", "20 Hz 가정")

    # 예제 1 — 서지 마진
    add("ch02_ex1", "SM_base", fmt(sm(12.0, 30.0, 14.5, 27.5), 1), "%", "PR 12, 30 kg/s")
    add("ch02_ex1", "SM_high", fmt(sm(13.0, 28.0, 14.5, 27.5), 1), "%", "PR 13, 28 kg/s로 올라간 뒤")
    add("ch02_ex1", "SM_zero_PR", fmt(14.5 * 30.0 / 27.5, 2), "–", "같은 서지점에서 SM 0이 되는 PR_op = PR_s·ṁ_op/ṁ_s")

    # 예제 2 — 블리드 20 %
    add("ch02_ex2", "Cx", 120.0, "m/s", "")
    add("ch02_ex2", "phi", fmt(120.0 / 300.0), "–", "")
    add("ch02_ex2", "beta1", fmt(math.degrees(math.atan2(300.0, 120.0)), 2), "deg", "")
    add("ch02_ex2", "d_beta", fmt(math.degrees(math.atan2(300.0, 120.0)) - math.degrees(math.atan2(300.0, 150.0)), 2), "deg", "")
    add("ch02_ex2", "mdot_out", 24.0, "kg/s", "30 kg/s × 0.8")


# ======================================================================
#  3장 — 충동·반동 터빈 · TIT · 냉각 · 단결정 크리프
# ======================================================================
def ch03():
    U, Cx = 350.0, 200.0

    # 50 % 반동 (대칭): α1 = 60°
    a1 = math.radians(60.0)
    ct1 = Cx * math.tan(a1)
    ct2 = U - ct1
    dct = ct1 - ct2
    dh0 = U * dct
    w1t = ct1 - U
    b1 = math.degrees(math.atan2(w1t, Cx))
    b2 = math.degrees(math.atan2(ct2 - U, Cx))
    a2 = math.degrees(math.atan2(ct2, Cx))
    C1 = math.hypot(Cx, ct1); C2 = math.hypot(Cx, ct2)
    W1 = math.hypot(Cx, w1t); W2 = math.hypot(Cx, ct2 - U)
    sec = "ch03_reaction50"
    add(sec, "alpha1", 60.0, "deg", "노즐 출구 절대 유동각(축방향 기준)")
    add(sec, "Ctheta1", fmt(ct1, 2), "m/s", "")
    add(sec, "Wtheta1", fmt(w1t, 2), "m/s", "")
    add(sec, "beta1", fmt(b1, 2), "deg", "")
    add(sec, "Ctheta2", fmt(ct2, 2), "m/s", "")
    add(sec, "alpha2", fmt(a2, 2), "deg", "")
    add(sec, "beta2", fmt(b2, 2), "deg", "")
    add(sec, "dCtheta", fmt(dct, 2), "m/s", "")
    add(sec, "dh0", fmt(dh0, 0), "J/kg", "")
    add(sec, "dT0", fmt(dh0 / CP_G, 1), "K", "")
    add(sec, "psi", fmt(dh0 / U ** 2), "–", "")
    add(sec, "R", 0.5, "–", "반동도")
    add(sec, "C1", fmt(C1, 1), "m/s", "")
    add(sec, "W1", fmt(W1, 1), "m/s", "")
    add(sec, "W2", fmt(W2, 1), "m/s", "")
    add(sec, "C2", fmt(C2, 1), "m/s", "")
    add(sec, "rotor_dh_static", fmt(0.5 * dh0, 0), "J/kg", "R·Δh0")
    add(sec, "turning", fmt(abs(b1) + abs(b2), 1), "deg", "상대 유동 회전각 |β1|+|β2|")

    # 충동 (R=0): α1 = 70°, Wθ2 = −Wθ1
    a1i = math.radians(70.0)
    ct1i = Cx * math.tan(a1i)
    w1ti = ct1i - U
    w2ti = -w1ti
    ct2i = U + w2ti
    dcti = ct1i - ct2i
    dh0i = U * dcti
    b1i = math.degrees(math.atan2(w1ti, Cx))
    b2i = math.degrees(math.atan2(w2ti, Cx))
    sec = "ch03_impulse"
    add(sec, "alpha1", 70.0, "deg", "")
    add(sec, "Ctheta1", fmt(ct1i, 2), "m/s", "")
    add(sec, "Wtheta1", fmt(w1ti, 2), "m/s", "")
    add(sec, "beta1", fmt(b1i, 2), "deg", "")
    add(sec, "Ctheta2", fmt(ct2i, 2), "m/s", "")
    add(sec, "beta2", fmt(b2i, 2), "deg", "")
    add(sec, "dCtheta", fmt(dcti, 2), "m/s", "")
    add(sec, "dh0", fmt(dh0i, 0), "J/kg", "")
    add(sec, "dT0", fmt(dh0i / CP_G, 1), "K", "")
    add(sec, "psi", fmt(dh0i / U ** 2), "–", "")
    add(sec, "R", 0.0, "–", "")
    add(sec, "C1", fmt(math.hypot(Cx, ct1i), 1), "m/s", "")
    add(sec, "W1", fmt(math.hypot(Cx, w1ti), 1), "m/s", "")
    add(sec, "W2", fmt(math.hypot(Cx, w2ti), 1), "m/s", "")
    add(sec, "C2", fmt(math.hypot(Cx, ct2i), 1), "m/s", "")
    add(sec, "turning", fmt(abs(b1i) + abs(b2i), 1), "deg", "상대 유동 회전각")

    # TIT 100 K — 브레이튼 사이클 (OPR 40, ηc 0.88, ηt 0.90)
    prev = None
    for tit in [1600, 1700, 1800, 1900, 2000]:
        eta, wn, wt, wc, qin, t2 = cycle(float(tit))
        add("ch03_tit", "TIT_%d_eta" % tit, fmt(eta * 100.0, 2), "%", "OPR 40, ηc 0.88, ηt 0.90")
        add("ch03_tit", "TIT_%d_w_net" % tit, fmt(wn, 1), "kJ/kg", "")
        add("ch03_tit", "TIT_%d_qin" % tit, fmt(qin, 1), "kJ/kg", "")
        add("ch03_tit", "TIT_%d_jet_speed_rel" % tit, fmt(math.sqrt(tit / 1700.0), 3), "–", "√(TIT/1700)")
        if prev is not None:
            add("ch03_tit", "d_eta_%d" % tit, fmt((eta - prev[0]) * 100.0, 2), "pt", "TIT %d→%d K" % (tit - 100, tit))
            add("ch03_tit", "d_work_%d" % tit, fmt((wn - prev[1]) / prev[1] * 100.0, 1), "%", "")
        prev = (eta, wn)
    add("ch03_tit", "T2", fmt(cycle(1700)[5], 1), "K", "압축기 출구 (공통)")
    add("ch03_tit", "w_c", fmt(cycle(1700)[3], 1), "kJ/kg", "")

    # 필름 냉각 효능 η와 TBC
    Tg, Tc = 1850.0, 850.0
    for eta_f in [0.20, 0.30, 0.40, 0.50]:
        taw = Tg - eta_f * (Tg - Tc)
        add("ch03_cooling", "film_eta_%d_Taw" % round(eta_f * 100), fmt(taw, 1), "K",
            "η=(Tg−Taw)/(Tg−Tc), Tg 1850 K, Tc 850 K")
    add("ch03_cooling", "coolant_fraction", 20.0, "%", "HPT 냉각에 쓰는 압축기 공기(최대 시점)")
    add("ch03_cooling", "TBC_dT", 157.5, "K", "YSZ 250 μm (24편 2장 계산)")
    add("ch03_cooling", "metal_T_nominal", fmt(Tg - 0.40 * (Tg - Tc) - 157.5, 1), "K",
        "필름 η 0.40 + TBC 157.5 K → 벽면 쪽 온도 어림")
    add("ch03_cooling", "coolant_ratio_penalty", 0.20, "–", "냉각 공기 20 %가 팽창 일을 하지 않음")

    # 크리프 — Larson–Miller P = T(C + log10 tr), C=20, P=27,600 K
    P = 27600.0
    C = 20.0
    for T in [1100, 1150, 1200, 1250]:
        logtr = P / T - C
        add("ch03_creep", "LM_T_%d_logtr" % T, fmt(logtr, 3), "–", "T(C+log t_r)=27,600")
        add("ch03_creep", "LM_T_%d_hours" % T, fmt(10 ** logtr, 0), "h", "")
    add("ch03_creep", "LM_1150_to_1200", fmt(10 ** (P / 1150 - C) / 10 ** (P / 1200 - C), 1), "배", "수명 감소 배수")
    add("ch03_creep", "LM_1150_to_1250", fmt(10 ** (P / 1150 - C) / 10 ** (P / 1250 - C), 1), "배", "")
    Q = 450.0  # kJ/mol
    for T1, T2 in [(1150, 1200), (1200, 1250)]:
        ratio = math.exp(Q * 1000.0 / 8.314 * (1.0 / T1 - 1.0 / T2))
        add("ch03_creep", "Arr_Q450_%d_%d" % (T1, T2), fmt(ratio, 1), "배", "t ∝ exp(Q/RT), Q=450 kJ/mol")

    # 예제 1 — 반동 50 % 한 단 계산 (위 값 정리)
    add("ch03_ex1", "dCtheta", fmt(dct, 2), "m/s", "")
    add("ch03_ex1", "dh0", fmt(dh0, 0), "J/kg", "")
    add("ch03_ex1", "psi", fmt(dh0 / U ** 2), "–", "")
    add("ch03_ex1", "C1", fmt(C1, 1), "m/s", "")
    add("ch03_ex1", "W1", fmt(W1, 1), "m/s", "")
    add("ch03_ex1", "W2", fmt(W2, 1), "m/s", "")
    add("ch03_ex1", "C2", fmt(C2, 1), "m/s", "")
    add("ch03_ex1", "turning", fmt(abs(b1) + abs(b2), 1), "deg", "")
    add("ch03_ex1", "rotor_dh_static", fmt(0.5 * dh0, 0), "J/kg", "")

    # 예제 2 — TIT 1,700→1,800 K, 크리프 1,150→1,200 K
    e17, w17 = cycle(1700.0)[0], cycle(1700.0)[1]
    e18, w18 = cycle(1800.0)[0], cycle(1800.0)[1]
    add("ch03_ex2", "eta_1700", fmt(e17 * 100.0, 2), "%", "")
    add("ch03_ex2", "eta_1800", fmt(e18 * 100.0, 2), "%", "")
    add("ch03_ex2", "d_eta", fmt((e18 - e17) * 100.0, 2), "pt", "")
    add("ch03_ex2", "w_1700", fmt(w17, 1), "kJ/kg", "")
    add("ch03_ex2", "w_1800", fmt(w18, 1), "kJ/kg", "")
    add("ch03_ex2", "d_work", fmt((w18 - w17) / w17 * 100.0, 1), "%", "")
    add("ch03_ex2", "life_1150", fmt(10 ** (P / 1150 - C), 0), "h", "Larson–Miller P 27,600")
    add("ch03_ex2", "life_1200", fmt(10 ** (P / 1200 - C), 0), "h", "")
    add("ch03_ex2", "life_ratio", fmt(10 ** (P / 1150 - C) / 10 ** (P / 1200 - C), 1), "배", "")


def main():
    prologue()
    ch01()
    ch02()
    ch03()
    with open("turbomachinery_overview.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=["section", "name", "value", "unit", "note"])
        w.writeheader()
        w.writerows(rows)
    print("rows:", len(rows))
    for r in rows:
        print("%-22s %-28s %12s %-12s %s" % (r["section"], r["name"], r["value"], r["unit"], r["note"]))


if __name__ == "__main__":
    main()
