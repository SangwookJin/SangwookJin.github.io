#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cycle_turboprop.py — 16편 3장: 터보프롭·터보샤프트 사이클 — 축출력 배분(α)과 프로펠러 추진효율
==================================================================================================

16편 · 3장 「터보프롭·터보샤프트 — 축출력 배분과 프로펠러 추진효율」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 cycle_turboprop.py
출력:  cycle_turboprop_sweep.csv (같은 폴더) 와 대표점 요약 표

무엇을 푸나
-----------
  자유터빈(free turbine) 터보프롭의 가스발생기(압축기 OPR → 연소기 TIT) 뒤에
  동력터빈이 얼마나 팽창시킬지 — 즉 터빈이 내준 일을 '프로펠러 축(W_s)'과
  '잔여 제트(½(1+f)V_e²)'로 어떻게 나눌지 — 를 T05(동력터빈 출구 총온도)로
  쓸어가며 최적 배분을 찾는다.

  (1) 흡입구·압축기·연소기: 1·2장과 같은 식(OPR, TIT, η_c, η_b, π_b)
  (2) 터빈(가스발생기+동력터빈): T04 = TIT, p04 = π_b p03,
      T05s = T04 − (T04 − T05)/η_t,  π_t = (T04/T05s)^(γ_h/(γ_h−1)),  p05 = p04/π_t
      축출력(공기 1 kg/s당)  W_s = η_m cp_h (T04 − T05) − cp_c (T03 − T02)
      (T05가 낮을수록 터빈이 많이 뽑는다 — W_s ≥ 0, p05 ≥ p∞ 범위에서)
  (3) 잔여 제트: p07 = π_n p05,  T_e = T05 (p∞/p07)^((γ_h−1)/γ_h),
      V_e = √(2 cp_h (T05 − T_e)),  F_jet = (1+f)(V_e − V0)
      (V_e < V0 이면 제트가 오히려 항력으로 작용한다 — 실제 터보프롭의 배기 속도는
       순항 속도와 비교해 몇백 m/s 수준이라 이 항이 작고 양음이 갈린다.)
  (4) 프로펠러: F_prop = η_prop(M0)·W_s / V0
        η_prop(M0) = 0.86·√(1 − exp(−(M0/0.15)²))·[1 − 0.9·max(0,(M0−0.55)/0.40)²]  (≥ 0.05)
        대표 프로펠러 효율 곡선(경험 모델): M 0.3~0.55에서 0.85 안팎, 마하 0.7에서
        약 0.75, 0.8에서 약 0.55, 0.9에서 약 0.27로 떨어진다.
  (5) 일분배 계수  α = W_s / [ W_s + ½ (1+f) V_e² ]   (축출력 몫, 0~1)
      — M 0.2·0.4·0.6에서 α를 쓸어가며 전체효율 η_o가 최대가 되는 α*(M)을 찾는다.
        (저속일수록 W_s를 키우는 쪽 — 거의 모든 에너지를 축으로 빼서 큰 프로펠러를
         돌리는 것이 낫다.)
  (6) 등가 출력·효율
      유효 추진동력  P_u = η_prop W_s + F_jet·V0
      등가 축출력    P_eq = W_s + F_jet·V0 / η_prop        (= P_u / η_prop)
      등가 마력      eshp = P_eq / 745.7                   [hp per (kg/s air)]
      등가 추력      F_eq = P_eq / V0                      [N per (kg/s air)]
      BSFC(등가)     = f·3600·1000 / P_eq                  [kg/kWh]
      BSFC(축)       = f·3600·1000 / W_s                   [kg/kWh]  (축출력 기준, W_s>0)
      TSFC(등가)     = f·3600 / F_eq                       [kg/(N·h)]
      KE_supplied    = W_s + ½[(1+f)V_e² − V0²]
      η_th = KE_supplied/(f h_PR),  η_p = P_u/KE_supplied,  η_o = P_u/(f h_PR)
  (7) 속도 비교(M 0.1~0.9, 공통 고도 8 km): 터보프롭(OPR 15, TIT 1400 K, 최적 배분)·
      터보팬(BPR 8, FPR 1.8, OPR_total 30, TIT 1600 K)·터보제트(OPR 25, TIT 1600 K)의
      η_p·η_o·TSFC. 세 엔진의 식은 1·2장 스크립트와 같은 것을 이 파일 안에 다시 적었다.

상수(대표 공학값)
----------------
  γ_c=1.40(cp_c=1004.7), γ_h=1.33(cp_h=1157.3) J/(kg·K), R=287.05 J/(kg·K), h_PR=43.0 MJ/kg
  η_c=0.88, η_t=0.90, η_b=0.98, η_m=0.99, π_d=0.98(아음속), π_b=0.96, π_n=0.98

한계
----
  * 프로펠러 효율은 대표 경험 곡선이다 — 깃 항력·팁 마하·깃 하중에 따른 차이는 없다.
  * 감속 기어·프로펠러 무게·냉각 공기 추출은 넣지 않았다.
  * 터보샤프트는 축출력만 쓰는 α→1 극한(제트 추력 0)에 해당한다(본문 참조).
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

ETA_C = 0.88
ETA_T = 0.90
ETA_B = 0.98
ETA_M = 0.99
ETA_F = 0.88
PI_D = 0.98
PI_B = 0.96
PI_N = 0.98
HP_W = 745.7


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


def eta_prop(M0, eta_peak=0.86):
    """대표 프로펠러 효율 곡선(경험 모델)."""
    rise = math.sqrt(max(1.0 - math.exp(-(M0 / 0.15) ** 2), 0.0))
    drop = 1.0 - 0.9 * max(0.0, (M0 - 0.55) / 0.40) ** 2
    return max(0.05, eta_peak * rise * max(drop, 0.05))


def _gas_gen(M0, h, OPR, TIT):
    """흡입구 → 압축기 → 연소기까지의 공통 상태(공기 1 kg/s당)."""
    Ta, pa = isa(h)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    pi_d = PI_D if M0 <= 1.0 else max(1.0 - 0.075 * (M0 - 1.0) ** 1.35, 0.05)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d
    p03 = OPR * p02
    T03 = T02 + T02 * (OPR ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_C
    w_c = CP_C * (T03 - T02)
    T04 = TIT
    p04 = PI_B * p03
    f = CP_H * (T04 - T03) / (ETA_B * H_PR)
    return dict(Ta=Ta, pa=pa, a0=a0, V0=V0, T02=T02, p02=p02, T03=T03, p03=p03,
                w_c=w_c, T04=T04, p04=p04, f=f)


def tp_bounds(M0, h, OPR, TIT):
    """동력터빈 출구 총온도 T05의 유효 범위 (T05_hi: 축일 0, T05_lo: p05 = p∞)."""
    g = _gas_gen(M0, h, OPR, TIT)
    T05_hi = g["T04"] - g["w_c"] / (ETA_M * CP_H)            # W_s = 0
    pi_full = g["p04"] / g["pa"]
    T05s_lo = g["T04"] / pi_full ** ((GAMMA_H - 1.0) / GAMMA_H)
    T05_lo = g["T04"] - ETA_T * (g["T04"] - T05s_lo)          # p05 = p∞
    return g, T05_lo, T05_hi


def turboprop(M0, h, OPR, TIT, T05, eta_prop_peak=0.86):
    """T05(K)를 주면 터보프롭 한 점을 계산. 반환: dict (공기 1 kg/s당)."""
    g = _gas_gen(M0, h, OPR, TIT)
    pa, V0, T04, p04, f = g["pa"], g["V0"], g["T04"], g["p04"], g["f"]
    T05 = float(T05)
    T05s = T04 - (T04 - T05) / ETA_T
    pi_t = (T04 / T05s) ** (GAMMA_H / (GAMMA_H - 1.0))
    p05 = p04 / pi_t
    W_s = ETA_M * CP_H * (T04 - T05) - g["w_c"]               # W per (kg/s air)
    valid = (W_s >= 0.0) and (p05 >= pa * 0.999)
    if not valid:
        return dict(valid=False, M0=M0, h=h, OPR=OPR, TIT=TIT, T05=T05, alpha=0.0)
    p07 = max(PI_N * p05, pa)
    Te = T05 * (pa / p07) ** ((GAMMA_H - 1.0) / GAMMA_H)
    Ve = math.sqrt(max(2.0 * CP_H * (T05 - Te), 0.0))
    F_jet = (1.0 + f) * (Ve - V0)
    ep = eta_prop(M0, eta_prop_peak)
    F_prop = ep * W_s / V0 if V0 > 0 else 0.0
    F = F_jet + F_prop
    P_u = ep * W_s + F_jet * V0
    P_eq = W_s + F_jet * V0 / ep if ep > 0 else 0.0
    eshp = P_eq / HP_W                                        # hp per (kg/s air)
    F_eq = P_eq / V0 if V0 > 0 else 0.0
    BSFC_eq = f * 3600.0 * 1000.0 / P_eq if P_eq > 0 else float("inf")
    BSFC_sh = f * 3600.0 * 1000.0 / W_s if W_s > 0 else float("inf")
    TSFC_eq = f * 3600.0 / F_eq if F_eq > 0 else float("inf")
    TSFC_net = f * 3600.0 / F if F > 0 else float("inf")
    KE_jet = 0.5 * (1.0 + f) * Ve * Ve
    KE_sup = W_s + 0.5 * ((1.0 + f) * Ve * Ve - V0 * V0)
    alpha = W_s / (W_s + KE_jet) if (W_s + KE_jet) > 0 else 0.0
    eta_th = KE_sup / (f * H_PR)
    eta_p = P_u / KE_sup if KE_sup > 0 else 0.0
    eta_o = P_u / (f * H_PR)
    return dict(valid=True, M0=M0, h=h, OPR=OPR, TIT=TIT, T05=T05, alpha=alpha,
                p05=p05, pi_t=pi_t, Ve=Ve, F_jet=F_jet, F_prop=F_prop, F=F,
                W_s=W_s, P_u=P_u, P_eq=P_eq, eshp=eshp, F_eq=F_eq,
                BSFC_eq=BSFC_eq, BSFC_sh=BSFC_sh, TSFC_eq=TSFC_eq, TSFC_net=TSFC_net,
                eta_th=eta_th, eta_p=eta_p, eta_o=eta_o, f=f,
                T03=g["T03"], T04=T04, T02=g["T02"])


def optimal_split(M0, h, OPR, TIT, n=81, eta_prop_peak=0.86):
    """T05를 T05_hi → T05_lo로 훑어 η_o 최대(최적 α*)인 점을 찾는다. (최적점, 곡선목록)"""
    g, lo, hi = tp_bounds(M0, h, OPR, TIT)
    curve = []
    best = None
    for i in range(n):
        T05 = hi + (lo - hi) * i / (n - 1.0)
        r = turboprop(M0, h, OPR, TIT, T05, eta_prop_peak)
        if r["valid"]:
            curve.append(r)
            if best is None or r["eta_o"] > best["eta_o"]:
                best = r
    return best, curve


# ---- 속도 비교용 참조 사이클 (1·2장 스크립트와 같은 식, 요약판) -----------------

def turbojet_ref(M0, h, OPR=25.0, TIT=1600.0):
    Ta, pa = isa(h)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    pi_d = PI_D if M0 <= 1.0 else max(1.0 - 0.075 * (M0 - 1.0) ** 1.35, 0.05)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d
    p03 = OPR * p02
    T03 = T02 + T02 * (OPR ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_C
    w_c = CP_C * (T03 - T02)
    T04 = TIT
    p04 = PI_B * p03
    f = CP_H * (T04 - T03) / (ETA_B * H_PR)
    w_t = w_c / ETA_M
    T05 = T04 - w_t / CP_H
    T05s = T04 - (T04 - T05) / ETA_T
    p05 = p04 / (T04 / T05s) ** (GAMMA_H / (GAMMA_H - 1.0))
    p07 = PI_N * p05
    Te = T05 * (pa / p07) ** ((GAMMA_H - 1.0) / GAMMA_H)
    Ve = math.sqrt(max(2.0 * CP_H * (T05 - Te), 0.0))
    F = (1.0 + f) * Ve - V0
    KE = 0.5 * ((1.0 + f) * Ve * Ve - V0 * V0)
    eta_th = KE / (f * H_PR)
    eta_p = F * V0 / KE if KE > 0 else 0.0
    eta_o = F * V0 / (f * H_PR)
    TSFC = f * 3600.0 / F if F > 0 else float("inf")
    return dict(F=F, TSFC=TSFC, eta_th=eta_th, eta_p=eta_p, eta_o=eta_o, Ve=Ve, T05=T05)


def turbofan_ref(M0, h, BPR=8.0, FPR=1.8, OPR_total=30.0, TIT=1600.0):
    Ta, pa = isa(h)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    pi_d = PI_D if M0 <= 1.0 else max(1.0 - 0.075 * (M0 - 1.0) ** 1.35, 0.05)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d
    p013 = FPR * p02
    T013 = T02 + T02 * (FPR ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_F
    w_fan = CP_C * (T013 - T02)
    OPR_core = OPR_total / FPR
    p03 = OPR_core * p013
    T03 = T013 + T013 * (OPR_core ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_C
    w_hpc = CP_C * (T03 - T013)
    T04 = TIT
    p04 = PI_B * p03
    f = CP_H * (T04 - T03) / (ETA_B * H_PR)
    w_t = (w_hpc + (1.0 + BPR) * w_fan) / ETA_M
    T05 = T04 - w_t / CP_H
    T05s = T04 - (T04 - T05) / ETA_T
    p05 = p04 / (T04 / T05s) ** (GAMMA_H / (GAMMA_H - 1.0))
    Te_c = T05 * (pa / (PI_N * p05)) ** ((GAMMA_H - 1.0) / GAMMA_H)
    Vc = math.sqrt(max(2.0 * CP_H * (T05 - Te_c), 0.0))
    Te_b = T013 * (pa / (PI_N * p013)) ** ((GAMMA_C - 1.0) / GAMMA_C)
    Vb = math.sqrt(max(2.0 * CP_C * (T013 - Te_b), 0.0))
    F = (1.0 + f) * Vc + BPR * Vb - (1.0 + BPR) * V0
    KE = 0.5 * ((1.0 + f) * Vc * Vc + BPR * Vb * Vb - (1.0 + BPR) * V0 * V0)
    eta_th = KE / (f * H_PR)
    eta_p = F * V0 / KE if KE > 0 else 0.0
    eta_o = F * V0 / (f * H_PR)
    TSFC = f * 3600.0 / F if F > 0 else float("inf")
    return dict(F=F, TSFC=TSFC, eta_th=eta_th, eta_p=eta_p, eta_o=eta_o, Vc=Vc, Vb=Vb)


# ---- 스윕 조건 ---------------------------------------------------------------

ALPHA_CASES = [("M0.2", 0.2, 6000.0, 15.0, 1400.0),
               ("M0.4", 0.4, 6000.0, 15.0, 1400.0),
               ("M0.6", 0.6, 6000.0, 15.0, 1400.0)]
OPR_LIST = [6, 8, 10, 12, 14, 16, 18, 20, 22, 24]
TIT_LIST = [1100, 1200, 1300, 1400, 1500]
OPT_TIT_LIST = [1100, 1200, 1300, 1400, 1500]
SWEEP_M0 = 0.5
SWEEP_H = 6000.0
SPEED_ALT = 8000.0
SPEED_MACHS = [round(0.1 + 0.05 * i, 2) for i in range(17)]   # 0.1 ~ 0.9

FIELDS = ["group", "engine", "M", "altitude_m", "OPR", "TIT_K", "T05_K", "alpha",
          "f_total", "W_s_kW_per_kgs", "P_eq_kW_per_kgs", "eshp_hp_per_kgs",
          "F_N_per_kgs", "F_eq_N_per_kgs", "BSFC_eq_kg_kWh", "BSFC_shaft_kg_kWh",
          "TSFC_net_kg_N_h", "TSFC_eq_kg_N_h", "eta_th", "eta_p", "eta_o",
          "Ve_or_Vc_m_s", "Vb_m_s", "valid"]


def row_of(group, engine, r):
    return [group, engine, "%.2f" % r["M0"], "%.0f" % r["h"],
            "%.1f" % r["OPR"], "%.0f" % r["TIT"], "%.1f" % r["T05"], "%.4f" % r["alpha"],
            "%.6f" % r["f"], "%.2f" % (r["W_s"] / 1000.0), "%.2f" % (r["P_eq"] / 1000.0),
            "%.2f" % r["eshp"], "%.1f" % r["F"], "%.1f" % r["F_eq"],
            "%.4f" % r["BSFC_eq"], "%.4f" % (r["BSFC_sh"] if r["BSFC_sh"] < 1e6 else 0.0),
            "%.5f" % r.get("TSFC_net", r["TSFC_eq"]), "%.5f" % r["TSFC_eq"],
            "%.4f" % r["eta_th"], "%.4f" % r["eta_p"],
            "%.4f" % r["eta_o"], "%.1f" % r["Ve"], "%.1f" % 0.0, str(int(r["valid"]))]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "cycle_turboprop_sweep.csv")
    rows = []

    # 1) α 최적화 곡선 (M 0.2·0.4·0.6)
    alpha_opts = {}
    for tag, M0, h, OPR, TIT in ALPHA_CASES:
        best, curve = optimal_split(M0, h, OPR, TIT, n=81)
        alpha_opts[tag] = best
        for r in curve:
            rows.append(row_of("alpha_curve", tag, r))

    # 2) OPR × TIT 스윕 (M 0.5, 6 km, α 최적)
    sweep_pts = {}
    for OPR in OPR_LIST:
        for TIT in TIT_LIST:
            best, _ = optimal_split(SWEEP_M0, SWEEP_H, float(OPR), float(TIT), n=61)
            sweep_pts[(OPR, TIT)] = best
            rows.append(row_of("opr_tit_opt", "M0.5", best))

    # 3) 속도 비교 (M 0.1~0.9, 8 km)
    speed = {}
    for M0 in SPEED_MACHS:
        bt, _ = optimal_split(M0, SPEED_ALT, 15.0, 1400.0, n=81)
        speed[(M0, "turboprop")] = bt
        rows.append(row_of("speed_compare", "turboprop", bt))
        rj = turbojet_ref(M0, SPEED_ALT)
        r = dict(M0=M0, h=SPEED_ALT, OPR=25.0, TIT=1600.0, T05=rj["T05"], alpha=0.0,
                 f=(1.0), W_s=0.0, P_eq=0.0, eshp=0.0, F=rj["F"], F_eq=0.0,
                 BSFC_eq=0.0, BSFC_sh=0.0, TSFC_eq=rj["TSFC"], TSFC_net=rj["TSFC"], eta_th=rj["eta_th"],
                 eta_p=rj["eta_p"], eta_o=rj["eta_o"], Ve=rj["Ve"], valid=True)
        speed[(M0, "turbojet")] = r
        # f는 turpoprop과 무관한 참고값이므로 turbojet f를 다시 계산해 넣는다
        Ta, pa = isa(SPEED_ALT)
        T02 = Ta * (1.0 + 0.2 * M0 * M0)
        pi_d = PI_D if M0 <= 1 else max(1.0 - 0.075 * (M0 - 1) ** 1.35, 0.05)
        p02 = pa * (1.0 + 0.2 * M0 * M0) ** 3.5 * pi_d
        T03 = T02 + T02 * (25.0 ** 0.285714 - 1.0) / ETA_C
        r["f"] = CP_H * (1600.0 - T03) / (ETA_B * H_PR)
        rows.append(row_of("speed_compare", "turbojet", r))
        rf = turbofan_ref(M0, SPEED_ALT)
        Ta, pa = isa(SPEED_ALT)
        T02 = Ta * (1.0 + 0.2 * M0 * M0)
        T013 = T02 + T02 * (1.8 ** 0.285714 - 1.0) / ETA_F
        T03 = T013 + T013 * ((30.0 / 1.8) ** 0.285714 - 1.0) / ETA_C
        r2 = dict(M0=M0, h=SPEED_ALT, OPR=30.0, TIT=1600.0, T05=0.0, alpha=0.0,
                  f=CP_H * (1600.0 - T03) / (ETA_B * H_PR), W_s=0.0, P_eq=0.0, eshp=0.0,
                  F=rf["F"], F_eq=0.0, BSFC_eq=0.0, BSFC_sh=0.0, TSFC_eq=rf["TSFC"], TSFC_net=rf["TSFC"],
                  eta_th=rf["eta_th"], eta_p=rf["eta_p"], eta_o=rf["eta_o"],
                  Ve=rf["Vc"], valid=True)
        speed[(M0, "turbofan")] = r2
        rows.append(row_of("speed_compare", "turbofan", r2))

    with open(out_path, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out_path, len(rows)))
    print()

    print("== 최적 일분배 (h 6 km, OPR 15, TIT 1400 K) ==")
    print("%6s | %6s %6s %8s %8s %8s %7s %7s" % (
        "case", "α*", "T05*", "eshp/kg/s", "BSFC_eq", "TSFC_eq", "η_p", "η_o"))
    for tag, M0, h, OPR, TIT in ALPHA_CASES:
        b = alpha_opts[tag]
        print("%6s | %6.3f %6.0f %8.1f %8.4f %8.4f %7.3f %7.3f" % (
            tag, b["alpha"], b["T05"], b["eshp"], b["BSFC_eq"], b["TSFC_eq"], b["eta_p"], b["eta_o"]))
    print()
    print("== OPR × TIT 스윕 (M 0.5, 6 km, α 최적): BSFC_eq [kg/kWh] / eshp [hp per kg/s] ==")
    print("OPR | " + " | ".join("TIT %d      " % t for t in TIT_LIST))
    for OPR in OPR_LIST:
        cells = []
        for TIT in TIT_LIST:
            b = sweep_pts[(OPR, TIT)]
            cells.append("%.3f/%6.1f" % (b["BSFC_eq"], b["eshp"]))
        print("%3d | %s" % (OPR, " | ".join(cells)))
    print()
    print("== 속도 비교 (8 km, 각 속도에서 최적 배분) ==")
    print("%5s | %-10s %-10s %-10s | %-10s %-10s %-10s" % (
        "M", "TP η_p", "TF η_p", "TJ η_p", "TP TSFC", "TF TSFC", "TJ TSFC"))
    for M0 in SPEED_MACHS:
        tp, tf, tj = (speed[(M0, "turboprop")], speed[(M0, "turbofan")], speed[(M0, "turbojet")])
        print("%5.2f | %10.3f %10.3f %10.3f | %10.4f %10.4f %10.4f" % (
            M0, tp["eta_p"], tf["eta_p"], tj["eta_p"], tp["TSFC_net"], tf["TSFC_eq"], tj["TSFC_eq"]))
    print()
    print("== 대표점: 터보프롭 M 0.5, 6 km, OPR 15, TIT 1400 K, 최적 배분 ==")
    b = sweep_pts[(16, 1400)] if (16, 1400) in sweep_pts else None
    best_default, _ = optimal_split(SWEEP_M0, SWEEP_H, 15.0, 1400.0, n=81)
    for key in ("alpha", "T05", "W_s", "P_eq", "eshp", "F", "F_eq", "BSFC_eq", "BSFC_sh",
                "TSFC_eq", "TSFC_net", "eta_th", "eta_p", "eta_o", "Ve", "F_jet", "F_prop", "f"):
        print("  %-8s %.4f" % (key, best_default[key]))
    return rows


if __name__ == "__main__":
    main()
