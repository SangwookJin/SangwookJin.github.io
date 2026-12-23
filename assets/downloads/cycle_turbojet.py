#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cycle_turbojet.py — 16편 1장: 터보제트(터보젯) 브레이튼 사이클 · OPR · TIT · 애프터버너 해석
==========================================================================================

16편 · 1장 「터보제트(Turbojet) — 브레이튼 사이클·OPR·TIT·애프터버너」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 cycle_turbojet.py
출력:  cycle_turbojet_sweep.csv (같은 폴더) 와 대표점 요약 표

무엇을 푸나
-----------
  비행 조건(마하수 M0, 고도 h — 표준대기 ISA)과 사이클 손잡이 — 압축기 압력비 OPR,
  터빈 입구 총온도 TIT, 애프터버너 유무(ON/OFF) — 를 주면
  터보제트의 각 단(흡입구 → 압축기 → 연소기 → 터빈 → (애프터버너) → 노즐)의
  총온도·총압력과 추력(단위 공기유량당 F/ṁ), 비연료소비율(TSFC), 비추력(Isp),
  열효율(η_th)·추진효율(η_p)·전체효율(η_o)을 계산한다.

  (1) 비행 조건: ISA 대기 T∞(h), p∞(h), 음속 a∞=√(γ_c R T∞), 속도 V0=M0 a∞
      전온도 T02 = T∞[1 + (γ_c−1)/2 · M0²]
      전압력 p02 = π_d p∞[1 + (γ_c−1)/2 · M0²]^(γ_c/(γ_c−1))
      흡입구 총압력 회복률(경험식, MIL-E-5008B 형): 아음속 π_d=0.98,
      초음속 π_d = 1 − 0.075 (M0−1)^1.35  (≥ 0.05)
  (2) 압축기: p03 = OPR · p02,  T03 = T02 [1 + (OPR^((γ_c−1)/γ_c) − 1)/η_c]
      압축 일 w_c = cp_c (T03 − T02)
  (3) 연소기: T04 = TIT,  p04 = π_b p03
      연료-공기비 f = cp_h (T04 − T03) / (η_b h_PR)   (kJ/kg 기준 일관)
  (4) 터빈: 압축기를 돌릴 일 w_t = w_c / η_m
      T05 = T04 − w_t / cp_h
      T05s = T04 − (T04 − T05)/η_t,  π_t = (T04/T05s)^(γ_h/(γ_h−1)),  p05 = p04/π_t
  (5) 애프터버너(선택): T06 = T_ab,  f_ab = cp_h (T06 − T05)/(η_b h_PR),  p06 = π_ab p05
  (6) 노즐: 총압력 손실 π_n 을 반영한 이상 팽창(CD 노즐, 출구 정압 = 대기압)
      T_e = T06 (p∞/(π_n p06))^((γ_h−1)/γ_h),  V_e = √(2 cp_h (T06 − T_e))
      추력(공기 1 kg/s당)  F/ṁ = (1+f+f_ab) V_e − V0
      TSFC = (f+f_ab)·3600 / (F/ṁ)            [kg/(N·h)]
      Isp  = (F/ṁ) / ((f+f_ab) g0)            [s]
      η_th = ½[(1+f+f_ab) V_e² − V0²] / ((f+f_ab) h_PR)
      η_p  = (F/ṁ) V0 / ½[(1+f+f_ab) V_e² − V0²]
      η_o  = (F/ṁ) V0 / ((f+f_ab) h_PR)  (= η_th · η_p)

기본 상수 (성분 효율은 대표 공학값; 모두 인자로 바꿀 수 있다)
------------------------------------------------------------
  R = 287.05 J/(kg·K),  g0 = 9.80665 m/s²
  냉단: γ_c = 1.40, cp_c = γ_c R/(γ_c−1) = 1004.7 J/(kg·K)
  냉단(연소 후): γ_h = 1.33, cp_h = γ_h R/(γ_h−1) = 1157.3 J/(kg·K)
  항공유 저위발열량 h_PR = 43.0 MJ/kg
  η_c = 0.88, η_t = 0.90, η_b = 0.98, η_m = 0.99,
  π_b = 0.96 (연소기), π_ab = 0.95 (애프터버너), π_n = 0.98 (노즐 총압력비)
  애프터버너 출구 총온도 T_ab = 2,000 K (기본값, 인자로 바꿀 수 있다)

이상 사이클 비교
----------------
  ideal=True 로 부르면 η_c=η_t=η_b=η_m=1, π_d=π_b=π_ab=π_n=1 인 이상 브레이튼
  사이클이 된다. 본 CSV의 'real'·'ideal' 행으로 비이상 손실의 몫을 나란히 본다.

한계
----
  * 노즐은 완전팽창(CD) 이상 팽창을 가정한다 — 고압비에서 수렴 노즐이 초크되는
    실제 형상 차이와 압력 추력은 넣지 않았다. 상대 경향·사이클 비교용이다.
  * 연소 가스는 비열 일정(γ_h=1.33)인 완전기체로 둔다. 실제 TIT 1,800 K 부근에서는
    γ가 1.30 안팎으로 더 내려간다(4편 11장은 가변 γ(T)를 쓴다).
  * 냉각 공기 추출·터빈 냉각 손실·덕트 손실·기계 효율의 세부는 뭉쳐서 반영했다.
"""

import csv
import math
import os

# ----------------------------------------------------------------------------
# 상수
# ----------------------------------------------------------------------------
R = 287.05            # 공기 비기체상수, J/(kg·K)
G0 = 9.80665          # 표준 중력가속도, m/s²

GAMMA_C = 1.40
CP_C = GAMMA_C * R / (GAMMA_C - 1.0)     # 1004.7 J/(kg·K)
GAMMA_H = 1.33
CP_H = GAMMA_H * R / (GAMMA_H - 1.0)     # 1157.3 J/(kg·K)
H_PR = 43.0e6          # 항공유 저위발열량 h_PR, J/kg

ETA_C = 0.88           # 압축기 효율
ETA_T = 0.90           # 터빈 효율
ETA_B = 0.98           # 연소기 효율
ETA_M = 0.99           # 기계 효율(축 전달)
PI_B = 0.96            # 연소기 총압력비
PI_AB = 0.95           # 애프터버너 총압력비
PI_N = 0.98            # 노즐 총압력비
T_AB_DEFAULT = 2000.0  # 애프터버너 출구 총온도, K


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


def intake_recovery(M0):
    """흡입구 총압력 회복률 π_d: 아음속 0.98, 초음속 MIL-E-5008B 형 경험식."""
    if M0 <= 1.0:
        return 0.98
    return max(1.0 - 0.075 * (M0 - 1.0) ** 1.35, 0.05)


def cycle(M0=0.0, h=0.0, OPR=25.0, TIT=1600.0, ab=False, T_ab=T_AB_DEFAULT,
          eta_c=ETA_C, eta_t=ETA_T, eta_b=ETA_B, eta_m=ETA_M,
          pi_b=PI_B, pi_ab=PI_AB, pi_n=PI_N, pi_d=None, ideal=False):
    """터보제트 사이클 한 점. 반환: dict (단위는 키 이름에 적음)."""
    if ideal:
        eta_c = eta_t = eta_b = eta_m = 1.0
        pi_b = pi_ab = pi_n = 1.0
        pi_d = 1.0
    if pi_d is None:
        pi_d = intake_recovery(M0)

    Ta, pa = isa(h)
    a0 = math.sqrt(GAMMA_C * R * Ta)
    V0 = M0 * a0
    T02 = Ta * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0)
    p02 = pa * (1.0 + 0.5 * (GAMMA_C - 1.0) * M0 * M0) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d

    # 압축기
    p03 = OPR * p02
    T03s = T02 * OPR ** ((GAMMA_C - 1.0) / GAMMA_C)
    T03 = T02 + (T03s - T02) / eta_c
    w_c = CP_C * (T03 - T02)

    # 연소기
    T04 = TIT
    p04 = pi_b * p03
    f = CP_H * (T04 - T03) / (eta_b * H_PR)

    # 터빈
    w_t = w_c / eta_m
    T05 = T04 - w_t / CP_H
    T05s = T04 - (T04 - T05) / eta_t
    pi_t = (T04 / T05s) ** (GAMMA_H / (GAMMA_H - 1.0))
    p05 = p04 / pi_t

    # 애프터버너
    T06 = T05
    p06 = p05
    f_ab = 0.0
    if ab:
        T06 = T_ab
        f_ab = CP_H * (T06 - T05) / (eta_b * H_PR)
        p06 = pi_ab * p05

    # 노즐 (이상 팽창, 출구 정압 = 대기압)
    p07 = pi_n * p06
    T07 = T06
    Te = T07 * (pa / p07) ** ((GAMMA_H - 1.0) / GAMMA_H)
    Ve = math.sqrt(max(2.0 * CP_H * (T07 - Te), 0.0))
    mdot_e = 1.0 + f + f_ab           # 출구 질량유량 / 흡입 공기유량
    F = mdot_e * Ve - V0              # N per (kg/s air)
    f_tot = f + f_ab
    TSFC = f_tot * 3600.0 / F if F > 0 else float("inf")     # kg/(N·h)
    Isp = F / (f_tot * G0) if f_tot > 0 else float("inf")    # s
    KE = 0.5 * (mdot_e * Ve * Ve - V0 * V0)                  # J per kg air
    eta_th = KE / (f_tot * H_PR) if f_tot > 0 else 0.0
    eta_p = F * V0 / KE if (KE > 0 and V0 > 0) else 0.0
    eta_o = F * V0 / (f_tot * H_PR) if f_tot > 0 else 0.0
    valid = T05 > T03   # 터빈 출구가 압축기 출구보다 뜨거워야 연소가 성립

    return dict(M0=M0, h=h, OPR=OPR, TIT=TIT, ab=int(bool(ab)), T_ab=(T_ab if ab else 0.0),
                Ta=Ta, pa=pa, a0=a0, V0=V0, T02=T02, p02=p02,
                p03=p03, T03=T03, w_c=w_c, f=f,
                T04=T04, p04=p04, w_t=w_t, T05=T05, T05s=T05s, pi_t=pi_t, p05=p05,
                T06=T06, p06=p06, f_ab=f_ab,
                p07=p07, Te=Te, Ve=Ve, mdot_e=mdot_e,
                F_per_mdot_air=F, TSFC=TSFC, Isp=Isp,
                eta_th=eta_th, eta_p=eta_p, eta_o=eta_o, valid=valid)


def ts_states(M0, h, OPR, TIT, ab=False, T_ab=T_AB_DEFAULT):
    """T–s 선도용 상태점 목록: (label, T[K], p[Pa], s[J/(kg·K)]).
    s = cp ln(T/T_ref) − R ln(p/p_ref), 기준은 (T_ref, p_ref) = (288.15 K, 101325 Pa).
    냉단은 cp_c·γ_c, 연소기 이후(4·5·6·e)는 cp_h·γ_h로 잰다(기준점을 이어 s의
    차이만 뜻이 있다)."""
    c = cycle(M0=M0, h=h, OPR=OPR, TIT=TIT, ab=ab, T_ab=T_ab)
    T_ref, p_ref = 288.15, 101325.0

    def s_c(T, p):
        return CP_C * math.log(T / T_ref) - R * math.log(p / p_ref)

    def s_h(T, p):
        return CP_C * math.log(c["T04"] / T_ref) - R * math.log(c["p04"] / p_ref) \
            + CP_H * math.log(T / c["T04"]) - R * math.log(p / c["p04"])

    pts = [
        ("0 자유류", c["Ta"], c["pa"], s_c(c["Ta"], c["pa"])),
        ("2 압축기 입구", c["T02"], c["p02"], s_c(c["T02"], c["p02"])),
        ("3 압축기 출구", c["T03"], c["p03"], s_c(c["T03"], c["p03"])),
        ("4 터빈 입구", c["T04"], c["p04"], s_h(c["T04"], c["p04"])),
        ("5 터빈 출구", c["T05"], c["p05"], s_h(c["T05"], c["p05"])),
        ("e 노즐 출구", c["Te"], c["pa"], s_h(c["Te"], c["pa"])),
    ]
    if ab:
        pts.insert(5, ("6 애프터버너 출구", c["T06"], c["p06"], s_h(c["T06"], c["p06"])))
    return c, pts


# ----------------------------------------------------------------------------
# 스윕 조건
# ----------------------------------------------------------------------------
CONDITIONS = [
    ("SLS", 0.0, 0.0),        # 정지 해면: M 0, h 0
    ("cruise_M085_11km", 0.85, 11000.0),
    ("cruise_M20_15km", 2.0, 15000.0),
]
OPR_LIST = list(range(4, 41, 2))                    # 4 ~ 40, 2 간격
TIT_LIST = [1200, 1300, 1400, 1500, 1600, 1700, 1800]
AB_CASES = [
    # (조건명, M0, h, OPR, TIT, T_ab)
    ("cruise_M20_15km", 2.0, 15000.0, 25.0, 1600.0, 2000.0),
    ("cruise_M20_15km", 2.0, 15000.0, 25.0, 1600.0, 2200.0),
    ("SLS", 0.0, 0.0, 25.0, 1600.0, 2000.0),
]
REAL_VS_IDEAL = ("cruise_M085_11km", 0.85, 11000.0, 25.0, 1600.0)

FIELDS = ["group", "condition", "mach", "altitude_m", "OPR", "TIT_K", "AB", "T_ab_K",
          "f_total", "F_per_mdot_air_Ns_kg", "TSFC_kg_N_h", "Isp_s",
          "eta_th", "eta_p", "eta_o", "Ve_m_s", "T03_K", "T05_K", "pi_t", "valid"]


def row_of(group, cond, r):
    return [group, cond, "%.3f" % r["M0"], "%.0f" % r["h"], "%.1f" % r["OPR"],
            "%.0f" % r["TIT"], str(r["ab"]), "%.0f" % r["T_ab"],
            "%.6f" % (r["f"] + r["f_ab"]), "%.2f" % r["F_per_mdot_air"],
            "%.5f" % r["TSFC"], "%.1f" % r["Isp"],
            "%.4f" % r["eta_th"], "%.4f" % r["eta_p"], "%.4f" % r["eta_o"],
            "%.2f" % r["Ve"], "%.1f" % r["T03"], "%.1f" % r["T05"],
            "%.3f" % r["pi_t"], str(int(r["valid"]))]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "cycle_turbojet_sweep.csv")
    rows = []

    # 1) OPR × TIT 스윕 (3개 비행 조건)
    for cond, M0, h in CONDITIONS:
        for OPR in OPR_LIST:
            for TIT in TIT_LIST:
                r = cycle(M0=M0, h=h, OPR=float(OPR), TIT=float(TIT))
                rows.append(row_of("sweep", cond, r))

    # 2) 애프터버너 ON/OFF 비교
    for cond, M0, h, OPR, TIT, T_ab in AB_CASES:
        for ab, Tab in ((False, 0.0), (True, T_ab)):
            r = cycle(M0=M0, h=h, OPR=OPR, TIT=TIT, ab=ab, T_ab=Tab)
            g = "ab_T%.0f" % T_ab if ab else "ab_off"
            rows.append(row_of(g, cond, r))

    # 3) 비이상 vs 이상 (같은 조건)
    cond, M0, h, OPR, TIT = REAL_VS_IDEAL
    for ideal, g in ((False, "real"), (True, "ideal")):
        r = cycle(M0=M0, h=h, OPR=OPR, TIT=TIT, ideal=ideal)
        rows.append(row_of(g, cond, r))

    with open(out_path, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out_path, len(rows)))
    print()

    # 대표점 요약 출력
    print("== 대표점 요약 (비이상, AB OFF) ==")
    print("%-20s %5s %5s %5s | %8s %8s %7s %6s %6s %6s" % (
        "condition", "OPR", "TIT", "M0", "F/ṁ", "TSFC", "Isp", "η_th", "η_p", "η_o"))
    for cond, M0, h in CONDITIONS:
        r = cycle(M0=M0, h=h, OPR=25.0, TIT=1600.0)
        print("%-20s %5.0f %5.0f %5.2f | %8.1f %8.4f %7.0f %6.3f %6.3f %6.3f" % (
            cond, 25, 1600, M0, r["F_per_mdot_air"], r["TSFC"], r["Isp"],
            r["eta_th"], r["eta_p"], r["eta_o"]))
    print()
    print("== 애프터버너 ON/OFF (OPR 25, TIT 1600 K) ==")
    for cond, M0, h, OPR, TIT, T_ab in AB_CASES:
        r0 = cycle(M0=M0, h=h, OPR=OPR, TIT=TIT, ab=False)
        r1 = cycle(M0=M0, h=h, OPR=OPR, TIT=TIT, ab=True, T_ab=T_ab)
        print("%-18s T_ab %.0f K | OFF F/ṁ %7.1f TSFC %.4f | ON F/ṁ %7.1f (+%.0f%%) TSFC %.4f (+%.0f%%)" % (
            cond, T_ab, r0["F_per_mdot_air"], r0["TSFC"], r1["F_per_mdot_air"],
            100.0 * (r1["F_per_mdot_air"] / r0["F_per_mdot_air"] - 1.0),
            r1["TSFC"], 100.0 * (r1["TSFC"] / r0["TSFC"] - 1.0)))
    print()
    print("== 비이상 vs 이상 (M 0.85, 11 km, OPR 25, TIT 1600 K) ==")
    for ideal, lab in ((False, "real "), (True, "ideal")):
        r = cycle(M0=0.85, h=11000.0, OPR=25.0, TIT=1600.0, ideal=ideal)
        print("%s | F/ṁ %7.1f  TSFC %.4f  η_th %.3f  η_p %.3f  η_o %.3f  Ve %.0f m/s  T05 %.0f K" % (
            lab, r["F_per_mdot_air"], r["TSFC"], r["eta_th"], r["eta_p"], r["eta_o"], r["Ve"], r["T05"]))
    print()
    print("== 최적 OPR (TSFC 최소) 조건별 ==")
    for cond, M0, h in CONDITIONS:
        best = None
        for OPR in OPR_LIST:
            for TIT in TIT_LIST:
                r = cycle(M0=M0, h=h, OPR=float(OPR), TIT=float(TIT))
                if r["valid"] and r["F_per_mdot_air"] > 0:
                    if best is None or r["TSFC"] < best["TSFC"]:
                        best = r
        print("%-18s 최소 TSFC %.4f kg/(N·h) at OPR %.0f, TIT %.0f K  (F/ṁ %.1f, η_o %.3f)" % (
            cond, best["TSFC"], best["OPR"], best["TIT"], best["F_per_mdot_air"], best["eta_o"]))
    return rows


if __name__ == "__main__":
    main()
