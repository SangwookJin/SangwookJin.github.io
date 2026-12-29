#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
trijet_erj_1d.py — 10편 9장: TriJet과 로켓 보조 TBCC(TRRE·XTER) — 1D 사이클 해석
================================================================================================

10편 · 9장 「TriJet과 로켓 보조 TBCC — M 2.5~4.0 천이 공백을 푸는 3채널 복합사이클」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 trijet_erj_1d.py
출력:  trijet_erj_1d_sweep.csv — M 0.0 → 7.0 (0.1 간격) 네 엔진 비교 스윕 (284행)

무엇을 푸나
-----------
  같은 상승 궤적(8장 corridor_alt_km 을 M 7까지 연장: M 4→7 에서 25→30 km) 위에서
  네 구성을 같은 날에 견준다. 모든 값은 '포착 공기 1 kg/s 당' 정규화 값이다.

  1) pure_tbcc — 순수 TBCC (M 2.5급 기성 터빈 + DMRJ)
       M 0~2.5: 10편 기준 터보제트(OPR 15 · T03 한계 1,100 K · TIT 1,800 K · AB 2,200 K, M≥0.9 AB ON)
       M 2.5~4.0: 천이 공백 — 터빈은 M 2.5에서 내려가고 DMRJ는 아직 못 켠다 (F = 0, valid = 0)
       M 4.0~4.5: DMRJ 램(아음속 연소, 레일리 Mc 0.25 · T_cap 2,800 K · η_b 0.90 램프)
       M 4.5~7.0: 스크램(초음속 연소, 레일리 Mc 1.5 · T_cap 2,800 K)
  2) trijet — Aerojet TriJet (T+RBCC · 3채널: 터빈 + ERJ + DMRJ)
       M 0~2.5: 위 터보제트
       M 2.5~4.0: ERJ 채널(로켓 이젝터 + 후연소) + DMRJ 채널(SAC 로 레일리 폐색 한계를 푼 램 연소)
                  분배비 λ_ERJ(M): 0.25(M 2.5) → 0.15(M 4.0), 엔트레인먼트 비 β = ṁ_a/ṁ_r = 3.0
       M 4.0~7.0: DMRJ/스크램 (pure_tbcc 와 같은 식)
  3) r_plus_tbcc — 외장 로켓 부스터를 단 R+TBCC
       M 0~2.5 · M 4.0~7.0: pure_tbcc 와 같다
       M 2.5~4.0: 외장 부스터 로켓만 — 추력 = 0.40 × (M 2.5 터보 추력), Isp 320 s
  4) turboramjet — 8장 동축 터보램제트 연장 (ERJ 없이 터빈이 OPR_max 로 낮춰가며 M 4.0 까지 계속)
       M 0~4.0: 8장 coaxial_point (α(M) 바이패스 · T07 2,200 + 200(α/0.60) K)
       M 4.0~7.0: DMRJ/스크램

  ERJ 스트림 모델 (1차 로켓 제트 + 2차 흡입 공기):
    ṁ_r (로켓 추진제) = ṁ_a / β,  u_r 2,600 m/s (LOX/JP-10, Isp_r 265 s), T0r 3,200 K, 노즐 출구 M 2.5
    2차 공기: ṁ_a, T0a = T02, u_a = 0.30 V0, p0a = p02
    운동량 혼합: u_m = (u_r + β u_a)/(1 + β) · η_mix_E (0.96)
    에너지 혼합: T06 = (c_p,h T0r + β c_p,c T0a)/(c_p,h + β c_p,c)
    혼합 전압력: p06 = η_mix_E (p0r + β p0a)/(1 + β),  p0r = p_amb (1 + 0.2 M_r²)^3.5
    후연소: T07 = 2,300 K (η_b 0.98 · π_ab 0.95), p07 = π_ab p06 → 완전 팽창 Ve
    F_stream = (1 + f_total) Ve − V0   [N per kg/s of ERJ stream]
    Φ (추력 증강비) = F_stream / (ṁ_r/ṁ_mix · u_r),  등가 Isp = F_stream / (f_total g0)

  ★ 실현형 챌린지(챌린지 2) 절 — ch09_ch2.py 대신 이 스크립트의 ch2_* 함수
    p21-ch10 식 10-2 를 그대로 재현(8장 turboramjet_1d.py 와 같은 상수·함수)하고,
    M 2.82 → 3.5 천이 구간에서 ① 기준선(π_c 5.0) ② 8장 VSV/블리드 ③ TriJet형 ERJ 점화 보조
    ④ ERJ 단독 가교의 질량·추력·Isp·추진제 소모를 q = 30 kPa 통로 위에서 견준다.

한계
----
  * 이상 1D 사이클 상한이다. 마찰·해리·열손실·설치 손실은 없다.
  * ERJ 혼합은 ch08 과 같은 '질량 가중 전압력 평균 × η_mix_E' 근사이고, 로켓 노즐 완전 팽창
    (출구 정압 = 주위 정압) 가정이다. 정확한 이젝터 상수면·Fabri 폐색 모델은 문헌마다 다르다.
  * 순수 TBCC 의 M 2.5~4.0 공백(F = 0)은 "터빈 정지 + DMRJ 미시동"이라는 정의를 그대로 그린 것이다.
  * 스크램(초음속 연소)은 8장 램 모델(레일리 Mc 0.25 · T_cap 2,800 K)의 등가 연장이며, M 7 탄화수소의 낮은 열침을 상한 2,800 K 로 반영한다.
"""

import csv
import math
import os

# ------------------------------------------------------------------ 공통 상수 (8장과 동일)
R = 287.05
G0 = 9.80665
GAMMA_C = 1.40
CP_C = GAMMA_C * R / (GAMMA_C - 1.0)          # 1,004.7 J/(kg·K)
GAMMA_H = 1.33
CP_H = GAMMA_H * R / (GAMMA_H - 1.0)          # 1,157.0 J/(kg·K)
GAMMA_RAM = 1.30
CP_RAM = GAMMA_RAM * R / (GAMMA_RAM - 1.0)    # 1,243.9 J/(kg·K)
H_PR = 43.0e6                                  # JP-7/등유/JP-10 저위발열량 J/kg

ETA_C = 0.88
ETA_T = 0.90
ETA_B = 0.98
ETA_B_CORE = 0.97
ETA_M = 0.99
PI_B = 0.96
PI_AB = 0.95
PI_N = 0.98
PI_DUCT = 0.96
ETA_MIX = 0.97

# 10편 기준 계열 (터보제트·동축) — 8장과 동일
OPR_DES = 15.0
T03_LIM = 1100.0
TIT = 1800.0
T_AB = 2200.0
ALPHA_M0 = 1.8
ALPHA_MAX = 0.60
T_AB_COAX_GAIN = 200.0
AB_ON_M = 0.9

# 램/스크램 — 8장과 동일 + 스크램 근사
ETA_B_RAM = 0.90
ETA_N_RAM = 0.95
T_CAP_RAM = 2800.0
RAM_MC = 0.25
SCRAM_M0 = 4.5

# TriJet · ERJ · 모드 스케줄
ERJ_BETA = 3.0
ERJ_T0R = 3200.0
ERJ_UR = 2600.0
ERJ_MR_EXIT = 2.5
ERJ_T_AB = 2300.0
ERJ_ETA_MIX = 0.96
ERJ_LAMBDA0 = 0.25      # M 2.5 에서 ERJ 채널에 들어가는 포착 유량 몫
ERJ_LAMBDA1 = 0.15      # M 4.0 에서
ERJ_M0 = 2.5
ERJ_M1 = 4.0
TBCC_TURBO_M_MAX = 2.5  # 기성 M 2.5급 터빈
DMRJ_M_MIN = 4.0        # TriJet 모드 스케줄의 DMRJ 인계점
BOOSTER_ISP = 320.0
BOOSTER_FRAC = 0.40     # 외장 부스터 = M 2.5 터보 추력의 40 %
U_A_FRAC = 0.30         # 2차 공기 유입 속도 = 0.30 V0

# ★ 실현형 챌린지(챌린지 2) — 8장·p21-ch10 과 같은 상수
CH2_GAMMA = 1.40
CH2_CP = 1005.0
CH2_R_AIR = 287.05287
CH2_USSA = [
    (0.0, 288.15, 101325.0, -0.0065),
    (11000.0, 216.65, 22632.06, 0.0),
    (20000.0, 216.65, 5474.889, 0.001),
    (32000.0, 228.65, 868.0187, 0.0028),
    (47000.0, 270.65, 110.9063, 0.0),
    (51000.0, 270.65, 66.93887, -0.0028),
    (71000.0, 214.65, 3.956420, -0.002),
    (84852.0, 186.946, 0.3734, 0.0),
]
CH2_PI_C = 5.0
CH2_ETA_C = 0.80
CH2_TT4 = 1250.0
CH2_ETA_T = 0.86
CH2_ETA_M = 0.99
CH2_PI_BCC = 0.95
CH2_PI_BYP = 0.92
CH2_PI_AB = 0.93
CH2_TT7_AB = 1950.0
CH2_PI_DMRJ = 0.82
CH2_TT7_DMRJ = 2500.0
CH2_F_STOICH = 0.067
CH2_ETA_N = 0.95
CH2_ETA_B = 0.95
CH2_ETA_B_CORE = 0.97
CH2_TT3_LIM = 973.0
CH2_ETA_CAP = 0.95
CH2_A_CAP = 0.14371933386764565
CH2_A_CORE = 0.021769854818140606
CH2_S_REF = 1.0374922218413343
CH2_Q_CORR = 30000.0
CH2_M0_A = 503.8
CH2_N_STAGE = 8
CH2_N_BLEED = 4
CH2_BLEED_M0 = 2.0
CH2_BLEED_M1 = 2.8
CH2_CD_M = {2.5: 0.0427, 3.0: 0.0384, 3.5: 0.0347, 4.0: 0.0317, 4.5: 0.0292, 5.0: 0.0272,
            5.5: 0.0269, 6.0: 0.0266}
CH2_F_MARGIN = 16.66          # 남은 질량 여유 [kg] (8장 표 8-9)
CH2_HERITAGE_ERJ_MASS = 4.0   # ERJ 로켓 이젝터 하드웨어(추정): 1.2 + 탱크·공급 2.0 + 밸브 0.5 + 열차폐 0.3


# ------------------------------------------------------------------ 대기 · 궤적
def isa(h_m):
    """6·8장과 같은 표준 대기 (11 km 까지 기온 감률, 그 위 등온)."""
    h = float(h_m)
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    elif h <= 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (R * T))
    else:
        T = 216.65
        p = 5474.89 * math.exp(-G0 * (h - 20000.0) / (R * T))
    rho = p / (R * T)
    a = math.sqrt(GAMMA_C * R * T)
    return T, p, rho, a


def corridor_alt_km(M):
    """8장과 같은 대표 상승 궤적 + M 4→7 에서 25→30 km (9장 연장)."""
    if M <= 0.8:
        return 11.0 * (M / 0.8)
    if M <= 2.0:
        return 11.0
    if M <= 4.0:
        return 11.0 + (25.0 - 11.0) * (M - 2.0) / 2.0
    if M <= 7.0:
        return 25.0 + (30.0 - 25.0) * (M - 4.0) / 3.0
    return 30.0


def intake_recovery(M):
    """MIL-E-5008B 계열 흡입구 전압력 회복률 (6·8장과 같은 식)."""
    if M <= 1.0:
        return 0.98
    return max(1.0 - 0.075 * (M - 1.0) ** 1.35, 0.05)


def opr_max_of(T02, T03_lim, eta_c=ETA_C):
    """T03 한계를 만족하는 최대 압력비 OPR_max(M)."""
    if T02 >= T03_lim:
        return 1.0
    return (1.0 + (T03_lim / T02 - 1.0) * eta_c) ** (GAMMA_C / (GAMMA_C - 1.0))


def nozzle_velocity(Tt7, pt7, pa, cp=CP_H, gamma=GAMMA_H, eta_n_pi=PI_N):
    """완전 팽창 노즐 — 총압 손실 η_n_pi 를 적용한 Ve [m/s]."""
    p0 = eta_n_pi * pt7
    if p0 <= pa:
        return 0.0
    return math.sqrt(max(0.0, 2.0 * cp * Tt7 * (1.0 - (pa / p0) ** ((gamma - 1.0) / gamma))))


# ------------------------------------------------------------------ 공통 코어 사이클 (8장과 동일)
def core_cycle(M, h, opr_des, t03_lim, tit, t_ab, ab, kind="turbojet", frac=0.0,
               eta_c=ETA_C, eta_t=ETA_T, eta_m=ETA_M, eta_b=ETA_B, eta_b_core=ETA_B_CORE,
               eta_mix=ETA_MIX, pi_duct=PI_DUCT, pi_ab=PI_AB, pi_n=PI_N, pi_b=PI_B,
               cp_c=CP_C, cp_h=CP_H, gamma_c=GAMMA_C, gamma_h=GAMMA_H,
               t_ab_cap=None, h_pr=H_PR):
    """코어 1D 사이클 — kind 'turbojet' 또는 'coaxial'(frac = α, 덕트 바이패스)."""
    T1, p1, rho1, a1 = isa(h)
    V0 = M * a1
    T02 = T1 * (1.0 + 0.5 * (gamma_c - 1.0) * M * M)
    p02 = p1 * (1.0 + 0.5 * (gamma_c - 1.0) * M * M) ** (gamma_c / (gamma_c - 1.0)) * intake_recovery(M)
    opr_max = opr_max_of(T02, t03_lim, eta_c)
    OPR = min(opr_des, opr_max)
    T03 = T02 * (1.0 + (OPR ** ((gamma_c - 1.0) / gamma_c) - 1.0) / eta_c)
    p03 = OPR * p02
    if kind == "turbojet":
        frac = 0.0
        T_b, p_b = T02, p02
        w_c = cp_c * (T03 - T02)
        core_air = 1.0
    elif kind == "coaxial":
        core_air = 1.0 - frac
        T_b, p_b = T02, pi_duct * p02
        w_c = core_air * cp_c * (T03 - T02)
    else:
        raise ValueError(kind)
    if tit > T03:
        f_c = cp_h * (tit - T03) / (eta_b_core * h_pr)
    else:
        f_c = 0.0
    p04 = pi_b * p03
    T05 = tit - w_c / max(eta_m * core_air * (1.0 + f_c) * cp_h, 1e-9)
    T05s = tit - (tit - T05) / eta_t if T05 < tit else tit
    pi_t = (tit / T05s) ** (gamma_h / (gamma_h - 1.0)) if T05s < tit else 1.0
    p05 = p04 / pi_t
    cp_mix = core_air * cp_h + frac * cp_c
    T06 = (core_air * cp_h * T05 + frac * cp_c * T_b) / cp_mix
    p06 = eta_mix * (core_air * p05 + frac * p_b)
    if t_ab_cap is None:
        t_ab_cap = t_ab
    if ab and t_ab_cap > T06:
        T07 = t_ab_cap
        f_ab = cp_mix * (T07 - T06) / (eta_b * h_pr)
        p07 = pi_ab * p06
    else:
        T07 = T06
        f_ab = 0.0
        p07 = p06
    Ve = nozzle_velocity(T07, p07, p1, cp=cp_h, gamma=gamma_h, eta_n_pi=pi_n)
    f_total = core_air * f_c + f_ab
    F = (1.0 + f_total) * Ve - V0
    Isp = F / (f_total * G0) if f_total > 1e-12 else float("nan")
    TSFC = f_total * 3600.0 / F if F > 0 else float("nan")
    valid = 1
    if F <= 0 or OPR < 1.05 or tit <= T03:
        valid = 0
    return dict(M=M, h_km=h / 1000.0, T02=T02, p02=p02, OPR=OPR, OPR_max=opr_max, T03=T03,
                p03=p03, T04=tit, T05=T05, p05=p05, T_b=T_b, p_b=p_b, T06=T06, p06=p06,
                T07=T07, p07=p07, f_c=f_c, f_ab=f_ab, f_total=f_total, frac=frac,
                Ve=Ve, V0=V0, F=F, Isp=Isp, TSFC=TSFC, valid=valid)


def alpha_schedule(M):
    """동축 터보램제트 바이패스 분배비 α(M) — 8장과 동일."""
    if M <= ALPHA_M0:
        return 0.0
    if M <= 2.5:
        return 0.45 * (M - ALPHA_M0) / (2.5 - ALPHA_M0)
    if M <= 3.0:
        return 0.45 + (0.55 - 0.45) * (M - 2.5) / 0.5
    if M <= 3.5:
        return 0.55 + (ALPHA_MAX - 0.55) * (M - 3.0) / 0.5
    return ALPHA_MAX


def turbojet_point(M, h):
    r = core_cycle(M, h, OPR_DES, T03_LIM, TIT, T_AB, ab=(M >= AB_ON_M), kind="turbojet")
    return r


def coaxial_point(M, h):
    a = alpha_schedule(M)
    cap = T_AB + T_AB_COAX_GAIN * (a / ALPHA_MAX)
    return core_cycle(M, h, OPR_DES, T03_LIM, TIT, cap, ab=(M >= AB_ON_M), kind="coaxial", frac=a)


# ------------------------------------------------------------------ 레일리 흐름 · 램/스크램
def rayleigh_T0_ratio(M, gamma):
    return 2.0 * (gamma + 1.0) * M * M * (1.0 + 0.5 * (gamma - 1.0) * M * M) / (1.0 + gamma * M * M) ** 2


def rayleigh_p0_ratio(M, gamma):
    return ((1.0 + gamma) / (1.0 + gamma * M * M)) * \
           (2.0 * (1.0 + 0.5 * (gamma - 1.0) * M * M) / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


def rayleigh_M3(mc, target, gamma):
    if target >= 1.0 - 1e-12:
        return 1.0
    if mc < 1.0:
        lo, hi = mc, 1.0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if rayleigh_T0_ratio(mid, gamma) < target:
                lo = mid
            else:
                hi = mid
    else:
        lo, hi = 1.0, mc
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            if rayleigh_T0_ratio(mid, gamma) > target:
                lo = mid
            else:
                hi = mid
    return 0.5 * (lo + hi)


def ram_point(M, h, sac=False, mc=None):
    """DMRJ 램/스크램 1점 — 8장 ramjet_point 를 일반화 (sac=True 면 레일리 폐색 한계를 푼다).

    8장 램 모델(레일리 Mc 0.25 · T_cap 2,800 K)을 M 7 까지 그대로 쓴다.
    M ≥ SCRAM_M0(4.5) 구간은 초음속 연소(스크램)지만 같은 Tt3 상한·압력 손실을
    등가 레일리(Mc 0.25)로 맞춘 근사다 — 레이블만 '스크램'으로 바꾼다.
    """
    if mc is None:
        mc = RAM_MC
    scram = M >= SCRAM_M0
    T1, p1, rho1, a1 = isa(h)
    V0 = M * a1
    Tt2 = T1 * (1.0 + 0.5 * (GAMMA_C - 1.0) * M * M)
    pi_d = intake_recovery(M)
    pt2 = p1 * (1.0 + 0.5 * (GAMMA_C - 1.0) * M * M) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d
    ramp = max(0.05, min(1.0, (M - 1.5) / 1.5)) ** 0.8
    eta_b = ETA_B_RAM * ramp
    T0r_in = rayleigh_T0_ratio(mc, GAMMA_RAM)
    Tt3_choke = Tt2 / T0r_in
    dT_choke = Tt3_choke - Tt2
    f_stoich = CH2_F_STOICH
    dT_cap = T_CAP_RAM - Tt2
    dT_st = f_stoich * eta_b * H_PR / ((1.0 + f_stoich) * CP_RAM)
    if sac:
        dT = min(dT_st, dT_cap)
    else:
        dT = min(dT_st, dT_cap, dT_choke)
    valid = 1
    choked = 0
    sac_used = 0
    if dT <= 0:
        f = 0.0
        Tt3 = Tt2
        valid = 0
        M3 = mc
        pi_b = 1.0
    else:
        q = CP_RAM * dT
        f = q / (eta_b * H_PR - q)
        Tt3 = Tt2 + f * eta_b * H_PR / ((1.0 + f) * CP_RAM)
        if dT >= dT_choke - 1e-6:
            choked = 1
        if sac and dT_choke < dT - 1e-9:
            # SAC: 열부가는 폐색 한계를 넘지만, 전압 손실은 폐색(M3 = 1) 값으로 잡는다
            M3 = 1.0
            sac_used = 1
            pi_b = rayleigh_p0_ratio(1.0, GAMMA_RAM) / rayleigh_p0_ratio(mc, GAMMA_RAM)
        else:
            target = T0r_in * Tt3 / Tt2
            M3 = rayleigh_M3(mc, target, GAMMA_RAM)
            pi_b = rayleigh_p0_ratio(M3, GAMMA_RAM) / rayleigh_p0_ratio(mc, GAMMA_RAM)
    pt3 = pt2 * pi_b
    if pt3 > p1:
        Ve = ETA_N_RAM * math.sqrt(max(0.0, 2.0 * CP_RAM * Tt3 * (1.0 - (p1 / pt3) ** ((GAMMA_RAM - 1.0) / GAMMA_RAM))))
    else:
        Ve = 0.0
    F = (1.0 + f) * Ve - V0
    Isp = F / (f * G0) if f > 0 else float("nan")
    TSFC = f * 3600.0 / F if (F > 0 and f > 0) else float("nan")
    if F <= 0:
        valid = 0
    return dict(M=M, h_km=h / 1000.0, T02=Tt2, p02=pt2, OPR=float("nan"), OPR_max=float("nan"),
                T03=float("nan"), p03=pt3, T04=float("nan"), T05=float("nan"), p05=float("nan"),
                T_b=Tt2, p_b=pt2, T06=Tt2, p06=pt2, T07=Tt3, p07=pt3, f_c=float("nan"), f_ab=f,
                f_total=f, frac=1.0, Ve=Ve, V0=V0, F=F, Isp=Isp, TSFC=TSFC, valid=valid,
                choked=choked, sac_used=sac_used, Mc=mc, scram=int(scram), pi_d=pi_d)


# ------------------------------------------------------------------ ERJ (이젝터 램제트) 스트림
def erj_schedule(M):
    """ERJ 채널로 가는 포착 유량 몫 λ(M): 0.25(M 2.5) → 0.15(M 4.0), 밖은 0."""
    if M <= ERJ_M0 or M >= ERJ_M1:
        return 0.0
    return ERJ_LAMBDA0 + (ERJ_LAMBDA1 - ERJ_LAMBDA0) * (M - ERJ_M0) / (ERJ_M1 - ERJ_M0)


def erj_stream(M, h, beta=ERJ_BETA, T0r=ERJ_T0R, ur=ERJ_UR, Mr=ERJ_MR_EXIT, T_ab=ERJ_T_AB,
               eta_mix=ERJ_ETA_MIX, u_a_frac=U_A_FRAC):
    """ERJ 스트림 1 kg/s 당 1D 이젝터 혼합 — 로켓 제트 + 2차 공기.

    반환값은 모두 'ERJ 스트림 1 kg/s' 기준이다.
    """
    T1, p1, rho1, a1 = isa(h)
    V0 = M * a1
    T02 = T1 * (1.0 + 0.5 * (GAMMA_C - 1.0) * M * M)
    p02 = p1 * (1.0 + 0.5 * (GAMMA_C - 1.0) * M * M) ** (GAMMA_C / (GAMMA_C - 1.0)) * intake_recovery(M)
    u_a = u_a_frac * V0
    m_r_frac = 1.0 / (1.0 + beta)            # 혼합물 1 kg 당 로켓 추진제
    m_a_frac = beta / (1.0 + beta)           # 혼합물 1 kg 당 2차 공기
    # 운동량 혼합 (η_mix_E)
    u_m = eta_mix * (ur + beta * u_a) / (1.0 + beta)
    # 에너지 혼합
    cp_mix = m_r_frac * CP_H + m_a_frac * CP_C
    T06 = (m_r_frac * CP_H * T0r + m_a_frac * CP_C * T02) / cp_mix
    # 전압력 혼합 — 로켓 노즐은 주위 정압까지 완전 팽창, 출구 마하 Mr
    p0r = p1 * (1.0 + 0.5 * (GAMMA_C - 1.0) * Mr * Mr) ** (GAMMA_C / (GAMMA_C - 1.0))
    p06 = eta_mix * (m_r_frac * p0r + m_a_frac * p02)
    # 후연소 (ERJ 램 연소실)
    if T_ab > T06:
        T07 = T_ab
        f_ab = cp_mix * (T07 - T06) / (ETA_B * H_PR)
        p07 = PI_AB * p06
    else:
        T07 = T06
        f_ab = 0.0
        p07 = p06
    f_total = m_r_frac + f_ab
    Ve = nozzle_velocity(T07, p07, p1, cp=CP_H, gamma=GAMMA_H, eta_n_pi=PI_N)
    F = (1.0 + f_total) * Ve - V0
    Isp = F / (f_total * G0) if f_total > 0 else float("nan")
    TSFC = f_total * 3600.0 / F if F > 0 else float("nan")
    F_rocket = m_r_frac * ur                 # 같은 로켓 유량으로 로켓 단독(정지 추력 기준)
    Phi = F / F_rocket if F_rocket > 0 else float("nan")
    Isp_rocket = ur / G0
    return dict(M=M, h_km=h / 1000.0, beta=beta, T02=T02, p02=p02, u_a=u_a, u_m=u_m, u_r=ur,
                T0r=T0r, T06=T06, p06=p06, p0r=p0r, T07=T07, p07=p07, f_ab=f_ab,
                f_total=f_total, m_r_frac=m_r_frac, Ve=Ve, V0=V0, F=F, Isp=Isp, TSFC=TSFC,
                F_rocket=F_rocket, Phi=Phi, Isp_rocket=Isp_rocket, valid=(1 if F > 0 else 0))


# ------------------------------------------------------------------ 네 구성 1점
def pure_tbcc_point(M, h):
    """순수 TBCC — 터빈 M≤2.5, 공백 2.5<M<4.0, DMRJ/스크램 M≥4.0."""
    if M <= TBCC_TURBO_M_MAX + 1e-9:
        r = turbojet_point(M, h)
        r["mode"] = "터보(OPR 15)"
        r["engine"] = "pure_tbcc"
        return r
    if M < DMRJ_M_MIN - 1e-9:
        T1, p1, rho1, a1 = isa(h)
        r = dict(M=M, h_km=h / 1000.0, T02=T1 * (1 + 0.2 * M * M), p02=float("nan"), OPR=float("nan"),
                 OPR_max=float("nan"), T03=float("nan"), p03=float("nan"), T04=float("nan"),
                 T05=float("nan"), p05=float("nan"), T_b=float("nan"), p_b=float("nan"),
                 T06=float("nan"), p06=float("nan"), T07=float("nan"), p07=float("nan"),
                 f_c=float("nan"), f_ab=float("nan"), f_total=float("nan"), frac=0.0,
                 Ve=float("nan"), V0=M * a1, F=0.0, Isp=float("nan"), TSFC=float("nan"),
                 valid=0, mode="천이 공백", engine="pure_tbcc")
        return r
    r = ram_point(M, h, sac=False)
    r["mode"] = "DMRJ 램" if M < SCRAM_M0 else "스크램"
    r["engine"] = "pure_tbcc"
    return r


def _booster_point(M, h):
    """외장 부스터 로켓 — M 2.5 터보 추력의 40 %, Isp 320 s."""
    r25 = turbojet_point(TBCC_TURBO_M_MAX, 14500.0)
    F_b = BOOSTER_FRAC * r25["F"]
    T1, p1, rho1, a1 = isa(h)
    V0 = M * a1
    f = F_b / (BOOSTER_ISP * G0)          # 추진제 질량 유량 (포착 공기 1 kg/s 당)
    return dict(M=M, h_km=h / 1000.0, T02=T1 * (1 + 0.2 * M * M), p02=float("nan"), OPR=float("nan"),
                OPR_max=float("nan"), T03=float("nan"), p03=float("nan"), T04=float("nan"),
                T05=float("nan"), p05=float("nan"), T_b=float("nan"), p_b=float("nan"),
                T06=float("nan"), p06=float("nan"), T07=float("nan"), p07=float("nan"),
                f_c=float("nan"), f_ab=f, f_total=f, frac=0.0, Ve=F_b / f + V0, V0=V0,
                F=F_b, Isp=BOOSTER_ISP, TSFC=f * 3600.0 / F_b, valid=1,
                mode="외장 부스터", engine="r_plus_tbcc")


def r_plus_tbcc_point(M, h):
    """R+TBCC — pure_tbcc 와 같되 2.5<M<4.0 은 외장 부스터 로켓."""
    if TBCC_TURBO_M_MAX + 1e-9 < M < DMRJ_M_MIN - 1e-9:
        return _booster_point(M, h)
    r = pure_tbcc_point(M, h)
    r["engine"] = "r_plus_tbcc"
    return r


def trijet_point(M, h):
    """Aerojet TriJet — 터보 M≤2.5, ERJ+DMRJ(SAC) M 2.5~4.0, DMRJ/스크램 M≥4.0."""
    if M <= TBCC_TURBO_M_MAX + 1e-9:
        r = turbojet_point(M, h)
        r["mode"] = "터보(OPR 15)"
        r["engine"] = "trijet"
        r["lam"] = 0.0
        return r
    if M >= DMRJ_M_MIN - 1e-9:
        r = ram_point(M, h, sac=False)
        r["mode"] = "DMRJ 램" if M < SCRAM_M0 else "스크램"
        r["engine"] = "trijet"
        r["lam"] = 0.0
        return r
    # 천이 구간 — ERJ 채널 + DMRJ(SAC) 채널
    lam = erj_schedule(M)
    e = erj_stream(M, h)
    d = ram_point(M, h, sac=True)
    F = lam * e["F"] + (1.0 - lam) * d["F"]
    f = lam * e["f_total"] + (1.0 - lam) * d["f_total"]
    V0 = e["V0"]
    Isp = F / (f * G0) if f > 0 else float("nan")
    TSFC = f * 3600.0 / F if F > 0 else float("nan")
    T1, p1, rho1, a1 = isa(h)
    r = dict(M=M, h_km=h / 1000.0, T02=e["T02"], p02=e["p02"], OPR=float("nan"), OPR_max=float("nan"),
             T03=float("nan"), p03=d["p03"], T04=float("nan"), T05=float("nan"), p05=float("nan"),
             T_b=e["T06"], p_b=e["p06"], T06=e["T06"], p06=e["p06"], T07=e["T07"], p07=e["p07"],
             f_c=float("nan"), f_ab=e["f_total"], f_total=f, frac=lam, Ve=F / (1.0 + f) + V0, V0=V0,
             F=F, Isp=Isp, TSFC=TSFC, valid=(1 if F > 0 else 0),
             mode="ERJ + DMRJ(SAC)", engine="trijet", lam=lam,
             lam_erj=lam, F_erj=lam * e["F"], F_dmrj=(1.0 - lam) * d["F"],
             f_erj=lam * e["f_total"], f_dmrj=(1.0 - lam) * d["f_total"],
             erj_Isp=e["Isp"], erj_Phi=e["Phi"], erj_T06=e["T06"], erj_u_m=e["u_m"],
             dmrj_Isp=d["Isp"], dmrj_sac=d["sac_used"], dmrj_choked=d["choked"])
    return r


def turboramjet_point(M, h):
    """8장 동축 터보램제트 연장 — M≤4.0 coaxial, M>4.0 DMRJ/스크램."""
    if M <= DMRJ_M_MIN + 1e-9:
        r = coaxial_point(M, h)
        r["mode"] = "동축 터보램제트"
        r["engine"] = "turboramjet"
        return r
    r = ram_point(M, h, sac=False)
    r["mode"] = "DMRJ 램" if M < SCRAM_M0 else "스크램"
    r["engine"] = "turboramjet"
    return r


# ------------------------------------------------------------------ 스윕 CSV
SWEEP_FIELDS = ["engine", "mode", "mach", "altitude_km", "lambda_erj", "OPR", "T02_K", "T06_K", "T07_K",
                "f_erj_channel", "f_dmrj_channel", "f_total", "Ve_mps", "V0_mps",
                "F_per_mdot_N_s_kg", "Isp_s", "TSFC_kg_per_N_h", "valid", "note"]


def fmt(v, nd):
    if v is None or (isinstance(v, float) and (v != v)):
        return ""
    return ("%." + str(nd) + "f") % v


def sweep_row(r):
    note = ""
    if r["engine"] in ("trijet",) and 2.5 < r["M"] < 4.0:
        note = "ERJ 람 %s + DMRJ(SAC) 람 %s" % (fmt(r.get("lam_erj"), 3), fmt(1.0 - r.get("lam_erj"), 3))
    if r["engine"] == "pure_tbcc" and 2.5 < r["M"] < 4.0:
        note = "천이 공백 — 터빈 정지 · DMRJ 미시동"
    if r["engine"] == "r_plus_tbcc" and 2.5 < r["M"] < 4.0:
        note = "외장 부스터 로켓 (Isp %.0f s)" % BOOSTER_ISP
    if r.get("sac_used"):
        note = (note + " · SAC" if note else "SAC") + " — 레일리 폐색 한계 초과 열부가"
    if r.get("choked") and not r.get("sac_used"):
        note = (note + " · " if note else "") + "레일리 폐색(choked)"
    if r["M"] < AB_ON_M and r["engine"] in ("pure_tbcc", "trijet", "r_plus_tbcc", "turboramjet") and r["M"] <= 2.5:
        note = (note + " · " if note else "") + "드라이(AB OFF)"
    return [r["engine"], r.get("mode", ""), "%.2f" % r["M"], "%.1f" % r["h_km"],
            fmt(r.get("lam"), 3), fmt(r.get("OPR"), 3), fmt(r.get("T02"), 1), fmt(r.get("T06"), 1),
            fmt(r.get("T07"), 1), fmt(r.get("f_erj"), 5) if r["engine"] == "trijet" else "",
            fmt(r.get("f_dmrj"), 5) if r["engine"] == "trijet" else "",
            fmt(r.get("f_total"), 5), fmt(r.get("Ve"), 1), fmt(r.get("V0"), 1),
            fmt(r.get("F"), 2), fmt(r.get("Isp"), 1), fmt(r.get("TSFC"), 5),
            str(r.get("valid", 0)), note]


def run_sweep():
    rows = []
    for i in range(0, 71):                 # M 0.0 ~ 7.0, 0.1 간격
        M = round(0.1 * i, 2)
        h = corridor_alt_km(M) * 1000.0
        for fn in (pure_tbcc_point, trijet_point, r_plus_tbcc_point, turboramjet_point):
            rows.append(sweep_row(fn(M, h)))
    return rows


# ------------------------------------------------------------------ ★ 실현형 챌린지(챌린지 2)
def isa_ch2(h_m):
    """USSA1976 8층 — p21·traj_3dof_ch2.py 와 같다."""
    h = max(0.0, min(h_m, 84852.0))
    for i in range(len(CH2_USSA) - 1):
        hb, Tb, pb, L = CH2_USSA[i]
        if h < CH2_USSA[i + 1][0]:
            T = Tb + L * (h - hb)
            if L != 0.0:
                p = pb * (T / Tb) ** (-G0 / (L * CH2_R_AIR))
            else:
                p = pb * math.exp(-G0 * (h - hb) / (CH2_R_AIR * Tb))
            rho = p / (CH2_R_AIR * T)
            return T, p, rho, math.sqrt(CH2_GAMMA * CH2_R_AIR * T)
    hb, Tb, pb, _ = CH2_USSA[-1]
    p = pb * math.exp(-G0 * (h - hb) / (CH2_R_AIR * Tb))
    T = Tb
    rho = p / (CH2_R_AIR * T)
    return T, p, rho, math.sqrt(CH2_GAMMA * CH2_R_AIR * T)


def p_to_h_ch2(p_target):
    lo, hi = 0.0, 84852.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if isa_ch2(mid)[1] > p_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ch2_pi_d_turbo(M):
    return 0.98 if M <= 1.0 else max(0.25, 1.0 - 0.075 * (M - 1.0) ** 1.35)


def ch2_pi_d_ram(M):
    return max(0.42, 0.92 - 0.085 * (M - 2.5))


def ch2_cd(M):
    ks = sorted(CH2_CD_M)
    if M <= ks[0]:
        return CH2_CD_M[ks[0]]
    if M >= ks[-1]:
        return CH2_CD_M[ks[-1]]
    for k0, k1 in zip(ks, ks[1:]):
        if M <= k1:
            t = (M - k0) / (k1 - k0)
            return CH2_CD_M[k0] + (CH2_CD_M[k1] - CH2_CD_M[k0]) * t


def ch2_q30_alt(M):
    p_req = 2.0 * CH2_Q_CORR / (CH2_GAMMA * M * M)
    return p_to_h_ch2(p_req)


def ch2_engine(M, h, mode="baseline"):
    """p21-ch10 식 10-2 재현 — 8장 ch2_engine 과 같은 식 (mode: baseline · vsv)."""
    T1, p1, rho1, a1 = isa_ch2(h)
    V0 = M * a1
    Tt2 = T1 * (1.0 + 0.2 * M * M)
    pt2 = p1 * (1.0 + 0.2 * M * M) ** 3.5 * ch2_pi_d_turbo(M)
    mdot_tot = CH2_ETA_CAP * rho1 * V0 * CH2_A_CAP
    mdot_core = min(mdot_tot, CH2_ETA_CAP * rho1 * V0 * CH2_A_CORE)
    alpha = 1.0 - mdot_core / mdot_tot if mdot_tot > 0 else 0.0
    m_byp = mdot_tot - mdot_core
    opr_max = opr_max_of(Tt2, CH2_TT3_LIM, CH2_ETA_C)
    pi_c = CH2_PI_C if mode == "baseline" else min(CH2_PI_C, opr_max)
    Tt3 = Tt2 * (1.0 + (pi_c ** ((CH2_GAMMA - 1.0) / CH2_GAMMA) - 1.0) / CH2_ETA_C)
    w_c = CH2_CP * (Tt3 - Tt2)
    Tt5 = CH2_TT4 - w_c / max(CH2_ETA_M * CH2_CP, 1e-9)
    pit = (1.0 - (CH2_TT4 - Tt5) / (CH2_ETA_T * CH2_TT4)) ** (-CH2_GAMMA / (CH2_GAMMA - 1.0))
    pt5 = CH2_PI_BCC * pi_c / pit * pt2
    fc = CH2_CP * (CH2_TT4 - Tt3) / (H_PR * CH2_ETA_B_CORE)
    m_ex = mdot_core * (1.0 + fc)
    mmix = m_ex + m_byp
    Tt6 = (m_ex * Tt5 + m_byp * Tt2) / mmix
    pt6 = (m_ex * pt5 + m_byp * CH2_PI_BYP * pt2) / mmix
    Tt7 = CH2_TT7_AB
    f = CH2_CP * (Tt7 - Tt6) / (H_PR * CH2_ETA_B)
    pt7 = CH2_PI_AB * pt6
    npr = max(pt7 / max(p1, 1e-6), 1.0001)
    Te = Tt7 / npr ** ((CH2_GAMMA - 1.0) / CH2_GAMMA)
    Ve = math.sqrt(max(0.0, 2.0 * CH2_CP * (Tt7 - Te) * CH2_ETA_N))
    F = mmix * (1.0 + f) * Ve - mdot_tot * V0
    ff = mdot_core * fc + mmix * f
    Isp = F / (ff * G0) if ff > 0 else float("nan")
    q = 0.5 * rho1 * V0 * V0
    D = q * CH2_S_REF * ch2_cd(M)
    return dict(mode=mode, M=M, h_km=h / 1000.0, Tt2=Tt2, pt2=pt2, pi_c=pi_c, pi_c_max=opr_max,
                Tt3=Tt3, alpha=alpha, mdot_tot=mdot_tot, mdot_core=mdot_core, mdot_byp=m_byp,
                Tt5=Tt5, pt5=pt5, Tt6=Tt6, pt6=pt6, Tt7=Tt7, pt7=pt7, fc=fc, f_ab=f, ff=ff,
                Ve=Ve, V0=V0, F=F, Fpm=F / mdot_tot if mdot_tot > 0 else float("nan"),
                Isp=Isp, TSFC=ff * 3600.0 / F if F > 0 else float("nan"), q=q, D=D,
                margin=F - D, valid=(1 if F > 0 else 0))


def ch2_dmrj(M, h):
    """p21-ch10 식 10-3 램 모드(DMRJ) — q 30 kPa 통로 · T_t7 2,500 K · π_DMRJ 0.82."""
    T1, p1, rho1, a1 = isa_ch2(h)
    V0 = M * a1
    Tt2 = T1 * (1.0 + 0.2 * M * M)
    pt2 = p1 * (1.0 + 0.2 * M * M) ** 3.5 * ch2_pi_d_ram(M)
    mdot = CH2_ETA_CAP * rho1 * V0 * CH2_A_CAP
    Tt7 = Tt2 + 1.0 * (CH2_TT7_DMRJ - Tt2)
    f = CH2_CP * (Tt7 - Tt2) / (H_PR * CH2_ETA_B)
    f = min(f, CH2_F_STOICH)
    pt7 = CH2_PI_DMRJ * pt2
    npr = max(pt7 / max(p1, 1e-6), 1.0001)
    Te = Tt7 / npr ** ((CH2_GAMMA - 1.0) / CH2_GAMMA)
    Ve = math.sqrt(max(0.0, 2.0 * CH2_CP * (Tt7 - Te) * CH2_ETA_N))
    F = mdot * (1.0 + f) * Ve - mdot * V0
    ff = mdot * f
    q = 0.5 * rho1 * V0 * V0
    D = q * CH2_S_REF * ch2_cd(M)
    return dict(mode="ch2_dmrj", M=M, h_km=h / 1000.0, Tt2=Tt2, pt2=pt2, mdot_tot=mdot,
                Tt7=Tt7, pt7=pt7, f_ab=f, ff=ff, Ve=Ve, V0=V0, F=F, Fpm=F / mdot,
                Isp=F / (ff * G0) if ff > 0 else float("nan"), q=q, D=D, margin=F - D,
                valid=(1 if F > 0 else 0))


def ch2_erj_point(M, h, F_rocket, beta=2.0):
    """챌린지 2용 ERJ — 로켓 이젝터 1대(F_rocket [N]) + 2차 공기.

    ERJ 스트림 1 kg/s 당 추력은 erj_stream 으로 계산(같은 ERJ 상수, bw 상수만 다름).
    2차 공기 유량 ṁ_a = β ṁ_r, ṁ_r = F_rocket / u_r. 반환 F·ff 는 차량 전체 [N], [kg/s].
    """
    T1, p1, rho1, a1 = isa_ch2(h)
    V0 = M * a1
    mdot_tot = CH2_ETA_CAP * rho1 * V0 * CH2_A_CAP
    m_r = F_rocket / ERJ_UR
    m_a = beta * m_r
    m_stream = m_r + m_a
    e = erj_stream(M, h, beta=beta)
    F = m_stream * e["F"]
    ff = m_stream * e["f_total"]
    mdot_share = m_a / mdot_tot if mdot_tot > 0 else float("nan")
    return dict(M=M, h_km=h / 1000.0, F_rocket=F_rocket, beta=beta, m_r=m_r, m_a=m_a,
                m_stream=m_stream, F=F, ff=ff, Phi=e["Phi"], Isp=F / (ff * G0) if ff > 0 else float("nan"),
                mdot_tot=mdot_tot, mdot_share=mdot_share, u_m=e["u_m"], T06=e["T06"], T07=e["T07"],
                Ve=e["Ve"], V0=V0)


def ch2_bridge_segment(mode, dM=0.01, M0=2.82, M1=3.5):
    """q 30 kPa 통로 M 2.82→3.5 적분 — 시간 [s] · 연료(추진제 포함) [kg] · 평균 비추력 [s].

    mode:
      'vsv'          — 8장 파생 ①: 가변 π_c 로 M 3.5 까지 터보 코어 유지
      'dmrj'         — 기준선 코어(M 2.824 정지) 뒤 DMRJ 가속 (자발화 가정)
      'dmrj_erj500'  — DMRJ + ERJ 로켓 500 N 점화 보조 (β 2.0 · 로켓 Isp 250 s)
      'erj1100'      — ERJ 단독 가교: 로켓 1,100 N · β 2.0, 터보 코어 끔
    """
    m = CH2_M0_A
    Mm = M0
    tt = 0.0
    fuel = 0.0
    thrust_int = 0.0
    while Mm < M1 - 1e-9:
        h = ch2_q30_alt(Mm)
        if mode == "vsv":
            r = ch2_engine(Mm, h, "vsv")
            F_tot = r["F"]
            net = r["F"] - r["D"]
            ff = r["ff"]
        elif mode == "dmrj":
            r = ch2_dmrj(Mm, h)
            F_tot = r["F"]
            net = r["margin"]
            ff = r["ff"]
        elif mode == "dmrj_erj500":
            r = ch2_dmrj(Mm, h)
            e = ch2_erj_point(Mm, h, 500.0, beta=2.0)
            F_tot = r["F"] + e["F"]
            net = r["margin"] + e["F"]
            ff = r["ff"] + 500.0 / (250.0 * G0)
        elif mode == "erj1100":
            e = ch2_erj_point(Mm, h, 1100.0, beta=2.0)
            F_drag = CH2_Q_CORR * CH2_S_REF * ch2_cd(Mm)
            F_tot = e["F"]
            net = e["F"] - F_drag
            ff = e["ff"]
        else:
            raise ValueError(mode)
        if net <= 0:
            return float("inf"), float("inf"), float("nan")
        dv = dM * math.sqrt(1.4 * CH2_R_AIR * isa_ch2(h)[0])
        dt = dv / (net / m)
        tt += dt
        fuel += ff * dt
        thrust_int += F_tot * dt
        Mm += dM
    Isp_avg = thrust_int / (fuel * G0) if fuel > 0 else float("nan")
    return tt, fuel, Isp_avg


# ------------------------------------------------------------------ 예제 1~3
def example1():
    """예제 1 — M 2.5 · 14.5 km ERJ 스트림 1 kg/s: β 3.0 혼합 속도·온도·전압력·후연소·F·Φ·Isp."""
    h = corridor_alt_km(2.5) * 1000.0
    e = erj_stream(2.5, h)
    print("\n[예제 1] M 2.5 · 14.5 km · ERJ 스트림 1 kg/s (β 3.0)")
    print("  T02 %.2f K · p02 %.2f kPa · V0 %.1f m/s · u_a %.2f m/s" % (e["T02"], e["p02"] / 1000, e["V0"], e["u_a"]))
    print("  로켓 몫 %.4f kg · 2차 공기 몫 %.4f kg · u_m(η 전) %.2f → %.2f m/s" % (e["m_r_frac"], 1 - e["m_r_frac"], (e["u_m"] / ERJ_ETA_MIX), e["u_m"]))
    print("  T06 %.2f K · p0r %.1f kPa · p06 %.2f kPa · p07 %.2f kPa" % (e["T06"], e["p0r"] / 1000, e["p06"] / 1000, e["p07"] / 1000))
    print("  T07 %.1f K · f_ab %.5f · f_total %.5f · Ve %.2f m/s" % (e["T07"], e["f_ab"], e["f_total"], e["Ve"]))
    print("  F_stream %.2f N/(kg/s) · F_rocket %.2f · Φ %.4f · Isp %.2f s (로켓 %.1f s)" % (e["F"], e["F_rocket"], e["Phi"], e["Isp"], e["Isp_rocket"]))
    return e


def example2():
    """예제 2 — M 3.0 · 18.0 km TriJet 천이 모드: λ·F_ERJ·F_DMRJ·총 F·f·Isp."""
    h = corridor_alt_km(3.0) * 1000.0
    r = trijet_point(3.0, h)
    e = erj_stream(3.0, h)
    d = ram_point(3.0, h, sac=True)
    d0 = ram_point(3.0, h, sac=False)
    print("\n[예제 2] M 3.0 · 18.0 km TriJet 천이 모드")
    print("  λ_ERJ %.4f · ERJ: F %.2f N/(kg/s) · f %.5f · Isp %.1f s · Φ %.3f" % (r["lam"], e["F"], e["f_total"], e["Isp"], e["Phi"]))
    print("  DMRJ(SAC): F %.2f · f %.5f · Isp %.1f s  (SAC 없으면 F %.2f · Isp %.1f s)" % (d["F"], d["f_total"], d["Isp"], d0["F"], d0["Isp"]))
    print("  TriJet 합계: F %.2f N/(kg/s) · f %.5f · Isp %.2f s · TSFC %.5f" % (r["F"], r["f_total"], r["Isp"], r["TSFC"]))
    print("  (참고) 순수 TBCC 이 점의 F = 0 · 터보램제트 8장: F %.1f · Isp %.1f s" % (turboramjet_point(3.0, h)["F"], turboramjet_point(3.0, h)["Isp"]))
    return r


def example3():
    """예제 3 — M 2.5~4.0 ERJ β 스윕(M 2.5) 과 R+TBCC 부스터 비교."""
    h = corridor_alt_km(2.5) * 1000.0
    print("\n[예제 3] M 2.5 · 14.5 km ERJ β 스윕 (β = 1, 2, 3, 4, 5)")
    rows = []
    for beta in (1.0, 2.0, 3.0, 4.0, 5.0):
        e = erj_stream(2.5, h, beta=beta)
        rows.append(e)
        print("  β %.1f: u_m %.1f m/s · T06 %.1f K · F %.1f · Φ %.3f · Isp %.1f s · f_total %.4f"
              % (beta, e["u_m"], e["T06"], e["F"], e["Phi"], e["Isp"], e["f_total"]))
    b = _booster_point(2.5, h)
    print("  R+TBCC 부스터: F %.2f N/(kg/s) · Isp %.0f s · f %.5f kg/(s·kg/s)" % (b["F"], b["Isp"], b["f_total"]))
    t = trijet_point(2.5, h)
    print("  TriJet M 2.5: F %.2f N/(kg/s) · Isp %.2f s · f %.5f (λ %.3f)" % (t["F"], t["Isp"], t["f_total"], t.get("lam", 0.0)))
    return rows


def print_bridge():
    """★ 챌린지 2 다리 놓기 — M 2.82~3.5."""
    print("\n[★ 챌린지 2] q 30 kPa 통로 M 2.82 → 3.5 (503.8 kg · 기준선 코어 π_c 5.0 은 M 2.824 정지)")
    for mode, label in (("vsv", "8장 가변 π_c (VSV) 터보 코어"),
                        ("dmrj", "DMRJ 단독 (자발화 가정)"),
                        ("dmrj_erj500", "DMRJ + ERJ 500 N 점화 보조"),
                        ("erj1100", "ERJ 단독 가교 (로켓 1,100 N · β 2)")):
        tt, fuel, isp = ch2_bridge_segment(mode)
        if tt == float("inf"):
            print("  %-30s: 가속 불가 (F < D)" % label)
        else:
            print("  %-30s: %.2f s · 연료 %.2f kg · 평균 Isp %.1f s" % (label, tt, fuel, isp))
    # 대표점들
    for M in (2.82, 2.9, 3.0, 3.2, 3.5):
        h = ch2_q30_alt(M)
        r0 = ch2_engine(M, h, "baseline")
        rv = ch2_engine(M, h, "vsv")
        rd = ch2_dmrj(M, h)
        F_drag = CH2_Q_CORR * CH2_S_REF * ch2_cd(M)
        e500 = ch2_erj_point(M, h, 500.0, beta=2.0)
        e1100 = ch2_erj_point(M, h, 1100.0, beta=2.0)
        ffe = 500.0 / (250.0 * G0)
        isp_comb = (rd["F"] + e500["F"]) / ((rd["ff"] + ffe) * G0)
        print("  M %.2f (%.2f km): 기준선 Tt3 %.1f K · F %.0f N · Isp %.0f s | VSV Tt3 %.1f K · F %.0f · Isp %.0f | DMRJ F %.0f · Isp %.0f | D %.0f | ERJ500 F %.0f (Φ %.2f) → DMRJ+ERJ Isp %.0f | ERJ1100 F %.0f"
              % (M, h / 1000.0, r0["Tt3"], r0["F"], r0["Isp"], rv["Tt3"], rv["F"], rv["Isp"], rd["F"], rd["Isp"], F_drag,
                 e500["F"], e500["Phi"], isp_comb, e1100["F"]))
    # 질량·추진제 비교
    t_e, fuel_e, isp_e = ch2_bridge_segment("dmrj_erj500")
    t_o, fuel_o, isp_o = ch2_bridge_segment("erj1100")
    t_v, fuel_v, isp_v = ch2_bridge_segment("vsv")
    t_d, fuel_d, isp_d = ch2_bridge_segment("dmrj")
    print("  VSV 패키지: +5.8 kg → 남는 여유 %.2f kg · %.1f s · JP-7 %.1f kg" % (CH2_F_MARGIN - 5.8, t_v, fuel_v))
    print("  DMRJ 단독: +0 kg → 남는 여유 %.2f kg · %.1f s · JP-7 %.1f kg" % (CH2_F_MARGIN, t_d, fuel_d))
    print("  ERJ 점화 보조(500 N · Isp 250 s): 로켓 추진제 %.2f kg + 하드웨어 %.1f kg = %.2f kg → 남는 여유 %.2f kg · %.1f s · 총 연료 %.2f kg · 평균 Isp %.0f s"
          % (500.0 * t_e / (250.0 * G0), CH2_HERITAGE_ERJ_MASS, 500.0 * t_e / (250.0 * G0) + CH2_HERITAGE_ERJ_MASS,
             CH2_F_MARGIN - 500.0 * t_e / (250.0 * G0) - CH2_HERITAGE_ERJ_MASS, t_e, fuel_e, isp_e))
    if t_o == float("inf"):
        print("  ERJ 단독 가교(1,100 N): 불가")
    else:
        print("  ERJ 단독 가교(1,100 N): %.1f s · 로켓 추진제 %.1f kg + %.1f = %.1f kg → 남는 여유 %.1f kg"
              % (t_o, 1100.0 * t_o / (250.0 * G0), CH2_HERITAGE_ERJ_MASS,
                 1100.0 * t_o / (250.0 * G0) + CH2_HERITAGE_ERJ_MASS, CH2_F_MARGIN - 1100.0 * t_o / (250.0 * G0) - CH2_HERITAGE_ERJ_MASS))


# ------------------------------------------------------------------ 실행
def main():
    here = os.path.dirname(os.path.abspath(__file__))
    rows = run_sweep()
    out = os.path.join(here, "trijet_erj_1d_sweep.csv")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(SWEEP_FIELDS)
        w.writerows(rows)
    print("wrote", out, len(rows), "rows")

    # 대표점 표
    print("\n[대표점] M · 고도 · pure TBCC F/Isp · TriJet F/Isp · R+TBCC F/Isp · 터보램제트 F/Isp")
    for M in (0.0, 0.5, 1.0, 2.0, 2.5, 2.7, 3.0, 3.2, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0):
        h = corridor_alt_km(M) * 1000.0
        vals = []
        for fn in (pure_tbcc_point, trijet_point, r_plus_tbcc_point, turboramjet_point):
            r = fn(M, h)
            vals.append((r["F"], r["Isp"]))
        print("  M %.1f (%4.1f km): " % (M, h / 1000) +
              " | ".join("%.1f / %.1f" % (v[0], v[1]) if v[0] > 0 else "0 / –" for v in vals))

    example1()
    example2()
    example3()
    print_bridge()


if __name__ == "__main__":
    main()
