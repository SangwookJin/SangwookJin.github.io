#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
turboramjet_1d.py — 10편 8장: 터보램제트(Turboramjet) 완전 해부 — 1D 사이클 해석
================================================================================================

10편 · 8장 「터보램제트 완전 해부 — 아키텍처 · 1D 사이클 · 블리드/천이 제어 · 예제」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 turboramjet_1d.py
출력:  turboramjet_1d_sweep.csv   — M 0.0 → 4.0 (0.1 간격) 4개 엔진 비교 스윕 (164행)
        turboramjet_ch2_sweep.csv  — ★ 실현형 챌린지(챌린지 2) 터보램제트 파생 설계 스윕 (별도 절)

무엇을 푸나
-----------
  같은 상승 궤적(6장 cycle_combined.py와 같은 corridor_alt_km: M 0→0.8 에서 0→11 km,
  0.8~2 는 11 km, 2~4 는 11→25 km, 4 이상 25 km) 위에서 네 엔진을 같은 날에 견준다.

  1) pure_turbojet_AB — 순수 애프터버닝 터보제트 (10편 기준 계열)
       OPR 설계 15 · T03 한계 1,100 K · TIT(T04) 1,800 K · AB(T07) 2,200 K
       M < 0.9 는 애프터버너 없이(드라이), M ≥ 0.9 는 애프터버너 켬.
       OPR(M) = min(15, OPR_max), OPR_max = [1 + (T03,max/T02 − 1)·η_c]^{γ/(γ−1)}
  2) ramjet — 순수 램제트 (5장 cycle_ram_scram.py · 6장 cycle_combined.py 와 같은 식)
       MIL-E-5008B 흡입구 회복률 · 레일리 열부가(Mc 0.25) · T_cap 2,800 K · η_b 0.90(낮은 M 램프)
       유효 구간 M 2.0 ~ 5.4 (스윕은 M 4.0 까지)
  3) coaxial_turboramjet — 동축/병렬(랩어라운드) 터보램제트
       코어 = 위 터보제트 계열, 바깥 램 덕트가 바이패스 α(M) 를 흡입해 터빈 뒤에서 섞는다.
       α(M): M 1.8 까지 0 → 2.5 에서 0.45 → 3.0 에서 0.55 → 3.5 이상 0.60 (예제 2의 α=0.45와 일치)
       혼합 버너 상한 T07,cap = 2,200 + 200·(α/0.60) K  (바이패스 공기 냉각 반영: α 0.60에서 2,400 K)
       혼합: T06 = [(1−α)c_p,h T05 + α c_p,c T02] / [(1−α)c_p,h + α c_p,c]  (건조 공기 기준)
             p06 = η_mix·[(1−α) p05 + α π_duct p02],  η_mix 0.97 · π_duct 0.96
  4) bleed_bypass_J58 — J58형 블리드 바이패스 터보제트 (SR-71 · 13편 2·5장 앵커)
       OPR 설계 8.8 · T03 한계 1,000 K · TIT 1,363 K · AB 2,000 K
       4단(9단 중) 뒤에서 코어 공기 b(M) 를 뽑아 6개 튜브로 애프터버너 직행
       b(M): M 2.2 까지 0 → M 3.0 에서 0.20 → 그 위 0.20.  설계 영역 M ≤ 3.2 (초과는 valid=0)
       π_4 = OPR^{4/9}, T_b = T02[1 + (π_4^{(γ−1)/γ} − 1)/η_c]
       w_c = (1−b)c_p,c(T03−T02) + b c_p,c(T_b−T02)
       T06 = [(1−b)c_p,h T05 + b c_p,c T_b] / [(1−b)c_p,h + b c_p,c]
       p06 = η_mix·[(1−b) p05 + b p_b]

  공통: JP-7/등유 h_PR = 43.0 MJ/kg · c_p,c = 1,004.7 (γ_c 1.40) · c_p,h = 1,157.0 J/(kg·K) (γ_h 1.33)
        η_c 0.88 · η_t 0.90 · η_b 0.98 · η_m 0.99 · π_b 0.96 · π_ab 0.95 · π_n 0.98 · η_mix 0.97
        노즐은 파이프 끝(pa)까지 완전 팽창, F = (1 + f_total)·Ve − V0  [N per kg/s]
        Isp = F/(f_total·g0) [s],  TSFC = f_total·3600/F [kg/(N·h)],  F/ṁ0 [N/(kg/s)]

  ★ 실현형 챌린지(챌린지 2) 절 — turboramjet_ch2_sweep.csv
    p21-ch10(식 10-2)·traj_3dof_ch2.py·challenge2_baseline.json 의 엔진 상수 그대로:
      π_c 5.0 · η_c 0.80 · T_t4 1,250 K · η_t 0.86 · η_m 0.99 · π_BCC 0.95 · π_BYP 0.92 · π_AB 0.93
      T_t7,AB 1,950 K · η_b,core 0.97 · η_b 0.95 · η_n 0.95 · η_cap 0.95 · T_t3 한계 973 K
      A_cap 0.14372 m² · A_core 0.021770 m² (α = 1 − A_core/A_cap = 0.8485) · F_class 2.5 kN
    두 줄을 비교한다 (파생 설계 · 검토):
      ch2_coaxial  — 기준선 그대로: AB 터보젯 코어 + 하단 덕트 바이패스 + 공용 AB
                     (터보 통로 15점 M 0.30→2.50, 이어서 q 30 kPa 통로 M 2.5→3.5)
      ch2_bleed    — 파생 개선안: 코어에 J58형 4단 블리드 b(M)(M 2.0→2.8 에서 0→0.20) +
                     가변 IGV/VSV 로 π_c(M) 를 낮춰 T_t3 ≤ 973 K 유지 → M 3.2 까지 터보 연장
                     (π_c(M) = min(5.0, OPR_max(T_t3 973 K)), 4단 분기 비율은 8단 중 4단 → π_4 = π_c^{4/8})
    * p21 기준선 숫자(M 0.30 F 2,955.5 N · M 1.1 F 11,450.7 N · M 2.5 F 7,328.9 N · T_t3 최대 843.2 K ·
      ṁ 19.88 kg/s @M 1.1 · 10.38 kg/s @M 2.5)은 실행 뒤 콘솔의 "p21 검산" 줄로 확인한다.

한계
----
  * 이상 1D 사이클 상한이다. 마찰·혼합 손실(η_mix 0.97 만)·해리·열손실·설치 손실은 없다.
  * 램제트는 최대 가열(φ→1 · T_cap 2,800 K) 기준이라 Isp 가 낮게, 터보 계열은 완전 팽창 기준이라
    높게 나온다. 실기 J58 의 M 3.2 순항 TSFC 1.9 lb/(lbf·h) ≈ Isp 1,900 s 보다 이 모델의 값이 높다.
  * 동축·블리드 혼합 전압력은 질량 가중 평균(η_mix 0.97) 근사다 — 정확한 상수면 혼합·이젝터
    모델은 문헌마다 다르다(본문 4절 "혼합 모델" 메모).
  * 챌린지 2 파생안의 블리드 튜브 질량·치수·제어 스케줄은 본문 7절의 '파생 설계 추정'이다.
"""

import csv
import math
import os

# ------------------------------------------------------------------ 공통 상수
R = 287.05
G0 = 9.80665
GAMMA_C = 1.40
CP_C = GAMMA_C * R / (GAMMA_C - 1.0)          # 1,004.7 J/(kg·K)
GAMMA_H = 1.33
CP_H = GAMMA_H * R / (GAMMA_H - 1.0)          # 1,157.0 J/(kg·K)
GAMMA_RAM = 1.30
CP_RAM = GAMMA_RAM * R / (GAMMA_RAM - 1.0)    # 1,243.9 J/(kg·K)
H_PR = 43.0e6                                  # JP-7/등유 저위발열량 J/kg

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

# 10편 기준 계열 (터보제트·동축)
OPR_DES = 15.0
T03_LIM = 1100.0
TIT = 1800.0
T_AB = 2200.0
ALPHA_M0 = 1.8
ALPHA_MAX = 0.60
T_AB_COAX_GAIN = 200.0     # α 0.60에서 +200 K (T07,cap 2,400 K)
AB_ON_M = 0.9

# J58형 블리드 바이패스 (13편 2·5장 앵커)
J58_OPR = 8.8
J58_T03_LIM = 1000.0
J58_TIT = 1363.0
J58_T_AB = 2000.0
J58_BLEED_MAX = 0.20
J58_BLEED_M0 = 2.2
J58_BLEED_M1 = 3.0
J58_M_MAX = 3.2
J58_N_STAGE = 9
J58_N_BLEED = 4

# 램제트 (5·6장과 같은 값)
ETA_B_RAM = 0.90
ETA_N_RAM = 0.95
T_CAP_RAM = 2800.0
RAM_MC = 0.25
RAM_M_MAX = 5.4
RAM_M_MIN = 2.0

# ★ 실현형 챌린지(챌린지 2) — challenge2_baseline.json · traj_3dof_ch2.py · p21-ch10 식 10-2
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
CH2_F_CLASS = 2500.0
CH2_F_ROCK = 4800.0
CH2_M0_A = 503.8
CH2_S_REF = 1.0374922218413343
CH2_Q_CORR = 30000.0
CH2_N_STAGE = 8
CH2_N_BLEED = 4
CH2_BLEED_M0 = 2.0
CH2_BLEED_M1 = 2.8
CH2_M_MAX = 3.2
CH2_TURBO_PTS = [(0.30, 2.0), (0.45, 2.6), (0.60, 3.4), (0.75, 4.6), (0.85, 5.8),
                 (0.95, 7.0), (1.05, 8.4), (1.10, 9.5), (1.20, 10.6), (1.35, 11.8),
                 (1.50, 12.9), (1.75, 14.6), (2.00, 16.3), (2.25, 17.9), (2.50, 19.0)]
# aero_db_v0.2 (L 4.20 m 기준 · M ≤ 5 는 v0.1) α 2° C_D · 기하 스케일은 면적과 무관하게 같다
CH2_CD_M = {2.5: 0.0427, 3.0: 0.0384, 3.5: 0.0347, 4.0: 0.0317, 4.5: 0.0292, 5.0: 0.0272,
            5.5: 0.0269, 6.0: 0.0266}


def isa_ch2(h_m):
    """★ 챌린지 2 USSA1976 8층 — traj_3dof_ch2.py 와 한 글자도 다르지 않게 복제."""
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


# ------------------------------------------------------------------ 대기 · 궤적
def isa(h_m):
    """6장과 같은 표준 대기 (11 km 까지 기온 감률, 그 위 등온)."""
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
    """6장 cycle_combined.py 와 같은 대표 상승 궤적."""
    if M <= 0.8:
        return 11.0 * (M / 0.8)
    if M <= 2.0:
        return 11.0
    if M <= 4.0:
        return 11.0 + (25.0 - 11.0) * (M - 2.0) / 2.0
    return 25.0


def intake_recovery(M):
    """MIL-E-5008B 계열 흡입구 전압력 회복률 (6장과 같은 식)."""
    if M <= 1.0:
        return 0.98
    return max(1.0 - 0.075 * (M - 1.0) ** 1.35, 0.05)


def ch2_pi_d_turbo(M):
    return 0.98 if M <= 1.0 else max(0.25, 1.0 - 0.075 * (M - 1.0) ** 1.35)


def ch2_pi_d_ram(M):
    return max(0.42, 0.92 - 0.085 * (M - 2.5))


def opr_max_of(T02, T03_lim, eta_c=ETA_C):
    """T03 한계를 만족하는 최대 압력비 OPR_max(M)."""
    if T02 >= T03_lim:
        return 1.0
    return (1.0 + (T03_lim / T02 - 1.0) * eta_c) ** (GAMMA_C / (GAMMA_C - 1.0))


def p_to_h(p_target):
    """p_to_h — 표준 대기의 압력 p [Pa] 로부터 고도 [m] (20 km 이상 등온식 + 11 km 대류권)."""
    if p_target >= 22632.06:
        T = 288.15 * (p_target / 101325.0) ** (1.0 / 5.25588)
        return (288.15 - T) / 0.0065
    if p_target >= 5474.89:
        return 11000.0 - R * 216.65 / G0 * math.log(p_target / 22632.06)
    return 20000.0 - R * 216.65 / G0 * math.log(p_target / 5474.89)


def nozzle_velocity(Tt7, pt7, pa, cp=CP_H, gamma=GAMMA_H, eta_n_pi=PI_N):
    """완전 팽창 노즐 — 총압 손실 η_n_pi 를 적용한 Ve [m/s]."""
    p0 = eta_n_pi * pt7
    if p0 <= pa:
        return 0.0
    return math.sqrt(max(0.0, 2.0 * cp * Tt7 * (1.0 - (pa / p0) ** ((gamma - 1.0) / gamma))))


# ------------------------------------------------------------------ 공통 코어 사이클
def core_cycle(M, h, opr_des, t03_lim, tit, t_ab, ab, kind="turbojet",
               frac=0.0, n_stage=J58_N_STAGE, n_bleed=J58_N_BLEED,
               eta_c=ETA_C, eta_t=ETA_T, eta_m=ETA_M, eta_b=ETA_B, eta_b_core=ETA_B_CORE,
               eta_mix=ETA_MIX, pi_duct=PI_DUCT, pi_ab=PI_AB, pi_n=PI_N, pi_b=PI_B,
               cp_c=CP_C, cp_h=CP_H, gamma_c=GAMMA_C, gamma_h=GAMMA_H,
               t_ab_cap=None, h_pr=H_PR):
    """코어 1D 사이클.

    kind: 'turbojet' (frac 무시) · 'coaxial' (frac = α, 덕트 바이패스) · 'bleed' (frac = b, 4단 블리드)
    """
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
    elif kind == "bleed":
        core_air = 1.0 - frac
        pi_4 = OPR ** (float(n_bleed) / float(n_stage))
        T_b = T02 * (1.0 + (pi_4 ** ((gamma_c - 1.0) / gamma_c) - 1.0) / eta_c)
        p_b = pi_4 * p02
        w_c = core_air * cp_c * (T03 - T02) + frac * cp_c * (T_b - T02)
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

    # 혼합 (건조 공기 가중: (1−frac)·c_p,h + frac·c_p,c)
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
                Ve=Ve, V0=V0, F=F, Isp=Isp, TSFC=TSFC, valid=valid, S=cp_mix / cp_h)


def alpha_schedule(M):
    """동축 터보램제트 바이패스 분배비 α(M) — 예제 2의 α(2.5) = 0.45 와 일치."""
    if M <= ALPHA_M0:
        return 0.0
    if M <= 2.5:
        return 0.45 * (M - ALPHA_M0) / (2.5 - ALPHA_M0)
    if M <= 3.0:
        return 0.45 + (0.55 - 0.45) * (M - 2.5) / 0.5
    if M <= 3.5:
        return 0.55 + (ALPHA_MAX - 0.55) * (M - 3.0) / 0.5
    return ALPHA_MAX


def bleed_schedule(M):
    """J58형 블리드 분기율 b(M): 0 (M≤2.2) → 0.20 (M≥3.0)."""
    if M <= J58_BLEED_M0:
        return 0.0
    if M >= J58_BLEED_M1:
        return J58_BLEED_MAX
    return J58_BLEED_MAX * (M - J58_BLEED_M0) / (J58_BLEED_M1 - J58_BLEED_M0)


def pure_turbojet_point(M, h):
    r = core_cycle(M, h, OPR_DES, T03_LIM, TIT, T_AB, ab=(M >= AB_ON_M), kind="turbojet")
    r["engine"] = "pure_turbojet_AB"
    return r


def coaxial_point(M, h):
    a = alpha_schedule(M)
    cap = T_AB + T_AB_COAX_GAIN * (a / ALPHA_MAX)
    r = core_cycle(M, h, OPR_DES, T03_LIM, TIT, cap, ab=(M >= AB_ON_M), kind="coaxial", frac=a)
    r["engine"] = "coaxial_turboramjet"
    return r


def bleed_point(M, h):
    b = bleed_schedule(M)
    r = core_cycle(M, h, J58_OPR, J58_T03_LIM, J58_TIT, J58_T_AB, ab=True, kind="bleed", frac=b,
                   n_stage=J58_N_STAGE, n_bleed=J58_N_BLEED)
    if M > J58_M_MAX + 1e-9:
        r["valid"] = 0
    r["engine"] = "bleed_bypass_J58"
    return r


# ------------------------------------------------------------------ 램제트 (5·6장)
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


def ramjet_point(M, h):
    T1, p1, rho1, a1 = isa(h)
    V0 = M * a1
    Tt2 = T1 * (1.0 + 0.5 * (GAMMA_C - 1.0) * M * M)
    pi_d = intake_recovery(M)
    pt2 = p1 * (1.0 + 0.5 * (GAMMA_C - 1.0) * M * M) ** (GAMMA_C / (GAMMA_C - 1.0)) * pi_d
    mc = RAM_MC
    ramp = max(0.05, min(1.0, (M - 1.5) / 1.5)) ** 0.8
    eta_b = ETA_B_RAM * ramp
    T0r_in = rayleigh_T0_ratio(mc, GAMMA_RAM)
    Tt3_choke = Tt2 / T0r_in
    f_stoich = CH2_F_STOICH
    dT_cap = T_CAP_RAM - Tt2
    dT_st = f_stoich * eta_b * H_PR / ((1.0 + f_stoich) * CP_RAM)
    dT = min(dT_st, dT_cap, Tt3_choke - Tt2)
    valid = 1
    choked = 0
    if dT <= 0:
        f = 0.0
        Tt3 = Tt2
        valid = 0
    else:
        q = CP_RAM * dT
        f = q / (eta_b * H_PR - q)
        Tt3 = Tt2 + f * eta_b * H_PR / ((1.0 + f) * CP_RAM)
        if abs(dT - (Tt3_choke - Tt2)) < 1e-6 and dT_cap > (Tt3_choke - Tt2) and dT_st >= (Tt3_choke - Tt2):
            choked = 1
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
    if M < RAM_M_MIN or M > RAM_M_MAX or F <= 0:
        valid = 0
    return dict(M=M, h_km=h / 1000.0, T02=Tt2, p02=pt2, OPR=float("nan"), OPR_max=float("nan"),
                T03=float("nan"), p03=pt3, T04=float("nan"), T05=float("nan"), p05=float("nan"),
                T_b=Tt2, p_b=pt2, T06=Tt2, p06=pt2, T07=Tt3, p07=pt3, f_c=float("nan"), f_ab=f,
                f_total=f, frac=1.0, Ve=Ve, V0=V0, F=F, Isp=Isp, TSFC=TSFC, valid=valid,
                S=1.0, engine="ramjet", choked=choked, Mc=mc, phi=f / f_stoich)


# ------------------------------------------------------------------ 스윕 CSV
SWEEP_FIELDS = ["engine", "mach", "altitude_km", "alpha_bypass", "bleed", "OPR", "OPR_max",
                "T02_K", "T03_K", "T04_K", "T05_K", "T06_K", "T07_K", "f_core", "f_ab", "f_total",
                "Ve_mps", "V0_mps", "F_per_mdot_N_s_kg", "Isp_s", "TSFC_kg_per_N_h", "valid", "note"]


def fmt(v, nd):
    if v is None or (isinstance(v, float) and (v != v)):
        return ""
    return ("%." + str(nd) + "f") % v


def sweep_row(r, note=""):
    frac = r.get("frac", 0.0)
    is_bleed = r["engine"] == "bleed_bypass_J58"
    return [r["engine"], "%.2f" % r["M"], "%.1f" % r["h_km"],
            fmt(frac, 4) if r["engine"] != "ramjet" else "",
            fmt(frac, 4) if is_bleed else "",
            fmt(r["OPR"], 3), fmt(r["OPR_max"], 3), fmt(r["T02"], 1), fmt(r["T03"], 1),
            fmt(r["T04"], 1), fmt(r["T05"], 1), fmt(r["T06"], 1), fmt(r["T07"], 1),
            fmt(r["f_c"], 5), fmt(r["f_ab"], 5), fmt(r["f_total"], 5), fmt(r["Ve"], 1),
            fmt(r["V0"], 1), fmt(r["F"], 2), fmt(r["Isp"], 1), fmt(r["TSFC"], 5),
            str(r["valid"]), note]


def run_sweep():
    rows = []
    M_list = [round(0.1 * i, 2) for i in range(0, 41)]     # 0.0 ~ 4.0
    for M in M_list:
        h = corridor_alt_km(M) * 1000.0
        for fn in (pure_turbojet_point, coaxial_point, bleed_point):
            r = fn(M, h)
            note = ""
            if r["engine"] == "bleed_bypass_J58" and M > J58_M_MAX + 1e-9:
                note = "설계 영역 밖(M>3.2) — 참고값"
            if r["engine"] == "pure_turbojet_AB" and M < AB_ON_M:
                note = "드라이(AB OFF)"
            if r["engine"] == "coaxial_turboramjet" and M < AB_ON_M:
                note = "드라이(AB OFF)"
            rows.append(sweep_row(r, note))
        r = ramjet_point(M, h)
        note = ""
        if M < RAM_M_MIN:
            note = "M<2.0 — 램 압축 부족(무효)"
        elif r.get("choked"):
            note = "레이리 열적 폐색(choked) — dT 가 Tt3_choke 에 걸림"
        rows.append(sweep_row(r, note))
    return rows


# ------------------------------------------------------------------ 예제 1·2·3
def example1():
    """예제 1 — 고도 18 km, M 2.8: T02 와 T03 1,100 K 한계를 만족하는 OPR_max."""
    T1, p1, rho1, a1 = isa(18000.0)
    M = 2.8
    T02 = T1 * (1.0 + 0.2 * M * M)
    opr = opr_max_of(T02, T03_LIM)
    T03 = T02 * (1.0 + (opr ** ((GAMMA_C - 1.0) / GAMMA_C) - 1.0) / ETA_C)
    return dict(h_km=18.0, M=M, T_inf=T1, T02=T02, OPR_max=opr, T03_check=T03)


def example2(alpha=0.45, T05=1150.0, T02=487.5, T07_base=2200.0, T07_cap=2350.0):
    """예제 2 — M 2.5, α 0.45: 코어(T05 1,150 K)와 덕트(T02 487.5 K) 혼합 T06, AB 연료공기비 f_ab."""
    cp_mix = (1.0 - alpha) * CP_H + alpha * CP_C
    T06 = ((1.0 - alpha) * CP_H * T05 + alpha * CP_C * T02) / cp_mix
    f_ab_base = cp_mix * (T07_base - T06) / (ETA_B * H_PR)
    f_ab_cap = cp_mix * (T07_cap - T06) / (ETA_B * H_PR)
    return dict(alpha=alpha, T05=T05, T02=T02, cp_mix=cp_mix, T06=T06,
                T07_base=T07_base, f_ab_base=f_ab_base,
                T07_cap=T07_cap, f_ab_cap=f_ab_cap)


def example3():
    """예제 3 — M 3.2 (19.4 km): J58형 엔진의 블리드 바이패스 모드(b 0.20) vs 순수 터보제트 모드(b 0)."""
    M = 3.2
    h = corridor_alt_km(M) * 1000.0
    out = {}
    for key, b in (("pure", 0.0), ("bleed", J58_BLEED_MAX)):
        r = core_cycle(M, h, J58_OPR, J58_T03_LIM, J58_TIT, J58_T_AB, ab=True, kind="bleed", frac=b,
                       n_stage=J58_N_STAGE, n_bleed=J58_N_BLEED)
        out[key] = r
    return out


def print_examples():
    e1 = example1()
    print("\n== 예제 1 — 고도 18 km (T∞ %.2f K) · M 2.8 ==" % e1["T_inf"])
    print("  T02 = %.2f K" % e1["T02"])
    print("  OPR_max = [1 + (T03,max/T02 − 1)·η_c]^{γ/(γ−1)} = %.4f" % e1["OPR_max"])
    print("  검산 T03(OPR_max) = %.2f K (한계 1,100 K)" % e1["T03_check"])

    e2 = example2()
    print("\n== 예제 2 — M 2.5 · α 0.45 · T05 1,150 K · T02 487.5 K ==")
    print("  c_p,mix = (1−α)c_p,h + α c_p,c = %.2f J/(kg·K)" % e2["cp_mix"])
    print("  T06 = %.2f K" % e2["T06"])
    print("  f_ab (T07 2,200 K) = %.5f" % e2["f_ab_base"])
    print("  T07,cap(α 0.45) = 2,200 + 200×(0.45/0.60) = %.1f K → f_ab = %.5f" % (e2["T07_cap"], e2["f_ab_cap"]))

    e3 = example3()
    print("\n== 예제 3 — M 3.2 · %.1f km: J58형 블리드 바이패스(b 0.20) vs 순수 터보제트 모드(b 0) ==" % e3["pure"]["h_km"])
    for key, lab in (("pure", "순수 터보제트 모드(b=0)  "), ("bleed", "블리드 바이패스 모드(b=0.20)")):
        r = e3[key]
        print("  %s OPR %.3f · T02 %.1f · T03 %.1f · T05 %.1f · T_b %.1f · T06 %.1f K · T07 %.0f K" % (
            lab, r["OPR"], r["T02"], r["T03"], r["T05"], r["T_b"], r["T06"], r["T07"]))
        print("      f_c %.5f · f_ab %.5f · f_total %.5f · Ve %.1f m/s · V0 %.1f m/s" % (
            r["f_c"], r["f_ab"], r["f_total"], r["Ve"], r["V0"]))
        print("      F/ṁ0 %.2f N/(kg/s) · Isp %.1f s · TSFC %.5f kg/(N·h) = %.2f g/(N·h)" % (
            r["F"], r["Isp"], r["TSFC"], r["TSFC"] * 1000.0))
    dF = (e3["bleed"]["F"] / e3["pure"]["F"] - 1.0) * 100.0
    dI = (e3["bleed"]["Isp"] / e3["pure"]["Isp"] - 1.0) * 100.0
    dT = (e3["bleed"]["TSFC"] / e3["pure"]["TSFC"] - 1.0) * 100.0
    print("  차이: F %+.2f %% · Isp %+.2f %% · TSFC %+.2f %%" % (dF, dI, dT))


# ------------------------------------------------------------------ ★ 실현형 챌린지(챌린지 2)
def ch2_area(mdot, Tt, pt, Mach, gamma=CH2_GAMMA, Rg=CH2_R_AIR):
    """연속 방정식 A = ṁ/(ρV) — 정온도·전압력·마하수로 단면적 [m²] 추정."""
    if mdot <= 0 or pt <= 0:
        return 0.0
    T = Tt / (1.0 + 0.5 * (gamma - 1.0) * Mach * Mach)
    p = pt / (1.0 + 0.5 * (gamma - 1.0) * Mach * Mach) ** (gamma / (gamma - 1.0))
    rho = p / (Rg * T)
    a = math.sqrt(gamma * Rg * T)
    return mdot / (rho * Mach * a)


def ch2_cd(M):
    """aero_db_v0.2 α 2° C_D — 표 사이 선형 보간 (M ≤ 5 는 v0.1 스케일)."""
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
    """q = 30 kPa 등동압 통로의 고도 [m]: p = 2q/(γM²) → p_to_h."""
    p_req = 2.0 * CH2_Q_CORR / (CH2_GAMMA * M * M)
    return p_to_h_ch2(p_req)


def ch2_engine(M, h, mode="baseline", Tt7_ab=CH2_TT7_AB):
    """★ 챌린지 2 엔진 1점 — p21-ch10 식 10-2 와 같은 상수 + (파생) 가변 π_c · J58형 블리드.

    mode = 'baseline' : p21 기준선 그대로 — AB 터보젯 코어(π_c 5.0 고정) + 하단 덕트 바이패스 + 공용 AB
    mode = 'vsv'      : 파생 ① 가변 IGV/VSV 로 π_c(M) = min(5.0, OPR_max(T_t3 973 K)) 만 (블리드 없음)
    mode = 'bleed'    : 파생 ② 가변 π_c(M) + J58형 4단 블리드 b(M)(2.0→2.8 에서 0→0.20) → M 3.2 연장
    """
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
    b = 0.0
    if mode in ("bleed", "vsv"):
        pass
    if mode == "bleed":
        if M <= CH2_BLEED_M0:
            b = 0.0
        elif M >= CH2_BLEED_M1:
            b = 0.20
        else:
            b = 0.20 * (M - CH2_BLEED_M0) / (CH2_BLEED_M1 - CH2_BLEED_M0)

    Tt3 = Tt2 * (1.0 + (pi_c ** ((CH2_GAMMA - 1.0) / CH2_GAMMA) - 1.0) / CH2_ETA_C)
    if mode == "bleed" and b > 0:
        pi_4 = pi_c ** (float(CH2_N_BLEED) / float(CH2_N_STAGE))
        T_b = Tt2 * (1.0 + (pi_4 ** ((CH2_GAMMA - 1.0) / CH2_GAMMA) - 1.0) / CH2_ETA_C)
        pt_b = pi_4 * pt2
        w_c = (1.0 - b) * CH2_CP * (Tt3 - Tt2) + b * CH2_CP * (T_b - Tt2)
    else:
        T_b = Tt2
        pt_b = pt2
        w_c = CH2_CP * (Tt3 - Tt2)
    Tt5 = CH2_TT4 - w_c / max(CH2_ETA_M * (1.0 - b) * 1.0 * CH2_CP, 1e-9)
    pit = (1.0 - (CH2_TT4 - Tt5) / (CH2_ETA_T * CH2_TT4)) ** (-CH2_GAMMA / (CH2_GAMMA - 1.0))
    pt5 = CH2_PI_BCC * pi_c / pit * pt2
    fc = CH2_CP * (CH2_TT4 - Tt3) / (H_PR * CH2_ETA_B_CORE)
    m_ex = mdot_core * (1.0 - b) * (1.0 + fc)
    m_bl = mdot_core * b
    mmix = m_ex + m_bl + m_byp
    if mode == "bleed" and b > 0:
        Tt6 = (m_ex * Tt5 + m_bl * T_b + m_byp * Tt2) / mmix
        pt6 = (m_ex * pt5 + m_bl * pt_b + m_byp * CH2_PI_BYP * pt2) / mmix
    else:
        Tt6 = (m_ex * Tt5 + m_byp * Tt2) / mmix
        pt6 = (m_ex * pt5 + m_byp * CH2_PI_BYP * pt2) / mmix
    Tt7 = Tt6 + 1.0 * (Tt7_ab - Tt6)
    f = CH2_CP * (Tt7 - Tt6) / (H_PR * CH2_ETA_B)
    pt7 = CH2_PI_AB * pt6
    npr = max(pt7 / max(p1, 1e-6), 1.0001)
    Te = Tt7 / npr ** ((CH2_GAMMA - 1.0) / CH2_GAMMA)
    Ve = math.sqrt(max(0.0, 2.0 * CH2_CP * (Tt7 - Te) * CH2_ETA_N))
    F = mmix * (1.0 + f) * Ve - mdot_tot * V0
    ff = mdot_core * (1.0 - b) * fc + mmix * f
    Isp = F / (ff * G0) if ff > 0 else float("nan")
    TSFC = ff * 3600.0 / F if F > 0 else float("nan")
    Fpm = F / mdot_tot if mdot_tot > 0 else float("nan")
    q = 0.5 * rho1 * V0 * V0
    D = q * CH2_S_REF * ch2_cd(M)
    valid = 1
    if V0 < 20.0 or F <= 0:
        valid = 0
    return dict(mode=mode, M=M, h_km=h / 1000.0, Tt2=Tt2, pt2=pt2, pi_c=pi_c, pi_c_max=opr_max, Tt3=Tt3,
                b=b, alpha=alpha, mdot_tot=mdot_tot, mdot_core=mdot_core, mdot_byp=m_byp, T_b=T_b,
                Tt5=Tt5, pt5=pt5, Tt6=Tt6, pt6=pt6, Tt7=Tt7, pt7=pt7, fc=fc, f_ab=f, ff=ff,
                Ve=Ve, V0=V0, F=F, Fpm=Fpm, Isp=Isp, TSFC=TSFC, q=q, D=D, margin=F - D, valid=valid)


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
    valid = 1 if (Tt7 > Tt2 + 1.0 and F > 0) else 0
    return dict(mode="ch2_dmrj", M=M, h_km=h / 1000.0, Tt2=Tt2, pt2=pt2, pi_c=float("nan"),
                pi_c_max=float("nan"), Tt3=float("nan"), b=0.0, alpha=1.0, mdot_tot=mdot,
                mdot_core=0.0, mdot_byp=mdot, T_b=Tt2, Tt5=float("nan"), pt5=float("nan"),
                Tt6=Tt2, pt6=pt2, Tt7=Tt7, pt7=pt7, fc=0.0, f_ab=f, ff=ff, Ve=Ve, V0=V0, F=F,
                Fpm=F / mdot, Isp=F / (ff * G0) if ff > 0 else float("nan"),
                TSFC=ff * 3600.0 / F if F > 0 else float("nan"), q=q, D=D, margin=F - D, valid=valid)


def ch2_throat_area(mdot_exit, Tt7, pt7, gamma=CH2_GAMMA, Rg=CH2_R_AIR):
    """초크 노즐 목 면적 A* [m²] — ṁ = A p_t/√T_t · √(γ/R) · (2/(γ+1))^{(γ+1)/(2(γ−1))}."""
    k = math.sqrt(gamma / Rg) * (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    return mdot_exit * math.sqrt(Tt7) / (pt7 * k)


CH2_FIELDS = ["mode", "mach", "altitude_km", "Tt2_K", "pt2_kPa", "pi_c", "pi_c_max_973K", "Tt3_K",
              "bleed_b", "alpha_bypass", "mdot_total_kgs", "mdot_core_kgs", "mdot_bypass_kgs",
              "T_b_K", "Tt5_K", "Tt6_K", "Tt7_K", "pt7_kPa", "f_core", "f_ab", "f_total",
              "Ve_mps", "V0_mps", "F_N", "F_per_mdot_N_s_kg", "Isp_s", "TSFC_kg_per_N_h",
              "q_kPa", "D_N", "margin_F_minus_D_N", "valid", "note"]


def ch2_row(r, note=""):
    return [r["mode"], "%.2f" % r["M"], "%.2f" % r["h_km"], fmt(r.get("Tt2"), 1),
            fmt(r.get("pt2", float("nan")) / 1000.0, 1), fmt(r.get("pi_c"), 3), fmt(r.get("pi_c_max"), 3),
            fmt(r.get("Tt3"), 1), fmt(r.get("b"), 3), fmt(r.get("alpha"), 4),
            fmt(r.get("mdot_tot"), 2), fmt(r.get("mdot_core"), 2), fmt(r.get("mdot_byp"), 2),
            fmt(r.get("T_b"), 1), fmt(r.get("Tt5"), 1), fmt(r.get("Tt6"), 1), fmt(r.get("Tt7"), 1),
            fmt(r.get("pt7"), 0) if False else fmt((r.get("pt7", float("nan")) / 1000.0), 1),
            fmt(r.get("fc"), 5), fmt(r.get("f_ab"), 5), fmt(r.get("ff"), 5), fmt(r.get("Ve"), 1),
            fmt(r.get("V0"), 1), fmt(r.get("F"), 1), fmt(r.get("Fpm"), 1), fmt(r.get("Isp"), 1),
            fmt(r.get("TSFC"), 5), fmt(r.get("q") / 1000.0, 1), fmt(r.get("D"), 1),
            fmt(r.get("margin"), 1), str(r.get("valid")), note]


def run_ch2_sweep():
    rows = []
    # ① 터보 통로 15점 (p21-ch10 표 5-1a) — 기준선(p21 그대로) · 파생 가변 π_c(vsv) · 파생 블리드
    for M, hkm in CH2_TURBO_PTS:
        h = hkm * 1000.0
        for mode in ("baseline", "vsv", "bleed"):
            r = ch2_engine(M, h, mode)
            note = "p21 터보 통로 15점"
            if mode == "baseline":
                note += " · 기준선(π_c 5.0 · 블리드 없음)"
            elif mode == "vsv":
                note += " · 파생 ① 가변 π_c (M<2.8 에서는 기준선과 같음)"
            else:
                note += (" · 파생 ② 블리드 닫힘(b=0 → 기준선과 같음)" if M < CH2_BLEED_M0
                         else " · 파생 ② 가변 π_c + J58형 블리드 b(M)")
            if r["Tt3"] > CH2_TT3_LIM + 0.5:
                r["valid"] = 0
                note += " · T_t3 > 973 K (한계 초과)"
            rows.append(ch2_row(r, note))
    # ② q 30 kPa 통로(확장) M 2.5 → 3.5 (0.1 간격) — 기준선 · vsv · bleed · DMRJ
    M = 2.5
    while M <= 3.5 + 1e-9:
        h = ch2_q30_alt(M)
        for mode in ("baseline", "vsv", "bleed"):
            r = ch2_engine(M, h, mode)
            if mode == "baseline":
                note = "q 30 kPa 통로 · 기준선 π_c 5.0 고정"
            elif mode == "vsv":
                note = "q 30 kPa 통로 · 파생 ① 가변 π_c (T_t3 ≤ 973 K)"
            else:
                note = "q 30 kPa 통로 · 파생 ② 가변 π_c + 블리드 b(M)"
            if r["Tt3"] > CH2_TT3_LIM + 0.5:
                r["valid"] = 0
                note += " · T_t3 > 973 K (한계 초과)"
            rows.append(ch2_row(r, note))
        rd = ch2_dmrj(M, h)
        rows.append(ch2_row(rd, "p21 식 10-3 DMRJ (q 30 kPa · T_t7 2,500 K)"))
        M = round(M + 0.1, 2)
    return rows


def ch2_design_stations():
    """파생 설계 — 대표 3점의 스테이션별 치수·유량 추정 (본문 7절 표 8-11용)."""
    pts = [("M 1.10 · 9.5 km (최대 유량)", 1.10, 9500.0), ("M 2.50 · 19.0 km (DMRJ 인계)", 2.50, 19000.0),
           ("M 3.20 · 21.7 km (q 30 kPa · 파생 연장)", 3.20, ch2_q30_alt(3.2))]
    out = []
    for label, M, h in pts:
        r = ch2_engine(M, h, "bleed")
        T1, p1, rho1, a1 = isa_ch2(h)
        # 가정한 각 단면 마하수 (파생 설계 추정)
        M2, M3, M4, M5, M6, M13 = 0.55, 0.35, 0.30, 0.45, 0.35, 0.60
        pt3 = r["pi_c"] * r["pt2"]
        pt4 = CH2_PI_BCC * pt3
        pt5 = r["pt5"]
        pt6 = r["pt6"]
        pt7 = r["pt7"]
        m_c = r["mdot_core"] * (1.0 - r["b"])
        m_b = r["mdot_core"] * r["b"]
        m_exit = r["mdot_tot"] + r["mdot_core"] * (1.0 - r["b"]) * r["fc"] + r["mdot_core"] * r["fc"] * 0.0 + \
            (r["mdot_tot"] * r["f_ab"])
        A2 = ch2_area(r["mdot_core"], r["Tt2"], r["pt2"], M2)
        A3 = ch2_area(m_c, r["Tt3"], pt3, M3)
        A4 = ch2_area(m_c * (1.0 + r["fc"]), CH2_TT4, pt4, M4)
        A5 = ch2_area(m_c * (1.0 + r["fc"]) + m_b, r["Tt6"], pt5, M5)
        A6 = ch2_area(r["mdot_tot"] + r["mdot_core"] * (1.0 - r["b"]) * r["fc"], r["Tt6"], pt6, M6)
        A7 = ch2_area(m_exit, r["Tt7"], pt7, 0.40)
        A13 = ch2_area(r["mdot_byp"], r["Tt2"], CH2_PI_BYP * r["pt2"], M13)
        Astar = ch2_throat_area(m_exit, r["Tt7"], r["pt7"])
        out.append(dict(label=label, M=M, h_km=h / 1000.0, r=r, A2=A2, A3=A3, A4=A4, A5=A5,
                        A6=A6, A7=A7, A8=Astar, A13=A13, m_c=m_c, m_b=m_b, m_exit=m_exit))
    return out


def print_ch2():
    d = ch2_design_stations()
    print("\n== ★ 챌린지 2 파생 설계 — 대표 3점 스테이션 추정 ==")
    for s in d:
        r = s["r"]
        print("  [%s] M %.2f · %.1f km · ṁ %.2f kg/s (코어 %.2f · 바이패스 %.2f · 블리드 %.2f, α %.4f) · π_c %.3f" % (
            s["label"], s["M"], s["h_km"], r["mdot_tot"], r["mdot_core"], r["mdot_byp"], s["m_b"], r["alpha"], r["pi_c"]))
        print("      T_t2 %.1f · T_t3 %.1f · T_t4 %.0f · T_t5 %.1f · T_b %.1f · T_t6 %.1f · T_t7 %.0f K" % (
            r["Tt2"], r["Tt3"], CH2_TT4, r["Tt5"], r["T_b"], r["Tt6"], r["Tt7"]))
        print("      p_t2 %.1f · p_t6 %.1f · p_t7 %.1f kPa · F %.0f N · F/ṁ0 %.1f · Isp %.0f s · TSFC %.4f kg/(N·h) · Ve %.0f m/s" % (
            r["pt2"] / 1000.0, r["pt6"] / 1000.0, r["pt7"] / 1000.0, r["F"], r["Fpm"], r["Isp"], r["TSFC"], r["Ve"]))
        print("      q %.1f kPa · D %.0f N · F−D %+.0f N · ṁ_exit %.2f kg/s · 초크 목 A* %.4f m²" % (
            r["q"] / 1000.0, r["D"], r["margin"], s["m_exit"], s["A8"]))
        print("      A2 %.4f · A3 %.4f · A4 %.4f · A5 %.4f · A6 %.4f · A7 %.4f · A13 %.4f m²" % (
            s["A2"], s["A3"], s["A4"], s["A5"], s["A6"], s["A7"], s["A13"]))

    print("\n== ★ 챌린지 2 — p21 기준선 검산 (M 0.30 / 1.10 / 2.50, 기준선 그대로) ==")
    for M, h in ((0.30, 2000.0), (1.10, 9500.0), (2.50, 19000.0)):
        r = ch2_engine(M, h, "baseline")
        print("  M %.2f · %.1f km: ṁ %.2f · F %.1f N · T_t3 %.1f K · F/ṁ0 %.1f · Isp %.0f s · TSFC %.4f" % (
            M, h / 1000.0, r["mdot_tot"], r["F"], r["Tt3"], r["Fpm"], r["Isp"], r["TSFC"]))
    print("  (p21-ch10: F 2,955.5 · 11,450.7 · 7,328.9 N · T_t3 843.2 K · ṁ 19.88 · 10.38 kg/s · Isp 535 / 1,430 / 2,000 s)")

    print("\n== ★ 챌린지 2 — q 30 kPa 통로 M 2.5 → 3.5: 기준선 · 파생 VSV · 파생 블리드 · DMRJ ==")
    print("  %5s %5s | %5s %6s %6s %6s %8s | %5s %6s %6s %8s | %5s %6s %6s %8s | %6s %6s" % (
        "M", "h_km", "πc", "Tt3", "F", "Isp", "F-D", "πc", "Tt3", "F", "F-D", "πc", "Tt3", "F", "F-D", "DMRJ_F", "DMRJ_F-D"))
    M = 2.5
    while M <= 3.5 + 1e-9:
        h = ch2_q30_alt(M)
        rb = ch2_engine(M, h, "baseline")
        rv = ch2_engine(M, h, "vsv")
        rl = ch2_engine(M, h, "bleed")
        rd = ch2_dmrj(M, h)
        print("  %5.2f %5.2f | %5.2f %6.0f %6.0f %6.0f %+8.0f | %5.2f %6.0f %6.0f %+8.0f | %5.2f %6.0f %6.0f %+8.0f | %6.0f %+6.0f" % (
            M, h / 1000.0, rb["pi_c"], rb["Tt3"], rb["F"], rb["Isp"], rb["margin"],
            rv["pi_c"], rv["Tt3"], rv["F"], rv["margin"],
            rl["pi_c"], rl["Tt3"], rl["F"], rl["margin"], rd["F"], rd["margin"]))
        M = round(M + 0.1, 2)
    # 파생 검산 — T_t3 973 K 도달 마하 · JP-7 자발화 555 K 도달 마하 · 초크 목 면적
    lo, hi = 2.5, 3.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if ch2_engine(mid, ch2_q30_alt(mid), "baseline")["Tt3"] < CH2_TT3_LIM:
            lo = mid
        else:
            hi = mid
    M_t3 = 0.5 * (lo + hi)
    h_t3 = ch2_q30_alt(M_t3)
    T0_t3 = isa_ch2(h_t3)[0] * (1.0 + 0.2 * M_t3 * M_t3)
    lo, hi = 2.0, 3.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        hh = ch2_q30_alt(mid)
        if isa_ch2(hh)[0] * (1.0 + 0.2 * mid * mid) < 555.0:
            lo = mid
        else:
            hi = mid
    M_ig = 0.5 * (lo + hi)
    print("  [검산] 기준선 π_c 5.0 고정 · T_t3 = 973 K 도달: M %.3f · %.2f km · T0 %.1f K (JP-7 자발화 555 K 교차 M %.3f)" % (M_t3, h_t3 / 1000.0, T0_t3, M_ig))
    print("  [검산] 초크 목 면적 A* — M 0.30 %.4f · M 1.10 %.4f · M 1.35 %.4f · M 2.50 %.4f · M 3.20 %.4f m² (OML v0.2 SERN 출구 0.0674 m²)" % tuple(
        ch2_throat_area(*[(lambda r: (r["mdot_tot"] + r["mdot_core"] * (1 - r["b"]) * r["fc"] + r["mdot_tot"] * r["f_ab"], r["Tt7"], r["pt7"]))(ch2_engine(M, h, "bleed"))][0]) for M, h in (
            (0.30, 2000.0), (1.10, 9500.0), (1.35, 11800.0), (2.50, 19000.0), (3.20, ch2_q30_alt(3.20)))))
    print("  (기준선 π_c 5.0 고정은 T_t3 973 K 한계를 M 2.8~2.9 사이에서 넘는다 — 파생 VSV 는 π_c 를 낮춰 M 3.5 까지 유지)")
    h32 = ch2_q30_alt(3.2)
    rv32 = ch2_engine(3.2, h32, "vsv")
    rl32 = ch2_engine(3.2, h32, "bleed")
    print("  (파생 블리드(b 0.20)·M 3.2: VSV 대비 F %+.2f %%·Isp %+.2f %% — 사이클 이득은 작지만 T_t5 %.1f→%.1f K(−%.0f K) · T_t6 %.1f→%.1f K · 블리드 공기 T_b %.0f K → 애프터버너·터빈 열부하 저감)" % (
        (rl32["F"] / rv32["F"] - 1.0) * 100.0, (rl32["Isp"] / rv32["Isp"] - 1.0) * 100.0,
        rv32["Tt5"], rl32["Tt5"], rv32["Tt5"] - rl32["Tt5"], rv32["Tt6"], rl32["Tt6"], rl32["T_b"]))


# ------------------------------------------------------------------ main
def main():
    here = os.path.dirname(os.path.abspath(__file__))
    rows = run_sweep()
    out1 = os.path.join(here, "turboramjet_1d_sweep.csv")
    with open(out1, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(SWEEP_FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out1, len(rows)))

    rows2 = run_ch2_sweep()
    out2 = os.path.join(here, "turboramjet_ch2_sweep.csv")
    with open(out2, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(CH2_FIELDS)
        w.writerows(rows2)
    print("저장: %s (%d행)" % (out2, len(rows2)))

    print("\n== 네 엔진 대표점 (F/ṁ0 N/(kg/s) · Isp s · TSFC g/(N·h)) ==")
    print("%5s %5s | %-22s %8s %6s %6s | %-18s %8s %6s %6s | %-16s %8s %6s %6s | %-8s %8s %6s %6s" % (
        "M", "h_km", "pure TJ", "F/mdot", "Isp", "TSFC", "coaxial", "F/mdot", "Isp", "TSFC",
        "bleed J58", "F/mdot", "Isp", "TSFC", "ramjet", "F/mdot", "Isp", "TSFC"))
    for M in (0.0, 0.3, 0.6, 0.8, 0.9, 1.2, 1.5, 1.8, 2.0, 2.2, 2.5, 2.8, 3.0, 3.2, 3.5, 4.0):
        h = corridor_alt_km(M) * 1000.0
        rs = [pure_turbojet_point(M, h), coaxial_point(M, h), bleed_point(M, h), ramjet_point(M, h)]
        cells = []
        for r in rs:
            ok = r["valid"] and r["Isp"] == r["Isp"] and r["F"] > 0
            cells += [("%.1f" % r["F"]) if ok else "-", ("%.0f" % r["Isp"]) if ok else "-",
                      ("%.1f" % (r["TSFC"] * 1000.0)) if (ok and r["TSFC"] == r["TSFC"]) else "-"]
        print("%5.2f %5.1f | %-22s %8s %6s %6s | %-18s %8s %6s %6s | %-16s %8s %6s %6s | %-8s %8s %6s %6s" % (
            M, corridor_alt_km(M), "", *cells[:3], "", *cells[3:6], "", *cells[6:9], "", *cells[9:12]))

    print_examples()
    print_ch2()
    print("\n완료.")


if __name__ == "__main__":
    main()
