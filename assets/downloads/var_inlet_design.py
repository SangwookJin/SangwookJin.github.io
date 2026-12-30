#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
var_inlet_design.py — ★ 축소형 vs 실현형 비교 3장: 챌린지 1·2 복합사이클 가변 흡입구 설계 스윕
================================================================================================

★ 축소형 vs 실현형 비교 3장 「3장. 챌린지 1·2 복합사이클 가변 흡입구 & 가변 메커니즘 상세 설계」
(p21-ch18.html)의 계산 스크립트. 표준 라이브러리(math, csv, os)만으로 동작한다.

실행:  python3 var_inlet_design.py
출력:  var_inlet_sweep.csv — 챌린지 1 (M 0.3→5.2) + 챌린지 2 (M 0.3→7.0), 0.1 간격 (118행)
       그리고 예제 1~3의 손계산 검산 값을 콘솔에 찍는다.

기준선(baseline) — 앞선 장에서 확인된 값 [확인됨]
-------------------------------------------------
  챌린지 1 (축소형, 35.0 kg · L 2.40 m · S_ref 0.30 m²)
    · 2D 배면 흡입구: 폭 80 mm · 립 높이 h_lip 43.5 mm · 램프 L_r 189 mm · θ 8° (설계 M 4.0)
    · A_cap 34.8 cm² (M 4.0 · 18 km · 0.5 kg/s) · 립 면 A_lip = 80 × 43.5 = 34.8 cm² (기준선은 A_cap=립 면)
    · 충격선–립 체결: L_r(cosθ·tanβ − sinθ) = h_lip → M 4.0에서 β 20.47°
    · 운용: M 0.3(1.8 km) → M 1.0(18.0 km) → 로켓 580 N × 19 s → M 2.125 → DMRJ M 2.5(22.4 km) → M 5.124(32.5 km)
  챌린지 2 (실현형, 503.8 kg · L 4.463 m · S_ref 1.0375 m²)
    · 배면 2D 흡입구: 폭 330 mm · 립 330 × 210 mm (A_lip 0.0693 m²) · 램프 x 0.85→1.75 m (0.90 m) · θ 8°
    · A_cap 0.1437 m² · A_core 0.0218 m² (상단 터보 66 mm) · α = 1 − A_core/A_cap = 84.85 %
    · 운용: 터보 M 0.30→2.50 (2.0→19.0 km) · DMRJ q 30 kPa 통로 M 2.50→6.00 (18.6→29.9 km) · M 6+ 로켓(폐쇄)

이 스크립트가 새로 정한 것 [파생 설계 추정]
------------------------------------------
  챌린지 1 — 2단 가변 램프 (δ1, δ2) · 고정 립 · 무릎 x1 = 0.45·X_L
      δ1(M): 첫 충격파가 립에 닿는 조건 (β1 = β_lip = 20.45° 고정)에서 θ–β–M 역풀이
      δ2(M): 무릎에서 난 둘째 충격파도 립에 닿는 조건 (고정 립·고정 무릎)
      M < 3.2: 램프 수납(θ=0) · 스필/보조 문 운용 (충격선–립 체결 불가 구간)
  챌린지 2 — 3단 가변 램프 (θ1, θ2, θ3; Oswatitsch 등압비 분배) + 회전 카울 립 + 가변 목
      총 회전각 θ_tot(M)은 외부 압축비 σ = A_cap/(η_cap·A_lip) = 2.183 을 만족하도록 푼다
      → 립 마하 M_lip · 충격선–립 체결 시 립 높이 Z_L(M) = X_L·tanβ1 (회전 카울 립 행정)
      → 임계 목(목 마하 1.10) 면적 A_th(M) · 내수축비 ICR = A_lip/A_th
      M ≤ 2.5: 램프 수납 · 스플리터 열림(코어) · π_d = MIL-E-5007D (터보 통로)
      M > 6.0: 폐쇄 도어 닫힘 (로켓 통로 · 흡입구 보호) — 개방 성능은 참고값(ref)만 계산

식 번호는 본문의 수식 카드와 같다.
  식 1  θ–β–M 와 경사충격파 뒤 상태
  식 2  Kantrowitz 시동 한계 ICR_K(M) · 등엔트로피 한계 ICR_isen(M)
  식 3  MIL-E-5007D 전압력 회복률
  식 4  램프 공력 하중 · 힌지 모멘트
  식 5  열팽창 ΔL = α·L·ΔT
  식 6  블리드/바이패스 질량유량과 오리피스 면적
"""

import math
import csv
import os

GAMMA = 1.4
R_AIR = 287.05
G0 = 9.80665
D2R = math.pi / 180.0

# =============================================================================================
# 0. 표준 대기 USSA1976 (0–84.852 km, 8층) — 앞선 장과 같은 식
# =============================================================================================
_LAYERS = [  # (h_bottom [m], T_bottom [K], lapse [K/m], p_bottom [Pa])
    (0.0, 288.15, -0.0065, 101325.0),
    (11000.0, 216.65, 0.0, 22632.0),
    (20000.0, 216.65, 0.0010, 5474.9),
    (32000.0, 228.65, 0.0028, 868.02),
    (47000.0, 270.65, 0.0, 110.91),
    (51000.0, 270.65, -0.0028, 66.939),
    (71000.0, 214.65, -0.0020, 3.9564),
    (84852.0, 186.95, 0.0, 0.3734),
]


def atmos(h_m):
    """USSA1976 기하 고도 h_m [m] → (T [K], p [Pa], rho [kg/m³], a [m/s])"""
    h_m = max(0.0, min(h_m, 84852.0))
    T = _LAYERS[0][1]
    p = _LAYERS[0][3]
    for i in range(len(_LAYERS) - 1, -1, -1):
        hb, Tb, L, pb = _LAYERS[i]
        if h_m >= hb:
            T = Tb + L * (h_m - hb)
            if abs(L) < 1e-12:
                p = pb * math.exp(-9.80665 * (h_m - hb) / (R_AIR * Tb))
            else:
                p = pb * (T / Tb) ** (-9.80665 / (L * R_AIR))
            break
    rho = p / (R_AIR * T)
    a = math.sqrt(GAMMA * R_AIR * T)
    return T, p, rho, a


# =============================================================================================
# 1. 등엔트로피 · 수직충격파 · 경사충격파 (식 1, 식 2)
# =============================================================================================
def area_ratio(M):
    """등엔트로피 면적비 A/A*(M) — 식 2의 등엔트로피 한계"""
    return (1.0 / M) * ((2.0 / (GAMMA + 1.0)) * (1.0 + 0.5 * (GAMMA - 1.0) * M * M)) ** \
        ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def q_mass(M):
    """질량유량 함수 q(M) = M (1 + 0.2 M²)^−3 — ṁ = p_t A √(γ/R)·q(M)/√T_t"""
    return M / (1.0 + 0.2 * M * M) ** 3


def mass_flux(p_t, T_t, M):
    """단면 질량유량 밀도 G = ṁ/A [kg/(m²·s)]"""
    return p_t * math.sqrt(GAMMA / R_AIR) * q_mass(M) / math.sqrt(T_t)


def normal_shock(M):
    """수직충격파: (뒤 마하, 전압력비) — γ 1.4"""
    M2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * M * M) / (GAMMA * M * M - 0.5 * (GAMMA - 1.0)))
    pt = ((GAMMA + 1.0) * M * M / ((GAMMA - 1.0) * M * M + 2.0)) ** (GAMMA / (GAMMA - 1.0)) * \
        ((GAMMA + 1.0) / (2.0 * GAMMA * M * M - (GAMMA - 1.0))) ** (1.0 / (GAMMA - 1.0))
    return M2, pt


def kantrowitz_limits(M):
    """식 2 — 시동 한계 ICR_K(M) = (A/A*)_M2 (립에 수직충격파) , 등엔트로피 한계 ICR_isen(M) = (A/A*)_M"""
    if M <= 1.0:
        return 1.0, 1.0
    M2, _ = normal_shock(M)
    return area_ratio(M2), area_ratio(M)


def _theta_of_beta(M, beta):
    sb = math.sin(beta)
    t = 2.0 / math.tan(beta) * (M * M * sb * sb - 1.0) / (M * M * (GAMMA + math.cos(2.0 * beta)) + 2.0)
    return math.atan(t)


def beta_of_theta(M, theta_deg):
    """θ–β–M 약한 충격파 해 β [deg]. 해 없음(탈설)이면 None"""
    if M <= 1.0 or theta_deg <= 0.0:
        return None
    th = theta_deg * D2R
    mu = math.asin(1.0 / M)
    # 최대 편향각이 있는 지점(peak)을 400점 스캔으로 찾는다
    n = 400
    peak_b = mu
    peak_v = -1.0
    for i in range(1, n + 1):
        b = mu + (math.radians(89.0) - mu) * i / n
        v = _theta_of_beta(M, b)
        if v > peak_v:
            peak_v = v
            peak_b = b
        else:
            break
    if th > peak_v:
        return None
    a, c = mu + 1e-7, peak_b
    if _theta_of_beta(M, a) >= th:
        return None
    for _ in range(70):
        m = 0.5 * (a + c)
        if _theta_of_beta(M, m) < th:
            a = m
        else:
            c = m
    return 0.5 * (a + c) / D2R


def shock_state(M, beta_deg):
    """식 1 — 경사충격파 뒤 상태"""
    b = beta_deg * D2R
    mn = M * math.sin(b)
    p21 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (mn * mn - 1.0)
    rho21 = (GAMMA + 1.0) * mn * mn / ((GAMMA - 1.0) * mn * mn + 2.0)
    T21 = p21 / rho21
    mn2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * mn * mn) / (GAMMA * mn * mn - 0.5 * (GAMMA - 1.0)))
    pt21 = ((GAMMA + 1.0) * mn * mn / ((GAMMA - 1.0) * mn * mn + 2.0)) ** (GAMMA / (GAMMA - 1.0)) * \
        ((GAMMA + 1.0) / (2.0 * GAMMA * mn * mn - (GAMMA - 1.0))) ** (1.0 / (GAMMA - 1.0))
    return {"Mn": mn, "p21": p21, "rho21": rho21, "T21": T21, "Mn2": mn2, "pt21": pt21}


def ramp_train(M, thetas):
    """연속 경사충격파 열: thetas [deg] 목록 → 각 충격파 상태 · 출구 마하 · 누적 전압력비 · 누적 정압비"""
    states = []
    Mcur = M
    pt_cum = 1.0
    p_cum = 1.0
    T_cum = 1.0
    ok = True
    for th in thetas:
        if th <= 1e-6:
            states.append({"theta": 0.0, "beta": None, "M_in": Mcur, "M_out": Mcur,
                           "p21": 1.0, "T21": 1.0, "pt21": 1.0, "Mn": 0.0})
            continue
        b = beta_of_theta(Mcur, th)
        if b is None:
            ok = False
            break
        s = shock_state(Mcur, b)
        Mout = s["Mn2"] / math.sin((b - th) * D2R)
        # 압력비·온도비는 충격파 앞 마하 기준(여기서는 앞 상태의 정압·정온도 기준)
        states.append({"theta": th, "beta": b, "M_in": Mcur, "M_out": Mout,
                       "p21": s["p21"], "T21": s["T21"], "pt21": s["pt21"], "Mn": s["Mn"]})
        p_cum *= s["p21"]
        T_cum *= s["T21"]
        pt_cum *= s["pt21"]
        Mcur = Mout
    return {"states": states, "M_out": Mcur, "pi_shock": pt_cum, "p_ratio": p_cum,
            "T_ratio": T_cum, "valid": ok}


def oswatitsch_split(M, n, theta_tot):
    """Oswatitsch 최적 분배 — n개 충격파의 정압비가 같도록 회전각을 나눈다 (좌표 상승 탐색)"""
    if theta_tot <= 0.0:
        return [0.0] * n

    def score(sp):
        r = ramp_train(M, sp)
        if not r["valid"]:
            return -1.0
        # 정압비 편차 최소화 + 전압력비 최대화 (같은 목적의 두 표현)
        prs = [s["p21"] for s in r["states"]]
        spread = max(prs) - min(prs)
        return r["pi_shock"] - 1e-6 * spread

    sp = [theta_tot / n] * n
    cur = score(sp)
    step = theta_tot / (2.0 * n)
    for _ in range(80):
        improved = False
        for i in range(n - 1):
            j = i + 1
            for s in (step, -step):
                cand = sp[:]
                cand[i] += s
                cand[j] -= s
                if min(cand) <= 0.05:
                    continue
                v = score(cand)
                if v > cur + 1e-12:
                    sp, cur, improved = cand, v, True
        if not improved:
            step *= 0.5
        if step < 1e-4:
            break
    return sp


def mil_e_5007d(M):
    """식 3 — MIL-E-5007D / MIL-E-5008B 전압력 회복률 기준선"""
    if M <= 1.0:
        return 1.0
    if M <= 5.0:
        return 1.0 - 0.075 * (M - 1.0) ** 1.35
    return 800.0 / (M ** 4 + 935.0)


# =============================================================================================
# 2. 기준선 상수 (앞선 장 [확인됨]) 과 비행 고도 통로
# =============================================================================================
CH1 = {
    "name": "ch1",
    "b": 0.080,            # 폭 [m]
    "h_lip": 0.0435,       # 립 높이 [m]
    "L_r": 0.189,          # 램프 길이 [m] (기준 θ 8°)
    "X_L": 0.189 * math.cos(8.0 * D2R),   # 0.1872 m — 팁→립 수평 거리
    "Z_L": 0.189 * math.sin(8.0 * D2R) + 0.0435,  # 0.0698 m — 팁 기준 립 높이
    "A_lip": 0.080 * 0.0435,   # 34.8 cm²
    "A_cap": 0.080 * 0.0435,   # 34.8 cm² (기준선은 립 면 = 포착 면)
    "eta_cap": 0.95,
    "x_knee": 0.45 * 0.189 * math.cos(8.0 * D2R),  # 0.0842 m — 무릎(2단 힌지) 수평 위치
    "mdot_ref": 0.5,       # 기준 공기 유량 [kg/s]
}
CH1["beta_lip"] = math.degrees(math.atan(CH1["Z_L"] / CH1["X_L"]))   # 20.451°

CH2 = {
    "name": "ch2",
    "b": 0.330,            # 폭 [m]
    "h_lip": 0.210,        # 기준 립 높이 [m]
    "X_L": 0.900,          # 램프 수평 길이 [m] (x 0.85 → 1.75)
    "A_lip": 0.330 * 0.210,   # 0.0693 m²
    "A_cap": 0.1437,          # m²
    "A_core": 0.0218,         # m² (상단 터보 330 × 66 mm)
    "eta_cap": 0.95,
    "Z_base": 0.900 * math.tan(8.0 * D2R) + 0.210,  # M 4.0·θ 8° 기준 립 높이 0.3365 m
}
CH2["sigma_target"] = CH2["A_cap"] / (CH2["eta_cap"] * CH2["A_lip"])  # 2.183
CH2["alpha_bypass"] = 1.0 - CH2["A_core"] / CH2["A_cap"]              # 84.85 %

# 챌린지 1 — 3-DOF 시나리오 C 통과점 (p21-ch09 표 6-3) : (M, h [km])
_CH1_ALT = [(0.30, 1.8), (0.50, 4.5), (0.80, 10.8), (1.00, 18.05), (1.50, 19.8), (2.00, 20.6),
            (2.125, 21.0), (2.50, 22.4), (3.00, 24.3), (3.50, 26.4), (4.00, 28.4), (4.50, 30.4),
            (5.00, 32.5), (5.124, 32.5), (5.20, 32.5)]
# 챌린지 2 — 터보 통로 M 0.30→2.50 (p21-ch10 표 5-1a) · DMRJ q 30 kPa 통로 M 2.50→6.00 (표 5-1b)
_CH2_TURBO = [(0.30, 2.0), (0.60, 3.4), (0.85, 5.8), (1.10, 9.5), (1.50, 12.9), (2.00, 16.3), (2.50, 19.0)]
_CH2_RAM = [(2.50, 18.6), (3.00, 20.9), (3.50, 22.9), (4.00, 24.6), (4.50, 26.1), (5.00, 27.5),
            (5.50, 28.7), (6.00, 29.9)]
# 로켓 통로 (p21-ch10 표 5-1c) — M 6.00 → 10.0 : (M, h km)
_CH2_ROCKET = [(6.00, 29.9), (6.857, 37.4), (7.593, 44.9), (8.583, 52.5), (10.0, 60.0)]


def _interp(tab, M):
    if M <= tab[0][0]:
        return tab[0][1]
    if M >= tab[-1][0]:
        return tab[-1][1]
    for (m0, h0), (m1, h1) in zip(tab[:-1], tab[1:]):
        if m0 <= M <= m1:
            return h0 + (h1 - h0) * (M - m0) / (m1 - m0)
    return tab[-1][1]


def alt_ch1(M):
    return _interp(_CH1_ALT, M)


def alt_ch2(M):
    if M <= 2.50:
        return _interp(_CH2_TURBO, M)
    if M <= 6.00:
        return _interp(_CH2_RAM, M)
    return _interp(_CH2_ROCKET, M)


# =============================================================================================
# 3. 챌린지 1 — 2단 가변 램프 스케줄 (고정 립 · 고정 무릎)
# =============================================================================================
def ch1_theta1(M):
    """δ1(M): 첫 충격파가 립에 닿는다 — β1(M, δ1) = β_lip (20.451°)"""
    lo, hi = 0.05, 25.0
    f = lambda th: (beta_of_theta(M, th) or -1.0) - CH1["beta_lip"]
    flo, fhi = f(lo), f(hi)
    if flo > 0 or fhi < 0:
        return None
    for _ in range(70):
        m = 0.5 * (lo + hi)
        if f(m) < 0:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def ch1_theta2(M, th1):
    """δ2(M): 무릎에서 난 둘째 충격파도 립에 닿는다 — tan(δ1+β2) = (Z_L − z_knee)/(X_L − x_knee)"""
    b1, M2, _ = None, None, None
    b1 = beta_of_theta(M, th1)
    if b1 is None:
        return None
    s = shock_state(M, b1)
    M2 = s["Mn2"] / math.sin((b1 - th1) * D2R)
    z1 = CH1["x_knee"] * math.tan(th1 * D2R)
    req = math.degrees(math.atan((CH1["Z_L"] - z1) / (CH1["X_L"] - CH1["x_knee"])))
    target = req - th1                       # β2 목표 [deg]
    if target <= 0:
        return None
    # β2(δ2) 는 δ2 에 대해 증가 → 이분법
    lo, hi = 0.01, 34.0
    f = lambda th: (beta_of_theta(M2, th) or 1e3) - target
    flo, fhi = f(lo), f(hi)
    if flo > 0 or fhi < 0:
        return None
    for _ in range(70):
        m = 0.5 * (lo + hi)
        if f(m) < 0:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def ch1_row(M):
    """챌린지 1 한 점 계산 → dict"""
    h_km = alt_ch1(M)
    h_m = h_km * 1000.0
    T, p, rho, a = atmos(h_m)
    V = M * a
    q = 0.5 * GAMMA * p * M * M
    Tt = T * (1.0 + 0.2 * M * M)
    pt_inf = p * (1.0 + 0.2 * M * M) ** (GAMMA / (GAMMA - 1.0))
    rhoV = rho * V
    mdot_cap = CH1["eta_cap"] * rhoV * CH1["A_cap"]

    row = {
        "case": "ch1", "M": M, "h_km": h_km, "T0_K": Tt, "p_kPa": p / 1000.0, "q_kPa": q / 1000.0,
        "rhoV_kg_m2s": rhoV, "mdot_cap_kg_s": mdot_cap,
        "delta1_deg": "", "delta2_deg": "", "delta3_deg": "",
        "beta1_deg": "", "M_lip": "", "pi_shock": "",
        "A_cap_cm2": CH1["A_cap"] * 1e4, "A_lip_cm2": CH1["A_lip"] * 1e4,
        "A_th_cm2": "", "CR": "", "ICR": "", "ICR_K_lip": "", "ICR_isen_lip": "",
        "start_ICR": 1.20, "start_margin_pct": "",
        "pi_d": "", "pi_d_MIL5007D": mil_e_5007d(M), "pi_d_margin_pct": "",
        "T2_K": "", "pt2_kPa": "",
        "F_ramp1_N": "", "F_ramp2_N": "", "F_ramp3_N": "",
        "T_hinge1_Nm": "", "T_hinge2_Nm": "", "T_hinge3_Nm": "",
        "mdot_bleed_kg_s": "", "A_bleed_cm2": "",
        "mode": "",
    }

    if M < 3.2:
        # 터보/천음속(램프 수납·스필) — 램프각 0, π_d 는 MIL 기준선(천음속 이하 0.98)
        row["delta1_deg"] = 0.0
        row["delta2_deg"] = 0.0
        row["mode"] = "램프수납·스필(터보/천음속)"
        if M <= 1.0:
            row["pi_d"] = 0.98
        else:
            row["pi_d"] = mil_e_5007d(M)
        row["pi_d_margin_pct"] = 100.0 * (row["pi_d"] / row["pi_d_MIL5007D"] - 1.0)
        return row

    th1 = ch1_theta1(M)
    th2 = ch1_theta2(M, th1) if th1 is not None else None
    if th1 is None or th2 is None:
        row["mode"] = "체결해 없음(범위 밖)"
        return row
    thetas = [th1, th2]
    r = ramp_train(M, thetas)
    if not r["valid"]:
        row["mode"] = "탈설(θ>θmax)"
        return row
    M_lip = r["M_out"]
    pi_shock = r["pi_shock"]
    p_lip = p * r["p_ratio"]
    T_lip = T * r["T_ratio"]
    pt_lip = pt_inf * pi_shock

    # 임계 목(목 마하 1.10) 면적 — 식 1의 연속 방정식
    M_th = 1.10
    A_th = mdot_cap / mass_flux(pt_lip, Tt, M_th)
    _, pt_n = normal_shock(M_th)
    pi_d = pi_shock * pt_n * 0.97        # 0.97 = 덕트 마찰·블리드·경계층 손실 계수(파생 가정)
    icr = CH1["A_lip"] / A_th
    icr_k, icr_isen = kantrowitz_limits(M_lip)

    # 램프 공력 하중 (식 4) — 각 판 정압 vs 뒤판 대기 정압(p∞) 가정, 힌지 = 각 판 앞끝
    st = r["states"]
    L1 = CH1["x_knee"] / math.cos(th1 * D2R)
    L2 = (CH1["X_L"] - CH1["x_knee"]) / math.cos((th1 + th2) * D2R)
    p1 = p * st[0]["p21"]
    p2 = p1 * st[1]["p21"]
    A1 = CH1["b"] * L1
    A2 = CH1["b"] * L2
    F1 = max(0.0, p1 - p) * A1
    F2 = max(0.0, p2 - p) * A2
    T1 = F1 * L1 / 2.0
    T2 = F2 * L2 / 2.0

    # 블리드 3 % (식 6) — 목 정압 기준, 오리피스 유출계수 0.65
    mdot_b = 0.03 * mdot_cap
    A_b = mdot_b / (0.65 * mass_flux(pt_lip, Tt, 1.0))   # 음속 오리피스 등가 면적

    row.update({
        "delta1_deg": th1, "delta2_deg": th2,
        "beta1_deg": st[0]["beta"], "M_lip": M_lip, "pi_shock": pi_shock,
        "A_th_cm2": A_th * 1e4, "CR": CH1["A_cap"] / A_th, "ICR": icr,
        "ICR_K_lip": icr_k, "ICR_isen_lip": icr_isen,
        "start_margin_pct": 100.0 * (icr_k / row["start_ICR"] - 1.0),
        "pi_d": pi_d, "pi_d_margin_pct": 100.0 * (pi_d / row["pi_d_MIL5007D"] - 1.0),
        "T2_K": T_lip, "pt2_kPa": pt_lip / 1000.0,
        "F_ramp1_N": F1, "F_ramp2_N": F2,
        "T_hinge1_Nm": T1, "T_hinge2_Nm": T2,
        "mdot_bleed_kg_s": mdot_b, "A_bleed_cm2": A_b * 1e4,
        "mode": "2단램프 체결 · DMRJ" if M >= 2.5 else "2단램프 체결",
    })
    return row


# =============================================================================================
# 4. 챌린지 2 — 3단 가변 램프 + 회전 카울 립 + 가변 목
# =============================================================================================
def ch2_sched(M, sigma_target=None, n=3):
    """M에서 σ = σ_target 이 되는 총 회전각 θ_tot (Oswatitsch 3분배) → (θ_tot, splits, ramp dict)"""
    if sigma_target is None:
        sigma_target = CH2["sigma_target"]
    # σ(θ_tot) = π_t · (A/A*)_M / (A/A*)_M_lip × cos θ_tot  (연속·등엔트로피)
    def sigma_of(tt):
        sp = oswatitsch_split(M, n, tt)
        r = ramp_train(M, sp)
        if not r["valid"]:
            return None
        Ml = r["M_out"]
        return r["pi_shock"] * area_ratio(M) / area_ratio(Ml) * math.cos(tt * D2R)

    # θ_tot 스캔 — σ(θ)는 θ에 대해 증가. 유효(약충격파 해 있음) 범위 안에서 목표를 넘는 θ를 찾는다
    prev_tt, prev_s = None, None
    bracket = None
    tt = 0.05
    while tt <= 44.0:
        sv = sigma_of(tt)
        if sv is not None:
            if sv >= sigma_target:
                if prev_s is None:
                    bracket = (tt, tt)
                else:
                    bracket = (prev_tt, tt)
                break
            prev_tt, prev_s = tt, sv
        tt += 0.25
    if bracket is None:
        return None
    lo, hi = bracket
    if lo == hi:
        tt = lo
    else:
        for _ in range(50):
            m = 0.5 * (lo + hi)
            sv = sigma_of(m)
            if sv is None or sv < sigma_target:
                lo = m
            else:
                hi = m
        tt = 0.5 * (lo + hi)
    sp = oswatitsch_split(M, n, tt)
    r = ramp_train(M, sp)
    return tt, sp, r, sigma_of(tt)


def ch2_row(M):
    h_km = alt_ch2(M)
    T, p, rho, a = atmos(h_km * 1000.0)
    V = M * a
    q = 0.5 * GAMMA * p * M * M
    Tt = T * (1.0 + 0.2 * M * M)
    pt_inf = p * (1.0 + 0.2 * M * M) ** (GAMMA / (GAMMA - 1.0))
    rhoV = rho * V
    mdot_cap = CH2["eta_cap"] * rhoV * CH2["A_cap"]

    row = {
        "case": "ch2", "M": M, "h_km": h_km, "T0_K": Tt, "p_kPa": p / 1000.0, "q_kPa": q / 1000.0,
        "rhoV_kg_m2s": rhoV, "mdot_cap_kg_s": mdot_cap,
        "delta1_deg": "", "delta2_deg": "", "delta3_deg": "",
        "beta1_deg": "", "M_lip": "", "pi_shock": "",
        "A_cap_cm2": CH2["A_cap"] * 1e4, "A_lip_cm2": CH2["A_lip"] * 1e4,
        "A_th_cm2": "", "CR": "", "ICR": "", "ICR_K_lip": "", "ICR_isen_lip": "",
        "start_ICR": 1.10, "start_margin_pct": "",
        "pi_d": "", "pi_d_MIL5007D": mil_e_5007d(M), "pi_d_margin_pct": "",
        "T2_K": "", "pt2_kPa": "",
        "F_ramp1_N": "", "F_ramp2_N": "", "F_ramp3_N": "",
        "T_hinge1_Nm": "", "T_hinge2_Nm": "", "T_hinge3_Nm": "",
        "mdot_bleed_kg_s": "", "A_bleed_cm2": "",
        "mode": "",
    }

    if M <= 2.50:
        # 터보 통로: 램프 수납 θ=0, 스플리터 열림(코어 15.15 %). π_d = MIL 기준선 (M≤1 0.98)
        row["delta1_deg"] = 0.0
        row["delta2_deg"] = 0.0
        row["delta3_deg"] = 0.0
        row["mode"] = "AB 터보통로(램프 수납·스플리터 열림)"
        row["pi_d"] = 0.98 if M <= 1.0 else min(0.98, mil_e_5007d(M))
        row["pi_d_margin_pct"] = 100.0 * (row["pi_d"] / row["pi_d_MIL5007D"] - 1.0)
        return row

    out = ch2_sched(M)
    if out is None:
        row["mode"] = "체결해 없음(범위 밖)"
        return row
    tt, sp, r, sigma = out
    st = r["states"]
    M_lip = r["M_out"]
    pi_shock = r["pi_shock"]
    p_lip = p * r["p_ratio"]
    pt_lip = pt_inf * pi_shock

    M_th = 1.10
    A_th = mdot_cap / mass_flux(pt_lip, Tt, M_th)
    _, pt_n = normal_shock(M_th)
    pi_d = pi_shock * pt_n * 0.97
    icr = CH2["A_lip"] / A_th
    icr_k, icr_isen = kantrowitz_limits(M_lip)

    # 램프 판 기하: 세 충격파가 모두 립을 지나도록 무릎 위치 x1, x2 를 푼다
    Z_L = CH2["X_L"] * math.tan(st[0]["beta"] * D2R)     # 충격선–립 체결 시 립 높이
    th1, th2, th3 = sp
    # 무릎 1: tan(θ1+β2) = (Z_L − x1 tanθ1)/(X_L − x1)
    b2 = st[1]["beta"]
    t12 = math.tan((th1 + b2) * D2R)
    t1 = math.tan(th1 * D2R)
    x1 = (Z_L - CH2["X_L"] * t12) / (t1 - t12) if abs(t1 - t12) > 1e-9 else 0.30 * CH2["X_L"]
    # 무릎 2: tan(θ1+θ2+β3) = (Z_L − z(x2))/(X_L − x2), z(x2)= x1 tanθ1 + (x2−x1) tan(θ1+θ2)
    b3 = st[2]["beta"]
    t123 = math.tan((th1 + th2 + b3) * D2R)
    t12s = math.tan((th1 + th2) * D2R)
    z1 = x1 * t1
    x2 = (Z_L - z1 + x1 * t12s - CH2["X_L"] * t123) / (t12s - t123) if abs(t12s - t123) > 1e-9 else 0.62 * CH2["X_L"]
    # 판 길이 [m]
    L1 = x1 / math.cos(th1 * D2R)
    L2 = max(1e-3, (x2 - x1)) / math.cos((th1 + th2) * D2R)
    L3 = max(1e-3, (CH2["X_L"] - x2)) / math.cos(tt * D2R)

    p0 = p
    p1 = p0 * st[0]["p21"]
    p2 = p1 * st[1]["p21"]
    p3 = p2 * st[2]["p21"]
    A1, A2, A3 = CH2["b"] * L1, CH2["b"] * L2, CH2["b"] * L3
    F1 = max(0.0, p1 - p0) * A1
    F2 = max(0.0, p2 - p0) * A2
    F3 = max(0.0, p3 - p0) * A3
    T1, T2, T3 = F1 * L1 / 2.0, F2 * L2 / 2.0, F3 * L3 / 2.0

    mdot_b = 0.03 * mdot_cap
    A_b = mdot_b / (0.65 * mass_flux(pt_lip, Tt, 1.0))

    row.update({
        "delta1_deg": th1, "delta2_deg": th2, "delta3_deg": th3,
        "beta1_deg": st[0]["beta"], "M_lip": M_lip, "pi_shock": pi_shock,
        "A_th_cm2": A_th * 1e4, "CR": CH2["A_cap"] / A_th, "ICR": icr,
        "ICR_K_lip": icr_k, "ICR_isen_lip": icr_isen,
        "start_margin_pct": 100.0 * (icr_k / row["start_ICR"] - 1.0),
        "pi_d": pi_d, "pi_d_margin_pct": 100.0 * (pi_d / row["pi_d_MIL5007D"] - 1.0),
        "T2_K": T * r["T_ratio"], "pt2_kPa": pt_lip / 1000.0,
        "F_ramp1_N": F1, "F_ramp2_N": F2, "F_ramp3_N": F3,
        "T_hinge1_Nm": T1, "T_hinge2_Nm": T2, "T_hinge3_Nm": T3,
        "mdot_bleed_kg_s": mdot_b, "A_bleed_cm2": A_b * 1e4,
        "mode": ("천이(터보램제트+3단램프)" if M <= 3.5 else "DMRJ 3단램프·가변목") if M <= 6.0 else "폐쇄도어(로켓 보호) — 개방 참고값",
        "_Z_L": Z_L, "_x1": x1, "_x2": x2, "_L1": L1, "_L2": L2, "_L3": L3,
        "_sigma": sigma, "_theta_tot": tt,
    })
    if M > 6.0:
        # M 6 초과: 폐쇄 도어 닫힘 — 위 계산은 '열려 있다면'의 참고값(ref). 운용 π_d 는 없음(보호 모드)
        row["mode"] = "폐쇄도어(로켓 보호) — 개방 참고값"
    return row


# =============================================================================================
# 5. 스윕 · CSV · 예제 출력
# =============================================================================================
CSV_COLS = ["case", "M", "h_km", "mode", "T0_K", "p_kPa", "q_kPa", "rhoV_kg_m2s", "mdot_cap_kg_s",
            "delta1_deg", "delta2_deg", "delta3_deg", "beta1_deg", "M_lip", "pi_shock",
            "A_cap_cm2", "A_lip_cm2", "A_th_cm2", "CR", "ICR", "ICR_K_lip", "ICR_isen_lip",
            "start_ICR", "start_margin_pct", "pi_d", "pi_d_MIL5007D", "pi_d_margin_pct",
            "T2_K", "pt2_kPa", "F_ramp1_N", "F_ramp2_N", "F_ramp3_N",
            "T_hinge1_Nm", "T_hinge2_Nm", "T_hinge3_Nm", "mdot_bleed_kg_s", "A_bleed_cm2"]


def fmt(v):
    if v == "" or v is None:
        return ""
    if isinstance(v, str):
        return v
    if isinstance(v, float):
        if abs(v) >= 100:
            return "%.1f" % v
        if abs(v) >= 1:
            return "%.2f" % v
        return "%.4f" % v
    return str(v)


def run_sweep():
    rows = []
    m = 0.3
    while m <= 5.201:            # 챌린지 1 : 0.3 → 5.2
        rows.append(ch1_row(round(m, 2)))
        m += 0.1
    m = 0.3
    while m <= 7.001:            # 챌린지 2 : 0.3 → 7.0
        rows.append(ch2_row(round(m, 2)))
        m += 0.1
    return rows


def write_csv(rows, path):
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(CSV_COLS)
        for r in rows:
            w.writerow([fmt(r.get(c, "")) for c in CSV_COLS])
    return len(rows)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    rows = run_sweep()
    out = os.path.join(here, "var_inlet_sweep.csv")
    n = write_csv(rows, out)
    print("var_inlet_sweep.csv — %d 행 (ch1 50 + ch2 68)" % n)

    # ── 주요 값 찍기 (본문 표와 같은 숫자) ────────────────────────────────────────────
    print("\n[챌린지 1] 2단 가변 램프 스케줄")
    print("   M    h[km]  δ1[°]  δ2[°]  β1[°]  M_lip  π_shock   π_d   MIL    A_th[cm²]  ICR  ICR_K  T2[N·m]")
    for r in rows:
        if r["case"] == "ch1" and r["M"] in (3.5, 4.0, 4.5, 5.0, 5.1):
            print("  %.1f  %5.1f  %5.2f  %5.2f  %5.2f  %5.2f   %.4f  %.3f  %.3f   %6.2f   %5.2f %5.3f  %6.2f" % (
                r["M"], r["h_km"], r["delta1_deg"], r["delta2_deg"], r["beta1_deg"], r["M_lip"],
                r["pi_shock"], r["pi_d"], r["pi_d_MIL5007D"], r["A_th_cm2"], r["ICR"],
                r["ICR_K_lip"], r["T_hinge2_Nm"]))

    def num(r, k, d=0.0):
        v = r.get(k, "")
        return d if v == "" or v is None else float(v)

    print("\n[챌린지 2] 3단 가변 램프 · 회전 카울 립 · 가변 목")
    print("   M    h[km]  θ1     θ2     θ3    θ_tot  M_lip  π_shock   π_d   MIL   A_th[cm²]  ICR   ICR_K  T3[N·m]  Z_L[mm]  x1[mm] x2[mm]")
    for r in rows:
        if r["case"] == "ch2" and r["M"] in (2.8, 3.5, 5.0, 6.0, 6.5, 6.9, 7.0):
            print("  %.1f  %5.1f  %5.2f  %5.2f  %5.2f  %5.2f  %5.2f  %.4f  %.4f  %.3f  %7.1f  %5.2f  %5.3f  %7.1f  %7.1f  %6.1f %6.1f  %s" % (
                r["M"], r["h_km"], num(r, "delta1_deg"), num(r, "delta2_deg"), num(r, "delta3_deg"), r.get("_theta_tot", 0),
                num(r, "M_lip"), num(r, "pi_shock"), num(r, "pi_d"), r["pi_d_MIL5007D"], num(r, "A_th_cm2"), num(r, "ICR"),
                num(r, "ICR_K_lip"), num(r, "T_hinge3_Nm"), r.get("_Z_L", 0) * 1000, r.get("_x1", 0) * 1000,
                r.get("_x2", 0) * 1000, r["mode"]))

    # ── 예제 검산 ─────────────────────────────────────────────────────────────────────
    print("\n예제 1 — 챌린지 2 · M 5.0 (q 30 kPa 통로 · 27.5 km)")
    r5 = [r for r in rows if r["case"] == "ch2" and r["M"] == 5.0][0]
    print("  θ_tot %.2f° = %.2f + %.2f + %.2f  · M_lip %.3f · π_shock %.4f · π_d %.4f (MIL %.4f)"
          % (r5["_theta_tot"], r5["delta1_deg"], r5["delta2_deg"], r5["delta3_deg"],
             r5["M_lip"], r5["pi_shock"], r5["pi_d"], r5["pi_d_MIL5007D"]))
    print("  A_th %.1f cm² · CR %.2f · ICR %.2f · ICR_K(M_lip) %.3f · ICR_isen %.2f · 시작 여유 %.1f %%"
          % (r5["A_th_cm2"], r5["CR"], r5["ICR"], r5["ICR_K_lip"], r5["ICR_isen_lip"], r5["start_margin_pct"]))
    print("  Z_L %.4f m (기준 M 4.0·θ 8° 0.3365 m 대비 %+.1f mm) · x1 %.3f m · x2 %.3f m"
          % (r5["_Z_L"], (r5["_Z_L"] - CH2["Z_base"]) * 1000, r5["_x1"], r5["_x2"]))
    print("  램프 하중 F1/F2/F3 %.0f / %.0f / %.0f N · 힌지 모멘트 T1/T2/T3 %.1f / %.1f / %.1f N·m"
          % (r5["F_ramp1_N"], r5["F_ramp2_N"], r5["F_ramp3_N"], r5["T_hinge1_Nm"], r5["T_hinge2_Nm"], r5["T_hinge3_Nm"]))
    print("  블리드 3 %%: ṁ_b %.4f kg/s · 오리피스 %.2f cm²" % (r5["mdot_bleed_kg_s"], r5["A_bleed_cm2"]))

    print("\n예제 2 — 챌린지 1 · M 4.0 (18 km · 0.5 kg/s)")
    r4 = [r for r in rows if r["case"] == "ch1" and r["M"] == 4.0][0]
    print("  δ1 %.2f° · δ2 %.2f° (합 %.2f°) · β1 %.2f° · M_lip %.3f · π_shock %.4f · π_d %.4f (MIL %.4f)"
          % (r4["delta1_deg"], r4["delta2_deg"], r4["delta1_deg"] + r4["delta2_deg"], r4["beta1_deg"],
             r4["M_lip"], r4["pi_shock"], r4["pi_d"], r4["pi_d_MIL5007D"]))
    print("  A_th %.2f cm² · CR %.2f · ICR %.2f · ICR_K(M_lip) %.3f · ICR_isen %.2f · 시작 여유 %.1f %%"
          % (r4["A_th_cm2"], r4["CR"], r4["ICR"], r4["ICR_K_lip"], r4["ICR_isen_lip"], r4["start_margin_pct"]))
    print("  F1/F2 %.1f / %.1f N · T1/T2 %.2f / %.2f N·m · 블리드 3 %% ṁ %.4f kg/s · A_b %.2f cm²"
          % (r4["F_ramp1_N"], r4["F_ramp2_N"], r4["T_hinge1_Nm"], r4["T_hinge2_Nm"],
             r4["mdot_bleed_kg_s"], r4["A_bleed_cm2"]))

    # 정적 설계점(M 4.0 · 18 km · 0.5 kg/s) — 기준선 3장과 같은 조건
    T18, p18, rho18, a18 = atmos(18000.0)
    Tt18 = T18 * (1 + 0.2 * 16.0)
    pt18 = p18 * (1 + 0.2 * 16.0) ** 3.5
    t1 = ch1_theta1(4.0); t2 = ch1_theta2(4.0, t1)
    rr = ramp_train(4.0, [t1, t2])
    Ath18 = 0.5 / mass_flux(pt18 * rr["pi_shock"], Tt18, 1.10)
    print("\n챌린지 1 정적 설계점 — M 4.0 · 18 km · 0.5 kg/s (기준선 3장 조건)")
    print("  δ1 %.2f° · δ2 %.2f° · M_lip %.3f · π_shock %.4f · π_d %.4f · A_th %.2f cm² · ICR %.2f"
          % (t1, t2, rr["M_out"], rr["pi_shock"], rr["pi_shock"] * normal_shock(1.10)[1] * 0.97,
             Ath18 * 1e4, CH1["A_lip"] / Ath18))
    print("\n챌린지 2 형상 스케줄 — Z_L · 무릎 x1·x2 · 판 길이 L1·L2·L3 [m]")
    for Mm in (2.8, 3.5, 4.0, 5.0, 6.0):
        r = ch2_row(Mm)
        print("  M %.1f : Z_L %.4f · x1 %.3f · x2 %.3f · L %.3f/%.3f/%.3f · σ %.3f"
              % (Mm, r["_Z_L"], r["_x1"], r["_x2"], r["_L1"], r["_L2"], r["_L3"], r["_sigma"]))

    print("\n예제 3 — Kantrowitz 한계 · 열팽창 · 언스타트 덤프 오리피스")
    for Mm in (2.5, 3.0, 4.0, 5.0, 6.0):
        k, s = kantrowitz_limits(Mm)
        print("  M %.1f : ICR_K %.3f · ICR_isen %.2f" % (Mm, k, s))
    # 열팽창 식 5
    for label, al, L, dT in (("Ti-6Al-4V 램프 0.90 m ΔT 500 K", 9.5e-6, 0.90, 500.0),
                             ("Al 7075 램프 0.90 m ΔT 500 K", 23.6e-6, 0.90, 500.0),
                             ("Ti/Al 차이 (같은 조건)", (23.6 - 9.5) * 1e-6, 0.90, 500.0),
                             ("챌린지 1 Ti 선단 0.19 m ΔT 250 K", 9.5e-6, 0.19, 250.0)):
        print("  ΔL = αLΔT : %s → %.2f mm" % (label, al * L * dT * 1000))
    # 언스타트 덤프: 챌린지 2, M 4.0에서 포착 유량의 15 %를 50 ms에 빼낸다 (오리피스 유출계수 0.7, 음속 등가)
    rr4 = [r for r in rows if r["case"] == "ch2" and r["M"] == 4.0][0]
    mdot_dump = 0.15 * rr4["mdot_cap_kg_s"]
    pt = rr4["pt2_kPa"] * 1000.0
    Tt4 = rr4["T0_K"]
    A_dump = mdot_dump / (0.7 * mass_flux(pt, Tt4, 1.0))
    print("  챌린지 2 M 4.0 : ṁ 15 %% = %.3f kg/s → 덤프 오리피스 %.1f cm² (C_d 0.7, 음속 등가)"
          % (mdot_dump, A_dump * 1e4))

    print("\n완료 — var_inlet_sweep.csv")


if __name__ == "__main__":
    main()
