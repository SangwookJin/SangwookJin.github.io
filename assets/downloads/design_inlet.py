#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_inlet.py — 17편 7장 「초음속·극초음속 흡입구 설계」 계산 스크립트
======================================================================

마하 5 · 고도 20 km를 기준으로 초음속·극초음속 흡입구의 다섯 가족을 계산한다.
표준 라이브러리만 쓴다.  python3 design_inlet.py

계산하는 것
-----------
0) 표준대기(ISA) — T, p, ρ, 음속 a, 비행속도 V, 동압 q.
1) 경사 충격파 θ–β–M (평면, 약한 해): β, M₂, p₂/p₁, 총압력 회복률 p₀₂/p₀₁.
   수직 충격파 회복률도 같은 식(M_n = M)으로 계산한다.
       tanθ = 2 cotβ (M² sin²β − 1) / [M²(γ + cos2β) + 2]
       p₂/p₁ = 1 + 2γ/(γ+1) (M_n² − 1)
       M₂ = sqrt[(1+(γ−1)/2 M_n²)/(γ M_n² − (γ−1)/2)] / sin(β−θ)
       p₀₂/p₀₁ = [((γ+1)/2 M_n²)/(1+(γ−1)/2 M_n²)]^{γ/(γ−1)}
                  × [(γ+1)/(2γ M_n² − (γ−1))]^{1/(γ−1)}
2) 2D 다단 램프: 회전각 합 Θ(20°)를 N=1·2·3단으로 나눌 때 총압력 회복률
   (모든 램프 충격파 × 목의 최종 수직충격파)을 최대화하는 분배(Oswatitsch 최적)를
   수치 탐색으로 찾는다. 충격파 강도(압력비)가 서로 가깝게 나뉘는 것을 확인한다.
   마하 2~6에서 1·2·3단과 수직충격파를 비교한다.
3) 축대칭 스파이크: 원추 충격파를 테일러–매콜(Taylor–Maccoll) 상미분방정식
       V_r' = V_θ
       V_θ' = [ V_r V_θ² − a² (2 V_r + V_θ cotθ) ] / (a² − V_θ²)
       a² = a₀² − (γ−1)/2 (V_r² + V_θ²)        (a∞ = 1, V∞ = M 로 무차원화)
   을 충격파각 β에서 원추면 θ_c까지 RK4로 적분해 V_θ = 0이 되는 β를 찾는다.
   원추 충격파의 M_n = M sinβ 로 회복률을 계산하고, 같은 회전각의 평면 쐐기와 견준다.
   다단 스파이크는 단 사이 흐름을 균일·원추면과 나란하다고 단순화한 개념 모델이다.
4) 부세만(Busemann) 내부압축과 칸트로비츠(Kantrowitz) 시동 한계:
       면적–마하 A/A* = (1/M)[(2/(γ+1))(1+(γ−1)/2 M²)]^{(γ+1)/(2(γ−1))}
       칸트로비츠 최대 수축비 CR_K = F(1)/F(M₂n),
       F(M) = M (1+(γ−1)/2 M²)^{-(γ+1)/(2(γ−1))}, M₂n은 수직충격파 뒤 마하수.
   이상 부세만(등엔트로피 압축→목 마하 1)의 회복률은 1이고 수축비는 A(M∞)/A*다.
   시동 한계까지 수축비를 줄인 '절단 부세만'은 목 마하 M_t(>1)에서 멈추고
   그 뒤 수직충격파가 서므로, 회복률은 수직충격파 회복률(p₀(M_t))이 된다.
5) REST(Rectangular-to-Elliptical Shape Transition) 덕트 형상:
   사각 포획면 0.20 m × 0.10 m(AR 2)에서 길이 0.60 m를 따라
   초타원(superellipse) 지수 n 8→2, 폭 0.20→0.144 m, 높이 0.10→0.116 m로
   매끄럽게 천이해 타원 목(0.144 m × 0.116 m)이 되고, 다시 같은 면적의
   원형 연소기 입구(반지름 0.065 m)로 이어진다. 단면적·둘레·수력지름 4A/P를 낸다.

한계
  · 무점성·1차원 충격파 이론이다. 경계층·누설·바이패스·충격파열·연소기 배압은 뺐다.
  · 다단 램프의 '최종 수직충격파'는 고전 교과서 비교 모델이다. 실제 극초음속
    흡입구는 격리부의 충격파열로 압축을 나눠 회복률을 더 지키고 초음속을 유지한다.
  · 원추 충격파 뒤 흐름은 균일하지 않다. 스파이크 다단은 단순화한 개념 모델이다.
  · 2D 램프는 회전각 합 20° 고정(마하 2~6 비교), 설계점은 마하 5다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_inlet.csv        — 설계 한 묶음(item/value/unit/note)
  · design_inlet_sweep.csv  — group: ramps / normal / conical / kantrowitz / rest
"""
import csv
import math
import os
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
GAMMA = 1.4
R_AIR = 287.05
G0 = 9.80665

M_DESIGN = 5.0
ALT = 20000.0          # m
THETA_TOTAL = 20.0     # 도, 2D 램프 회전각 합 (마하 2~6 공통 비교)

# REST 덕트 기하 (m)
REST_W0, REST_H0 = 0.20, 0.10       # 사각 포획면
REST_W1, REST_H1 = 0.144, 0.116     # 타원 목 (2a × 2b)
REST_L = 0.60                       # 천이 길이
REST_L_DIFF = 0.15                  # 타원 목 → 원형 연소기 입구


# ---------------------------------------------------------------------------
# 표준대기
# ---------------------------------------------------------------------------
def isa(h):
    """ISA 대류권~성층권(0~20 km) — T, p, ρ, a."""
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    else:
        T11 = 216.65
        p11 = 22632.0
        T = T11
        p = p11 * math.exp(-G0 * (h - 11000.0) / (R_AIR * T11))
    rho = p / (R_AIR * T)
    a = math.sqrt(GAMMA * R_AIR * T)
    return T, p, rho, a


# ---------------------------------------------------------------------------
# 충격파 관계식
# ---------------------------------------------------------------------------
def theta_of_beta(M, beta):
    """θ–β–M 관계 — β에서 회전각 θ(rad)."""
    if M * math.sin(beta) <= 1.0:
        return 0.0
    num = 2.0 * (M * M * math.sin(beta) ** 2 - 1.0) / math.tan(beta)
    den = M * M * (GAMMA + math.cos(2.0 * beta)) + 2.0
    return math.atan(num / den)


def beta_oblique(M, theta_deg, strong=False):
    """약한 해(기본)의 충격파각 β(rad). 해가 없으면 None."""
    th = math.radians(theta_deg)
    lo = math.asin(1.0 / M) + 1e-7
    hi = math.radians(89.999)
    # 최대 회전각(이탈) 찾기
    n = 300
    bmax, tmax = lo, 0.0
    for i in range(1, n):
        b = lo + (hi - lo) * i / n
        t = theta_of_beta(M, b)
        if t > tmax:
            tmax, bmax = t, b
    if th > tmax + 1e-12:
        return None
    # 약한 해: lo → bmax 사이에서 θ가 th가 되는 첫 지점
    a, b = lo, bmax
    for _ in range(80):
        m = 0.5 * (a + b)
        if theta_of_beta(M, m) < th:
            a = m
        else:
            b = m
    weak = 0.5 * (a + b)
    if not strong:
        return weak
    # 강한 해: bmax → 90° 사이
    a, b = bmax, math.radians(89.99)
    for _ in range(80):
        m = 0.5 * (a + b)
        if theta_of_beta(M, m) > th:
            a = m
        else:
            b = m
    return 0.5 * (a + b)


def shock_from_Mn(Mn):
    """수직충격파 관계 — p2/p1, ρ2/ρ1, M2(충격파 뒤)."""
    if Mn <= 1.0:
        return 1.0, 1.0, 1.0
    p2 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn * Mn - 1.0)
    rho2 = (GAMMA + 1.0) * Mn * Mn / ((GAMMA - 1.0) * Mn * Mn + 2.0)
    M2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * Mn * Mn) /
                   (GAMMA * Mn * Mn - 0.5 * (GAMMA - 1.0)))
    return p2, rho2, M2


def p0_ratio_normal(M):
    """수직충격파 총압력 회복률 p₀₂/p₀₁."""
    if M <= 1.0:
        return 1.0
    Mn = M
    return (((GAMMA + 1.0) * Mn * Mn / (2.0 + (GAMMA - 1.0) * Mn * Mn)) ** (GAMMA / (GAMMA - 1.0)) *
            ((GAMMA + 1.0) / (2.0 * GAMMA * Mn * Mn - (GAMMA - 1.0))) ** (1.0 / (GAMMA - 1.0)))


@lru_cache(maxsize=None)
def oblique_shock(M, theta_deg):
    """평면 경사충격파(약한 해) — β, M2, p2/p1, p0₂/p0₁."""
    beta = beta_oblique(M, theta_deg)
    if beta is None:
        return None
    Mn = M * math.sin(beta)
    p2, rho2, M2n = shock_from_Mn(Mn)
    M2 = M2n / math.sin(beta - math.radians(theta_deg))
    p0 = p0_ratio_normal(Mn)
    return dict(beta=beta, beta_deg=math.degrees(beta), Mn=Mn, M2=M2,
                p2=p2, rho2=rho2, p0=p0)


# ---------------------------------------------------------------------------
# 2D 다단 램프 — Oswatitsch 최적 분배
# ---------------------------------------------------------------------------
def ramp_series(M, thetas, terminal_shock=True):
    """램프 회전각 목록 → 각 단 결과와 전체 회복률·압력비·목 마하수."""
    m = M
    p_cum, p0_cum = 1.0, 1.0
    stages = []
    for th in thetas:
        r = oblique_shock(m, th)
        if r is None:
            return None
        stages.append(dict(theta=th, **r, M_in=m))
        p_cum *= r["p2"]
        p0_cum *= r["p0"]
        m = r["M2"]
    m_throat = m
    p0_comp = p0_cum
    if terminal_shock:
        p_n, _, _ = shock_from_Mn(m)
        p_cum *= p_n
        p0_cum *= p0_ratio_normal(m)
    return dict(stages=stages, M_throat=m_throat, p_ratio=p_cum,
                p0_ratio=p0_cum, p0_comp=p0_comp, thetas=list(thetas))


def _search_split(M, N, total):
    """회전각 합 total(도)을 N단 최적 분배 — 격자 탐색 + 좌표 정밀화."""
    if N == 1:
        return (total,)
    if N == 2:
        cands = [(total * i / 80.0, total * (80 - i) / 80.0) for i in range(1, 80)]
    else:
        cands = []
        step = total / 40.0
        for i in range(1, 40):
            for j in range(1, 40 - i):
                k = 40 - i - j
                cands.append((step * i, step * j, step * k))
    best, best_rec = None, -1.0
    for c in cands:
        r = ramp_series(M, c)
        if r and r["p0_ratio"] > best_rec:
            best, best_rec = c, r["p0_ratio"]
    # 좌표 정밀화 (마지막 각이 합을 맞춘다)
    splits = list(best)
    for _ in range(3):
        for i in range(N - 1):
            lo = max(0.05, splits[i] - 1.0)
            hi = splits[i] + 1.0
            base = splits[i]
            for _ in range(30):
                d = (hi - lo) / 3.0
                x1, x2 = lo + d, hi - d
                c1 = list(splits); c1[i] = x1; c1[-1] = total - sum(c1[:-1])
                c2 = list(splits); c2[i] = x2; c2[-1] = total - sum(c2[:-1])
                if min(c1) <= 0.01 or min(c2) <= 0.01:
                    break
                r1, r2 = ramp_series(M, c1), ramp_series(M, c2)
                f1 = r1["p0_ratio"] if r1 else -1.0
                f2 = r2["p0_ratio"] if r2 else -1.0
                if f1 < f2:
                    lo = x1
                else:
                    hi = x2
            splits[i] = 0.5 * (lo + hi)
            splits[-1] = total - sum(splits[:-1])
    splits = [round(x, 2) for x in splits]
    splits[-1] = round(total - sum(splits[:-1]), 2)
    return tuple(splits)


# ---------------------------------------------------------------------------
# 축대칭 원추 충격파 — Taylor–Maccoll
# ---------------------------------------------------------------------------
def _tm_integrate(M, beta, thc, n=100):
    """β(충격파각)에서 θc(원추 반각)까지 RK4 적분. 특이점( a²−Vθ²≤0 )이면 None."""
    a0sq = 1.0 + 0.5 * (GAMMA - 1.0) * M * M
    Mn1 = M * math.sin(beta)
    rho_ratio = (GAMMA + 1.0) * Mn1 * Mn1 / ((GAMMA - 1.0) * Mn1 * Mn1 + 2.0)
    Vr = M * math.cos(beta)
    Vth = -M * math.sin(beta) / rho_ratio
    dth = (thc - beta) / n
    th = beta

    def deriv(th_, vr, vth):
        a2 = a0sq - 0.5 * (GAMMA - 1.0) * (vr * vr + vth * vth)
        return vth, (vr * vth * vth - a2 * (2.0 * vr + vth / math.tan(th_))) / (a2 - vth * vth)

    for _ in range(n):
        a2 = a0sq - 0.5 * (GAMMA - 1.0) * (Vr * Vr + Vth * Vth)
        if a2 - Vth * Vth <= 1e-4:
            return None
        k1 = deriv(th, Vr, Vth)
        k2 = deriv(th + dth / 2, Vr + k1[0] * dth / 2, Vth + k1[1] * dth / 2)
        k3 = deriv(th + dth / 2, Vr + k2[0] * dth / 2, Vth + k2[1] * dth / 2)
        k4 = deriv(th + dth, Vr + k3[0] * dth, Vth + k3[1] * dth)
        Vr += dth / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        Vth += dth / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        th += dth
        if not math.isfinite(Vth):
            return None
    return Vr, Vth


def cone_shock_beta(M, theta_c_deg, n=100, nscan=30):
    """원추 반각 θc에 대한 원추 충격파각 β(rad) — 테일러–매콜 경계값."""
    thc = math.radians(theta_c_deg)
    bw = beta_oblique(M, theta_c_deg)
    if bw is None:
        return None
    # 1) 거친 스캔으로 '유효한(특이점 없이 적분되는)' 구간을 찾는다
    valid = []
    for i in range(nscan + 1):
        b = thc + (bw - thc) * i / nscan
        r = _tm_integrate(M, b, thc, n)
        if r is not None:
            valid.append((b, r[1]))
    if not valid:
        return None
    # 2) 가장 작은 β의 유효점 근처를 잘게 훑어 Vθ = 0 교차를 찾는다
    b0, w0 = valid[0]
    step = (bw - thc) / nscan
    lo_b = max(thc + 1e-7, b0 - 3.0 * step)
    br = None
    prev = None
    K = 120
    for i in range(K + 1):
        b = lo_b + (b0 - lo_b) * i / K
        r = _tm_integrate(M, b, thc, n)
        w = None if r is None else r[1]
        if w is not None and prev is not None and prev[1] <= 0.0 < w:
            br = (prev[0], b)
            break
        if w is not None:
            prev = (b, w)
    if br is None:
        # w0 자체가 0 근처인 경우
        if abs(w0) < 1e-4:
            return b0
        for i in range(1, len(valid)):
            b1, w1 = valid[i]
            if valid[i - 1][1] <= 0.0 < w1:
                br = (valid[i - 1][0], b1)
                break
    if br is None:
        return None
    a, c = br
    for _ in range(40):
        m = 0.5 * (a + c)
        r = _tm_integrate(M, m, thc, n)
        if r is None:
            return None
        if r[1] > 0.0:
            c = m
        else:
            a = m
    return 0.5 * (a + c)


@lru_cache(maxsize=None)
def cone_shock(M, theta_c_deg):
    """원추 충격파 — β, M_n, M₂(충격파 직후), p₂/p₁, p0₂/p0₁."""
    beta = cone_shock_beta(M, theta_c_deg)
    if beta is None:
        return None
    Mn = M * math.sin(beta)
    p2, rho2, _ = shock_from_Mn(Mn)
    p0 = p0_ratio_normal(Mn)
    # 충격파 직후 속도 성분(수직 성분만 1/ρ2로 줄고 접선 성분은 그대로) → M2
    Vr2 = M * math.cos(beta)
    Vth2 = -M * math.sin(beta) / rho2
    V2 = math.hypot(Vr2, Vth2)
    a0sq = 1.0 + 0.5 * (GAMMA - 1.0) * M * M
    a2 = math.sqrt(a0sq - 0.5 * (GAMMA - 1.0) * V2 * V2)
    M2 = V2 / a2
    # 충격파 직후 유동의 편향각(원추면보다 작다 — 뒤이어 등엔트로피 압축)
    delta = beta + math.atan(Vth2 / Vr2)
    # 원추면 위(θ=θc)까지 적분해 표면 마하수 — 충격파 뒤 등엔트로피 압축의 결과
    thc = math.radians(theta_c_deg)
    rs = _tm_integrate(M, beta, thc, 100)
    if rs is not None and rs[0] > 0.0:
        Vsurf = rs[0]
        a_surf = math.sqrt(a0sq - 0.5 * (GAMMA - 1.0) * Vsurf * Vsurf)
        M_surf = Vsurf / a_surf
    else:
        M_surf = M2
    return dict(beta=beta, beta_deg=math.degrees(beta), Mn=Mn, M2=M2,
                M_surf=M_surf, p2=p2, p0=p0, delta_deg=math.degrees(delta))


def spike_series(M, cones, terminal_shock=True):
    """다단 스파이크 개념 모델 — 단 사이 흐름을 균일·원추면과 나란하다고 단순화."""
    m = M
    p_cum, p0_cum = 1.0, 1.0
    stages = []
    for th in cones:
        r = cone_shock(m, th)
        if r is None:
            return None
        stages.append(dict(theta=th, **r, M_in=m))
        p_cum *= r["p2"]
        p0_cum *= r["p0"]
        m = r["M_surf"]     # 원추면 위 마하수(등엔트로피 압축 뒤)가 다음 단의 입력
    M_throat = m
    p0_comp = p0_cum
    if terminal_shock:
        p_n, _, _ = shock_from_Mn(m)
        p_cum *= p_n
        p0_cum *= p0_ratio_normal(m)
    return dict(stages=stages, M_throat=M_throat, p_ratio=p_cum, p0_ratio=p0_cum, p0_comp=p0_comp)


def _opt_cones(M, N, total):
    """원추 반각 합 total을 N단으로 나누는 최적 분배(개념 모델) — 2D 램프 최적해에서 출발해 좌표 정밀화."""
    if N == 1:
        return (total,)
    splits = list(_search_split(M, N, total))

    def rec_of(c):
        if min(c) <= 0.01:
            return -1.0
        r = spike_series(M, c)
        return r["p0_ratio"] if r else -1.0

    for _ in range(2):
        for i in range(N - 1):
            lo = max(0.05, splits[i] - 1.0)
            hi = splits[i] + 1.0
            for _ in range(16):
                d = (hi - lo) / 3.0
                x1, x2 = lo + d, hi - d
                c1 = list(splits); c1[i] = x1; c1[-1] = total - sum(c1[:-1])
                c2 = list(splits); c2[i] = x2; c2[-1] = total - sum(c2[:-1])
                f1, f2 = rec_of(c1), rec_of(c2)
                if f1 < f2:
                    lo = x1
                else:
                    hi = x2
            splits[i] = 0.5 * (lo + hi)
            splits[-1] = total - sum(splits[:-1])
    return tuple(round(x, 1) for x in splits)


# ---------------------------------------------------------------------------
# 면적–마하, 칸트로비츠 시동 한계, 부세만
# ---------------------------------------------------------------------------
def area_ratio(M):
    """A/A*(M) — 등엔트로피 면적비."""
    if abs(M - 1.0) < 1e-9:
        return 1.0
    k = (GAMMA + 1.0) / 2.0
    return (1.0 / M) * ((2.0 / (GAMMA + 1.0)) * (1.0 + 0.5 * (GAMMA - 1.0) * M * M)) ** ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def mach_from_area_sup(AR):
    """A/A* → 초음속 마하수(이분법)."""
    lo, hi = 1.0000001, 20.0
    while area_ratio(hi) < AR:
        hi *= 1.5
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if area_ratio(m) < AR:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def mach_from_area_sub(AR):
    """A/A* → 아음속 마하수(이분법)."""
    lo, hi = 1e-6, 1.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if area_ratio(m) > AR:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def mass_flux_fn(M):
    """무차원 질량유량 함수 F(M) = M (1+(γ−1)/2 M²)^{-(γ+1)/(2(γ−1))}."""
    return M * (1.0 + 0.5 * (GAMMA - 1.0) * M * M) ** (-(GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def kantrowitz_cr(M):
    """칸트로비츠 시동 한계 수축비 A_포획/A_목 = F(1)/F(M₂n)."""
    if M <= 1.0:
        return 1.0
    _, _, M2n = shock_from_Mn(M)
    return mass_flux_fn(1.0) / mass_flux_fn(M2n)


def busemann_info(M):
    """부세만 — 이상(등엔트로피→목 마하 1)과 칸트로비츠 한계 절단형."""
    cr_ideal = area_ratio(M)                 # A_포획/A*(M∞)  (등엔트로피 압축비)
    cr_k = kantrowitz_cr(M)
    # 절단형: 수축비를 CR_K로 제한 → 목 마하 M_t>1 (등엔트로피)
    ar_t = cr_ideal / cr_k
    if ar_t <= 1.0:
        M_t, rec_t, pr_t = 1.0, 1.0, 1.0
    else:
        M_t = mach_from_area_sup(ar_t)
        p_isen = ((1.0 + 0.5 * (GAMMA - 1.0) * M * M) /
                  (1.0 + 0.5 * (GAMMA - 1.0) * M_t * M_t)) ** (GAMMA / (GAMMA - 1.0))
        p_n, _, _ = shock_from_Mn(M_t)
        rec_t = p0_ratio_normal(M_t)
        pr_t = p_isen * p_n
    return dict(cr_ideal=cr_ideal, cr_k=cr_k, M_t=M_t, rec_trunc=rec_t, p_ratio_trunc=pr_t,
                M_sub=mach_from_area_sub(1.0 / cr_ideal * cr_ideal / 1.0) if False else None)


# ---------------------------------------------------------------------------
# REST 덕트 형상 — 초타원 천이
# ---------------------------------------------------------------------------
def _superellipse_point(a, b, n, t):
    """초타원 |x/a|^n + |y/b|^n = 1 의 점 (a=반폭, b=반높이, t∈[0,2π))."""
    c, s = math.cos(t), math.sin(t)
    x = a * (abs(c) ** (2.0 / n)) * (1.0 if c >= 0 else -1.0)
    y = b * (abs(s) ** (2.0 / n)) * (1.0 if s >= 0 else -1.0)
    return x, y


def rest_station(frac):
    """천이 진행률 frac(0~1)에서 단면: 반폭 a, 반높이 b, 지수 n, 면적·둘레·수력지름."""
    # 매끄러운 천이 — cosine (S자) 곡선
    s = 0.5 * (1.0 - math.cos(math.pi * frac))
    a = 0.5 * (REST_W0 + (REST_W1 - REST_W0) * s)
    b = 0.5 * (REST_H0 + (REST_H1 - REST_H0) * s)
    n = 8.0 + (2.0 - 8.0) * s
    # 면적·둘레 — 수치 적분 (1,600점)
    area = 0.0
    perim = 0.0
    K = 1600
    pts = []
    for i in range(K):
        t = 2.0 * math.pi * i / K
        pts.append(_superellipse_point(a, b, n, t))
    for i in range(K):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % K]
        area += 0.5 * (x0 * y1 - x1 * y0)
        perim += math.hypot(x1 - x0, y1 - y0)
    area = abs(area)
    dh = 4.0 * area / perim
    return dict(frac=frac, a=a, b=b, n=n, width=2 * a, height=2 * b, area=area,
                perimeter=perim, dh=dh, aspect=a / b)


def rest_circle_radius():
    st = rest_station(1.0)
    return math.sqrt(st["area"] / math.pi)


# ---------------------------------------------------------------------------
# 본 계산
# ---------------------------------------------------------------------------
def main():
    T0, p0, rho0, a0 = isa(ALT)
    V0 = M_DESIGN * a0
    q0 = 0.5 * rho0 * V0 * V0

    # --- 다단 램프 (마하 5 설계점) ---
    splits = {}
    ramp_res = {}
    for N in (1, 2, 3):
        sp = _search_split(M_DESIGN, N, THETA_TOTAL)
        splits[N] = sp
        ramp_res[N] = ramp_series(M_DESIGN, sp)

    # --- 스파이크 (마하 5 설계점) ---
    cones3 = _opt_cones(M_DESIGN, 3, THETA_TOTAL)
    spike3 = spike_series(M_DESIGN, cones3) if cones3 else None
    cones1 = (THETA_TOTAL,)
    spike1 = spike_series(M_DESIGN, cones1)

    # --- 부세만 / 칸트로비츠 (마하 5) ---
    bus = busemann_info(M_DESIGN)

    # --- REST (마하 5) ---
    rest0 = rest_station(0.0)
    rest1 = rest_station(1.0)
    r_circ = rest_circle_radius()
    cr_rest = rest0["area"] / rest1["area"]

    # =====================================================================
    # 출력 1 — 설계 한 묶음
    # =====================================================================
    rows = []

    def add(item, val, unit="", note=""):
        rows.append((item, val, unit, note))

    add("flight_mach", round(M_DESIGN, 2), "-", "설계점 비행 마하수")
    add("flight_alt_m", ALT, "m", "고도 20 km (성층권)")
    add("T_inf", round(T0, 2), "K", "자유류 정온도")
    add("p_inf", round(p0, 1), "Pa", "자유류 정압")
    add("rho_inf", round(rho0, 4), "kg/m3", "자유류 밀도")
    add("a_inf", round(a0, 2), "m/s", "음속")
    add("V_inf", round(V0, 1), "m/s", "비행속도")
    add("q_inf", round(q0, 0), "Pa", "동압")

    add("theta_total_deg", THETA_TOTAL, "deg", "2D 램프·스파이크 회전각 합 (마하 2~6 비교 공통)")
    add("normal_shock_p0_ratio", round(p0_ratio_normal(M_DESIGN), 4), "-", "수직충격파 총압력 회복률 (기준)")

    for N in (1, 2, 3):
        r = ramp_res[N]
        add("ramp%d_thetas_deg" % N, " / ".join("%.1f" % t for t in r["thetas"]), "deg", "Oswatitsch 최적 분배")
        add("ramp%d_betas_deg" % N, " / ".join("%.1f" % s["beta_deg"] for s in r["stages"]), "deg", "램프 충격파각")
        add("ramp%d_M_after_deg" % N, " / ".join("%.2f" % s["M2"] for s in r["stages"]), "-", "각 충격파 뒤 마하수")
        add("ramp%d_p_stage" % N, " / ".join("%.2f" % s["p2"] for s in r["stages"]), "-", "각 충격파 정압비 p2/p1")
        add("ramp%d_p0_stage" % N, " / ".join("%.3f" % s["p0"] for s in r["stages"]), "-", "각 충격파 총압력 회복률")
        add("ramp%d_p_ratio_total" % N, round(r["p_ratio"], 1), "-", "램프 충격파+목 수직충격파 정압비")
        add("ramp%d_M_throat" % N, round(r["M_throat"], 2), "-", "목 도달 마하수(수직충격파 전)")
        add("ramp%d_p0_compression" % N, round(r["p0_comp"], 4), "-", "램프 충격파만의 총압력 회복률(수직충격파 전)")
        add("ramp%d_p0_ratio_total" % N, round(r["p0_ratio"], 4), "-", "램프 충격파+목 수직충격파 총압력 회복률")

    if spike3:
        add("spike3_cones_deg", " / ".join("%.1f" % t for t in cones3), "deg", "3원추 스파이크 반각(개념 모델 최적)")
        add("spike3_betas_deg", " / ".join("%.2f" % s["beta_deg"] for s in spike3["stages"]), "deg", "테일러–매콜 원추 충격파각")
        add("spike3_p0_stage", " / ".join("%.3f" % s["p0"] for s in spike3["stages"]), "-", "원추 충격파별 회복률")
        add("spike3_M_after_deg", " / ".join("%.2f" % st["M_surf"] for st in spike3["stages"]), "-", "각 원추면 위 마하수")
        add("spike3_M_throat", round(spike3["M_throat"], 2), "-", "목 도달 마하수")
        add("spike3_p0_compression", round(spike3["p0_comp"], 4), "-", "원추 충격파만의 총압력 회복률(등엔트로피 압축 포함)")
        add("spike3_p0_ratio_total", round(spike3["p0_ratio"], 4), "-", "원추 충격파+목 수직충격파 회복률")
    add("spike1_20deg_beta_deg", round(spike1["stages"][0]["beta_deg"], 2), "deg", "20° 단원추 충격파각")
    add("spike1_20deg_p0_shock", round(spike1["stages"][0]["p0"], 4), "-", "20° 단원추 충격파 회복률(충격파만)")
    add("spike1_20deg_p0_total", round(spike1["p0_ratio"], 4), "-", "20° 단원추+목 수직충격파 회복률")
    add("wedge1_20deg_p0_total", round(ramp_series(M_DESIGN, (20.0,))["p0_ratio"], 4), "-", "20° 평면 쐐기+목 수직충격파 회복률")
    w20 = oblique_shock(M_DESIGN, 20.0)
    add("wedge1_20deg_beta_deg", round(w20["beta_deg"], 2), "deg", "20° 평면 쐐기 충격파각")
    add("wedge1_20deg_p0_shock", round(w20["p0"], 4), "-", "20° 평면 쐐기 충격파 회복률(충격파만)")

    add("kantrowitz_CR_M5", round(bus["cr_k"], 3), "-", "마하 5 칸트로비츠 최대 수축비 (자기시동)")
    add("busemann_ideal_CR", round(bus["cr_ideal"], 1), "-", "이상 부세만 등엔트로피 압축 수축비 A/A*")
    add("busemann_ideal_p0_ratio", 1.0, "-", "이상 부세만(목 마하 1) 총압력 회복률")
    add("busemann_trunc_M_throat", round(bus["M_t"], 2), "-", "칸트로비츠 한계까지 줄인 절단형 목 마하수")
    add("busemann_trunc_p0_ratio", round(bus["rec_trunc"], 4), "-", "절단형 목 수직충격파 회복률")
    add("busemann_trunc_p_ratio", round(bus["p_ratio_trunc"], 2), "-", "절단형 등엔트로피+수직충격파 정압비")

    add("rest_capture_area", round(rest0["area"], 5), "m2", "사각 포획면 0.20 × 0.10 m")
    add("rest_capture_perimeter", round(rest0["perimeter"], 4), "m", "둘레")
    add("rest_throat_area", round(rest1["area"], 5), "m2", "타원 목 0.144 × 0.116 m")
    add("rest_throat_perimeter", round(rest1["perimeter"], 4), "m", "타원 둘레")
    add("rest_contraction", round(cr_rest, 3), "-", "수축비 A_포획/A_목 (칸트로비츠 한계 이하)")
    add("rest_transition_length", REST_L, "m", "사각→타원 천이 길이")
    add("rest_circle_radius", round(r_circ, 4), "m", "같은 면적의 원형 연소기 입구 반지름")
    add("rest_throat_hydraulic_d", round(rest1["dh"], 4), "m", "수력지름 4A/P")
    add("rest_length_diameter_ratio", round(REST_L / rest1["dh"], 2), "-", "천이 길이 / 목 수력지름")

    with open(os.path.join(HERE, "design_inlet.csv"), "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["item", "value", "unit", "note"])
        for r in rows:
            w.writerow(r)

    # =====================================================================
    # 출력 2 — 스윕
    # =====================================================================
    # 헤더: group, series, mach, x, v1..v6, note
    with open(os.path.join(HERE, "design_inlet_sweep.csv"), "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["group", "series", "mach", "x", "v1", "v2", "v3", "v4", "v5", "v6", "note"])

        # --- ramps / normal: 마하 2~6 (0.25 간격) ---
        for mi in range(200, 626, 25):
            M = mi / 100.0
            w.writerow(["normal", "normal", round(M, 2), 0, round(p0_ratio_normal(M), 5),
                        round(shock_from_Mn(M)[0], 3), round(M, 3), "", "", 1.0, "수직충격파"])
            for N in (1, 2, 3):
                sp = _search_split(M, N, THETA_TOTAL)
                r = ramp_series(M, sp)
                if r is None:
                    continue
                w.writerow(["ramps", "n%d" % N, round(M, 2), THETA_TOTAL,
                            round(r["p0_ratio"], 5), round(r["p_ratio"], 2), round(r["M_throat"], 3),
                            round(sp[0], 2), round(r["stages"][-1]["beta_deg"], 2),
                            round(r["p0_comp"], 5),
                            "분배 " + "+".join("%.1f" % x for x in sp)])

        # --- conical vs wedge: θ 10°, 20°, 마하 2~6 (0.25) ---
        for mi in range(200, 601, 25):
            M = mi / 100.0
            for th in (10.0, 20.0):
                ow = oblique_shock(M, th)
                cs = cone_shock(M, th)
                if ow:
                    w.writerow(["conical", "wedge%.0f" % th, round(M, 2), th, round(ow["beta_deg"], 2),
                                round(ow["p0"], 5), round(ow["M2"], 3), round(ow["p2"], 3), "", "", "평면 쐐기"])
                if cs:
                    w.writerow(["conical", "cone%.0f" % th, round(M, 2), th, round(cs["beta_deg"], 2),
                                round(cs["p0"], 5), round(cs["M2"], 3), round(cs["p2"], 3),
                                round(cs["delta_deg"], 2), "", "원추(테일러–매콜)"])

        # --- kantrowitz / busemann: 마하 1.5~8 ---
        for mi in range(150, 801, 10):
            M = mi / 100.0
            b = busemann_info(M)
            w.writerow(["kantrowitz", "CR_K", round(M, 2), round(b["cr_k"], 4),
                        round(b["cr_ideal"], 3), round(b["M_t"], 3), round(b["rec_trunc"], 5),
                        round(b["p_ratio_trunc"], 3), "", "",
                        "CR_K=포획/목, A/A*=등엔트로피 수축비, M_t=절단형 목 마하"])

        # --- rest: 천이 0~1 (41점) + 원형 연소기 입구 (별도 flag) ---
        for i in range(41):
            frac = i / 40.0
            st = rest_station(frac)
            w.writerow(["rest", "duct", "", round(frac * REST_L, 4),
                        round(st["width"], 4), round(st["height"], 4), round(st["area"], 5),
                        round(st["perimeter"], 4), round(st["dh"], 4), round(st["n"], 3),
                        "x/L=%.2f" % frac])
        # 원형 연소기 입구 (반지름 r_circ, 같은 면적)
        area_c = math.pi * r_circ * r_circ
        w.writerow(["rest", "circle", "", round(REST_L + REST_L_DIFF, 4),
                    round(2 * r_circ, 4), round(2 * r_circ, 4), round(area_c, 5),
                    round(2 * math.pi * r_circ, 4), round(2 * r_circ, 4), 2.0, "원형 연소기 입구"])

    print("CSV 작성: design_inlet.csv, design_inlet_sweep.csv")
    print("설계점 마하 %.1f, 고도 %.0f km: T %.2f K, p %.1f Pa, V %.1f m/s" % (M_DESIGN, ALT / 1000, T0, p0, V0))
    for N in (1, 2, 3):
        r = ramp_res[N]
        print("  %d단 램프 %s → 회복률(수직포함) %.4f, 압축계 %.4f, 목 M %.2f, 정압비 %.1f" %
              (N, r["thetas"], r["p0_ratio"], r["p0_comp"], r["M_throat"], r["p_ratio"]))
    print("  수직충격파 회복률 %.4f" % p0_ratio_normal(M_DESIGN))
    if spike3:
        print("  3원추 스파이크 %s → 회복률(수직포함) %.4f, 압축계 %.4f, 목 M %.2f" % (cones3, spike3["p0_ratio"], spike3["p0_comp"], spike3["M_throat"]))
    print("  칸트로비츠 CR_K %.3f vs 부세만 이상 CR %.1f, 절단형 M_t %.2f 회복률 %.4f" %
          (bus["cr_k"], bus["cr_ideal"], bus["M_t"], bus["rec_trunc"]))
    print("  REST 수축비 %.3f (포획 %.4f → 목 %.4f m2), 목 수력지름 %.4f m" %
          (cr_rest, rest0["area"], rest1["area"], rest1["dh"]))


if __name__ == "__main__":
    main()
