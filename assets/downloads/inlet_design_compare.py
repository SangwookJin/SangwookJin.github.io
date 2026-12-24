#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
inlet_design_compare.py — 23편 「공기흡입구 총람」 2부(4~6장) 계산기
=====================================================================
표준 라이브러리만 쓴다.  python3 inlet_design_compare.py

계산하는 것
-----------
1) 마하 1.5 ~ 6.0 (0.25 간격) 흡입구 회복률 비교
   · 단일 수직충격파                    π_d = p02/p01 (normal shock)
   · 2단 경사충격파 + 목 수직충격파     회전각 합까지 최적화(Oswatitsch 등강도 분배)
   · 3단 경사충격파 + 목 수직충격파     같은 방법
   · 원뿔 스파이크(SR-71형 근사)        13° 원추 충격파(테일러–마콜) + 등엔트로피 내부압축
                                        (목 마하 1.35 고정) + 목 수직충격파
   · MIL-E-5008B 기준선                 1 − 0.075(M−1)^1.35  (M 1~5),  800/(M⁴+935) (M > 5)
   · 칸트로비츠 시동 한계 수축비 CR_K, 등엔트로피 면적비 A/A* 와 그 비
2) 4장 — 격리부 길이(Waltrup–Billig 1973 경험식) 예제, M 3.0 칸트로비츠 한계 vs 등엔트로피 한계
3) 5장 — 모드 천이 두 덕트 질량유량 분배(터보 30 % ↔ 램 70 %)와 압력 손실,
   스플리터 회전각에 따른 포획 면적비 변화
4) 6장 — M 3.0 3단 Oswatitsch 최적 회복률 단별 검산, 40-프로브(8×5) AIP DC60 계산

한계
  · 무점성·1차원 충격파 이론. 경계층·누설·바이패스·충격파열·연소기 배압은 뺐다.
  · 2단·3단 램프는 ‘램프 회전각 합을 마하마다 최적화’한 1차원 최적해다(2장 그림 2-8은
    회전각 합을 20°로 고정해 비교했다 — 6장 그림 6-1은 이 최적해를 쓴다).
    마지막 램프 뒤에는 목 수직충격파가 선다고 모사했다(고전 비교 모델).
  · 원뿔 스파이크는 13° 원추 충격파 뒤 등엔트로피 내부압축을 거쳐 목 마하 1.35에서
    수직충격파가 서는 이상 혼합압축 모델이다. 블리드·바이패스·점성 손실이 없어 실제
    SR-71(마하 3.2에서 π_d 0.809)보다 높게 나온다 — ‘이상 상한’으로 읽는다.
    마하 1.6 미만에서는 13° 원추가 약한 충격파를 만들지 못해(스파이크 후퇴·아음속 모드)
    값을 내지 않는다.
  · Waltrup–Billig 식은 원형 덕트 실험(1.53 ≤ M ≤ 2.72)에서 얻은 경험식이다. 마하 3 이상은
    외삽이며, 직사각형 덕트에는 Billig(1993) 수정식(Re_θ^1/5, 높이 H)을 쓴다.
  · DC60 예는 설명을 위해 만든 40개 프로브 값이다(실측이 아님).

출력 CSV (이 스크립트와 같은 폴더)
  · inlet_design_compare.csv — section · name · value · unit · note
"""
import csv
import math
import os
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
GAMMA = 1.4
R_AIR = 287.05
G0 = 9.80665


# ---------------------------------------------------------------------------
# 표준대기(0~32 km)와 등엔트로피 관계
# ---------------------------------------------------------------------------
def isa(h):
    """ISA(0~32 km) — h[m] → T[K], p[Pa], ρ[kg/m³], a[m/s]."""
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** (G0 / (R_AIR * 0.0065))
    elif h <= 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (R_AIR * T))
    else:
        T = 216.65 + 0.001 * (h - 20000.0)
        p = 5474.89 * (T / 216.65) ** (-G0 / (R_AIR * 0.001))
    rho = p / (R_AIR * T)
    a = math.sqrt(GAMMA * R_AIR * T)
    return T, p, rho, a


def isentropic_p0_over_p(M):
    return (1.0 + 0.5 * (GAMMA - 1.0) * M * M) ** (GAMMA / (GAMMA - 1.0))


def isentropic_T0_over_T(M):
    return 1.0 + 0.5 * (GAMMA - 1.0) * M * M


# ---------------------------------------------------------------------------
# 충격파 (수직·경사)
# ---------------------------------------------------------------------------
def shock_from_Mn(Mn):
    """수직 충격파(Mn = M sinβ) — p2/p1, ρ2/ρ1, M2n, p02/p01."""
    if Mn <= 1.0:
        return 1.0, 1.0, 1.0, 1.0
    p2p1 = 1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * (Mn * Mn - 1.0)
    r2r1 = (GAMMA + 1.0) * Mn * Mn / ((GAMMA - 1.0) * Mn * Mn + 2.0)
    M2 = math.sqrt((1.0 + 0.5 * (GAMMA - 1.0) * Mn * Mn) /
                   (GAMMA * Mn * Mn - 0.5 * (GAMMA - 1.0)))
    p02p01 = (((GAMMA + 1.0) * Mn * Mn / ((GAMMA - 1.0) * Mn * Mn + 2.0)) ** (GAMMA / (GAMMA - 1.0)) *
              ((GAMMA + 1.0) / (2.0 * GAMMA * Mn * Mn - (GAMMA - 1.0))) ** (1.0 / (GAMMA - 1.0)))
    return p2p1, r2r1, M2, p02p01


def p0_ratio_normal(M):
    return shock_from_Mn(M)[3]


def theta_of_beta(M, beta):
    """θ–β–M: tanθ = 2 cotβ (M² sin²β − 1) / (M²(γ + cos2β) + 2)."""
    sb = math.sin(beta)
    num = 2.0 / math.tan(beta) * (M * M * sb * sb - 1.0)
    den = M * M * (GAMMA + math.cos(2.0 * beta)) + 2.0
    return math.atan(num / den)


def beta_oblique(M, theta_deg, strong=False):
    """θ–β–M 약한 해(또는 강한 해) — 이분법."""
    th = math.radians(theta_deg)
    if theta_deg <= 0.0:
        return math.asin(min(1.0, 1.0 / M)) if M > 1.0 else math.pi / 2
    lo, hi = math.asin(1.0 / M), math.pi / 2
    best_beta, best_th = lo, -1.0
    N = 240
    for i in range(N + 1):
        b = lo + (hi - lo) * i / N
        t = theta_of_beta(M, b)
        if t > best_th:
            best_th, best_beta = t, b
    if th > best_th:
        return None
    a, b = (best_beta, math.pi / 2) if strong else (lo, best_beta)
    for _ in range(60):
        m = 0.5 * (a + b)
        if theta_of_beta(M, m) < th:
            a = m
        else:
            b = m
    return 0.5 * (a + b)


@lru_cache(maxsize=None)
def oblique_shock(M, theta_deg):
    b = beta_oblique(M, theta_deg)
    if b is None:
        return None
    Mn = M * math.sin(b)
    p2p1, r2r1, M2n, p0r = shock_from_Mn(Mn)
    M2 = M2n / math.sin(b - math.radians(theta_deg))
    return dict(beta=math.degrees(b), Mn=Mn, p2p1=p2p1, r2r1=r2r1, M2=M2, p0r=p0r)


def ramp_series(M, thetas, terminal_shock=True):
    """램프 회전각 리스트 → 각 단 β, M, p2/p1, p02/p01, 합계."""
    stages = []
    Mk = M
    p0tot, prtot = 1.0, 1.0
    for th in thetas:
        s = oblique_shock(round(Mk, 7), round(th, 6))
        if s is None:
            return None
        stages.append(dict(theta=th, beta=s["beta"], M_in=Mk, M_out=s["M2"], p2p1=s["p2p1"], p0r=s["p0r"]))
        Mk = s["M2"]
        p0tot *= s["p0r"]
        prtot *= s["p2p1"]
    rec_normal = p0_ratio_normal(Mk) if (terminal_shock and Mk > 1.0) else 1.0
    return dict(stages=stages, M_end=Mk, p0_comp=p0tot, p0_total=p0tot * rec_normal,
                p_ratio=prtot, p0_normal=rec_normal)


# ---------------------------------------------------------------------------
# 2단·3단 최적 램프 — Oswatitsch 등강도 분배에서 출발해 좌표 정밀화
# ---------------------------------------------------------------------------
def _eq_strength_angles(M, N, Mn):
    """모든 경사충격파의 수직 마하수 Mn이 같도록 회전각을 나눈다(오스와티츠)."""
    m = M
    ths = []
    for _ in range(N):
        if Mn >= m - 1e-9:
            return None
        beta = math.asin(Mn / m)
        th = theta_of_beta(m, beta)
        if th <= 1e-7:
            return None
        M2n = shock_from_Mn(Mn)[2]
        m2 = M2n / math.sin(beta - th)
        ths.append(math.degrees(th))
        m = m2
    return ths


def _rec_of(M, ths):
    r = ramp_series(M, ths, True)
    return None if r is None else r["p0_total"]


def optimal_ramps(M, N):
    """마하 M에서 N단 램프(+목 수직충격파)의 회복률을 최대로 하는 회전각."""
    if M <= 1.0:
        return None
    best = None
    lo, hi = 1.001, min(3.0, M - 0.02)
    # 1) 등강도(오스와티츠) 1변수 탐색 — Mn을 늘리며 회복률 최대점을 찾는다
    steps = 600
    for i in range(steps + 1):
        Mn = lo + (hi - lo) * i / steps
        ths = _eq_strength_angles(M, N, Mn)
        if ths is None:
            continue
        p = _rec_of(M, ths)
        if p is not None and (best is None or p > best[0]):
            best = (p, list(ths))
    if best is None:
        return None
    p, ths = best
    # 2) 각도 직접 좌표 정밀화(등강도에서 조금 벗어난 최적을 잡는다)
    for _ in range(60):
        improved = False
        for i in range(N):
            for sgn in (1.0, -1.0):
                c = list(ths)
                c[i] += sgn * 0.02
                r = _rec_of(M, c)
                if r is not None and r > p + 1e-8:
                    p, ths, improved = r, c, True
        if not improved:
            break
    return dict(p0_total=p, thetas=ths, total=sum(ths))


# ---------------------------------------------------------------------------
# 축대칭 원추 충격파 — Taylor–Maccoll
# ---------------------------------------------------------------------------
def _tm_integrate(M, beta, thc, n=80):
    """β(충격파각)에서 θc(원추 반각)까지 RK4 적분. 특이점이면 None."""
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


def cone_shock_beta(M, theta_c_deg, n=80, nscan=24):
    """원추 반각 θc에 대한 원추 충격파각 β(rad) — 테일러–매콜 경계값."""
    thc = math.radians(theta_c_deg)
    bw = beta_oblique(M, theta_c_deg)
    if bw is None:
        return None
    valid = []
    for i in range(nscan + 1):
        b = thc + (bw - thc) * i / nscan
        r = _tm_integrate(M, b, thc, n)
        if r is not None:
            valid.append((b, r[1]))
    if not valid:
        return None
    b0, w0 = valid[0]
    step = (bw - thc) / nscan
    lo_b = max(thc + 1e-7, b0 - 3.0 * step)
    br = None
    prev = None
    K = 100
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
    for _ in range(32):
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
    """원추 충격파 — β, M2(직후), M_surf(원추면 위, 등엔트로피 압축 뒤), p0비."""
    beta = cone_shock_beta(M, theta_c_deg)
    if beta is None:
        return None
    Mn = M * math.sin(beta)
    p2, rho2, _, p0 = shock_from_Mn(Mn)
    Vr2 = M * math.cos(beta)
    Vth2 = -M * math.sin(beta) / rho2
    V2 = math.hypot(Vr2, Vth2)
    a0sq = 1.0 + 0.5 * (GAMMA - 1.0) * M * M
    a2 = math.sqrt(a0sq - 0.5 * (GAMMA - 1.0) * V2 * V2)
    M2 = V2 / a2
    thc = math.radians(theta_c_deg)
    rs = _tm_integrate(M, beta, thc, 80)
    if rs is not None and rs[0] > 0.0:
        a_surf = math.sqrt(a0sq - 0.5 * (GAMMA - 1.0) * rs[0] * rs[0])
        M_surf = rs[0] / a_surf
    else:
        M_surf = M2
    return dict(beta_deg=math.degrees(beta), Mn=Mn, M2=M2, M_surf=M_surf, p2=p2, p0=p0)


def conical_spike(M, theta_c=13.0, M_throat=1.35):
    """SR-71형 근사 — 13° 원추 충격파 + 등엔트로피 내부압축(목 M_throat) + 목 수직충격파."""
    cs = cone_shock(round(M, 5), theta_c)
    if cs is None or cs["M_surf"] <= M_throat:
        return None
    rec = cs["p0"] * p0_ratio_normal(M_throat)
    return dict(beta_deg=cs["beta_deg"], M_surf=cs["M_surf"], p0_cone=cs["p0"],
                p0_throat_shock=p0_ratio_normal(M_throat), p0_total=rec)


def mil_e_5008b(M):
    """MIL-E-5008B 기준 회복률 — 1 − 0.075(M−1)^1.35 (1<M≤5), 800/(M⁴+935) (M>5)."""
    if M <= 1.0:
        return 1.0
    if M <= 5.0:
        return 1.0 - 0.075 * (M - 1.0) ** 1.35
    return 800.0 / (M ** 4 + 935.0)


# ---------------------------------------------------------------------------
# 면적–마하 · 칸트로비츠 시동 한계
# ---------------------------------------------------------------------------
def area_ratio(M):
    if abs(M - 1.0) < 1e-9:
        return 1.0
    return (1.0 / M) * ((2.0 / (GAMMA + 1.0)) * (1.0 + 0.5 * (GAMMA - 1.0) * M * M)) ** \
        ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def mach_from_area_sup(AR):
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


def mass_flux_fn(M):
    return M * (1.0 + 0.5 * (GAMMA - 1.0) * M * M) ** (-(GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def kantrowitz_cr(M):
    """칸트로비츠 한계 — 수직충격파를 삼키며 통과할 수 있는 최대 수축비 A_c/A_t."""
    if M <= 1.0:
        return 1.0
    M2n = shock_from_Mn(M)[2]
    return mass_flux_fn(1.0) / mass_flux_fn(M2n)


# ---------------------------------------------------------------------------
# 4장 — Waltrup–Billig 격리부(충격파열) 길이
# ---------------------------------------------------------------------------
def waltrup_billig(M_in, D, theta_m, Re_theta, pr, rectangular=False):
    """충격파열 길이 SCL[m].  pr = p3/p2 (격리부 배압비).
    원형 덕트(1973):  SCL = sqrt(D θ) · [50(pr−1) + 170(pr−1)²] / [(M²−1) Re_θ^(1/4)]
    직사각형(Billig 1993): D→H, Re_θ^(1/5)
    """
    dp = pr - 1.0
    rhs = 50.0 * dp + 170.0 * dp * dp
    exp = 5 if rectangular else 4
    den = (M_in * M_in - 1.0) * (Re_theta ** (1.0 / exp))
    return math.sqrt(D * theta_m) * rhs / den, rhs, den


# ---------------------------------------------------------------------------
# 6장 — 40-프로브(8×5) AIP DC60
# ---------------------------------------------------------------------------
# 반경 0.20 m 원형 AIP, 8개 레이크(45° 간격) × 5개 프로브(반경 0.04~0.19 m)
# 각 프로브 정체압 p_t [kPa]. 한쪽(–90° 부근) 부채꼴이 낮은 ‘예시’ 배열.
_DC60_PT = {
    # rake:  [r=0.04, 0.08, 0.12, 0.16, 0.19]
    0: [98.5, 96.8, 93.5, 88.5, 81.5],   # 0°   (이 부채꼴이 가장 낮다)
    1: [100.3, 99.8, 98.1, 95.2, 92.0],   # 45°
    2: [100.8, 100.5, 99.6, 98.0, 96.2],  # 90°
    3: [101.0, 100.8, 100.2, 99.2, 98.1], # 135°
    4: [101.0, 100.9, 100.5, 99.8, 99.0], # 180°
    5: [100.9, 100.7, 100.1, 99.0, 97.8], # 225°
    6: [100.5, 100.2, 99.2, 97.6, 95.6],  # 270°
    7: [99.9, 99.4, 97.9, 95.0, 91.8],    # 315°
}
_DC60_R = [0.04, 0.08, 0.12, 0.16, 0.19]
_DC60_Q = 25.0  # AIP 평균 동압 [kPa] (예)


def dc60_40probe(q_avg=_DC60_Q, sector=60.0):
    """8×5 40-프로브 배열로 DC60 = (p̄ − p̄_60,min)/q̄ 를 계산한다.
    프로브 무게는 안쪽 레이크가 덮는 고리 면적(면적 가중). 60° 부채꼴은
    0°~360°를 1°씩 돌리며 그 안에 드는 프로브를 면적 가중 평균한다."""
    probes = []  # (angle_deg, r, pt, weight)
    edges = [0.0] + [( _DC60_R[i] + _DC60_R[i + 1]) / 2.0 for i in range(4)] + [0.20]
    for k in range(8):
        ang = k * 45.0
        for j in range(5):
            r = _DC60_R[j]
            w = 0.5 * (edges[j + 1] ** 2 - edges[j] ** 2)  # ∝ 고리 면적
            probes.append((ang, r, _DC60_PT[k][j], w))
    wsum = sum(p[3] for p in probes)
    p_avg = sum(p[2] * p[3] for p in probes) / wsum
    best = None
    for start in range(0, 360):
        lo = start % 360
        sel = [p for p in probes if ((p[0] - lo) % 360.0) <= sector]
        if not sel:
            continue
        ws = sum(p[3] for p in sel)
        pm = sum(p[2] * p[3] for p in sel) / ws
        if best is None or pm < best[0]:
            best = (pm, lo, len(sel))
    p60_min, start, n = best
    dc60 = (p60_min - p_avg) / q_avg
    return dict(p_avg=p_avg, p60_min=p60_min, sector_start=start, n=n, q_avg=q_avg,
                dc60=dc60, abs_dc60=abs(dc60), n_probes=40)


# ---------------------------------------------------------------------------
# 본 계산
# ---------------------------------------------------------------------------
def main():
    rows = []

    def add(section, name, value, unit="", note=""):
        sval = f"{value:.6g}" if isinstance(value, float) else str(value)
        rows.append(dict(section=section, name=name, value=sval, unit=unit, note=note))

    # ---- 1) 마하 1.5 ~ 6.0 회복률 비교 ----
    Ms = [round(1.5 + 0.25 * i, 2) for i in range(19)]
    best_cache = {}
    for M in Ms:
        ns = p0_ratio_normal(M) if M > 1.0 else 1.0
        mil = mil_e_5008b(M)
        r2 = optimal_ramps(M, 2)
        r3 = optimal_ramps(M, 3)
        cs = conical_spike(M)
        crk = kantrowitz_cr(M)
        ar = area_ratio(M)
        best_cache[M] = dict(ns=ns, mil=mil, r2=r2, r3=r3, cs=cs, crk=crk, ar=ar)
        sec = f"compare_M{M:.2f}"
        add(sec, "normal_shock", round(ns, 5), "-", "단일 수직충격파 p02/p01")
        add(sec, "ramp2_pi_d", round(r2["p0_total"], 5) if r2 else "", "-",
            ("2단 최적 %.2f°+%.2f°" % tuple(r2["thetas"])) if r2 else "해 없음")
        if r2:
            add(sec, "ramp2_theta1", round(r2["thetas"][0], 3), "deg", "")
            add(sec, "ramp2_theta2", round(r2["thetas"][1], 3), "deg", "")
            add(sec, "ramp2_total", round(r2["total"], 3), "deg", "회전각 합")
        add(sec, "ramp3_pi_d", round(r3["p0_total"], 5) if r3 else "", "-",
            ("3단 최적 %.2f°+%.2f°+%.2f°" % tuple(r3["thetas"])) if r3 else "해 없음")
        if r3:
            add(sec, "ramp3_theta1", round(r3["thetas"][0], 3), "deg", "")
            add(sec, "ramp3_theta2", round(r3["thetas"][1], 3), "deg", "")
            add(sec, "ramp3_theta3", round(r3["thetas"][2], 3), "deg", "")
            add(sec, "ramp3_total", round(r3["total"], 3), "deg", "회전각 합")
        add(sec, "cone13_pi_d", round(cs["p0_total"], 5) if cs else "", "-",
            "13° 원추 + 등엔트로피 내부압축(목 M 1.35) + 수직충격파(이상)" if cs else "원추 충격파 없음(아음속 모드)")
        if cs:
            add(sec, "cone13_beta", round(cs["beta_deg"], 3), "deg", "테일러–매콜 원추 충격파각")
            add(sec, "cone13_M_surf", round(cs["M_surf"], 3), "-", "원추면 위 마하수")
        add(sec, "mil_e_5008b", round(mil, 5), "-", "1−0.075(M−1)^1.35 / 800/(M⁴+935)")
        add(sec, "kantrowitz_cr", round(crk, 5), "-", "칸트로비츠 시동 한계 수축비")
        add(sec, "isentropic_area_ratio", round(ar, 4), "-", "A/A* (등엔트로피 한계 수축비)")
        add(sec, "limit_ratio", round(ar / crk, 4), "-", "A/A* ÷ 칸트로비츠 한계")

    # ---- 2) 4장 예제 A — Waltrup–Billig 격리부 길이 ----
    wb_sec = "ch04_isolator"
    D, theta_m, Re_th, M_in = 0.15, 0.0015, 1.5e4, 2.5
    add(wb_sec, "input_D", D, "m", "격리부 수력지름(원형 덕트 지름)")
    add(wb_sec, "input_theta", theta_m * 1000.0, "mm", "입구 경계층 운동량 두께")
    add(wb_sec, "input_Re_theta", Re_th, "-", "운동량 두께 레이놀즈 수")
    add(wb_sec, "input_M_in", M_in, "-", "격리부 입구 마하수(경험식 범위 1.53~2.72)")
    for pr in (3.0, 4.0, 5.0):
        scl, rhs, den = waltrup_billig(M_in, D, theta_m, Re_th, pr)
        add(wb_sec, f"pr{pr:.1f}_rhs", round(rhs, 2), "-", "50(pr−1)+170(pr−1)²")
        add(wb_sec, f"pr{pr:.1f}_SCL_m", round(scl, 4), "m", "Waltrup–Billig 원형 덕트")
        add(wb_sec, f"pr{pr:.1f}_SCL_over_D", round(scl / D, 3), "-", "길이/지름")
    # 직사각형(Billig 1993) 비교 — 높이 0.15 m, 같은 조건
    scl_r, _, _ = waltrup_billig(M_in, D, theta_m, Re_th, 5.0, rectangular=True)
    add(wb_sec, "rect_pr5.0_SCL_m", round(scl_r, 4), "m", "Billig 1993 직사각형(Re^1/5)")
    add(wb_sec, "rect_pr5.0_SCL_over_H", round(scl_r / D, 3), "-", "길이/높이")

    # ---- 3) 4장 예제 B — M 3.0 칸트로비츠 한계 vs 등엔트로피 한계 ----
    M = 3.0
    crk = kantrowitz_cr(M)
    ar = area_ratio(M)
    M2n = shock_from_Mn(M)[2]
    add("ch04_limits", "M", M, "-", "")
    add("ch04_limits", "normal_shock_pi_d", round(p0_ratio_normal(M), 5), "-", "M 3.0 수직충격파 총압력비")
    add("ch04_limits", "shock_M2n", round(M2n, 4), "-", "수직충격파 뒤 아음속 마하수")
    add("ch04_limits", "kantrowitz_cr", round(crk, 4), "-", "칸트로비츠 시동 한계 수축비")
    add("ch04_limits", "isentropic_area_ratio", round(ar, 4), "-", "A/A* 등엔트로피 한계 수축비")
    add("ch04_limits", "ratio_iso_over_kant", round(ar / crk, 4), "-", "등엔트로피 ÷ 칸트로비츠")

    # ---- 4) 5장 예제 A — 모드 천이 질량유량 분배와 압력 손실 ----
    h, M = 18000.0, 3.5
    T, p, rho, a = isa(h)
    V = M * a
    A_cap = 0.5
    mdot = rho * V * A_cap
    p0 = p * isentropic_p0_over_p(M)
    T0 = T * isentropic_T0_over_T(M)
    add("ch05_transition", "h", h, "m", "")
    add("ch05_transition", "M", M, "-", "")
    add("ch05_transition", "T", round(T, 3), "K", "")
    add("ch05_transition", "p", round(p / 1000.0, 4), "kPa", "")
    add("ch05_transition", "rho", round(rho, 5), "kg/m3", "")
    add("ch05_transition", "a", round(a, 3), "m/s", "")
    add("ch05_transition", "V", round(V, 2), "m/s", "")
    add("ch05_transition", "T0", round(T0, 2), "K", "")
    add("ch05_transition", "p0", round(p0 / 1000.0, 2), "kPa", "")
    add("ch05_transition", "A_capture", A_cap, "m2", "포획 면적(예)")
    add("ch05_transition", "mdot_total", round(mdot, 3), "kg/s", "ρ∞ V∞ A_c")
    pi_t, pi_r = 0.74, 0.66
    add("ch05_transition", "pi_LSFP_turbine", pi_t, "-", "저속(터빈) 덕트 회복률(예)")
    add("ch05_transition", "pi_HSFP_ramsram", pi_r, "-", "고속(램/스크램) 덕트 회복률(예)")
    for frac_t, lab in ((0.30, "30_70"),):
        frac_r = 1.0 - frac_t
        mt, mr = mdot * frac_t, mdot * frac_r
        p0t, p0r = p0 * pi_t, p0 * pi_r
        add("ch05_transition", f"split_{lab}", f"{frac_t*100:.0f}/{frac_r*100:.0f}", "%", "터보/램 질량유량 분배")
        add("ch05_transition", f"mdot_LSFP_{lab}", round(mt, 3), "kg/s", "터보 덕트")
        add("ch05_transition", f"mdot_HSFP_{lab}", round(mr, 3), "kg/s", "램/스크램 덕트")
        add("ch05_transition", f"p02_LSFP_{lab}", round(p0t / 1000.0, 2), "kPa", "π_LSFP·p0∞")
        add("ch05_transition", f"p02_HSFP_{lab}", round(p0r / 1000.0, 2), "kPa", "π_HSFP·p0∞")
        add("ch05_transition", f"pi_mass_weighted_{lab}", round(frac_t * pi_t + frac_r * pi_r, 4), "-", "질량가중 회복률")
        add("ch05_transition", f"dp0_LSFP_{lab}", round(p0 * (1 - pi_t) / 1000.0, 2), "kPa", "p0∞−p02")
        add("ch05_transition", f"dp0_HSFP_{lab}", round(p0 * (1 - pi_r) / 1000.0, 2), "kPa", "p0∞−p02")
        add("ch05_transition", f"dp0_weighted_{lab}", round(p0 * ((1 - pi_t) * frac_t + (1 - pi_r) * frac_r) / 1000.0, 2), "kPa", "질량가중 총압력 손실")
    # 50/50(천이 전) 비교
    mt, mr = mdot * 0.5, mdot * 0.5
    add("ch05_transition", "split_50_50", "50/50", "%", "천이 전 대비")
    add("ch05_transition", "mdot_LSFP_50_50", round(mt, 3), "kg/s", "")
    add("ch05_transition", "mdot_HSFP_50_50", round(mr, 3), "kg/s", "")
    add("ch05_transition", "pi_mass_weighted_50_50", round(0.5 * pi_t + 0.5 * pi_r, 4), "-", "")

    # ---- 5) 5장 예제 B — 스플리터 회전각 vs 포획 면적비 ----
    H, W, L = 0.40, 0.50, 0.70
    A_tot = H * W
    add("ch05_splitter", "H_capture", H, "m", "포획 창 높이(예)")
    add("ch05_splitter", "W_capture", W, "m", "포획 창 폭(예)")
    add("ch05_splitter", "A_total", round(A_tot, 4), "m2", "H×W")
    add("ch05_splitter", "splitter_chord_L", L, "m", "힌지에서 앞전까지 길이")
    add("ch05_splitter", "h_LSFP_0deg", 0.20, "m", "회전 0°에서 터보 덕트 몫")
    add("ch05_splitter", "fraction_LSFP_0deg", 0.5, "-", "50 %")
    for d in (4.0, 6.56, 8.0):
        drop = L * math.sin(math.radians(d))
        h_l = 0.20 - drop
        h_h = 0.20 + drop
        add("ch05_splitter", f"delta_{d:g}deg_drop", round(drop, 5), "m", "L·sinδ")
        add("ch05_splitter", f"delta_{d:g}deg_h_LSFP", round(h_l, 5), "m", "")
        add("ch05_splitter", f"delta_{d:g}deg_frac_LSFP", round(h_l / H, 4), "-", "A_LSFP/A_total")
        add("ch05_splitter", f"delta_{d:g}deg_frac_HSFP", round(h_h / H, 4), "-", "A_HSFP/A_total")
        add("ch05_splitter", f"delta_{d:g}deg_A_LSFP", round(h_l * W, 5), "m2", "")
        add("ch05_splitter", f"delta_{d:g}deg_A_HSFP", round(h_h * W, 5), "m2", "")
    # 30 %가 되는 회전각
    delta30 = math.degrees(math.asin((0.20 - 0.30 * H) / L))
    add("ch05_splitter", "delta_for_30pct_LSFP", round(delta30, 3), "deg", "asin((0.20−0.30H)/L)")

    # ---- 6) 6장 예제 A — M 3.0 3단 Oswatitsch 회복률 검산 ----
    r3 = best_cache[3.0]["r3"]
    rr = ramp_series(3.0, r3["thetas"], True)
    add("ch06_oswatitsch", "M", 3.0, "-", "")
    for i, st in enumerate(rr["stages"], 1):
        add("ch06_oswatitsch", f"stage{i}_theta", round(st["theta"], 3), "deg", "")
        add("ch06_oswatitsch", f"stage{i}_beta", round(st["beta"], 3), "deg", "")
        add("ch06_oswatitsch", f"stage{i}_M_in", round(st["M_in"], 4), "-", "")
        add("ch06_oswatitsch", f"stage{i}_M_out", round(st["M_out"], 4), "-", "")
        add("ch06_oswatitsch", f"stage{i}_p2p1", round(st["p2p1"], 5), "-", "")
        add("ch06_oswatitsch", f"stage{i}_p0r", round(st["p0r"], 5), "-", "")
    add("ch06_oswatitsch", "total_turning", round(r3["total"], 3), "deg", "")
    add("ch06_oswatitsch", "compression_p0_ratio", round(rr["p0_comp"], 5), "-", "압축계(램프 3단 곱)")
    add("ch06_oswatitsch", "M_before_normal", round(rr["M_end"], 4), "-", "목 수직충격파 앞 마하수")
    add("ch06_oswatitsch", "normal_shock_p0", round(rr["p0_normal"], 5), "-", "목 수직충격파 총압력비")
    add("ch06_oswatitsch", "p0_total", round(rr["p0_total"], 5), "-", "전체 회복률 π_d")
    add("ch06_oswatitsch", "p_ratio", round(rr["p_ratio"], 2), "-", "정압비 곱(충격파 3단)")
    r2 = best_cache[3.0]["r2"]
    rr2 = ramp_series(3.0, r2["thetas"], True)
    add("ch06_oswatitsch", "ramp2_thetas", "%.2f/%.2f" % tuple(r2["thetas"]), "deg", "2단 최적")
    add("ch06_oswatitsch", "ramp2_p0_total", round(rr2["p0_total"], 5), "-", "")
    add("ch06_oswatitsch", "normal_shock_p0", round(best_cache[3.0]["ns"], 5), "-", "단일 수직충격파")
    add("ch06_oswatitsch", "mil_e_5008b", round(best_cache[3.0]["mil"], 5), "-", "")

    # ---- 7) 6장 예제 B — 40-프로브 AIP DC60 ----
    dc = dc60_40probe()
    for k, v in dc.items():
        add("ch06_dc60", k, round(v, 4) if isinstance(v, float) else v,
            "kPa" if k in ("p_avg", "p60_min", "q_avg") else ("-" if k in ("dc60", "abs_dc60") else ""),
            "40-프로브 8×5 예시 배열 · 60° 부채꼴 탐색")

    # ---- CSV 쓰기 ----
    out = os.path.join(HERE, "inlet_design_compare.csv")
    with open(out, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["section", "name", "value", "unit", "note"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("wrote", out, len(rows), "rows")

    # ---- 요약 출력 ----
    print("\n  M    normal   ramp2   ramp3   cone13   MIL-5008B  CR_K   A/A*")
    for M in Ms:
        b = best_cache[M]
        print("%4.2f  %6.4f  %6.4f  %6.4f  %6s  %6.4f     %5.3f  %6.3f" % (
            M, b["ns"], b["r2"]["p0_total"] if b["r2"] else float("nan"),
            b["r3"]["p0_total"] if b["r3"] else float("nan"),
            ("%.4f" % b["cs"]["p0_total"]) if b["cs"] else "  –   ",
            b["mil"], b["crk"], b["ar"]))
    print("\nM 3.0 3단 최적:", ["%.2f" % t for t in best_cache[3.0]["r3"]["thetas"]], "π_d = %.4f" % r3["p0_total"])
    print("DC60 40-프로브:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in dc.items()})
    print("스플리터 30 %% 회전각: %.2f°" % delta30)


if __name__ == "__main__":
    main()
