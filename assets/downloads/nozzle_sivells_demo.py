#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nozzle_sivells_demo.py — 20편 7장. 고엔탈피 극초음속 노즐(M 6.0, 축대칭)을 위한
                            Sivells 방법 축약 데모 (천음속 급수 → 반경류 → 중심선 다항식 → 경계층 보정)
==========================================================================================
표준 라이브러리만으로 돈다. 실행하면 같은 폴더에 nozzle_sivells_m6_coords.csv 를 쓴다.

설계 조건 (1부 프롤로그 표와 동일)
  공기 γ 1.4, R 287.05 J/(kg·K), P0 10 MPa, T0 2,500 K, 목 반지름 y* 50 mm (D* 100 mm),
  출구 M_e 6.0 → 면적비 53.18, 출구(유효) 반지름 364.6 mm (D_e 729 mm), ṁ 63.5 kg/s, F_진공 136 kN.

Sivells(J. C. Sivells, AEDC-TR-78-63, 1978)의 4구역을 축약해 구현한다.
  ① 목 근방 천음속 급수 (Hall 1962 / Kliegel-Levine 1969 계열의 첫 항)
       TSP 방정식 (γ+1) φ_x φ_xx = φ_yy + φ_y/y  (φ_x = u = V/a* − 1, φ_y = θ)
       목 벽 원호 반지름 R_c = 2 y* 에서
         u(x,y) = C x + y²/(2 R_c y*),   θ(x,y) = x y/(R_c y*),   C = sqrt(2/((γ+1) R_c y*))
         음속선( u = 0 ):  x_s(y) = − y² / (2 R_c y* C)      ← 목 벽 쪽이 중심선보다 앞(위)에 있다
       중심선 M = 1.1 이 되는 x1 에서 급수를 접고 그 뒤는 중심선 마하수 분포로 넘긴다.
  ② 반경류(Radial flow, 소스류) 구역
       목 벽 원호에 접하는 반각 θ_max 원추 벽. 가상 소스 (x_src, 0) 에서 거리 R 인 구면 위의
       마하는 구면적 면적-마하 관계  A/A* = (R/R*)²,  R* = y*/sqrt(2(1−cos θ_max)) 로 정한다.
  ③ 천이 구역(중심선 다항식 + 특성선법)
       중심선 마하수 M(x,0) 을 6차 다항식으로: 시작점 B(M_B, 기울기는 반경류 해석식)에서
       출구 C(M_e)까지, C에서 1·2·3계 미분이 모두 0(Sivells의 "매끄럽게 시험부로 들어가는" 조건).
       출구 특성선 CD 는 M_e 의 직선(각 μ_e = sin⁻¹(1/M_e)) — D가 노즐 립.
       축대칭 특성선 호환식(2D 평면과 다른 sinθ/y 항):
          C+ : d(θ − ν) = − (sin θ sin μ / y) dℓ
          C− : d(θ + ν) = + (sin θ sin μ / y) dℓ       (dℓ = 특성선 호 길이)
       이 데모는 벽을 목 원호 → θ_max 원추 → 3차 에르미트 곡선(립 D에서 기울기 0)으로 잇고,
       중심선에서 쏜 C+ 특성선을 따라 위 호환식으로 벽면 마하수를 검산한다.
  ④ 경계층 배제두께 보정(반복 수렴)
       von Kármán 운동량 적분 방정식(난류, Cf = 0.0592 Re_θ^(−1/5), H = 1.35)을 벽을 따라 적분해
       δ*(x) 를 구하고, 벽을 국소 법선 방향으로 δ* 만큼 옮긴다. 2~3회 반복해 수렴 확인.
       유효(코어) 윤곽 = 비점성 윤곽, 실제 가공 벽 = 비점성 윤곽 + δ*.

한계 — 교육·개념 검증용 축약 구현이다. Sivells 원 코드(CONTUR)처럼 2차원 특성선 격자 전체를
채워 내부 유동장을 푸는 것은 아니며, 벽 곡선은 3차 에르미트로 매끄럽게 잇고 호환식은 검산에 쓴다.
풍동 노즐 제작용 좌표는 반드시 CONTUR 등 검증된 코드로 다시 계산해야 한다.
"""
import csv
import math
import os

# ------------------------------ 기체·설계 조건 ------------------------------
G = 1.4
R_GAS = 287.05
P0 = 10.0e6
T0 = 2500.0
Y_STAR = 0.050           # 목 반지름 [m]
M_E = 6.0
RC_RATIO = 2.0           # 목 벽 원호 반지름 / y*
THETA_MAX_DEG = 20.0     # 반경류 원추 반각
M_B = 3.6                # 반경류 → 천이 구역 중심선 마하수 (≈ 0.6 M_e)
L3 = 0.45                # 천이 구역 중심선 길이 x_C − x_B [m]
RHO0 = P0 / (R_GAS * T0)
A0 = math.sqrt(G * R_GAS * T0)
CSTAR = math.sqrt(R_GAS * T0) / (math.sqrt(G) * (2.0 / (G + 1.0)) ** ((G + 1.0) / (2.0 * (G - 1.0))))
MDOT = P0 * math.pi * Y_STAR ** 2 / CSTAR


def area_ratio(M):
    return (1.0 / M) * ((2.0 / (G + 1.0)) * (1.0 + (G - 1.0) / 2.0 * M * M)) ** ((G + 1.0) / (2.0 * (G - 1.0)))


_TAB = [1.0 + 14.0 * i / 6000 for i in range(6001)]


def mach_from_area(eps):
    lo, hi = 0, len(_TAB) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if area_ratio(_TAB[mid]) < eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (_TAB[lo] + _TAB[hi])


def nu_of_M(M):
    a = math.sqrt((G + 1.0) / (G - 1.0))
    return a * math.atan(math.sqrt((G - 1.0) / (G + 1.0) * (M * M - 1.0))) - math.atan(math.sqrt(M * M - 1.0))


def u_of_M(M):
    return M * math.sqrt((G + 1.0) / (2.0 + (G - 1.0) * M * M)) - 1.0


def M_of_u(u):
    q = 1.0 + u
    return math.sqrt(2.0 * q * q / ((G + 1.0) - (G - 1.0) * q * q))


# ------------------------------ ① 천음속 급수 ------------------------------
RC = RC_RATIO * Y_STAR
C_TR = math.sqrt(2.0 / ((G + 1.0) * RC * Y_STAR))
M1 = 1.1
U1 = u_of_M(M1)
X1 = U1 / C_TR
RW0 = Y_STAR + X1 * X1 / (2.0 * RC)
THW0 = X1 / RC
UW0 = C_TR * X1 + RW0 * RW0 / (2.0 * RC * Y_STAR)
MW0 = M_of_u(UW0)
# 중심선 dM/dx at x1 (급수에서)
DQ = 1.0 + U1
DD = (G + 1.0) - (G - 1.0) * DQ * DQ
DMDU = (4.0 * DQ * DD + 2.0 * DQ * DQ * (G - 1.0) * 2.0 * DQ) / (DD * DD) / (2.0 * M1)
SLOPE_X1 = C_TR * DMDU
SONIC_WALL_X = -Y_STAR / (2.0 * RC * C_TR)     # 음속선이 벽과 만나는 x


def sonic_line(y):
    return -y * y / (2.0 * RC * Y_STAR * C_TR)


def transonic_M(x, y):
    u = C_TR * x + y * y / (2.0 * RC * Y_STAR)
    return M_of_u(u)


# ------------------------------ ② 반경류 구역 ------------------------------
TH_MAX = math.radians(THETA_MAX_DEG)
X_ARC = RC * math.sin(TH_MAX)
R_ARC = Y_STAR + RC * (1.0 - math.cos(TH_MAX))
X_SRC = X_ARC - R_ARC / math.tan(TH_MAX)          # 원추 벽이 축과 만나는 가상 소스
R_STAR_SRC = Y_STAR / math.sqrt(2.0 * (1.0 - math.cos(TH_MAX)))
EPS_B = area_ratio(M_B)
R_B = R_STAR_SRC * math.sqrt(EPS_B)
X_B = X_SRC + R_B
XA = X_SRC + R_B * math.cos(TH_MAX)
RA = R_B * math.sin(TH_MAX)
# 반경류에서 중심선 dM/dx at B
DE = 0.002 * EPS_B
DMDE = (mach_from_area(EPS_B + DE) - mach_from_area(EPS_B - DE)) / (2.0 * DE)
SLOPE_B = DMDE * 2.0 * R_B / (R_STAR_SRC ** 2)


def radical_M(x):
    """반경류 구역 중심선(축) 마하수 — 원추 벽의 반경류와 같은 구면 위 값."""
    RR = x - X_SRC
    eps = (RR / R_STAR_SRC) ** 2
    return 1.0 if eps <= 1.0 else mach_from_area(eps)


def cone_M(x):
    """원추 벽 위(x)의 반경류 마하수."""
    RR = (x - X_SRC) / math.cos(TH_MAX)
    return mach_from_area(max(1.0, (RR / R_STAR_SRC) ** 2))


# ------------------------------ ③ 중심선 다항식 ------------------------------
def poly_fit():
    xB, xC = X_B, X_B + L3
    L = L3
    n = 7
    A = []
    b = []

    def row(order, xi):
        r = []
        for k in range(n):
            if k < order:
                r.append(0.0)
            else:
                val = 1.0
                for q in range(order):
                    val *= (k - q)
                r.append(val * xi ** (k - order))
        return r
    A.append(row(0, 0.0)); b.append(M_B)
    A.append(row(1, 0.0)); b.append(SLOPE_B * L)
    A.append(row(2, 0.0)); b.append(0.0)
    A.append(row(0, 1.0)); b.append(M_E)
    A.append(row(1, 1.0)); b.append(0.0)
    A.append(row(2, 1.0)); b.append(0.0)
    A.append(row(3, 1.0)); b.append(0.0)
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[piv] = A[piv], A[i]
        b[i], b[piv] = b[piv], b[i]
        for r in range(i + 1, n):
            f = A[r][i] / A[i][i]
            for c in range(i, n):
                A[r][c] -= f * A[i][c]
            b[r] -= f * b[i]
    coef = [0.0] * n
    for i in range(n - 1, -1, -1):
        coef[i] = (b[i] - sum(A[i][c] * coef[c] for c in range(i + 1, n))) / A[i][i]
    return coef


COEF = poly_fit()
X_C = X_B + L3
MU_E = math.asin(1.0 / M_E)
R_E = Y_STAR * math.sqrt(area_ratio(M_E))
X_D = X_C + R_E / math.tan(MU_E)


def center_M(x):
    if x <= X1:
        return M_of_u(C_TR * x)
    if x <= X_B:
        return radical_M(x)
    if x <= X_C:
        xi = (x - X_B) / L3
        return sum(COEF[k] * xi ** k for k in range(len(COEF)))
    return M_E


def center_M_deriv(x):
    if x <= X_B:
        DE = 0.002 * ((x - X_SRC) / R_STAR_SRC) ** 2
        eps = max(1.0001, ((x - X_SRC) / R_STAR_SRC) ** 2)
        return (mach_from_area(eps + DE) - mach_from_area(max(1.0001, eps - DE))) / (2.0 * DE) * 2.0 * (x - X_SRC) / (R_STAR_SRC ** 2)
    if x <= X_C:
        xi = (x - X_B) / L3
        return sum(k * COEF[k] * xi ** (k - 1) for k in range(1, len(COEF))) / L3
    return 0.0


# ------------------------------ 벽 윤곽 (비점성) ------------------------------
def _wall_table(p_exp, n=4000):
    xs = [XA + (X_D - XA) * i / n for i in range(n + 1)]
    rs = [RA]
    ths = [TH_MAX]
    for i in range(1, n + 1):
        t = i / n
        th = TH_MAX * (1.0 - t) ** p_exp
        dx = (X_D - XA) / n
        rs.append(rs[-1] + math.tan(0.5 * (ths[-1] + th)) * dx)
        ths.append(th)
    return xs, rs, ths


def _solve_wall_power():
    lo, hi = 0.3, 8.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        _, rs, _ = _wall_table(mid, 1500)
        if rs[-1] > R_E:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


P_WALL = _solve_wall_power()
_WX, _WR, _WT = _wall_table(P_WALL, 4000)


def _interp_tab(x, tab):
    if x <= _WX[0]:
        return tab[0]
    if x >= _WX[-1]:
        return tab[-1]
    n = len(_WX) - 1
    pos = (x - _WX[0]) / (_WX[-1] - _WX[0]) * n
    i = int(pos)
    f = pos - i
    return tab[i] + f * (tab[i + 1] - tab[i])


def wall_inviscid(x):
    """x 위치의 비점성 벽 반지름과 벽각(rad). 목 원호 → θ_max 원추 → θ=θ_max(1−t)^p 곡선(립에서 0)."""
    if x <= X_ARC:
        rr = Y_STAR + RC - math.sqrt(max(0.0, RC * RC - x * x))
        th = math.asin(max(-1.0, min(1.0, x / RC)))
        return rr, th
    if x <= XA:
        return R_ARC + (x - X_ARC) * math.tan(TH_MAX), TH_MAX
    rr = _interp_tab(x, _WR)
    return rr, _interp_tab(x, _WT)


def wall_slope_angle(x):
    return wall_inviscid(x)[1]


def mach_along_wall_inviscid(x):
    """벽 위 흐름의 참고 마하수: 목~A는 목 원호/원추(반경류), 이후는 중심선-벽 면적비 보간."""
    if x <= XA:
        if x <= X_ARC:
            return 1.0 + (cone_M(X_ARC) - 1.0) * (x / X_ARC if X_ARC > 0 else 0.0) ** 1.5
        return cone_M(x)
    # 천이 구역: x 지점 벽 반지름으로 면적비 → 준1차원 마하수(근사)
    r, _ = wall_inviscid(x)
    return mach_from_area(max(1.0, (r / Y_STAR) ** 2))


# ------------------------------ ④ 축대칭 특성선 호환식 검산 ------------------------------
def cplus_to_wall(x_axis, npts=60):
    """중심선 (x_axis, 0)에서 C+ 특성선을 벽까지 그어 벽 상태를 호환식으로 구한다."""
    Mj = center_M(x_axis)
    nu_j = nu_of_M(Mj)
    # 특성선 방향각을 직선으로 가정하고 벽과의 교점을 이분법으로 찾는다.
    def hit(alpha):
        # 직선 r = (x - x_axis) tan(alpha) 와 벽 r_w(x) 의 교점의 x
        lo, hi = x_axis + 1e-4, X_D
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            rw = wall_inviscid(mid)[0]
            rl = (mid - x_axis) * math.tan(alpha)
            if rl < rw:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    alpha = (math.asin(1.0 / Mj))
    for _ in range(30):
        xw = hit(alpha)
        rw, thw = wall_inviscid(xw)
        # 특성선 호 길이를 따라 호환식 적분: θ(r)를 중심선 0 → 벽 θw 직선 보간
        Lch = math.hypot(xw - x_axis, rw)
        I = 0.0
        for i in range(npts):
            s = (i + 0.5) / npts
            th = thw * s
            rr = rw * s
            nu = nu_j + th + I
            M = mach_from_area(1.0) if nu <= 1e-6 else M_from_nu(nu)
            mu = math.asin(1.0 / M)
            if rr < 1e-9:
                continue
            I += (math.sin(th) / rr) * (math.sin(mu) / math.sin(th + mu)) * rw / npts
        nu_w = nu_j + thw + I
        Mw = M_from_nu(nu_w)
        mw = math.asin(1.0 / Mw)
        alpha_new = 0.5 * (0.0 + thw) + 0.5 * (math.asin(1.0 / Mj) + mw)
        if abs(alpha_new - alpha) < 1e-6:
            alpha = alpha_new
            break
        alpha = 0.7 * alpha + 0.3 * alpha_new
        alpha = min(max(alpha, 1e-4), 1.5)
    xw = hit(alpha)
    rw, thw = wall_inviscid(xw)
    return dict(x=xw, r=rw, theta=thw, M=center_M(xw) if xw <= X_C and False else Mw, M_wall=Mw, I=I, M_axis=Mj)


_MNU = [nu_of_M(1.0 + 14.0 * i / 6000) for i in range(6001)]


def M_from_nu(nu):
    if nu <= 0:
        return 1.0
    if nu >= _MNU[-1]:
        return 15.0
    lo, hi = 0, len(_MNU) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _MNU[mid] < nu:
            lo = mid
        else:
            hi = mid
    f = (nu - _MNU[lo]) / (_MNU[hi] - _MNU[lo]) if _MNU[hi] > _MNU[lo] else 0.0
    return (1.0 + 14.0 * (lo + f) / 6000)


# ------------------------------ ④ 경계층 보정 ------------------------------
def bl_correction(niter=3, npts=240, H=1.35):
    """von Kármán 운동량 적분 → δ* → 벽을 법선 방향으로 이동. 반복마다 가장자리 마하수를
    '보정된 벽의 면적비'로 다시 읽어 δ* 를 갱신한다(축대칭 면적 보정 + 반복 수렴)."""
    results = []
    xs = [X_D * (i / npts) ** 1.6 for i in range(npts + 1)]
    dstar = [0.0] * (npts + 1)
    shift = [0.0] * (npts + 1)       # 이전 반복의 δ* (면적비 보정에 사용)
    for it in range(niter):
        theta_m = 1.0e-5
        dstar_new = [0.0] * (npts + 1)
        for i in range(1, npts + 1):
            x0, x1 = xs[i - 1], xs[i]
            xm = 0.5 * (x0 + x1)
            rw, thw = wall_inviscid(xm)
            dx = math.hypot(x1 - x0, wall_inviscid(x1)[0] - wall_inviscid(x0)[0])
            # 보정된(물리) 벽의 반지름 — 첫 반복은 비점성 윤곽 그대로
            reff0 = wall_inviscid(x0)[0] + shift[min(npts, max(0, i - 1))]
            reff1 = wall_inviscid(x1)[0] + shift[min(npts, i)]
            reffm = wall_inviscid(xm)[0] + 0.5 * (shift[i - 1] + shift[i])
            Mw = mach_along_wall_inviscid(xm) if it == 0 else mach_from_area(max(1.0, (reffm / Y_STAR) ** 2))
            M0 = mach_along_wall_inviscid(x0) if it == 0 else mach_from_area(max(1.0, (reff0 / Y_STAR) ** 2))
            M1 = mach_along_wall_inviscid(x1) if it == 0 else mach_from_area(max(1.0, (reff1 / Y_STAR) ** 2))
            dMdx = (M1 - M0) / max(1e-9, x1 - x0)
            drdx = math.tan(thw)
            T = T0 / (1.0 + (G - 1.0) / 2.0 * Mw * Mw)
            P = P0 * (1.0 + (G - 1.0) / 2.0 * Mw * Mw) ** (-G / (G - 1.0))
            rho = P / (R_GAS * T)
            V = Mw * math.sqrt(G * R_GAS * T)
            mu = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
            Re_theta = max(1.0, rho * V * theta_m / mu)
            Cf = 0.0592 * Re_theta ** (-0.2)
            beta = thw
            Pterm = (2.0 + (H - 1.0) * Mw * Mw) / (Mw * (1.0 + (G - 1.0) / 2.0 * Mw * Mw)) * dMdx + (1.0 / rw) * drdx
            dtheta = Cf / 2.0 / math.cos(beta) - theta_m * Pterm
            theta_m = max(2e-6, theta_m + dtheta * dx)
            dstar_new[i] = H * theta_m
        diff = max(abs(dstar_new[i] - shift[i]) for i in range(npts + 1))
        dstar = dstar_new
        shift = dstar_new
        results.append(dict(iter=it + 1, dstar_exit_mm=dstar[-1] * 1e3, dstar_throat_mm=dstar[min(3, npts)] * 1e3, change_mm=diff * 1e3))
    return xs, dstar, results


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out_csv = os.path.join(here, "nozzle_sivells_m6_coords.csv")
    print("=" * 82)
    print("Sivells 데모 — 축대칭 M6.0 초음속 시험 노즐 (공기 γ1.4, P0 10 MPa, T0 2,500 K, y* 50 mm)")
    print("  면적비 %.2f  유효 출구 반지름 %.1f mm (D_e %.1f mm)  c* %.1f m/s  ṁ %.2f kg/s" % (area_ratio(M_E), R_E * 1e3, 2 * R_E * 1e3, CSTAR, MDOT))
    print("  F_진공 = ṁ c* C_F = %.2f kN  (C_F 1.732)" % (MDOT * CSTAR * 1.732 / 1e3))
    print("\n[① 천음속] 목 원호 R_c = %.0f mm (%.1f y*)  C = %.3f /m" % (RC * 1e3, RC_RATIO, C_TR))
    print("  x1(중심선 M 1.1) = %.2f mm  급수 기울기 dM/dx = %.2f /m" % (X1 * 1e3, SLOPE_X1))
    print("  음속선: x_s(y) = −y²/(2 R_c y* C) → 벽(y=50 mm)에서 x = %.1f mm, 중심선에서 0" % (SONIC_WALL_X * 1e3))
    print("  급수 벽점(x1): r %.2f mm, θ %.2f°, M %.3f" % (RW0 * 1e3, math.degrees(THW0), MW0))
    print("\n[② 반경류] θ_max = %.1f°, 벽 원호 끝 (%.1f, %.1f) mm, 가상 소스 x_src = %.1f mm, R* = %.1f mm" % (THETA_MAX_DEG, X_ARC * 1e3, R_ARC * 1e3, X_SRC * 1e3, R_STAR_SRC * 1e3))
    print("  M_B %.2f → R_B %.1f mm: 중심선 x_B %.1f mm, 벽점 A (%.1f, %.1f) mm, 반경류 기울기 %.2f /m" % (M_B, R_B * 1e3, X_B * 1e3, XA * 1e3, RA * 1e3, SLOPE_B))
    print("\n[③ 천이] 중심선 6차 다항식 (x_B→x_C, 길이 %.0f mm) 계수(ξ=(x−x_B)/L):" % (L3 * 1e3))
    print("   " + ", ".join("%+.3f" % c for c in COEF))
    print("  x_C = %.1f mm (중심선 M_e), μ_e = %.2f°, 립 D: x_D = x_C + r_e/tan μ_e = %.1f + %.1f = %.1f mm" % (X_C * 1e3, math.degrees(MU_E), X_C * 1e3, (X_D - X_C) * 1e3, X_D * 1e3))
    print("  전체 노즐 길이(목→립) %.1f mm  (L/D_e = %.2f)" % (X_D * 1e3, X_D / (2 * R_E)))
    print("  천이 곡선: 벽각 θ(t) = θ_max (1−t)^%.2f (t=(x−x_A)/(x_D−x_A)) — 립에서 θ=0, r %0.1f mm" % (P_WALL, _WR[-1] * 1e3))

    # C+ 특성선 호환식 검산 (중심선 → 벽)
    print("\n[③ 검산] 중심선에서 쏜 C+ 특성선의 벽면 상태 (축대칭 호환식 d(θ−ν) = −(sinθ sinμ/y)dℓ)")
    print("   x_axis    M_axis   ν_axis    x_wall   r_wall   θ_wall   M_wall    I+")
    checks = []
    for xa in [X_B + (X_C - X_B) * f for f in (0.0, 0.15, 0.3, 0.5, 0.7, 0.85, 1.0)]:
        c = cplus_to_wall(xa)
        checks.append(c)
        print("  %8.1f  %7.3f  %7.2f  %8.1f  %7.1f  %7.2f  %7.3f  %6.2f"
              % (xa * 1e3, c["M_axis"], math.degrees(nu_of_M(c["M_axis"])), c["x"] * 1e3, c["r"] * 1e3, math.degrees(c["theta"]), c["M_wall"], math.degrees(c["I"])))
    print("  (참고) 립 D: x %.1f mm, r %.1f mm, 벽각 0° — 출구 특성선 CD: θ 0, M %.2f (균일 시험부)" % (X_D * 1e3, R_E * 1e3, M_E))

    # 경계층 보정
    xs, dstar, its = bl_correction(niter=3, npts=240)
    print("\n[④ 경계층 보정] von Kármán 운동량 적분(난류, H 1.35) + 반복")
    for rrow in its:
        print("  반복 %d: δ*(목) %.3f mm  δ*(출구) %.3f mm  최대 변화 %.3f mm" % (rrow["iter"], rrow["dstar_throat_mm"], rrow["dstar_exit_mm"], rrow["change_mm"]))
    print("  물리 벽 출구 반지름 = 유효 %.1f + δ* %.1f = %.1f mm (D %.1f mm)" % (R_E * 1e3, dstar[-1] * 1e3, (R_E + dstar[-1]) * 1e3, 2 * (R_E + dstar[-1]) * 1e3))
    print("  (H 1.35는 비압축 난류 근사. M6 고마하 압축성으로 H≈1.8~2.5면 δ*는 더 커진다 — 여기 값은 자릿수 어림.)")

    # CSV
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["kind", "x_mm", "r_mm", "M", "theta_deg", "nu_deg", "delta_star_mm", "note"])
        # sonic line
        for i in range(0, 51):
            y = Y_STAR * i / 50
            w.writerow(["sonic_line", "%.3f" % (sonic_line(y) * 1e3), "%.3f" % (y * 1e3), "%.4f" % (1.0 if y < Y_STAR * 0.999 else transonic_M(sonic_line(y), y)),
                        "%.3f" % math.degrees(math.atan(y / (RC * C_TR * 1.0) * 0.0)) if False else "0.000", "0.00", "", "u=0 (천음속 급수)"])
        # centerline
        for i in range(0, 121):
            x = X1 + (X_C - X1) * i / 120
            M = center_M(x)
            w.writerow(["centerline", "%.3f" % (x * 1e3), "0.000", "%.5f" % M, "0.000", "%.3f" % math.degrees(nu_of_M(M)), "", "M(x,0)"])
        # wall (inviscid + physical), with delta* interpolated
        nw = 180
        for i in range(0, nw + 1):
            x = -0.02 + (X_D + 0.02) * i / nw if i < 0 else X_D * (i / nw) ** 1.35
            r, th = wall_inviscid(x)
            # δ* 보간
            j = 0
            while j < len(xs) - 2 and xs[j + 1] < x:
                j += 1
            f = (x - xs[j]) / (xs[j + 1] - xs[j]) if xs[j + 1] > xs[j] else 0.0
            ds = dstar[j] + f * (dstar[j + 1] - dstar[j])
            nx, nr = -math.sin(th), math.cos(th)
            rp = r + ds * nr
            xp = x + ds * nx
            Mw = mach_along_wall_inviscid(x)
            w.writerow(["wall_inviscid", "%.3f" % (x * 1e3), "%.3f" % (r * 1e3), "%.4f" % Mw, "%.3f" % math.degrees(th), "%.3f" % math.degrees(nu_of_M(max(1.0, Mw))), "%.3f" % (ds * 1e3), "유효(코어) 윤곽"])
            w.writerow(["wall_physical", "%.3f" % (xp * 1e3), "%.3f" % (rp * 1e3), "%.4f" % Mw, "%.3f" % math.degrees(th), "%.3f" % math.degrees(nu_of_M(max(1.0, Mw))), "%.3f" % (ds * 1e3), "가공 벽 = 비점성 + δ*"])
    print("\nwrote", out_csv)


if __name__ == "__main__":
    main()
