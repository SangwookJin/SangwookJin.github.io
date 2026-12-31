# -*- coding: utf-8 -*-
"""별책 2 · 08 광학 간섭계 · 홀로그래피 — 재현 스크립트 (interferometry_calcs.py)

이 스크립트 하나로 이 장의 자체 계산 그림 10종과 손계산 예제 5문항, CSV 4종을 모두 재현한다.
  python3 interferometry_calcs.py            → 계산 결과 출력 + CSV 4종 저장(현재 폴더)
  python3 interferometry_calcs.py <outdir>   → CSV 저장 위치 지정

물성·가정
  · 공기: 이상기체 R = 287.05 J/(kg·K), γ = 1.4, 표준 해면 p0 = 101,325 Pa, T0 = 288.15 K
  · 글래드스턴-데일 상수(공기, 가시광): K = 2.26e-4 m³/kg   (0.226 cm³/g, Settles 2001)
    n − 1 = K ρ
  · 위상차: Δφ = (2π/λ)(n − 1)L = (2π K L / λ) Δρ  [rad]
  · 줄무늬 차수: N = Δφ/(2π) = K L Δρ / λ   → 한 줄무늬당 Δρ = λ/(K L)
  · 플라즈마: n − 1 = K ρ − (e² λ²)/(8π² ε0 m_e c²) n_e = K ρ − r_e λ² n_e/(2π)
    r_e = 2.81794e-15 m (전자 고전 반지름), 임계밀도 n_c = 4π² ε0 m_e c²/(e² λ²)
  · 축대칭: OPD(x) = 2∫_x^∞ Δn(r) r dr/√(r²−x²),  Δn(r) = −(1/π)∫_r^∞ (dOPD/dx)/√(x²−r²) dx
"""
import csv
import math
import os
import sys

import numpy as np

# ------------------------------------------------------------------ 물성
R_AIR = 287.05            # J/(kg·K)
GAMMA = 1.4
P0 = 101325.0             # Pa
T0 = 288.15               # K
K_AIR = 2.26e-4           # m³/kg
LAM_HE_NE = 632.8e-9      # m
LAM_Nd_YAG = 532.0e-9     # m (2ω)
LAM_405 = 405.0e-9
LAM_1064 = 1064.0e-9
RE = 2.8179403262e-15     # m, classical electron radius
EPS0 = 8.8541878128e-12
ME = 9.1093837015e-31
QE = 1.602176634e-19
C0 = 299792458.0


# ------------------------------------------------------------------ 기본 관계
def air_density(T, p=P0):
    """이상기체 공기 밀도 [kg/m³]."""
    return p / (R_AIR * T)


def n_air(rho, K=K_AIR):
    return 1.0 + K * rho


def phase_shift(drho, L, lam, K=K_AIR):
    """밀도 변화 drho [kg/m³] 가 두께 L[m] 에서 만드는 위상차 [rad]."""
    return 2.0 * math.pi * K * L * drho / lam


def phase_from_rho(rho, L, lam, K=K_AIR):
    return 2.0 * math.pi * K * L * rho / lam


def fringe_order(drho, L, lam, K=K_AIR):
    return K * L * drho / lam


def drho_per_fringe(L, lam, K=K_AIR):
    """한 줄무늬(2π)에 해당하는 밀도 변화 [kg/m³]."""
    return lam / (K * L)


def drho_from_phase(dphi, L, lam, K=K_AIR):
    return dphi * lam / (2.0 * math.pi * K * L)


def temp_from_drho(drho, T, p=P0):
    """일정 압력에서 밀도 변화 drho 에 해당하는 온도 [K]."""
    rho = air_density(T, p)
    return T * rho / (rho + drho)


def drho_from_temp(dT, T, p=P0):
    """온도 변화 dT [K] 에 해당하는 밀도 변화 [kg/m³] (T → T + dT, 압력 일정)."""
    return air_density(T, p) - air_density(T + dT, p)


def visibility(imax, imin):
    return (imax - imin) / (imax + imin)


def fringe_spacing(lam, alpha):
    """Michelson 계열에서 거울 기울기 alpha [rad] 가 만드는 유한 줄무늬 간격 [m]."""
    return lam / (2.0 * alpha)


def talbot_distance(p, lam):
    """진폭격자(또는 흡수격자)의 Talbot 거리 Z_T = 2 p²/λ [m]."""
    return 2.0 * p * p / lam


def shear_phase(dphi_dx, s):
    """전단량 s [m] 인 전단 간섭계가 재는 위상차 = s · ∂φ/∂x [rad]."""
    return s * dphi_dx


# ------------------------------------------------------------------ 플라즈마
def critical_density(lam):
    """임계 전자밀도 n_c [m⁻³]: ω_p = 2πc/λ."""
    return 4.0 * math.pi ** 2 * EPS0 * ME * C0 ** 2 / (QE ** 2 * lam ** 2)


def plasma_phase(drho, ne, L, lam, K=K_AIR):
    """n − 1 = Kρ − r_e λ² n_e/(2π) → 위상차 [rad]."""
    dn = K * drho - RE * lam ** 2 * ne / (2.0 * math.pi)
    return 2.0 * math.pi * L * dn / lam


def two_wavelength_solve(dphi1, lam1, dphi2, lam2, L, K=K_AIR):
    """두 파장의 위상차에서 (Δρ, n_e) 를 분리한다.
    Δφλ/(2π) = L(K Δρ − r_e λ² n_e/(2π))  →  C ≡ Δφ λ/(2π) = L K Δρ − L r_e λ² n_e/(2π)
    C1 − C2 = −L r_e (λ1² − λ2²) n_e/(2π)  →  n_e = 2π (C2 − C1) / (L r_e (λ1² − λ2²))
    """
    C1 = dphi1 * lam1 / (2.0 * math.pi)
    C2 = dphi2 * lam2 / (2.0 * math.pi)
    ne = 2.0 * math.pi * (C2 - C1) / (L * RE * (lam1 ** 2 - lam2 ** 2))
    dn_gas = (C1 / L) + RE * lam1 ** 2 * ne / (2.0 * math.pi)
    drho = dn_gas / K
    return drho, ne


def two_wavelength_forward(drho, ne, L, lam, K=K_AIR):
    return plasma_phase(drho, ne, L, lam, K)


# ------------------------------------------------------------------ 아벨·단층
def abel_forward(dn, r):
    """축대칭 Δn(r) → 선적분 OPD(x) (r, dn 은 같은 격자 배열)."""
    r = np.asarray(r, float)
    dn = np.asarray(dn, float)
    out = np.zeros_like(dn)
    for i, x in enumerate(r):
        m = r >= x
        rr = r[m]
        if rr.size < 2:
            continue
        # OPD(x) = 2∫ Δn(r) r/√(r²−x²) dr, r = x cosh t 로 치환
        # r² − x² = x² sinh²t, dr = x sinh t dt → 적분 = 2∫ Δn(x cosh t) x cosh t dt
        tmax = math.acosh(max(rr[-1] / x, 1.0001)) if x > 0 else 0.0
        if x == 0:
            out[i] = 2.0 * np.trapezoid(r * dn, r) if r[0] == 0 else 0.0
            continue
        t = np.linspace(0.0, tmax, 400)
        rc = x * np.cosh(t)
        fn = np.interp(rc, r, dn)
        out[i] = 2.0 * np.trapezoid(fn * x * np.cosh(t), t)
    return out


def abel_invert(opd, x, npts=1200):
    """선적분 OPD(x) → Δn(r) (아벨 역변환).

    x = r cosh t 로 치환하면 dx/√(x²−r²) = dt 이므로
      Δn(r) = −(1/π) ∫_0^∞ (dOPD/dx)(r cosh t) dt.
    첫 점(r = 0)은 0 대신 격자 반 칸(h/2)에서 계산한다(축 특이점 회피).
    """
    x = np.asarray(x, float)
    opd = np.asarray(opd, float)
    h = x[1] - x[0]
    eps = 0.25 * h
    rec = np.zeros(x.size)
    for i, r0 in enumerate(x):
        r0 = max(r0, 0.5 * h)
        tmax = math.acosh(max(x[-1] / r0, 1.0001))
        t = np.linspace(0.0, tmax, npts)
        rc = r0 * np.cosh(t)
        d = (np.interp(rc + eps, x, opd) - np.interp(rc - eps, x, opd)) / (2.0 * eps)
        rec[i] = -(1.0 / math.pi) * np.trapezoid(d, t)
    return rec


def gaussian_abel_forward(dn0, a, x):
    """Δn(r) = dn0 exp(−r²/a²) → OPD(x) = √π a dn0 exp(−x²/a²)."""
    return math.sqrt(math.pi) * a * dn0 * np.exp(-(np.asarray(x) / a) ** 2)


def _phantom_grid(n=128, extent=0.03):
    """단층 검증용 2D 팬텀 — 비축대칭 두 제트(가장자리가 급한 초가우시안 두 덩이)."""
    ax = np.linspace(-extent, extent, n)
    X, Y = np.meshgrid(ax, ax)
    a = -5.0e-5 * np.exp(-(((X - 0.005) ** 2 + Y ** 2) / 0.005 ** 2) ** 1.5)
    b = -3.0e-5 * np.exp(-(((X + 0.007) ** 2 + (Y - 0.004) ** 2) / 0.004 ** 2) ** 1.5)
    return ax, a + b


def _project(ph, ax, theta_deg):
    """평행빔 선적분 (쌍선형 보간). 투영 좌표 s 는 (sinθ, cosθ) 방향."""
    n = ax.size
    d = ax[1] - ax[0]
    th = math.radians(theta_deg)
    s = ax
    S, R = np.meshgrid(s, s, indexing='ij')
    X = R * math.cos(th) + S * math.sin(th)
    Y = -R * math.sin(th) + S * math.cos(th)
    fx = (X - ax[0]) / d
    fy = (Y - ax[0]) / d
    ix = np.floor(fx).astype(int)
    iy = np.floor(fy).astype(int)
    wx = fx - ix
    wy = fy - iy
    ok = (ix >= 0) & (ix < n - 1) & (iy >= 0) & (iy < n - 1)
    ixc = np.clip(ix, 0, n - 2)
    iyc = np.clip(iy, 0, n - 2)
    v = ((1 - wx) * (1 - wy) * ph[iyc, ixc] + wx * (1 - wy) * ph[iyc, ixc + 1]
         + (1 - wx) * wy * ph[iyc + 1, ixc] + wx * wy * ph[iyc + 1, ixc + 1])
    return np.where(ok, v, 0.0).sum(axis=1) * d


def fbp_reconstruct(proj, thetas, n, extent):
    """필터 역투영(FBP) — 램프 필터 |k| 후 s = x sinθ + y cosθ 로 되돌려 놓는다."""
    ns = proj.shape[1]
    d = 2.0 * extent / (ns - 1)
    P = np.fft.fft(proj, axis=1)
    k = np.abs(np.fft.fftfreq(ns, d))
    q = np.real(np.fft.ifft(P * k, axis=1))
    ax = np.linspace(-extent, extent, n)
    X, Y = np.meshgrid(ax, ax)
    img = np.zeros_like(X)
    for i, th in enumerate(np.radians(thetas)):
        s = X * np.sin(th) + Y * np.cos(th)
        idx = (s - ax[0]) / d
        i0 = np.clip(np.floor(idx).astype(int), 0, ns - 2)
        fr = idx - i0
        img += (1 - fr) * q[i, i0] + fr * q[i, i0 + 1]
    img *= math.pi / len(thetas)
    return img


def tomo_error_vs_angles(angles_list, n=128, extent=0.03):
    """각도 수에 따른 FBP 재구성 RMS 오차(%) — 식 18 검증."""
    ax, ph = _phantom_grid(n, extent)
    peak = float(np.max(np.abs(ph)))
    out = []
    for N in angles_list:
        ths = np.linspace(0.0, 180.0, N, endpoint=False)
        pr = np.stack([_project(ph, ax, t) for t in ths])
        rec = fbp_reconstruct(pr, ths, n, extent)
        mask = np.abs(ph) > 0.08 * peak
        err = np.sqrt(np.mean((rec[mask] - ph[mask]) ** 2)) / peak * 100.0
        out.append((N, round(float(err), 2)))
    return out


# ------------------------------------------------------------------ 불확도
def gum_density_uncertainty(dphi, lam, L, K=K_AIR,
                            u_dphi=0.05, u_lam=0.01e-9, u_L=0.2e-3, u_K_rel=0.01,
                            u_alpha_deg=0.3):
    """Δρ = λ Δφ/(2π K L) 의 GUM 불확도 예산. (반환: dict)"""
    drho = drho_from_phase(dphi, L, lam, K)
    rel = {
        'dphi': u_dphi / dphi,
        'lambda': u_lam / lam,
        'L': u_L / L,
        'K': u_K_rel,
    }
    # 광선 굽힘(경로 각도 α) 항: 경로 L → L/cosα ≈ L(1+α²/2), 상대 민감도 ∂lnΔρ/∂α = −α
    alpha = math.radians(u_alpha_deg)
    u_alpha = math.radians(0.1)
    rel['angle'] = alpha * u_alpha
    u_rel = math.sqrt(sum(v ** 2 for v in rel.values()))
    return {'drho': drho, 'rel': rel, 'u_rel': u_rel, 'u_abs': abs(drho) * u_rel,
            'U95': 2.0 * abs(drho) * u_rel}


# ------------------------------------------------------------------ 예제 5문항
def problem1():
    """10 K 뜨거운 공기 기둥(폭 10 mm, L = 100 mm, λ = 532 nm) — 위상차와 줄무늬 수."""
    T = 293.0
    dT = 10.0
    drho = drho_from_temp(dT, T)
    L = 0.100
    lam = LAM_Nd_YAG
    dphi = phase_shift(drho, L, lam)
    return {'T_K': T, 'dT_K': dT, 'rho_kg_m3': air_density(T), 'drho_kg_m3': drho,
            'dphi_rad': dphi, 'fringes': dphi / (2.0 * math.pi), 'dphi_deg': math.degrees(dphi)}


def problem2():
    """MZI 감도 — 한 줄무늬당 밀도·온도, 그리고 1/100 줄무늬 검출."""
    L = 0.100
    lam = LAM_Nd_YAG
    drho = drho_per_fringe(L, lam)
    T = 293.0
    rho = air_density(T)
    dT = temp_from_drho(drho, T)
    dphi_min = 2.0 * math.pi / 100.0
    return {'L_m': L, 'lam_nm': lam * 1e9, 'drho_per_fringe': drho, 'dT_per_fringe_K': T - dT,
            'rho_ref': rho, 'drho_1_100_fringe': drho / 100.0,
            'dT_1_100_fringe_mK': (T - temp_from_drho(drho / 100.0, T)) * 1000.0}


def problem3():
    """아벨 역변환 손계산 — 가우시안 Δn(r) = Δn0 exp(−r²/a²) (Δn0 = −2.0e-5, a = 5 mm)."""
    dn0 = -2.0e-5
    a = 0.005
    rf = np.linspace(0.0, 0.015, 31)          # 0.5 mm 간격
    opd = gaussian_abel_forward(dn0, a, rf)
    rec = abel_invert(opd, rf)
    idx = [0, 5, 10, 15, 20, 25, 30]          # 0, 2.5, 5, 7.5, 10, 12.5, 15 mm
    return {'dn0': dn0, 'a_m': a,
            'r_mm': [round(float(rf[i] * 1000), 2) for i in idx],
            'opd_um': [round(float(opd[i] * 1e6), 4) for i in idx],
            'dn_rec': [f'{rec[i]:.3e}' for i in idx],
            'dn_true': [f'{dn0 * math.exp(-(rf[i] / a) ** 2):.3e}' for i in idx]}


def problem4():
    """두 파장(532 nm · 632.8 nm)으로 전자밀도와 중성기체 밀도 분리.
    기준(진공)에서 잰 위상차 Δφ532 = −1.134 rad, Δφ632.8 = −1.163 rad, L = 0.20 m."""
    lam1, lam2 = LAM_Nd_YAG, LAM_HE_NE
    L = 0.20
    dphi1, dphi2 = -1.134, -1.163
    drho, ne = two_wavelength_solve(dphi1, lam1, dphi2, lam2, L)
    rho0 = air_density(300.0)
    return {'dphi532': dphi1, 'dphi632': dphi2, 'L_m': L,
            'drho_kg_m3': drho, 'ne_m3': ne, 'ne_cm3': ne / 1e6,
            'nc_532_cm3': critical_density(lam1) / 1e6, 'nc_632_cm3': critical_density(lam2) / 1e6,
            'rho0': rho0, 'rel_drho': drho / rho0}


def problem5():
    """GUM 불확도 — Δφ = 1.00 rad, λ = 532 nm, L = 0.100 m, K = 2.26e-4 m³/kg.
    u(Δφ) = 0.05 rad, u(λ) = 0.01 nm, u(L) = 0.2 mm, u(K)/K = 1 %, 광선 굽힘 α = 0.3° (u(α) = 0.1°)."""
    g = gum_density_uncertainty(1.00, LAM_Nd_YAG, 0.100)
    return {'drho': g['drho'], 'rel_pct': {k: v * 100 for k, v in g['rel'].items()},
            'u_rel_pct': g['u_rel'] * 100, 'u_abs': g['u_abs'], 'U95_abs': g['U95'],
            'U95_rel_pct': g['U95'] / abs(g['drho']) * 100}


# ------------------------------------------------------------------ CSV
def write_csv_sensitivity(path):
    rows = []
    for L_mm in (10, 25, 50, 100, 200, 500):
        for lam_nm in (405.0, 532.0, 632.8, 1064.0):
            L = L_mm * 1e-3
            lam = lam_nm * 1e-9
            dr = drho_per_fringe(L, lam)
            rows.append([L_mm, lam_nm, f'{dr:.5f}',
                         f'{T0 - temp_from_drho(dr, T0):.3f}',
                         f'{phase_shift(0.01, L, lam):.4f}',
                         f'{drho_from_phase(0.01, L, lam):.5f}'])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['L_mm', 'lambda_nm', 'drho_per_fringe_kg_m3', 'dT_per_fringe_at_288K',
                    'dphi_rad_for_drho_0p01', 'drho_for_dphi_0p01_rad'])
        w.writerows(rows)
    return len(rows)


def write_csv_abel(path):
    r = np.linspace(0.0, 0.030, 61)
    a = 0.006
    dn0 = -5.0e-5
    dn = dn0 * np.exp(-(r / a) ** 2)
    opd = gaussian_abel_forward(dn0, a, r)   # 해석해 (수치 적분 오차와 비교용)
    rec = abel_invert(opd, r)
    rows = []
    for i in range(len(r)):
        err = 100.0 * (rec[i] - dn[i]) / dn0 if abs(dn0) > 0 else 0.0
        rows.append([round(r[i] * 1000, 3), f'{dn[i]:.4e}', f'{opd[i] * 1e6:.4f}',
                     f'{rec[i]:.4e}', round(err, 2)])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['r_mm', 'dn_true', 'opd_um', 'dn_abel_recovered', 'err_pct_of_peak'])
        w.writerows(rows)
    return len(rows)


def write_csv_tomo(path):
    rows = tomo_error_vs_angles([4, 6, 8, 10, 12, 16, 20, 24, 30, 36, 48, 60])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['n_angles_0_180', 'rms_error_pct_of_peak'])
        w.writerows(rows)
    return len(rows)


def write_csv_two_color(path):
    rows = []
    L = 0.20
    drho = 0.01
    for ne_cm3 in (1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22, 1e23):
        ne = ne_cm3 * 1e6
        d1 = plasma_phase(drho, ne, L, LAM_Nd_YAG)
        d2 = plasma_phase(drho, ne, L, LAM_HE_NE)
        rows.append([f'{ne_cm3:.0e}', f'{d1:.5f}', f'{d2:.5f}',
                     f'{d2 - d1:.5f}', f'{critical_density(LAM_Nd_YAG) / ne:.3e}'])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['ne_cm3', 'dphi_532_rad', 'dphi_632p8_rad', 'diff_632_minus_532_rad', 'nc_over_ne'])
        w.writerows(rows)
    return len(rows)


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else '.'
    os.makedirs(outdir, exist_ok=True)
    n1 = write_csv_sensitivity(os.path.join(outdir, 'if_phase_sensitivity.csv'))
    n2 = write_csv_abel(os.path.join(outdir, 'if_abel_reconstruction.csv'))
    n3 = write_csv_tomo(os.path.join(outdir, 'if_tomo_angles.csv'))
    n4 = write_csv_two_color(os.path.join(outdir, 'if_two_color_plasma.csv'))
    print('CSV rows:', n1, n2, n3, n4)
    print()
    for name, fn in (('P1', problem1), ('P2', problem2), ('P3', problem3),
                     ('P4', problem4), ('P5', problem5)):
        r = fn()
        print(name, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})
    print()
    print('rho0(288.15K) =', round(air_density(T0), 4), 'kg/m³ · n-1 =', f'{K_AIR * air_density(T0):.4e}')
    print('drho per fringe (L=0.1 m, 532 nm) =', round(drho_per_fringe(0.100, LAM_Nd_YAG), 5), 'kg/m³')
    print('n_c(532 nm) =', f'{critical_density(LAM_Nd_YAG):.4e}', 'm⁻³ =',
          f'{critical_density(LAM_Nd_YAG) / 1e6:.3e}', 'cm⁻³')
    print('Talbot Z_T (p=20 µm, 532 nm) =', round(talbot_distance(20e-6, LAM_Nd_YAG) * 1000, 2), 'mm')
    print('tomo errors:', tomo_error_vs_angles([4, 8, 12, 24, 48]))


if __name__ == '__main__':
    main()
