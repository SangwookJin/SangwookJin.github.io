# -*- coding: utf-8 -*-
"""별책 2 · 07 슐리렌 · 섀도우그래프 · BOS — 재현 스크립트 (schlieren_bos_calcs.py)

이 스크립트 하나로 이 장의 자체 계산 그림 8종과 손계산 예제 5문항, CSV 3종을 모두 재현한다.
  python3 schlieren_bos_calcs.py            → 계산 결과 출력 + CSV 3종 저장(현재 폴더)
  python3 schlieren_bos_calcs.py <outdir>   → CSV 저장 위치 지정

물성·가정
  · 공기: 이상기체 R = 287.05 J/(kg·K), γ = 1.4, 표준 해면 p0 = 101,325 Pa, T0 = 288.15 K (a0 = 340.3 m/s)
  · 글래드스턴-데일 상수(공기, 589 nm): K = 0.226 cm³/g = 2.26e-4 m³/kg   (Settles 2001, Table 1.1)
    n − 1 = K ρ  (굴절률 n 은 1 에 가까워 분모 n ≈ 1 로 두어도 0.03 % 이내)
  · 2차원 유동(빛이 지나는 두께 L): εx = (K L / n) ∂ρ/∂x
  · 칼날 절단: ΔI/I0 = f ε / a (광원 슬릿 상의 폭 a, 오목거울 초점거리 f, 50 % 절단 기준)
  · BOS: Δy = f ε (1 − Z_D/Z_B)  (Z_D 렌즈–대상, Z_B 렌즈–배경; Z_B ≫ f 근사)
  · 아벨 역변환: Δn(r) = −(1/π) ∫_r^∞ ε(x)/√(x²−r²) dx  (축대칭)
  · 푸아송: ∇²ρ = (n/(K L))(∂εx/∂x + ∂εy/∂y)  →  FFT 로 역산
"""
import math
import os
import sys
import csv

import numpy as np

# ------------------------------------------------------------------ 물성
R_AIR = 287.05          # J/(kg·K)
GAMMA = 1.4             # 공기 비열비
P0 = 101325.0           # Pa
T0 = 288.15             # K (ISA 해면)
K_AIR = 2.26e-4         # m³/kg  (0.226 cm³/g, 589 nm, 공기)
A0 = math.sqrt(GAMMA * R_AIR * T0)   # 340.3 m/s


def air_density(T, p=P0):
    """이상기체 공기 밀도 [kg/m³]."""
    return p / (R_AIR * T)


def air_sound_speed(T):
    return math.sqrt(GAMMA * R_AIR * T)


def n_air(rho, K=K_AIR):
    """글래드스턴-데일: n = 1 + K ρ."""
    return 1.0 + K * rho


def delta_n(drho, K=K_AIR):
    return K * drho


def deflection_angle(drho_dx, L, K=K_AIR, n=1.0):
    """2차원 두께 L[m] 를 지나는 빛의 굴절각 ε [rad] (∂ρ/∂x: kg/m⁴)."""
    return K * L * drho_dx / n


def deflection_from_density_rise(drho, width, L, K=K_AIR, n=1.0):
    """폭 width[m] 에 걸쳐 밀도가 drho 만큼 변할 때의 최대 굴절각(기울기 Δρ/폭)."""
    return deflection_angle(drho / width, L, K, n)


# ------------------------------------------------------------------ 충격파
def normal_shock_ratio(M, gamma=GAMMA):
    """수직 충격파 밀도비 ρ2/ρ1."""
    return (gamma + 1) * M * M / ((gamma - 1) * M * M + 2)


def shock_density_ratio(M, beta_deg, gamma=GAMMA):
    """경사 충격파(β)의 밀도비. Mn = M sin β."""
    Mn = M * math.sin(math.radians(beta_deg))
    return (gamma + 1) * Mn * Mn / ((gamma - 1) * Mn * Mn + 2)


def theta_deg_from_beta(M, beta_deg, gamma=GAMMA):
    """θ–β–M 관계: 쐐기각 θ."""
    b = math.radians(beta_deg)
    num = 2.0 / math.tan(b) * (M * M * math.sin(b) ** 2 - 1.0)
    den = M * M * (gamma + math.cos(2 * b)) + 2.0
    return math.degrees(math.atan(num / den))


def beta_deg_from_theta(M, theta_d, gamma=GAMMA):
    """θ–β–M 관계를 β 에 대해 이분법으로 푼다(약충격파 가지, β_min = μ)."""
    mu = math.degrees(math.asin(1.0 / M))
    lo, hi = mu + 1e-6, 89.9
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if theta_deg_from_beta(M, mid, gamma) < theta_d:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def mach_angle_deg(M):
    return math.degrees(math.asin(1.0 / M))


# ------------------------------------------------------------------ 칼날·수차
def knife_contrast(eps, f, a):
    """ΔI/I0 = f ε / a (절단율 50 %, 작은 변위)."""
    return f * eps / a


def knife_sensitivity(f, a):
    """S = f/a [rad⁻¹] — 굴절각 1 rad 이 만드는 대비."""
    return f / a


def eps_saturation(f, a):
    """절단율 50 % 에서 대비가 100 %/-100 % 에 닿는 굴절각 ±a/(2f)."""
    return a / (2.0 * f)


def astigmatism(f, theta_deg):
    """축외각 θ 인 구면 거울의 접선·구심 초점 분리: f_t = f cosθ, f_s = f/cosθ."""
    t = math.radians(theta_deg)
    ft = f * math.cos(t)
    fs = f / math.cos(t)
    return ft, fs, fs - ft


def coma_blur(D, f, theta_deg):
    """포물면 거울 축외 코마 흐림 지름 3 θ D² / (16 f) [m]."""
    return 3.0 * math.radians(theta_deg) * D * D / (16.0 * f)


# ------------------------------------------------------------------ BOS
def bos_displacement(f, eps, ZD, ZB):
    """Δy = f ε (1 − Z_D/Z_B) [m]."""
    return f * eps * (1.0 - ZD / ZB)


def bos_eps_from_shift(dy_m, f, ZD, ZB):
    return dy_m / (f * (1.0 - ZD / ZB))


def bos_px_per_urad(f, pitch, ZD, ZB):
    return bos_displacement(f, 1e-6, ZD, ZB) / pitch


def bos_eps_for_px(px, f, pitch, ZD, ZB):
    return bos_eps_from_shift(px * pitch, f, ZD, ZB)


# ------------------------------------------------------------------ 아벨·푸아송
def abel_forward(dn, r):
    """축대칭 Δn(r) [r: 배열] → 굴절각 투영 ε(x) = 2x ∫_x^∞ (dn/dr)/√(r²−x²) dr.

    r = x cosh u 치환으로 특이점을 없앤다: ∫_x^∞ g(r)/√(r²−x²) dr = ∫_0^∞ g(x cosh u) du.
    """
    dndr = np.gradient(dn, r)
    g = lambda rr: np.interp(rr, r, dndr, right=0.0)
    eps = np.zeros_like(r)
    rmax = r[-1]
    for i, x in enumerate(r):
        if x <= 1e-9:
            eps[i] = 0.0
            continue
        umax = math.acosh(max(rmax / x, 1.000001))
        u = np.linspace(0.0, umax, 400)
        rr = x * np.cosh(u)
        val = g(rr)
        val[-1] = 0.0 if rr[-1] >= rmax * 0.999 else val[-1]
        eps[i] = 2.0 * x * np.trapezoid(val, u)
    return eps


def abel_invert(eps, x):
    """Δn(r) = −(1/π) ∫_r^∞ ε(x)/√(x²−r²) dx  (x = r cosh u 치환, 사다리꼴)."""
    e = lambda xx: np.interp(xx, x, eps, right=0.0)
    out = np.zeros_like(x)
    xmax = x[-1]
    for i, r in enumerate(x):
        if r <= 1e-9:
            # r → 0: ∫ ε(x)/x dx
            xx = np.linspace(1e-9, xmax, 2000)
            out[i] = -np.trapezoid(e(xx) / xx, xx) / math.pi
            continue
        umax = math.acosh(max(xmax / r, 1.000001))
        u = np.linspace(0.0, umax, 400)
        xx = r * np.cosh(u)
        val = e(xx)
        val[-1] = 0.0 if xx[-1] >= xmax * 0.999 else val[-1]
        out[i] = -np.trapezoid(val, u) / math.pi
    return out


def poisson_recover(epsx, epsy, dx, K=K_AIR, L=1.0, n=1.0):
    """∇²ρ = (n/(K L))(∂εx/∂x + ∂εy/∂y) 을 FFT 로 푼다(주기 경계, 평균 0)."""
    Ny, Nx = epsx.shape
    kx = 2 * np.pi * np.fft.fftfreq(Nx, d=dx)[None, :]
    ky = 2 * np.pi * np.fft.fftfreq(Ny, d=dx)[:, None]
    src = np.fft.fft2(epsx) * (1j * kx) + np.fft.fft2(epsy) * (1j * ky)
    k2 = kx * kx + ky * ky
    k2[0, 0] = 1.0
    rho_hat = -src * (n / (K * L)) / k2
    rho_hat[0, 0] = 0.0
    return np.real(np.fft.ifft2(rho_hat))


# ------------------------------------------------------------------ 노광
def exposure_blur(V, t_exp, scale_m_per_px):
    """모션 블러 [px] = V · t_exp / (m/px)."""
    return V * t_exp / scale_m_per_px


def t_exp_limit(V, scale_m_per_px, px=1.0):
    return px * scale_m_per_px / V


# ------------------------------------------------------------------ 손계산 5문항
def problem1(T=300.0, dT=10.0, width=0.02, L=0.30, f=1.5, a=0.5e-3):
    """1) 10 K 뜨거운 공기 덩어리 → Δρ → Δn → ε → 칼날 대비."""
    rho = air_density(T)
    rho2 = air_density(T + dT)
    drho = rho2 - rho
    dn = delta_n(drho)
    drho_dx = abs(drho) / width
    eps = deflection_angle(drho_dx, L)
    c = knife_contrast(eps, f, a)
    return dict(T=T, rho=rho, drho=drho, dn=dn, drho_dx=drho_dx, eps_urad=eps * 1e6,
                contrast=c, eps_sat_urad=eps_saturation(f, a) * 1e6)


def problem2(f=1.5, a=0.5e-3, L=0.30, noise=0.01):
    """2) Z형 f=1.5 m·슬릿 0.5 mm — 감도 S, 포화 굴절각, 1 % 대비 최소 굴절각."""
    S = knife_sensitivity(f, a)
    esat = eps_saturation(f, a)
    eps_min = noise * a / f
    drhodx_min = eps_min * 1.0 / (K_AIR * L)
    return dict(S=S, eps_sat_urad=esat * 1e6, eps_min_urad=eps_min * 1e6,
                drhodx_min=drhodx_min, eps_full_urad=a / f * 1e6)


def problem3(M=3.0, theta=15.0, T=T0, L=0.30, f=1.5, a=0.5e-3):
    """3) 마하 3·쐐기 15° — 충격파각 β·밀도비·슐리렌 대비(굴절각은 밀도 도약 폭 0.5 mm 가정)."""
    beta = beta_deg_from_theta(M, theta)
    ratio = shock_density_ratio(M, beta)
    rho1 = air_density(T)
    drho = rho1 * (ratio - 1.0)
    width = 0.5e-3
    eps = deflection_angle(drho / width, L)
    return dict(M=M, theta=theta, beta=beta, mu=mach_angle_deg(M), ratio=ratio,
                rho1=rho1, drho=drho, eps_urad=eps * 1e6,
                contrast=knife_contrast(eps, f, a))


def problem4(f=85e-3, pitch=5.5e-6, ZD=1.5, ZB=4.5, L=0.30, px=0.1):
    """4) BOS 설계 — Δy[px]/µrad, 0.1 px 가 되는 ε, 그때의 ∂ρ/∂x."""
    per_urad = bos_px_per_urad(f, pitch, ZD, ZB)
    eps = bos_eps_for_px(px, f, pitch, ZD, ZB)
    drhodx = eps / (K_AIR * L)
    return dict(f=f, pitch=pitch, ZD=ZD, ZB=ZB, px_per_urad=per_urad,
                eps_01px_urad=eps * 1e6, drhodx=drhodx,
                dy_at_10urad_px=per_urad * 10.0)


def problem5(M=3.0, T=T0, scale_mm=0.10, fps=500000.0, maxblur=1.0):
    """5) 노광·프레임 — 1 px 블러 노광 한계, 500 kHz 카메라 한 프레임 간격."""
    V = M * air_sound_speed(T)
    scale = scale_mm * 1e-3
    t_lim = t_exp_limit(V, scale, maxblur)
    return dict(M=M, V=V, scale_mm=scale_mm, t_lim_ns=t_lim * 1e9,
                frame_us=1e6 / fps, blur_at_100ns_px=exposure_blur(V, 1e-7, scale))


# ------------------------------------------------------------------ CSV 3종
def write_csv_schlieren(path):
    """칼날 대비표: f × 슬릿 a × 에 굴절각 ε."""
    rows = []
    for f in (0.5, 1.0, 1.5, 2.0, 3.0):
        for a_mm in (0.2, 0.5, 1.0):
            a = a_mm * 1e-3
            for eps_ur in (1, 2, 5, 10, 20, 50, 100):
                c = knife_contrast(eps_ur * 1e-6, f, a)
                rows.append([f, a_mm, eps_ur, round(c, 4),
                             round(eps_saturation(f, a) * 1e6, 1)])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['f_m', 'slit_mm', 'eps_urad', 'dI_over_I', 'eps_sat_urad'])
        w.writerows(rows)
    return len(rows)


def write_csv_bos(path):
    """BOS 설계표: 초점거리 f × 화소 피치 → 0.1 px 변위의 굴절각·밀도 기울기."""
    rows = []
    for f_mm in (35, 50, 85, 135, 200):
        for pitch_um in (3.45, 5.5, 6.5):
            for ZD, ZB in ((1.5, 4.5), (1.0, 4.0), (2.0, 3.0)):
                f = f_mm * 1e-3
                p = pitch_um * 1e-6
                per = bos_px_per_urad(f, p, ZD, ZB)
                eps = bos_eps_for_px(0.1, f, p, ZD, ZB)
                rows.append([f_mm, pitch_um, ZD, ZB, round(per, 5),
                             round(eps * 1e6, 2), round(eps / (K_AIR * 0.30), 4)])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['f_mm', 'pitch_um', 'Z_D_m', 'Z_B_m', 'px_per_urad',
                    'eps_urad_at_0p1px', 'drho_dx_kg_m4_at_0p1px_L0p30m'])
        w.writerows(rows)
    return len(rows)


def write_csv_abel(path):
    """아벨 역변환 재현표: 합성 축대칭 가열 제트(가우시안 Δn)."""
    r = np.linspace(0.0, 0.030, 61)             # 0~30 mm
    r0 = 0.006                                   # 가우시안 반폭 6 mm
    dn0 = -5.0e-5                                # 중심 Δn (뜨거운 공기: 음)
    dn = dn0 * np.exp(-(r / r0) ** 2)
    eps = abel_forward(dn, r)
    rec = abel_invert(eps, r)
    rows = []
    for i in range(len(r)):
        err = 100.0 * (rec[i] - dn[i]) / dn0 if abs(dn0) > 0 else 0.0
        rows.append([round(r[i] * 1000, 3), f'{dn[i]:.4e}', f'{eps[i] * 1e6:.3f}',
                     f'{rec[i]:.4e}', round(err, 2)])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['r_mm', 'dn_true', 'eps_urad_at_impact_x', 'dn_abel_recovered',
                    'err_pct_of_peak'])
        w.writerows(rows)
    return len(rows)


def write_csv_exposure(path):
    """노광 한계표: 마하수 × 화소 척도 → 1 px 블러 노광 시간."""
    rows = []
    for M in (0.5, 1.0, 2.0, 3.0, 5.0, 10.0):
        V = M * A0
        for scale_mm in (0.05, 0.10, 0.20, 0.50):
            rows.append([M, round(V, 1), scale_mm,
                         round(t_exp_limit(V, scale_mm * 1e-3, 1.0) * 1e9, 1),
                         round(exposure_blur(V, 1e-7, scale_mm * 1e-3), 2),
                         round(exposure_blur(V, 1e-6, scale_mm * 1e-3), 2)])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['Mach', 'V_m_s', 'scale_mm_per_px', 't_exp_1px_ns',
                    'blur_100ns_px', 'blur_1us_px'])
        w.writerows(rows)
    return len(rows)


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else '.'
    os.makedirs(outdir, exist_ok=True)
    n1 = write_csv_schlieren(os.path.join(outdir, 'sb_schlieren_contrast.csv'))
    n2 = write_csv_bos(os.path.join(outdir, 'sb_bos_design.csv'))
    n3 = write_csv_abel(os.path.join(outdir, 'sb_abel_reconstruction.csv'))
    n4 = write_csv_exposure(os.path.join(outdir, 'sb_exposure_limits.csv'))
    print('CSV rows:', n1, n2, n3, n4)
    print()
    p1 = problem1(); print('P1', {k: round(v, 4) if isinstance(v, float) else v for k, v in p1.items()})
    p2 = problem2(); print('P2', {k: round(v, 4) if isinstance(v, float) else v for k, v in p2.items()})
    p3 = problem3(); print('P3', {k: round(v, 4) if isinstance(v, float) else v for k, v in p3.items()})
    p4 = problem4(); print('P4', {k: round(v, 5) if isinstance(v, float) else v for k, v in p4.items()})
    p5 = problem5(); print('P5', {k: round(v, 3) if isinstance(v, float) else v for k, v in p5.items()})
    print()
    print('a0 =', round(A0, 2), 'm/s')
    print('n-1 (air, 288.15 K, 1 atm) =', f'{K_AIR * air_density(T0):.6e}')
    for M in (1.0, 2.0, 3.0, 5.0):
        print(f'  M={M}: rho2/rho1={normal_shock_ratio(M):.4f}, mu={mach_angle_deg(M):.2f} deg')


if __name__ == '__main__':
    main()
