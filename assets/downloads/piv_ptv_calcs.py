# -*- coding: utf-8 -*-
"""별책 2 · 09 PIV·PTV (입자영상 · 입자추적 유속계) — 재현 스크립트 (piv_ptv_calcs.py)

이 스크립트 하나로 이 장의 자체 계산 그림 10종과 손계산 예제 5문항, CSV 4종을 모두 재현한다.
  python3 piv_ptv_calcs.py            → 계산 결과 출력 + CSV 4종 저장(현재 폴더)
  python3 piv_ptv_calcs.py <outdir>   → CSV 저장 위치 지정

물성·가정
  · 공기(288 K, 1 atm): 밀도 ρ = 1.225 kg/m³, 점성계수 μ = 1.81e-5 Pa·s, 음속 a = 340.3 m/s
  · 스토크스 항력 완화 시간: τ_p = ρ_p d_p² / (18 μ)  [s],  C_c(슬립) 곱으로 유효 τ_p = τ_p·C_c
  · 평균자유행로(공기) λ_mfp = 68 nm,  Kn = 2λ_mfp/d_p,  C_c = 1 + Kn[1.257 + 0.4 exp(−1.1/Kn)]
  · 스토크스 수 Stk = τ_p U / L,  침강 속도 v_s = (ρ_p − ρ_f) d_p² g / (18 μ)
  · 충격파 뒤(M = 2): T2 = T0/(1+0.2 M²) = 160.1 K, a2 = 253.6 m/s, U2 = M a2 = 507.1 m/s
  · PIV 기본식: u = Δx / (M Δt)   (M: 배율 [px/m 또는 px/mm], Δx: 화소 변위)
  · 입자 영상 직경 d_pi = sqrt[(M d_p)² + (2.44 (1+M) λ f#)²]  (회절 한계 Airy 지름)
  · 상호상관 R(s) = Σ A(x)B(x+s),  3점 가우시안: Δ = 0.5·[ln R(−1) − ln R(+1)]/[ln R(−1) − 2 ln R(0) + ln R(+1)]
  · 스테레오 PIV(반각 α): w = (u1 − u2)/(2 sin α),  u = (u1 + u2)/(2 cos α)
      오차: σ_w = σ_Δ/(√2 sin α),  σ_u = σ_Δ/(√2 cos α)   (σ_Δ: 화소 변위 오차의 속도 환산)
  · 푸아송 압력: ∇²p = −ρ ∇·(Du/Dt),  Du/Dt = ∂u/∂t + (u·∇)u ;  Taylor 가정 ∂/∂t ≈ −U_c ∂/∂x
  · GUM(JCGM 100:2008): u_c²(u)/u² = Σ (u_i/x_i)²,  U = k u_c (k = 2)
"""
import csv
import math
import os
import sys

import numpy as np

# ------------------------------------------------------------------ 물성
MU_AIR = 1.81e-5          # Pa·s (288 K)
RHO_AIR = 1.225           # kg/m³
A_AIR = 340.3             # m/s (288 K)
G0 = 9.81                 # m/s²
LAMBDA_MFP = 68e-9        # m, 공기 평균자유행로
R_AIR = 287.05
GAMMA = 1.4
T0 = 288.15
P0 = 101325.0

# 추적 입자 재료 (밀도 kg/m³)
MAT = {
    'DEHS': 912.0,        # 디에틸헥실 세바케이트(오일) — 기체 유동의 표준
    'Water': 998.0,       # 물·안개
    'TiO2': 4230.0,       # 이산화티타늄(루타일) — 연소·초음속
    'Al2O3': 3950.0,      # 알루미나
    'SiO2': 2200.0,       # 실리카
    'Glass': 2500.0,      # 유리구 — 물·액체 PIV
    'PS': 1050.0,         # 폴리스티렌 — micro-PIV 형광 입자
}


# ------------------------------------------------------------------ 입자 추종
def cunningham(d_m):
    """슬립 보정 계수 C_c (d_m: 입자 지름 [m])."""
    kn = 2.0 * LAMBDA_MFP / d_m
    return 1.0 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))


def tau_stokes(rho_p, d_m, mu=MU_AIR):
    """스토크스 완화 시간 τ_p = ρ_p d²/(18 μ) [s]."""
    return rho_p * d_m ** 2 / (18.0 * mu)


def tau_effective(rho_p, d_m, mu=MU_AIR):
    """슬립 보정을 넣은 유효 완화 시간 [s]."""
    return tau_stokes(rho_p, d_m, mu) * cunningham(d_m)


def stokes_number(tau, U, L):
    """스토크스 수 Stk = τ U / L (L: 유동의 특성 길이 [m])."""
    return tau * U / L


def settling_velocity(rho_p, d_m, mu=MU_AIR, rho_f=RHO_AIR):
    """스토크스 침강 속도 [m/s] (부력 보정 포함)."""
    return (rho_p - rho_f) * d_m ** 2 * G0 / (18.0 * mu)


def particle_response(t, tau):
    """계단 변화 후 입자 속도 응답 u_p/u = 1 − exp(−t/τ)."""
    t = np.asarray(t, dtype=float)
    return 1.0 - np.exp(-t / np.asarray(tau, dtype=float))


def normal_shock(M, T1=T0, gamma=GAMMA):
    """수직 충격파 뒤 정상온도 T2 [K]와 유속 U2 [m/s] (정압비·밀도비도 함께)."""
    # 정확식: T2/T1 = [(1 + (γ−1)/2 M²)( (2γ/(γ−1)) M² − 1 )] / [((γ+1)²/(2(γ−1))) M²]
    T2 = T1 * ((1.0 + 0.5 * (gamma - 1.0) * M * M) * (2.0 * gamma / (gamma - 1.0) * M * M - 1.0)) / (
        ((gamma + 1.0) ** 2 / (2.0 * (gamma - 1.0))) * M * M)
    a1 = math.sqrt(gamma * R_AIR * T1)
    U1 = M * a1
    # 정상 충격파의 밀도비 ρ2/ρ1 = (γ+1)M² / [(γ−1)M² + 2] → U2 = U1·ρ1/ρ2
    U2 = U1 * ((gamma - 1.0) * M * M + 2.0) / ((gamma + 1.0) * M * M)
    a2 = math.sqrt(gamma * R_AIR * T2)
    return T2, a2, U2


def shock_relax_length(tau, M=2.0, T1=T0):
    """충격파 뒤 입자 이완 길이 ξ_p = τ_p·U2 [m]."""
    T2, a2, U2 = normal_shock(M, T1)
    return tau * U2


# ------------------------------------------------------------------ 입자 영상·변위
def particle_image_diameter(M, d_p, lam=532e-9, f_num=8.0, d_diff_scale=2.44):
    """입자 영상 직경 d_pi [m]: 기하학적 지름과 회절 한계를 제곱합."""
    d_geo = M * d_p
    d_diff = d_diff_scale * (1.0 + M) * lam * f_num   # Airy 지름 (M ≪ 1)
    return math.sqrt(d_geo ** 2 + d_diff ** 2)


def displacement_px(u, dt, M_px_per_m):
    """화소 변위 Δx = M·u·Δt [px]."""
    return M_px_per_m * u * dt


def velocity_from_displacement(dx_px, M_px_per_m, dt):
    """PIV 기본식 u = Δx/(M Δt) [m/s]."""
    return dx_px / (M_px_per_m * dt)


def dt_window(u, M_px_per_m, dx_min=2.0, dx_max=8.0):
    """변위 2~8 px가 되는 Δt 범위 [s] → (dt_min, dt_opt(4px), dt_max)."""
    return (dx_min / (M_px_per_m * u), 4.0 / (M_px_per_m * u), dx_max / (M_px_per_m * u))


# ------------------------------------------------------------------ 서브픽셀·피크 록킹
def gaussian_subpixel(rm, r0, rp):
    """3점 가우시안 서브픽셀 피팅 (식 11) — 표본 rm·r0·rp는 상관 피크의 이웃 세 점."""
    rm, r0, rp = max(rm, 1e-12), max(r0, 1e-12), max(rp, 1e-12)
    return 0.5 * (math.log(rm) - math.log(rp)) / (math.log(rm) - 2.0 * math.log(r0) + math.log(rp))


def _gauss_profile_1d(x, x0, sigma):
    """화소 적분(면적 평균)한 1D 가우시안: ∫_{x−½}^{x+½} exp(−(ξ−x0)²/2σ²) dξ."""
    from math import erf, sqrt
    c = 1.0 / (sqrt(2.0) * sigma)
    return 0.5 * (erf((x + 0.5 - x0) * c) - erf((x - 0.5 - x0) * c))


def _point_gauss_1d(x, x0, sigma):
    return math.exp(-0.5 * ((x - x0) / sigma) ** 2)


def synthetic_piv_pair(rng, win, npair, d_pi, shift_x, sigma_noise=0.0, integrate=False):
    """합성 PIV 화상 쌍(같은 입자가 shift_x만큼 x로 이동) — d_pi: 가우시안 입자 영상 지름(=2σ) [px].
    integrate=True 면 화소 면적 적분(anti-alias), False 면 화소 중심 점 샘플(고전적 합성 화상, 피크 록킹이 드러남)."""
    sigma = d_pi / 2.0
    g1 = _gauss_profile_1d if integrate else _point_gauss_1d
    A = np.zeros((win, win), dtype=float)
    B = np.zeros((win, win), dtype=float)
    pad = max(3.0, 2.0 * d_pi)
    xs_c = rng.uniform(pad, win - pad - shift_x - 1.0, npair)
    ys_c = rng.uniform(pad, win - pad - 1.0, npair)
    amps = rng.uniform(0.6, 1.0, npair)
    for x0, y0, a in zip(xs_c, ys_c, amps):
        px = int(math.floor(x0)); py = int(math.floor(y0))
        for ix in range(px - 5, px + 6):
            gx = g1(ix, x0, sigma)
            if gx <= 0:
                continue
            for iy in range(py - 5, py + 6):
                gy = g1(iy, y0, sigma)
                if gy <= 0:
                    continue
                if 0 <= ix < win and 0 <= iy < win:
                    A[iy, ix] += a * gx * gy
        # 두 번째 화상: x로 shift_x 이동
        for ix in range(px - 5, px + 8):
            gx = g1(ix, x0 + shift_x, sigma)
            if gx <= 0:
                continue
            for iy in range(py - 5, py + 6):
                gy = g1(iy, y0, sigma)
                if gy <= 0:
                    continue
                if 0 <= ix < win and 0 <= iy < win:
                    B[iy, ix] += a * gx * gy
    if sigma_noise > 0:
        A = A + rng.normal(0.0, sigma_noise, A.shape)
        B = B + rng.normal(0.0, sigma_noise, B.shape)
    return A, B


def xcorr_peak(A, B):
    """FFT 상호상관의 피크 위치와 이웃 세 점(서브픽셀 3점 가우시안). 반환: (int_px, sub_px, R_m, R_0, R_p)."""
    Fa = np.fft.fft2(A - A.mean())
    Fb = np.fft.fft2(B - B.mean())
    R = np.real(np.fft.ifft2(Fa * np.conj(Fb)))
    # R = ifft(Fa·conj(Fb))의 피크는 B가 +s만큼 이동했을 때 «−s» 위치에 선다(아래에서 부호 반전)
    iy, ix = np.unravel_index(np.argmax(R), R.shape)
    win_y, win_x = R.shape
    # x 방향 이웃 (주기 경계 처리)
    rm = R[iy, (ix - 1) % win_x]
    r0 = R[iy, ix]
    rp = R[iy, (ix + 1) % win_x]
    sub = gaussian_subpixel(rm, r0, rp)
    # 부호: B가 +s 옮겨졌으면 R=ifft(Fa·conj(Fb))의 피크는 −s에 선다 → s = −(ix + sub)
    x = ix if ix < win_x / 2 else ix - win_x
    s = -(x + sub)
    if s < -win_x / 2:
        s += win_x
    return s, r0, rm, rp


def peak_locking_curve(d_pi, shifts, win=32, npair=18, trials=40, seed=1, integrate=False):
    """입자 영상 직경 d_pi [px]에서 참 변위 shifts 각각의 «측정» 변위(평균) [px]."""
    rng = np.random.default_rng(seed)
    out = []
    for s in shifts:
        vals = []
        for _ in range(trials):
            A, B = synthetic_piv_pair(rng, win, npair, d_pi, s, integrate=integrate)
            meas, *_ = xcorr_peak(A, B)
            vals.append(meas)
        out.append(float(np.mean(vals)))
    return np.array(out)


def mc_displacement_error(npair_list, d_pi=2.5, shift=3.2, win=32, trials=120, seed=7):
    """조사 창 안 입자 수 N vs 변위 오차(제곱평균) [px] — 몬테카를로(화소 적분 합성 화상)."""
    rng = np.random.default_rng(seed)
    out = []
    for n in npair_list:
        errs = []
        for _ in range(trials):
            A, B = synthetic_piv_pair(rng, win, n, d_pi, shift, sigma_noise=0.02, integrate=True)
            meas, *_ = xcorr_peak(A, B)
            errs.append(meas - shift)
        errs = np.array(errs)
        out.append((n, float(np.sqrt(np.mean(errs ** 2))), float(np.mean(errs))))
    return out


# ------------------------------------------------------------------ 확장 기법
def stereo_errors(alpha_deg, sigma_dx_px, M_px_per_m, dt):
    """스테레오 PIV 반각 α [deg]에서 면외(w)·면내(u) 변위 오차 [m/s]."""
    a = math.radians(alpha_deg)
    s = velocity_from_displacement(sigma_dx_px, M_px_per_m, dt)   # 화소 오차 → 속도 오차
    return s / (math.sqrt(2.0) * math.cos(a)), s / (math.sqrt(2.0) * math.sin(a))


def micro_piv_brownian(d_m, dt, T=293.15, mu=1.0e-3):
    """micro-PIV 입자의 브라운 운동 변위(1D rms) [m] = sqrt(2 D Δt), D = k_B T/(3πμd)."""
    kB = 1.380649e-23
    D = kB * T / (3.0 * math.pi * mu * d_m)
    return math.sqrt(2.0 * D * dt), D


def tr_piv_nyquist_st(fs, u_over_d):
    """TR-PIV 샘플링 주파수 fs [Hz]에서 나이퀴스트까지 담는 최대 Strouhal 수 = fs/(2 U/D)."""
    return fs / (2.0 * u_over_d)


# ------------------------------------------------------------------ 압력 역산 (Poisson)
def pressure_from_velocity_poisson(u, v, rho=RHO_AIR, dx=1.0):
    """2D 주기 격자(균일 dx)에서 ∇²p = −ρ ∇·(u·∇u)를 FFT로 푼다 — 상대 압력 [Pa] (평균 0).
    u, v: (N, N) 속도장 [m/s]."""
    N = u.shape[0]
    kx = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    ky = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY = np.meshgrid(kx, ky)
    # 스펙트럴 미분
    ux = np.real(np.fft.ifft2(np.fft.fft2(u) * 1j * KX))
    uy = np.real(np.fft.ifft2(np.fft.fft2(u) * 1j * KY))
    vx = np.real(np.fft.ifft2(np.fft.fft2(v) * 1j * KX))
    vy = np.real(np.fft.ifft2(np.fft.fft2(v) * 1j * KY))
    # ∇·(u·∇u) = ∂x(u ux + v uy) + ∂y(u vx + v vy)
    ax = u * ux + v * uy
    ay = u * vx + v * vy
    div = np.real(np.fft.ifft2(np.fft.fft2(ax) * 1j * KX)) + np.real(np.fft.ifft2(np.fft.fft2(ay) * 1j * KY))
    f_hat = np.fft.fft2(-rho * div)
    lap = -(KX ** 2 + KY ** 2)
    p_hat = np.zeros_like(f_hat)
    mask = (KX ** 2 + KY ** 2) > 0
    p_hat[mask] = f_hat[mask] / lap[mask]
    p = np.real(np.fft.ifft2(p_hat))
    return p - p.mean()


def taylor_green(N=128, L=1.0, U0=1.0):
    """2D Taylor–Green 와동: u = U0 sin(kx) cos(ky), v = −U0 cos(kx) sin(ky), k = 2π/L.
    해석 압력: p = (ρ U0²/4)(cos 2kx + cos 2ky)."""
    x = np.linspace(0, L, N, endpoint=False)
    X, Y = np.meshgrid(x, x)
    k = 2.0 * np.pi / L
    u = U0 * np.sin(k * X) * np.cos(k * Y)
    v = -U0 * np.cos(k * X) * np.sin(k * Y)
    return u, v


def pressure_error_vs_noise(noise_levels, N=128, U0=1.0, trials=8, seed=3):
    """Taylor–Green 와동에 백색 잡음을 더했을 때 푸아송 압력의 상대 오차(rms/피크)."""
    rng = np.random.default_rng(seed)
    u, v = taylor_green(N, U0=U0)
    k = 2.0 * np.pi
    X = np.linspace(0, 1, N, endpoint=False)
    XX, YY = np.meshgrid(X, X)
    p_true = 0.25 * RHO_AIR * U0 ** 2 * (np.cos(2 * k * XX) + np.cos(2 * k * YY))
    p_amp = 0.25 * RHO_AIR * U0 ** 2   # 피크 진폭 기준
    res = []
    for eps in noise_levels:
        errs = []
        for _ in range(trials):
            un = u + rng.normal(0.0, eps * U0, u.shape)
            vn = v + rng.normal(0.0, eps * U0, v.shape)
            p = pressure_from_velocity_poisson(un, vn)
            errs.append(np.sqrt(np.mean((p - p_true) ** 2)) / p_amp)
        res.append((eps, float(np.mean(errs))))
    return res


# ------------------------------------------------------------------ GUM 불확도
def gum_velocity_budget(dx_px=2.0, M_px_per_mm=10.0, dt_s=10e-6,
                        u_dx=0.05, u_M_rel=0.002, u_dt_rel=0.0005,
                        u_slip_rel=0.004, u_peak_rel=0.003, u_persp_rel=0.005,
                        u_corr_rel=0.010, u_seed_rel=0.003):
    """u = Δx/(M Δt)의 GUM 불확도 예산 — 항목 리스트, 합성·확장 불확도."""
    M = M_px_per_mm * 1000.0
    u = velocity_from_displacement(dx_px, M, dt_s)
    rel = {
        'Δx (변위, 무작위)': u_dx / dx_px,
        'M (배율·보정)': u_M_rel,
        'Δt (타이머)': u_dt_rel,
        '입자 지연 (τ_p)': u_slip_rel,
        '피크 록킹 (계통)': u_peak_rel,
        '시차·원근 (스테레오)': u_persp_rel,
        '상관 통계 (공간 구배)': u_corr_rel,
        '시딩·면외 손실': u_seed_rel,
    }
    tot = math.sqrt(sum(v ** 2 for v in rel.values()))
    items = []
    for k, v in rel.items():
        items.append((k, v, 100.0 * v ** 2 / (tot ** 2)))
    return u, rel, tot, items


# ------------------------------------------------------------------ 손계산 예제 5문항
def problem1():
    """P1 — DEHS 입자 1 μm: τ_p, 슬립 보정, Stk, 침강, 충격파 이완 길이."""
    d = 1.0e-6
    tau = tau_stokes(MAT['DEHS'], d)
    tau_eff = tau_effective(MAT['DEHS'], d)
    stk = stokes_number(tau, 10.0, 0.010)
    vs = settling_velocity(MAT['DEHS'], d)
    xi = shock_relax_length(tau, 2.0)
    return {'tau_us': tau * 1e6, 'Cc': cunningham(d), 'tau_eff_us': tau_eff * 1e6,
            'Stk': stk, 'vs_mm_s': vs * 1e3, 'xi_mm_M2': xi * 1e3}


def problem2():
    """P2 — Δt 설계: U = 20 m/s, M = 10 px/mm, 변위 2~8 px → Δt, Δx."""
    u, M = 20.0, 10.0 * 1000.0
    dt_min, dt_opt, dt_max = dt_window(u, M)
    return {'dt_min_us': dt_min * 1e6, 'dt_opt_us': dt_opt * 1e6, 'dt_max_us': dt_max * 1e6,
            'dx_mm_at_opt': displacement_px(u, dt_opt, M) / 10.0,  # px → mm (10 px/mm)
            'u_at_opt': velocity_from_displacement(4.0, M, dt_opt)}


def problem3():
    """P3 — 3점 가우시안 서브픽셀: R(−1)=40, R(0)=100, R(1)=55 → Δ, 속도."""
    sub = gaussian_subpixel(40.0, 100.0, 55.0)
    v = velocity_from_displacement(sub, 10.0 * 1000.0, 20e-6)
    return {'subpixel_px': sub, 'u_m_s': v, 'u_cm_s': v * 100.0}


def problem4():
    """P4 — 스테레오 PIV 반각 30°: σ_Δ 0.05 px → 면내·면외 오차."""
    ui, wo = stereo_errors(30.0, 0.05, 10.0 * 1000.0, 10e-6)
    u15i, w15o = stereo_errors(15.0, 0.05, 10.0 * 1000.0, 10e-6)
    u45i, w45o = stereo_errors(45.0, 0.05, 10.0 * 1000.0, 10e-6)
    return {'sigma_u_30': ui, 'sigma_w_30': wo, 'sigma_w_15': w15o, 'sigma_w_45': w45o,
            'sigma_u_15': u15i, 'sigma_u_45': u45i}


def problem5():
    """P5 — GUM: Δx = 2.00 px, M = 10 px/mm, Δt = 10 μs → u = 20 m/s와 불확도."""
    u, rel, tot, items = gum_velocity_budget()
    return {'u_m_s': u, 'u_c_rel_pct': 100.0 * tot, 'U_k2_rel_pct': 200.0 * tot,
            'u_c_abs_m_s': u * tot, 'top': max(rel.items(), key=lambda kv: kv[1])}


# ------------------------------------------------------------------ CSV 4종
def write_csv_seeding(outdir):
    rows = []
    cases = [('DEHS', [0.3, 0.5, 1.0, 2.0]), ('Water', [0.5, 1.0, 2.0, 5.0]),
             ('TiO2', [0.3, 0.5, 1.0, 2.0]), ('Al2O3', [0.5, 1.0]), ('SiO2', [0.5, 1.0]),
             ('Glass', [5.0, 10.0, 20.0, 40.0]), ('PS', [0.5, 1.0, 2.0, 5.0])]
    T2, a2, U2 = normal_shock(2.0)
    for mat, ds in cases:
        for d_um in ds:
            d = d_um * 1e-6
            tau = tau_stokes(MAT[mat], d)
            tau_e = tau_effective(MAT[mat], d)
            rows.append({
                'material': mat, 'rho_p_kg_m3': f'{MAT[mat]:.0f}', 'd_um': f'{d_um:g}',
                'tau_p_us': f'{tau*1e6:.4f}', 'tau_p_slip_us': f'{tau_e*1e6:.4f}',
                'stk_U10_L10mm': f'{stokes_number(tau_e, 10.0, 0.010):.4e}',
                'settling_mm_s': f'{settling_velocity(MAT[mat], d)*1e3:.4e}',
                'shock_relax_mm_M2': f'{tau_e*U2*1e3:.4f}',
            })
    path = os.path.join(outdir, 'piv_seeding_response.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    return path, len(rows)


def write_csv_dt(outdir):
    rows = []
    M = 10.0 * 1000.0   # 10 px/mm
    for u in [0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0]:
        dt_min, dt_opt, dt_max = dt_window(u, M)
        rows.append({
            'u_m_s': f'{u:g}', 'dt_min_us': f'{dt_min*1e6:.3f}', 'dt_opt_us': f'{dt_opt*1e6:.3f}',
            'dt_max_us': f'{dt_max*1e6:.3f}', 'disp_px_at_opt': '4.0',
            'fps_max_for_dt_opt': f'{1.0/dt_opt:.1f}',
        })
    path = os.path.join(outdir, 'piv_dt_design.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    return path, len(rows)


def write_csv_peak_locking(outdir):
    shifts = np.linspace(0.0, 1.0, 21)
    ds = [0.5, 0.8, 1.0, 2.0, 3.0]
    curves = {}
    for d in ds:
        curves[d] = peak_locking_curve(d, shifts, win=32, npair=18, trials=30, seed=11, integrate=False)
    rows = []
    for i, s in enumerate(shifts):
        row = {'true_shift_px': f'{s:.3f}'}
        for d in ds:
            row[f'meas_d{str(d).replace(".", "p")}px'] = f'{curves[d][i]:.4f}'
        row['bias_d0p5px_pct'] = f'{100.0*(curves[0.5][i]-s)/1.0:.2f}'
        row['bias_d1p0px_pct'] = f'{100.0*(curves[1.0][i]-s)/1.0:.2f}'
        row['bias_d3p0px_pct'] = f'{100.0*(curves[3.0][i]-s)/1.0:.2f}'
        rows.append(row)
    path = os.path.join(outdir, 'piv_peak_locking.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    return path, len(rows)


def write_csv_budget(outdir):
    u, rel, tot, items = gum_velocity_budget()
    absU = 20.0 * tot
    rows = []
    for k, v, share in items:
        rows.append({'term': k, 'relative_pct': f'{100.0*v:.3f}', 'variance_share_pct': f'{share:.2f}',
                     'abs_m_s_at_20ms': f'{20.0*v:.4f}'})
    rows.append({'term': '합성표준불확도 u_c', 'relative_pct': f'{100.0*tot:.3f}', 'variance_share_pct': '100.00',
                 'abs_m_s_at_20ms': f'{absU:.4f}'})
    rows.append({'term': '확장불확도 U (k=2)', 'relative_pct': f'{200.0*tot:.3f}', 'variance_share_pct': '—',
                 'abs_m_s_at_20ms': f'{2*absU:.4f}'})
    path = os.path.join(outdir, 'piv_uncertainty_budget.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    return path, len(rows)


def main(outdir='.'):
    os.makedirs(outdir, exist_ok=True)
    for fn in (write_csv_seeding, write_csv_dt, write_csv_peak_locking, write_csv_budget):
        p, n = fn(outdir)
        print('wrote', p, n, 'rows')
    print('P1', problem1())
    print('P2', problem2())
    print('P3', problem3())
    print('P4', problem4())
    print('P5', problem5())


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '.')
