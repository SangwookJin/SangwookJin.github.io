# -*- coding: utf-8 -*-
"""별책 2 · 10 LDV·LDA (레이저 도플러 유속계) — 재현 스크립트.

numpy 하나로 이 장의 자체 계산 그림 10종, 손계산 예제 5문항, CSV 4종을 재현한다.
그림을 다시 그릴 때만 matplotlib를 쓴다(gen_figures.py).

기준값
- 공기 288 K · 1기압: μ = 1.81e-5 Pa·s, ρ = 1.225 kg/m³
- 광원: Ar-ion 488.0 / 514.5 nm, Nd:YAG 532 nm, HeNe 633 nm
- 렌즈: f = 500 mm, 입사 빔 지름(e^-2) D = 1.35 mm, 빔 확대 M = 1
- 입자: DEHS(oil) 912 kg/m³, 물 1000, 유리 2500, TiO2 4000 kg/m³

실행
    python3 ldv_lda_calcs.py            # 현재 폴더에 CSV 4종 + 예제 5문항 출력
    python3 ldv_lda_calcs.py /저장/폴더
"""
import math
import os
import sys

import numpy as np

MU_AIR = 1.81e-5        # Pa·s (288 K)
RHO_AIR = 1.225         # kg/m³
LAMBDA_MFP = 0.068      # µm, 공기 분자 자유행로(288 K, 1 atm)
G0 = 9.81

MATERIALS = {
    'DEHS (oil)': 912.0,
    'Water (glycol)': 1000.0,
    'Glass (hollow)': 1100.0,
    'Polystyrene': 1050.0,
    'Al2O3': 3950.0,
    'TiO2': 4230.0,
    'SiO2': 2200.0,
}


# --------------------------------------------------------------------- #
# 1. 간섭무늬 · 도플러 주파수
# --------------------------------------------------------------------- #
def fringe_spacing_um(lam_nm, theta_deg):
    """무늬 간격 d_f = λ / (2 sin(θ/2)) [µm]. θ는 두 빔의 교차각(전각)."""
    return lam_nm / 1e3 / (2.0 * math.sin(math.radians(theta_deg) / 2.0))


def doppler_hz(u_ms, df_um):
    """f_D = u / d_f [Hz]."""
    return u_ms / (df_um * 1e-6)


def velocity_ms(fd_hz, df_um):
    """u = f_D · d_f [m/s]."""
    return fd_hz * df_um * 1e-6


def half_angle_deg(s_mm, f_mm):
    """렌즈 앞 빔 간격 s, 초점거리 f → 반각 κ = atan(s/(2f)) [deg]."""
    return math.degrees(math.atan(s_mm / (2.0 * f_mm)))


def separation_mm(theta_deg, f_mm):
    """교차각 θ → 렌즈 앞 빔 간격 s = 2 f tan(θ/2) [mm]."""
    return 2.0 * f_mm * math.tan(math.radians(theta_deg) / 2.0)


# --------------------------------------------------------------------- #
# 2. 브래그 셀(음향광학 변조기) · 방향 구분
# --------------------------------------------------------------------- #
def bragg_measured_hz(u_ms, df_um, fs_hz):
    """측정 주파수 f_D = f_s + u/d_f (u는 f_s 방향을 +로)."""
    return fs_hz + doppler_hz(u_ms, df_um)


def bragg_velocity_ms(fd_meas_hz, df_um, fs_hz):
    """부호 있는 속도 u = (f_D − f_s)·d_f [m/s]."""
    return (fd_meas_hz - fs_hz) * df_um * 1e-6


def bragg_velocity_offset_ms(fs_hz, df_um):
    """주파수 이동 f_s가 만드는 속도 영점 이동 u_s = f_s·d_f [m/s]."""
    return fs_hz * df_um * 1e-6


def max_velocity_ms(f_max_hz, fs_hz, df_um):
    """상한 주파수 f_max에서 잴 수 있는 최대 속도 (f_max − f_s)·d_f."""
    return (f_max_hz - fs_hz) * df_um * 1e-6


# --------------------------------------------------------------------- #
# 3. 가우시안 빔 · 측정 체적
# --------------------------------------------------------------------- #
def beam_waist_um(lam_nm, f_mm, D_mm, M=1.0):
    """초점 빔 지름 d_b = 4 λ f M / (π D) [µm] (e^-2 기준)."""
    lam_mm = lam_nm * 1e-6
    return (4.0 * lam_mm * f_mm * M / (math.pi * D_mm)) * 1e3


def probe_volume(lam_nm, theta_deg, f_mm, D_mm, M=1.0):
    """측정 체적 — d_b, d_m(지름), l_m(길이), 무늬 수 N_f, 부피 V."""
    k = math.radians(theta_deg) / 2.0
    db = beam_waist_um(lam_nm, f_mm, D_mm, M)          # µm
    dm = db / math.cos(k)                               # µm
    lm = db / math.sin(k)                               # µm
    df = fringe_spacing_um(lam_nm, theta_deg)           # µm
    nf = dm / df
    vol_m3 = math.pi * (db * 1e-6) ** 3 / (6.0 * math.cos(k) * math.sin(k))
    return {'d_b_um': db, 'd_m_um': dm, 'l_m_mm': lm / 1e3, 'N_f': nf,
            'V_mm3': vol_m3 * 1e9, 'd_f_um': df}


def water_length_mm(lm_air_mm, n_w=1.333, n_a=1.0):
    """물속(창을 지난 뒤) 측정 체적 길이 — 빔이 꺾여 초점거리가 n_w/n_a배로 길어진다."""
    return lm_air_mm * n_w / n_a


def refraction_angles(theta_air_deg, n_w=1.333, n_a=1.0):
    """평면 창을 지난 물속 반각 κ_w (Snell) [deg]."""
    ka = math.radians(theta_air_deg) / 2.0
    kw = math.asin(n_a * math.sin(ka) / n_w)
    return math.degrees(kw)


def fringe_water_um(lam_nm, theta_air_deg, n_w=1.333, n_a=1.0):
    """물속 무늬 간격 = (λ/n_w) / (2 sin κ_w). 공기 값과 사실상 같다."""
    kw = math.radians(refraction_angles(theta_air_deg, n_w, n_a))
    return (lam_nm / n_w) / 1e3 / (2.0 * math.sin(kw))


# --------------------------------------------------------------------- #
# 4. 추적 입자 — 완화 시간 · 스토크스 수 · 응답 · Mie 산란
# --------------------------------------------------------------------- #
def cunningham(d_um, lam_mfp=LAMBDA_MFP):
    """슬립 보정 C_c = 1 + Kn(1.257 + 0.4 e^{-1.1/Kn}), Kn = 2 λ_mfp/d."""
    kn = 2.0 * lam_mfp / d_um
    return 1.0 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))


def relaxation_time(d_um, rho_p, mu=MU_AIR):
    """스토크스 완화 시간 τ_p = ρ_p d_p² / (18 μ) [s]."""
    d_m = d_um * 1e-6
    return rho_p * d_m * d_m / (18.0 * mu)


def stokes_number(tau_s, U_ms, L_m):
    return tau_s * U_ms / L_m


def settling_velocity_ms(d_um, rho_p, rho_f=RHO_AIR, mu=MU_AIR):
    """침강 속도 v_s = (ρ_p − ρ_f) d² g / (18 μ) [m/s]."""
    d_m = d_um * 1e-6
    return (rho_p - rho_f) * d_m * d_m * G0 / (18.0 * mu)


def response_amplitude(f_hz, tau_s):
    """입자가 주파수 f의 유동 요동을 따르는 진폭비 A = 1/√(1+(2πfτ)²)."""
    return 1.0 / math.sqrt(1.0 + (2.0 * math.pi * f_hz * tau_s) ** 2)


def cutoff_frequency_khz(tau_s):
    """-3 dB 차단 주파수(진폭 1/√2) f_c = 1/(2π τ_p) [kHz]."""
    return 1.0 / (2.0 * math.pi * tau_s) / 1e3


def mie_scattering_intensity(x_m, theta_deg):
    """개략 Mie 세기 — Rayleigh(x⁶)·Mie·기하광학(x²) 곡선을 잇는 자체 모형(교육용)."""
    x = np.asarray(x_m, dtype=float)
    th = math.radians(theta_deg)
    rayleigh = 1e-10 * x ** 6
    geo = 1e-2 * x ** 2
    return rayleigh + geo


# --------------------------------------------------------------------- #
# 5. 버스트 신호 · FFT 주파수 추정 · Cramér–Rao
# --------------------------------------------------------------------- #
def synthetic_burst(f_d, f_s=20e6, n_points=8192, n_fringes=20, noise=0.02,
                    pedestal=0.8, seed=1):
    """가우시안 포락선 버스트 — I(t) = [ped + cos(2π f_D t)]·exp(−2(t/τ)²) + 잡음."""
    rng = np.random.default_rng(seed)
    T = n_points / f_s
    t = np.arange(n_points) / f_s
    # 버스트 지속 시간: 무늬 n_fringes개를 지나는 시간
    tau = n_fringes / f_d
    tc = T * 0.5
    env = np.exp(-2.0 * ((t - tc) / (tau / 2.0)) ** 2)
    sig = (pedestal + np.cos(2.0 * math.pi * f_d * (t - tc))) * env
    sig = sig + noise * rng.standard_normal(n_points)
    return t, sig, env


def burst_spectrum_peak(sig, f_s=20e6, pad=4):
    """FFT(제로 패딩)에서 피크 주파수와 SNR(dB)를 찾는다."""
    x = np.asarray(sig, dtype=float)
    x = x - np.mean(x)
    n = len(x)
    w = np.hanning(n)
    X = np.fft.rfft(x * w, n * pad)
    P = np.abs(X) ** 2
    f = np.fft.rfftfreq(n * pad, 1.0 / f_s)
    k = int(np.argmax(P[1:]) + 1)
    # 이웃 3점 포물선 보간
    if 1 <= k < len(P) - 1:
        a, b, c = np.log(P[k - 1] + 1e-30), np.log(P[k] + 1e-30), np.log(P[k + 1] + 1e-30)
        d = 0.5 * (a - c) / (a - 2 * b + c)
    else:
        d = 0.0
    fpeak = f[k] + d * (f[1] - f[0])
    noise_med = np.median(P[1:])
    snr_db = 10.0 * math.log10(P[k] / (noise_med + 1e-30))
    return fpeak, snr_db


def crlb_freq_sigma(f_d, n_fringes, snr_lin):
    """정현파 주파수 추정의 Cramér–Rao 근사 σ_f ≈ (1/(2πT))√(6/SNR), T = N_f/f_D."""
    T = n_fringes / f_d
    return (1.0 / (2.0 * math.pi * T)) * math.sqrt(6.0 / snr_lin)


# --------------------------------------------------------------------- #
# 6. 속도 편향 · 체류 시간 가중 · 데드타임
# --------------------------------------------------------------------- #
def velocity_bias_mc(tu, n=40000, seed=7):
    """1차원 난류 U=1, 난류강도 Tu — 도달률 ∝ |u|인 버스트의 산술·체류시간 가중 통계."""
    rng = np.random.default_rng(seed)
    u_true_mean = 1.0
    u_true_rms = tu
    # 후보 입자: 정규분포 속도(음수 없이 절단하지 않고 |u| 가중)
    cand = rng.normal(u_true_mean, u_true_rms, size=n * 6)
    cand = cand[cand > 0.05]
    w = cand / cand.sum()
    pick = rng.choice(len(cand), size=n, replace=True, p=w)
    us = cand[pick]
    mean_a = us.mean()
    rms_a = math.sqrt(np.mean((us - mean_a) ** 2))
    # 체류 시간 가중: τ ∝ 1/u
    tw = 1.0 / us
    mean_t = np.sum(us * tw) / np.sum(tw)
    rms_t = math.sqrt(np.sum(((us - mean_t) ** 2) * tw) / np.sum(tw))
    return {'mean_arith': mean_a, 'rms_arith': rms_a,
            'mean_ttw': mean_t, 'rms_ttw': rms_t,
            'mean_analytic': u_true_mean * (1.0 + tu ** 2)}


def rms_arith_analytic(tu):
    """산술 표집 난류강도 해석값: √(⟨u³⟩/⟨u⟩ − (⟨u²⟩/⟨u⟩)²) for U=1."""
    # ⟨u⟩=U, ⟨u²⟩=U²(1+Tu²), ⟨u³⟩=U³(1+3Tu²)  (정규분포, 절단 없음)
    m2 = 1.0 + 3.0 * tu ** 2        # E_samp[u²]
    m1 = 1.0 + tu ** 2              # E_samp[u]
    return math.sqrt(m2 - m1 ** 2)


def dead_time_rate(n_true, tau_d):
    """비마비형(non-paralyzable) 데드타임: 측정율 m = n/(1+n τ_d)."""
    return n_true / (1.0 + n_true * tau_d)


def dead_time_corrected(m_meas, tau_d):
    """측정율 m에서 참 도달률 n = m/(1 − m τ_d)."""
    return m_meas / (1.0 - m_meas * tau_d)


# --------------------------------------------------------------------- #
# 7. 불규칙 샘플링 스펙트럼 — Lomb–Scargle · slot correlation
# --------------------------------------------------------------------- #
def lomb_scargle(t, x, freqs):
    """Lomb–Scargle 주기그램(정규화): P(ω) = 1/(2σ²)[(Σx cos)²/Σcos² + (Σx sin)²/Σsin²]."""
    t = np.asarray(t, dtype=float)
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    var = np.var(x)
    out = np.zeros(len(freqs))
    for i, f in enumerate(freqs):
        w = 2.0 * math.pi * f
        wt = w * t
        tau = math.atan2(np.sum(np.sin(2 * wt)), np.sum(np.cos(2 * wt))) / (2.0 * w)
        c = np.cos(w * (t - tau))
        s = np.sin(w * (t - tau))
        out[i] = 0.5 / var * ((np.sum(x * c) ** 2) / np.sum(c * c) +
                              (np.sum(x * s) ** 2) / np.sum(s * s))
    return out


def slot_correlation(t, u, lags, slot):
    """slot correlation — 시차 bin 안 모든 쌍의 곱 평균(불규칙 표본용 자체상관 추정)."""
    t = np.asarray(t, dtype=float)
    u = np.asarray(u, dtype=float)
    u = u - u.mean()
    var = np.mean(u * u)
    cu = np.concatenate([[0.0], np.cumsum(u)])
    out = np.zeros(len(lags))
    for i, lag in enumerate(lags):
        lo = np.searchsorted(t, t + lag - slot, side='left')
        hi = np.searchsorted(t, t + lag + slot, side='right')
        cnt = int(np.sum(hi - lo))
        if cnt:
            acc = float(np.sum(u * (cu[hi] - cu[lo])))
            out[i] = acc / cnt / var
    return out


def irregular_spectrum_demo(n=1200, f_arr=1500.0, seed=3, f_list=(120.0, 350.0, 700.0), T=3.0):
    """불규칙 도달(포아송, 평균 1.5 kHz)의 합성 신호 + 세 추정기 비교."""
    rng = np.random.default_rng(seed)
    t = np.cumsum(rng.exponential(1.0 / f_arr, size=int(T * f_arr * 1.6)))
    t = t[t < T]
    amp = [1.0, 0.7, 0.45]
    ph = [0.3, 1.1, 2.0]
    u = np.ones_like(t)
    for a, f, p in zip(amp, f_list, ph):
        u = u + a * np.cos(2 * math.pi * f * t + p)
    u = u + 0.15 * rng.standard_normal(len(t))
    freqs = np.linspace(20.0, 1000.0, 400)
    ls = lomb_scargle(t, u, freqs)
    lags = np.arange(0.0005, 0.012, 0.00025)
    sc = slot_correlation(t, u, lags, slot=0.0002)
    grid = np.arange(0.0, T, 1.0 / 4096.0)
    idx = np.searchsorted(t, grid)
    idx = np.clip(idx, 0, len(t) - 1)
    uu = u[idx] - u[idx].mean()
    P = np.abs(np.fft.rfft(uu * np.hanning(len(uu)))) ** 2
    ff = np.fft.rfftfreq(len(uu), 1.0 / 4096.0)
    return {'t': t, 'u': u, 'freqs': freqs, 'ls': ls, 'lags': lags, 'sc': sc,
            'fft_f': ff, 'fft_p': P, 'f_list': f_list}


# --------------------------------------------------------------------- #
# 8. PDPA — 위상차 ↔ 지름
# --------------------------------------------------------------------- #
def pdpa_phase_deg(d_um, slope_deg_per_um):
    """선형 위상–지름 관계 Δφ = K·d_p [deg]."""
    return slope_deg_per_um * d_um


def pdpa_size_limit_um(slope_deg_per_um):
    """위상차 360°(2π)를 넘지 않는 선형 범위 D_max = 360/K [µm]."""
    return 360.0 / slope_deg_per_um


# --------------------------------------------------------------------- #
# 9. GUM 불확도
# --------------------------------------------------------------------- #
DEFAULT_TERMS = [
    ('주파수 추정 (FFT 피크)', 0.10, 'random'),
    ('무늬 간격 — 교차각 θ', 0.20, 'systematic'),
    ('무늬 간격 — 파장 λ', 0.005, 'systematic'),
    ('브래그 이동 f_s', 0.05, 'systematic'),
    ('속도 편향 잔여', 0.30, 'systematic'),
    ('난류 통계 (표본 N)', 0.40, 'random'),
    ('시딩·입자 지연', 0.20, 'systematic'),
    ('창 굴절·정렬', 0.10, 'systematic'),
    ('배경 잡음·SNR', 0.10, 'random'),
]


def gum_budget(u_ms=50.0, terms=None, k=2.0):
    terms = terms or DEFAULT_TERMS
    rel = np.array([t[1] for t in terms], dtype=float)
    var = rel ** 2
    uc_rel = math.sqrt(var.sum())
    out = []
    for (name, r, kind), v in zip(terms, var):
        out.append({'term': name, 'relative_pct': r, 'variance_share_pct': 100.0 * v / var.sum(),
                    'abs_m_s': u_ms * r / 100.0, 'kind': kind})
    return {'terms': out, 'uc_rel_pct': uc_rel, 'U_rel_pct': k * uc_rel,
            'uc_abs_m_s': u_ms * uc_rel / 100.0, 'U_abs_m_s': u_ms * k * uc_rel / 100.0}


# --------------------------------------------------------------------- #
# 손계산 예제 5문항
# --------------------------------------------------------------------- #
def problem1():
    """θ=10°·λ=532 nm: d_f, f_D→u, 브래그 셀 40 MHz에서 부호 있는 속도."""
    df = fringe_spacing_um(532.0, 10.0)
    fd = doppler_hz(75.1, df)
    # 예: u = 75.1 m/s → f_D = 24.6 MHz. 브래그 40 MHz면 측정 주파수 64.6 MHz.
    f_meas = 64.6e6
    u_from_bragg = bragg_velocity_ms(f_meas, df, 40e6)
    u_neg = bragg_velocity_ms(37.2e6, df, 40e6)   # 역방향 예
    return {'d_f_um': round(df, 3), 'f_D_MHz': round(fd / 1e6, 2),
            'u_from_bragg_ms': round(u_from_bragg, 1),
            'u_neg_ms': round(u_neg, 2),
            'u_offset_ms': round(bragg_velocity_offset_ms(40e6, df), 2)}


def problem2():
    """f=500 mm, D=1.35 mm, M=1, θ=10°: 빔 웨이스트·측정 체적·무늬 수·부피."""
    pv = probe_volume(532.0, 10.0, 500.0, 1.35, 1.0)
    return {'d_b_um': round(pv['d_b_um'], 1), 'd_m_um': round(pv['d_m_um'], 1),
            'l_m_mm': round(pv['l_m_mm'], 2), 'N_f': round(pv['N_f'], 1),
            'V_mm3': round(pv['V_mm3'], 4),
            'l_m_water_mm': round(water_length_mm(pv['l_m_mm']), 2)}


def problem3():
    """DEHS 1 µm: τ_p, f_c, 10 kHz 응답, Stk, 침강, 충격파 이완."""
    tau = relaxation_time(1.0, MATERIALS['DEHS (oil)'])
    cc = cunningham(1.0)
    tau_eff = tau * cc
    fc = cutoff_frequency_khz(tau)
    a10 = response_amplitude(10e3, tau)
    a100 = response_amplitude(100e3, tau)
    stk = stokes_number(tau, 50.0, 0.010)
    vs = settling_velocity_ms(1.0, MATERIALS['DEHS (oil)'])
    # M=2 normal shock: T2/T1 = 1.8, a2 = 347*sqrt(1.8), U2 = 255 m/s (approx)
    U2 = 255.0
    xi = tau_eff * U2
    return {'tau_us': round(tau * 1e6, 2), 'Cc': round(cc, 3), 'tau_eff_us': round(tau_eff * 1e6, 2),
            'f_c_kHz': round(fc, 1), 'A_10kHz': round(a10, 3), 'A_100kHz': round(a100, 3),
            'Stk': round(stk, 4), 'vs_mm_s': round(vs * 1e3, 4), 'xi_mm_M2': round(xi * 1e3, 2)}


def problem4():
    """1차원 난류 U=20 m/s, Tu=15 %: 산술 편향, 체류 시간 가중, 통계 오차."""
    U = 20.0
    tu = 0.15
    bias_mean = U * (1.0 + tu ** 2) - U
    rms_a = U * rms_arith_analytic(tu)
    rms_true = U * tu
    res = velocity_bias_mc(tu, n=40000, seed=11)
    sigma = U * tu
    N = 10000
    stat_err = sigma / math.sqrt(N)
    return {'bias_mean_ms': round(bias_mean, 2), 'bias_mean_pct': round(100 * bias_mean / U, 2),
            'rms_arith_ms': round(rms_a, 2), 'rms_true_ms': round(rms_true, 2),
            'rms_bias_pct': round(100 * (rms_a - rms_true) / rms_true, 1),
            'mc_mean_arith': round(res['mean_arith'] * U, 3),
            'mc_mean_ttw': round(res['mean_ttw'] * U, 3),
            'mc_rms_arith': round(res['rms_arith'] * U, 3),
            'mc_rms_ttw': round(res['rms_ttw'] * U, 3),
            'stat_err_ms': round(stat_err, 3),
            'stat_err_pct': round(100 * stat_err / U, 2)}


def problem5():
    """GUM 불확도 — U=50 m/s, 9개 항목 → u_c, U(k=2)."""
    g = gum_budget(50.0)
    return {'u_c_rel_pct': round(g['uc_rel_pct'], 2), 'U_k2_rel_pct': round(g['U_rel_pct'], 2),
            'u_c_abs_m_s': round(g['uc_abs_m_s'], 2), 'U_abs_m_s': round(g['U_abs_m_s'], 2),
            'top_term': max(g['terms'], key=lambda t: t['variance_share_pct'])['term']}


# --------------------------------------------------------------------- #
# CSV 4종
# --------------------------------------------------------------------- #
def write_csv_fringe(outdir):
    path = os.path.join(outdir, 'ldv_fringe_angle.csv')
    rows = []
    thetas = [1, 2, 3, 4, 5, 7.5, 10, 15, 20, 30, 40, 60]
    for th in thetas:
        r = {'theta_deg': th, 'half_angle_deg': th / 2.0}
        for lam in (488.0, 514.5, 532.0, 633.0):
            df = fringe_spacing_um(lam, th)
            r[f'd_f_um_{int(lam)}'] = round(df, 3)
        df = fringe_spacing_um(532.0, th)
        r['fD_per_1ms_MHz'] = round(doppler_hz(1.0, df) / 1e6, 4)
        r['u_per_1MHz_ms'] = round(velocity_ms(1e6, df), 3)
        rows.append(r)
    cols = ['theta_deg', 'half_angle_deg', 'd_f_um_488', 'd_f_um_514', 'd_f_um_532', 'd_f_um_633',
            'fD_per_1ms_MHz', 'u_per_1MHz_ms']
    with open(path, 'w', encoding='utf-8') as f:
        f.write(','.join(cols) + '\n')
        for r in rows:
            f.write(','.join(str(r[c]) for c in cols) + '\n')
    return path, len(rows)


def write_csv_probe(outdir):
    path = os.path.join(outdir, 'ldv_probe_volume.csv')
    rows = []
    for f_mm in (200.0, 300.0, 500.0, 750.0, 1000.0, 1600.0):
        for th in (5.0, 10.0, 20.0):
            pv = probe_volume(532.0, th, f_mm, 1.35, 1.0)
            rows.append({'f_mm': f_mm, 'theta_deg': th, 'd_b_um': round(pv['d_b_um'], 1),
                         'd_m_um': round(pv['d_m_um'], 1), 'l_m_mm': round(pv['l_m_mm'], 2),
                         'd_f_um': round(pv['d_f_um'], 3), 'N_f': round(pv['N_f'], 1),
                         'V_mm3': round(pv['V_mm3'], 5),
                         'l_m_water_mm': round(water_length_mm(pv['l_m_mm']), 2)})
    cols = ['f_mm', 'theta_deg', 'd_b_um', 'd_m_um', 'l_m_mm', 'd_f_um', 'N_f', 'V_mm3', 'l_m_water_mm']
    with open(path, 'w', encoding='utf-8') as f:
        f.write(','.join(cols) + '\n')
        for r in rows:
            f.write(','.join(str(r[c]) for c in cols) + '\n')
    return path, len(rows)


def write_csv_seeding(outdir):
    path = os.path.join(outdir, 'ldv_seeding_response.csv')
    rows = []
    sizes = [0.3, 0.5, 0.8, 1.0, 2.0, 3.0, 5.0, 10.0]
    for mat, rho in MATERIALS.items():
        for d in sizes:
            tau = relaxation_time(d, rho)
            rows.append({'material': mat, 'rho_p_kg_m3': rho, 'd_um': d,
                         'tau_p_us': round(tau * 1e6, 3),
                         'tau_p_slip_us': round(tau * cunningham(d) * 1e6, 3),
                         'f_c_kHz': round(cutoff_frequency_khz(tau), 2),
                         'A_at_10kHz': round(response_amplitude(10e3, tau), 3),
                         'A_at_100kHz': round(response_amplitude(100e3, tau), 4),
                         'Stk_U50_L10mm': round(stokes_number(tau, 50.0, 0.010), 4),
                         'settling_mm_s': round(settling_velocity_ms(d, rho) * 1e3, 4)})
    cols = ['material', 'rho_p_kg_m3', 'd_um', 'tau_p_us', 'tau_p_slip_us', 'f_c_kHz',
            'A_at_10kHz', 'A_at_100kHz', 'Stk_U50_L10mm', 'settling_mm_s']
    with open(path, 'w', encoding='utf-8') as f:
        f.write(','.join(cols) + '\n')
        for r in rows:
            f.write(','.join(str(r[c]) for c in cols) + '\n')
    return path, len(rows)


def write_csv_budget(outdir):
    path = os.path.join(outdir, 'ldv_uncertainty_budget.csv')
    g = gum_budget(50.0)
    rows = g['terms']
    with open(path, 'w', encoding='utf-8') as f:
        f.write('term,kind,relative_pct,variance_share_pct,abs_m_s_at_50ms\n')
        for r in rows:
            f.write(f"{r['term']},{r['kind']},{r['relative_pct']},{r['variance_share_pct']:.2f},{r['abs_m_s']:.3f}\n")
        f.write(f"합성표준불확도 u_c,,{g['uc_rel_pct']:.3f},100.00,{g['uc_abs_m_s']:.3f}\n")
        f.write(f"확장불확도 U(k=2),,{g['U_rel_pct']:.3f},,{g['U_abs_m_s']:.3f}\n")
    return path, len(rows) + 2


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
    os.makedirs(outdir, exist_ok=True)
    for fn in (write_csv_fringe, write_csv_probe, write_csv_seeding, write_csv_budget):
        p, n = fn(outdir)
        print('CSV', p, n, 'rows')
    print('P1', problem1())
    print('P2', problem2())
    print('P3', problem3())
    print('P4', problem4())
    print('P5', problem5())


if __name__ == '__main__':
    main()
