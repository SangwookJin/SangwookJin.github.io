# -*- coding: utf-8 -*-
"""
ultrasonic_tof_regression.py
고체연료·하이브리드 연료 초음파 펄스-에코(TOF) 후퇴율 — 합성 A-scan · 에코 검출 ·
음속 온도 보정 유무 비교 · 후퇴율 회귀(r = a·G^n, r = a·p^n) · 손계산 검증 · CSV 출력.

「바람과 불의 공학」 별책 1 · 5장 「고체 연료·연소실 계측」 부속 스크립트 (2026-12-30)
Python 3 + numpy(필수). matplotlib 이 있으면 그림 3장도 저장한다(없으면 숫자·CSV만).

실행:
    python3 ultrasonic_tof_regression.py                       # 콘솔 출력 + CSV(./ultrasonic_tof_sample.csv)
    python3 ultrasonic_tof_regression.py --csv out.csv --figdir figs
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

# --------------------------------------------------------------------------- #
# 1) 물성·가정값 (근거는 본문 「그림·표 출처」와 참고문헌에)
# --------------------------------------------------------------------------- #
# 기준 음속: HTPB 계열 연료 1,470 m/s (DLR AHRES 2014: 1,470–1,500 m/s · 1 MHz)
C_REF = 1470.0            # m/s, 기준 온도 T_R · 기준 압력 p_R 에서의 응결상 음속
T_REF = 293.0             # K
P_REF = 0.10e6            # Pa
# 온도계수 K_T = -3.23e-3 /K  (Deepak et al. 1998, AP/Al/HTPB · 293–333 K)
# 압력계수 K_p = +3.32e-9 /Pa (Deepak et al. 1998, AP/Al/HTPB · 0–3 MPa)
#   Evans 2023 박사논문 2.2.2절 Eq. 2.4 와 같은 값 (HTPB K_p 문헌값 2.1–3.56e-9 /Pa)
K_T = -3.23e-3            # 1/K
K_P = 3.32e-9             # 1/Pa
RHO_F = 920.0             # kg/m3, HTPB 밀도
FS = 20.0e6               # Hz, 샘플링 (Evans 2023: 20 MHz)
F0 = 1.0e6                # Hz, 트랜스듀서 중심 주파수 (1 MHz)
T_DELAY = 13.0e-6         # s, 송신 펄스 → 연료 표면 에코 기준점까지 고정 지연(케이스·지연선 왕복)
W0 = 25.0e-3              # m, 초기 연료 두께(웹) 25 mm
R_TRUE = 1.50e-3          # m/s, 참 후퇴율 (SFRJ 실측 1.35–1.74 mm/s 범위 · Evans 2023)
BURN_T = 10.0             # s
P_CH = 1.2e6              # Pa, 연소실 압력(압력 보정 예시)
T_SURF = 430.0            # K, 합성 연소면 온도(약한 가열 예시)
DELTA_T = 0.35e-3         # m, 열확산 거리(합성 예시)
ALPHA_ATT = 2.2           # Np/m/MHz, 감쇠 계수 예시 α(f)=ALPHA_ATT·f[MHz] (HTPB·1 MHz ≈ 2.2 Np/m)


# --------------------------------------------------------------------------- #
# 2) 음속 모델 · TOF · 임피던스
# --------------------------------------------------------------------------- #
def sound_speed(T, p, c_ref=C_REF, T_ref=T_REF, p_ref=P_REF, K_T=K_T, K_p=K_P):
    """c/c_ref = [1 + K_T (T - T_ref)] [1 + K_p (p - p_ref)]  — Evans 2023 Eq. 2.4."""
    return c_ref * (1.0 + K_T * (T - T_ref)) * (1.0 + K_p * (p - p_ref))


def thickness_from_tof(dt_echo, t_delay=T_DELAY, c=C_REF):
    """L = c (Δt − t_delay) / 2   — 왕복 비행시간(식 1)."""
    return c * (dt_echo - t_delay) / 2.0


def reflection_coeff(Z1, Z2):
    """강도 반사계수 R = ((Z2 − Z1)/(Z2 + Z1))², 강도 투과율 T = 1 − R."""
    r = (Z2 - Z1) / (Z2 + Z1)
    return r * r


def impedance(rho, c):
    """음향 임피던스 Z = ρ c  [Rayl = kg/(m²·s)]."""
    return rho * c


# --------------------------------------------------------------------------- #
# 3) 합성 A-scan (다층: 송신 펄스 → 케이스·지연선 고정 에코 → 연소면 에코 → 2차 에코)
# --------------------------------------------------------------------------- #
def echo_pulse(t, t_c, f0=F0, width_cycles=2.2, amp=1.0):
    """가우시안 포락 사인 버스트 — 중심시각 t_c, 폭 width_cycles/f0."""
    tau = width_cycles / f0
    return amp * np.exp(-0.5 * ((t - t_c) / tau) ** 2) * np.cos(2.0 * np.pi * f0 * (t - t_c))


def synth_ascan(L_fuel, c_fuel, t_delay=T_DELAY, fs=FS, t_end=60e-6, noise=0.008, seed=1,
                amp_surface=0.55, case_mm=15.0, c_case=2500.0, delay_mm=6.0, c_delay=2400.0):
    """다층 A-scan 한 장.
    - 송신 펄스(0 µs)
    - 케이스 안쪽 면·지연선 경계의 고정 에코 2개 — t_delay 안에 모인 ‘지저분한 고정 메아리’
    - 연료-연소면 에코: t_delay + 2L/c_fuel  (왕복)
    - 2차 에코(케이스-연료 계면에서 다시 튕긴 것): t_delay + 4L/c_fuel (감쇠로 작게)
    """
    t = np.arange(0.0, t_end, 1.0 / fs)
    sig = echo_pulse(t, 0.0, amp=1.0, width_cycles=1.2)
    sig += echo_pulse(t, 2.0 * case_mm * 1e-3 / c_case, amp=0.28, width_cycles=2.0)
    sig += echo_pulse(t, 2.0 * (case_mm + delay_mm) * 1e-3 / c_delay, amp=0.22, width_cycles=2.0)
    t_s = t_delay + 2.0 * L_fuel / c_fuel
    t_s2 = t_delay + 4.0 * L_fuel / c_fuel
    # 왕복 2L 만큼의 감쇠 α(1 MHz)=2.2 Np/m → exp(−α·2L)
    att = math.exp(-ALPHA_ATT * 2.0 * L_fuel)
    sig += echo_pulse(t, t_s, amp=amp_surface * att, width_cycles=2.2)
    sig += echo_pulse(t, t_s2, amp=0.16 * att * att, width_cycles=2.4)
    rng = np.random.default_rng(seed)
    sig += noise * rng.standard_normal(t.size)
    sig += 0.008 * np.sin(2.0 * np.pi * 0.75e6 * t)    # 고정 전자기 간섭
    return t, sig


def envelope(sig):
    """해석 신호의 크기 — FFT 힐버트 변환."""
    n = sig.size
    S = np.fft.fft(sig)
    h = np.zeros(n)
    h[0] = 1.0
    if n % 2 == 0:
        h[n // 2] = 1.0
        h[1:n // 2] = 2.0
    else:
        h[1:(n + 1) // 2] = 2.0
    return np.abs(np.fft.ifft(S * h))


def pick_echo_peak(t, sig, t_lo, t_hi):
    """게이트 [t_lo, t_hi] 안에서 포락선 최대 봉우리 시각 [s]."""
    env = envelope(sig)
    m = (t >= t_lo) & (t <= t_hi)
    idx = int(np.argmax(env[m]))
    return float(t[m][idx]), env


def pick_echo_xcorr(t, sig, template, t_lo, t_hi):
    """정합 필터(교차상관)로 에코의 절대 시각 [s] 을 찾는다 — Evans 2023 Fig. 2.3 의
    교차상관 방식. template 은 중심이 t=0 인 기준 에코(대표 파형)."""
    n = sig.size
    m = template.size
    nfft = 1 << int(np.ceil(np.log2(n + m)))
    X = np.fft.rfft(sig, nfft) * np.conj(np.fft.rfft(template, nfft))
    cc = np.fft.irfft(X, nfft)[: n]
    cc = cc / (np.linalg.norm(template) * np.linalg.norm(sig) + 1e-12)
    lo = int(t_lo * FS)
    hi = min(n, int(t_hi * FS))
    k = lo + int(np.argmax(cc[lo:hi]))
    # 상호상관 c[n] = Σ x[n+k]·t[k] 은 템플릿 ‘중심’(샘플 m/2)이 겹칠 때 피크 → 반 샘플 폭 보정
    return (k + (m - 1) / 2.0) / FS, cc


# --------------------------------------------------------------------------- #
# 4) 합성 연소 시계열 — 보정 없음(고정 c_R) vs 온도·압력 보정
# --------------------------------------------------------------------------- #
def thermal_profile(L, delta=DELTA_T, T_s=T_SURF, T_i=300.0, n=1500):
    """연소면(y=0)에서 안쪽으로 들어가는 온도 분포 T(y) = T_i + (T_s − T_i)·exp(−y/delta)."""
    y = np.linspace(0.0, L, n)
    T = T_i + (T_s - T_i) * np.exp(-y / delta)
    return y, T


def round_trip(L, delta=DELTA_T, T_s=T_SURF, T_i=300.0, p=P_CH):
    """지금 두께 L 에서의 왕복시간 [s] (열확산층이 자란 뒤) 와 겉보기 음속 c_eff = 2L/Δt.
    압력 p 는 전 두께에, 온도는 연소면 쪽 열확산층에만."""
    y, T = thermal_profile(L, delta=delta, T_s=T_s, T_i=T_i)
    c_loc = sound_speed(T, p)
    tt = 2.0 * float(np.trapezoid(1.0 / c_loc, y))
    return tt, 2.0 * L / tt


def simulate_burn(n_pulses=101, t_end=BURN_T, r_true=R_TRUE, w0=W0, p_ch=P_CH,
                  noise_len=0.006e-3, grow_time=1.2, seed=7):
    """10 Hz 펄스 101개(0~10 s)의 합성 연소 시계열.
    - 참 두께 L_true = w0 − r_true·t.
    - 열확산층은 점화 뒤 grow_time 초 동안 ‘자라서’ 고정 폭(DELTA_T)이 된다.
    - Δt_echo = t_delay + 2∫dy/c(T(y), p) — 참 음속.
    - 보정 없음(baseline): 고정 c_R 로 L_meas = c_R(Δt − t_delay)/2 → 열확산층을
      통과하는 동안의 ‘느려진 음속’을 두께로 착각해 두껍게 읽는다.
    - 보정: 추정한 온도분포·압력으로 평균 음속비 c_eff/c_R 를 곱해 되돌린다
      (여기서는 이상 보정 + 같은 크기의 검출 잡음만 남긴다).
    """
    rng = np.random.default_rng(seed)
    rows = []
    for k in range(n_pulses):
        t = k * (t_end / (n_pulses - 1))
        L_true = w0 - r_true * t
        g = min(1.0, max(0.0, (t - 0.1) / grow_time))
        delta = max(1e-5, DELTA_T * g)
        T_s = 300.0 + (T_SURF - 300.0) * g
        if g > 0:
            tt, c_eff = round_trip(L_true, delta=delta, T_s=T_s, p=p_ch)
        else:
            c_eff = sound_speed(300.0, p_ch)
            tt = 2.0 * L_true / c_eff
        dt_echo = T_DELAY + tt
        # 검출 잡음: 포락선 봉우리 시각의 흔들림(두께 0.006 mm 상당)
        L_meas = C_REF * (dt_echo - T_DELAY) / 2.0 + rng.normal(0.0, noise_len)
        L_corr = c_eff * (dt_echo - T_DELAY) / 2.0 + rng.normal(0.0, noise_len)
        rows.append((t, dt_echo * 1e6, c_eff, L_true * 1e3, L_meas * 1e3, L_corr * 1e3))
    return rows


# --------------------------------------------------------------------------- #
# 5) 미분 · Savitzky–Golay · 선형회귀 · 회귀식(r = a G^n, r = a p^n)
# --------------------------------------------------------------------------- #
def sg_slope(y, dt, window=21, poly=2):
    """Savitzky–Golay 다항의 1차 계수 — 후퇴율 = −dL/dt [입력 단위/s]."""
    y = np.asarray(y, float)
    n = len(y)
    half = window // 2
    d = np.empty(n)
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        x = (np.arange(lo, hi) - i) * dt
        coef = np.polyfit(x, y[lo:hi], min(poly, hi - lo - 1))
        d[i] = coef[-2] if len(coef) >= 2 else 0.0
    return -d


def linear_fit(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    A = np.vstack([x, np.ones_like(x)]).T
    (m, b), *_ = np.linalg.lstsq(A, y, rcond=None)
    yh = m * x + b
    ss_res = float(np.sum((y - yh) ** 2)); ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return float(m), float(b), r2


def power_law_fit(G, r):
    """ln r = ln a + n ln G → r = a G^n (또는 p)."""
    m, b, r2 = linear_fit(np.log(np.asarray(G, float)), np.log(np.asarray(r, float)))
    return math.exp(b), m, r2


# --------------------------------------------------------------------------- #
# 6) 손계산 예제 검증 (본문 예제 1~5와 같은 숫자)
# --------------------------------------------------------------------------- #
def hand_examples():
    out = {}
    # 예제 1 — 왕복 시간 → 두께
    dt = 30.0e-6
    out['ex1_dt_us'] = dt * 1e6
    out['ex1_L_mm'] = thickness_from_tof(dt) * 1e3
    # 예제 2 — 샘플링 분해능 · 후퇴율 양자화
    dx = C_REF / (2.0 * FS)
    out['ex2_res_um'] = dx * 1e6
    out['ex2_rate_over_002s_mms'] = dx / 0.02 * 1e3
    out['ex2_rate_over_1s_mms'] = dx / 1.0 * 1e3
    # 예제 3 — 온도·압력 보정
    dT = 40.0
    c_40 = sound_speed(T_REF + dT, P_REF)
    out['ex3_c_at_333'] = c_40
    out['ex3_dc_pct'] = (c_40 / C_REF - 1.0) * 100.0
    out['ex3_L_overread_pct'] = (C_REF / c_40 - 1.0) * 100.0
    c_p = sound_speed(T_REF, 1.2e6)
    out['ex3_c_at_1p2MPa'] = c_p
    out['ex3_dc_p_pct'] = (c_p / C_REF - 1.0) * 100.0
    # 예제 4 — 임피던스 · 반사계수
    Z_steel = impedance(7900.0, 5900.0)
    Z_phen = impedance(1350.0, 2900.0)
    Z_fuel = impedance(RHO_F, C_REF)
    Z_gas_hot = impedance(0.35, 1100.0)
    out['Z_steel_MRayl'] = Z_steel / 1e6
    out['Z_phen_MRayl'] = Z_phen / 1e6
    out['Z_fuel_MRayl'] = Z_fuel / 1e6
    out['Z_gas_MRayl'] = Z_gas_hot / 1e6
    out['R_steel_fuel'] = reflection_coeff(Z_steel, Z_fuel)
    out['R_phen_fuel'] = reflection_coeff(Z_phen, Z_fuel)
    out['R_fuel_gas'] = reflection_coeff(Z_fuel, Z_gas_hot)
    out['T_fuel_gas_pct'] = (1.0 - reflection_coeff(Z_fuel, Z_gas_hot)) * 100.0
    out['R_air_gap'] = reflection_coeff(Z_phen, 1.4 * 343.0)
    # 예제 5 — 질량 차감 & 목 침식 역산
    D_port = 0.054; L_grain = 0.305
    A_b = math.pi * D_port * L_grain
    rdot = 1.50e-3
    out['ex5_Ab_cm2'] = A_b * 1e4
    out['ex5_mdot_g_s'] = RHO_F * A_b * rdot * 1e3
    F = 250.0; pc = 1.2e6; CF = 1.45
    At = F / (CF * pc)
    out['ex5_At_cm2'] = At * 1e4
    out['ex5_Dt_mm'] = math.sqrt(4.0 * At / math.pi) * 1e3
    mdot_ch = out['ex5_mdot_g_s'] * 1e-3
    out['ex5_Cstar'] = pc * At / mdot_ch
    Dt2 = out['ex5_Dt_mm'] + 0.8
    At2 = math.pi * (Dt2 * 1e-3) ** 2 / 4.0
    out['ex5_pc_after_erosion_kPa'] = F / (CF * At2) / 1e3
    out['ex5_Dt_plus_mm'] = Dt2 - out['ex5_Dt_mm']
    return out


# --------------------------------------------------------------------------- #
# 7) 그림 3장 (matplotlib 이 있을 때만)
# --------------------------------------------------------------------------- #
def make_figs(figdir, rows):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib import font_manager as fm
    except Exception as e:               # pragma: no cover
        print('matplotlib 없음 — 그림 생략:', e)
        return None
    for f in ['/workspace/.fontcache/NotoSansKR-Regular.ttf', '/workspace/.fontcache/NotoSansKR-Bold.ttf']:
        if os.path.exists(f):
            fm.fontManager.addfont(f)
    plt.rcParams['font.family'] = 'Noto Sans KR'
    plt.rcParams['axes.unicode_minus'] = False
    plt.rcParams['mathtext.fontset'] = 'dejavusans'
    os.makedirs(figdir, exist_ok=True)

    # ---- 그림 A: 합성 A-scan 2장(연소 전·후) + 포락선
    t1, s1 = synth_ascan(W0, C_REF, seed=3, t_end=100e-6)
    t2, s2 = synth_ascan(W0 - R_TRUE * 5.0, C_REF, seed=4, t_end=100e-6)
    t_s1 = (T_DELAY + 2 * W0 / C_REF) * 1e6
    t_s2 = (T_DELAY + 2 * (W0 - R_TRUE * 5.0) / C_REF) * 1e6
    t_2nd = (T_DELAY + 4 * W0 / C_REF) * 1e6
    fig, ax = plt.subplots(2, 1, figsize=(9.2, 5.4), dpi=300, sharex=True)
    for a, tt, ss, lab in [(ax[0], t1, s1, '연소 전 (L = 25.0 mm)'), (ax[1], t2, s2, '연소 5 s 뒤 (L = 17.5 mm)')]:
        a.plot(tt * 1e6, ss, color='#1f2937', lw=0.7)
        env = envelope(ss)
        a.plot(tt * 1e6, env, color='#1d4ed8', lw=1.1, alpha=0.9, label='포락선')
        a.set_xlim(0, 92); a.set_ylim(-0.75, 1.12)
        a.set_ylabel('진폭 (임의)', fontsize=8.5)
        a.grid(alpha=0.2)
        a.legend(loc='upper right', fontsize=7.5, framealpha=0.9)
        a.set_title(lab, fontsize=9.5, loc='left')
    ax[1].set_xlabel('시간 $t$  [µs]', fontsize=9)
    ax[0].annotate('송신 펄스', xy=(0.5, 0.95), xytext=(3.0, 0.70), fontsize=7.5,
                   arrowprops=dict(arrowstyle='->', lw=0.8))
    ax[0].annotate('케이스·지연선\n고정 메아리', xy=(11.5, 0.29), xytext=(14.0, 0.86), fontsize=7.5,
                   arrowprops=dict(arrowstyle='->', lw=0.8))
    ax[0].annotate('연소면 에코\n$t_{delay} + 2L/c$', xy=(t_s1 + 1.5, 0.59), xytext=(58.0, 0.80), fontsize=7.5,
                   arrowprops=dict(arrowstyle='->', lw=0.8))
    ax[0].annotate('2차 에코\n$t_{delay} + 4L/c$', xy=(t_2nd + 1.5, 0.20), xytext=(80.0, 0.62), fontsize=7.2,
                   arrowprops=dict(arrowstyle='->', lw=0.8), ha='center')
    ax[1].annotate('5 s 뒤 에코가 당겨짐\n(Δt ↓ → L ↓)', xy=(t_s2 + 1.0, 0.59), xytext=(58.0, 0.80), fontsize=7.5,
                   arrowprops=dict(arrowstyle='->', lw=0.8))
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, 'fig_own_ascan.png'), facecolor='white')
    plt.close(fig)

    # ---- 그림 B: 두께·후퇴율 — 보정 없음 vs 보정
    t = np.array([r[0] for r in rows]); L_true = np.array([r[3] for r in rows])
    L_meas = np.array([r[4] for r in rows]); L_corr = np.array([r[5] for r in rows])
    dt_ = t[1] - t[0]
    r_true_arr = np.full_like(t, R_TRUE * 1e3)
    r_meas = sg_slope(L_meas * 1e-3, dt_, window=21) * 1e3
    r_corr = sg_slope(L_corr * 1e-3, dt_, window=21) * 1e3
    fig, ax = plt.subplots(2, 1, figsize=(9.2, 5.6), dpi=300)
    ax[0].plot(t, L_true, color='#111827', lw=1.8, label='참 두께 $L_{true}$')
    ax[0].plot(t, L_meas, color='#b45309', lw=1.3, ls='--', label='보정 없음 (고정 $c_R$ = 1,470 m/s)')
    ax[0].plot(t, L_corr, color='#1d4ed8', lw=1.3, label='온도·압력 보정')
    ax[0].set_ylabel('남은 두께 $L$  [mm]', fontsize=9); ax[0].grid(alpha=0.25)
    ax[0].legend(fontsize=7.5, loc='lower left'); ax[0].set_xlim(0, 10)
    ax[0].set_title('(a) 남은 두께 시계열', fontsize=9.5, loc='left')
    ax[1].plot(t, r_true_arr, color='#111827', lw=1.6, label='참 후퇴율 1.50 mm/s')
    ax[1].plot(t, r_meas, color='#b45309', lw=1.2, ls='--', label='보정 없음 — Savitzky–Golay 미분')
    ax[1].plot(t, r_corr, color='#1d4ed8', lw=1.2, label='보정 후')
    ax[1].set_ylim(0.8, 2.0); ax[1].set_xlim(0, 10)
    ax[1].set_xlabel('시간 $t$  [s]', fontsize=9); ax[1].set_ylabel('후퇴율 $\\dot r$  [mm/s]', fontsize=9)
    ax[1].grid(alpha=0.25); ax[1].legend(fontsize=7.5, loc='lower right')
    ax[1].set_title('(b) 후퇴율 — 보정 없는 곡선은 열확산층이 자라는 동안 아래로 처진다', fontsize=9.5, loc='left')
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, 'fig_own_bias.png'), facecolor='white')
    plt.close(fig)

    # ---- 그림 C: 회귀 r = a G^n (SFRJ 기준) + r = a p^n
    G = np.array([397.0, 440.0, 480.0, 520.0, 561.0, 600.0])
    a_true, n_true = 0.0533, 0.50
    rng = np.random.default_rng(1)
    r_dat = a_true * G ** n_true * (1.0 + rng.normal(0, 0.012, G.size))
    a_fit, n_fit, r2 = power_law_fit(G, r_dat)
    Gg = np.linspace(380, 620, 100)
    fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.9), dpi=300)
    ax[0].loglog(G, r_dat, 'o', color='#111827', ms=5, label='시험점 6개(합성)')
    ax[0].loglog(Gg, a_true * Gg ** n_true, color='#9ca3af', lw=1.3, ls=':',
                 label='참 직선: $\\dot r = 0.0533\\,G^{0.50}$')
    ax[0].loglog(Gg, a_fit * Gg ** n_fit, color='#1d4ed8', lw=1.8,
                 label=f'맞춤: $\\dot r = {a_fit:.4f}\\,G^{{{n_fit:.3f}}}$, $R^2$={r2:.3f}')
    ax[0].set_xlabel('공기 질량유속 $G_{air}$  [kg/(m$^2$·s)]', fontsize=8.5)
    ax[0].set_ylabel('후퇴율 $\\dot r$  [mm/s]', fontsize=8.5)
    ax[0].legend(fontsize=7.2, loc='lower right'); ax[0].grid(alpha=0.25, which='both')
    ax[0].set_title('(a) SFRJ — $\\dot r = a\\,G^n$', fontsize=9.5, loc='left')
    p = np.array([0.7, 1.0, 1.3, 1.6, 1.9, 2.2])
    a2, n2 = 2.6, 0.35
    r2d = a2 * p ** n2 * (1.0 + rng.normal(0, 0.035, p.size))
    a2f, n2f, rr2 = power_law_fit(p, r2d)
    pp = np.linspace(0.6, 2.4, 100)
    ax[1].loglog(p, r2d, 'o', color='#111827', ms=5, label='시험점 6개(합성)')
    ax[1].loglog(pp, a2 * pp ** n2, color='#9ca3af', lw=1.3, ls=':', label='참 직선: $\\dot r = 2.6\\,p^{0.35}$')
    ax[1].loglog(pp, a2f * pp ** n2f, color='#1d4ed8', lw=1.8, label=f'맞춤: $n$={n2f:.3f}, $R^2$={rr2:.3f}')
    ax[1].set_xlabel('연소실 압력 $p$  [MPa]', fontsize=8.5)
    ax[1].set_ylabel('후퇴율 $\\dot r$  [mm/s]', fontsize=8.5)
    ax[1].legend(fontsize=7.2, loc='lower right'); ax[1].grid(alpha=0.25, which='both')
    ax[1].set_title('(b) 고체 추진제 — $\\dot r = a\\,p^n$', fontsize=9.5, loc='left')
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, 'fig_own_law.png'), facecolor='white')
    plt.close(fig)
    return dict(a_fit=a_fit, n_fit=n_fit, r2=r2, a_p=a2f, n_p=n2f, r2_p=rr2)


# --------------------------------------------------------------------------- #
# 8) main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--csv', default='ultrasonic_tof_sample.csv')
    ap.add_argument('--figdir', default=None)
    args = ap.parse_args()

    print('=' * 78)
    print('초음파 펄스-에코(TOF) 후퇴율 — 합성 A-scan · 보정 비교 · 회귀 · 손계산 검증')
    print('=' * 78)

    # (1) A-scan 한 장: 두께 읽기
    t, sig = synth_ascan(W0, C_REF, seed=5)
    dt_peak, env = pick_echo_peak(t, sig, 20e-6, 55e-6)
    L_read = thickness_from_tof(dt_peak)
    print(f'[A-scan] L=25.0 mm: 포락선 봉우리 Δt = {dt_peak*1e6:6.2f} µs → L = {L_read*1e3:6.2f} mm '
          f'(참 25.00 mm, 오차 {(L_read-0.025)*1e3:+.3f} mm)')

    # (2) 교차상관(정합 필터)
    tpl = echo_pulse(np.arange(-2e-6, 2e-6, 1.0 / FS), 0.0, amp=1.0, width_cycles=2.2)
    t_xc, cc = pick_echo_xcorr(t, sig, tpl, 20e-6, 55e-6)
    print(f'[교차상관] 정합필터 피크 = {t_xc*1e6:6.2f} µs (정규화 상관 {cc.max():.3f}) → L = '
          f'{thickness_from_tof(t_xc)*1e3:6.2f} mm')

    # (3) 합성 연소 시계열
    rows = simulate_burn()
    t = np.array([r[0] for r in rows]); L_true = np.array([r[3] for r in rows])
    L_meas = np.array([r[4] for r in rows]); L_corr = np.array([r[5] for r in rows])
    r_true = R_TRUE * 1e3
    rate_meas = linear_fit(t, L_meas)[0] * -1.0
    rate_corr = linear_fit(t, L_corr)[0] * -1.0
    print(f'[보정 비교] 참 후퇴율 {r_true:.3f} mm/s · t=10 s 참 두께 {L_true[-1]:.2f} mm')
    print(f'            보정 없음(고정 c_R) 선형회귀 {rate_meas:.3f} mm/s (오차 {(rate_meas/r_true-1)*100:+.1f} %)')
    print(f'            온도·압력 보정 후    선형회귀 {rate_corr:.3f} mm/s (오차 {(rate_corr/r_true-1)*100:+.1f} %)')
    print(f'            t=10 s: 무보정 두께 {L_meas[-1]:.2f} mm (과대 {L_meas[-1]-L_true[-1]:+.2f} mm) · '
          f'보정 {L_corr[-1]:.2f} mm')

    # (4) 회귀
    G = np.array([397.0, 440.0, 480.0, 520.0, 561.0, 600.0])
    rng = np.random.default_rng(1)
    r_dat = 0.0533 * G ** 0.50 * (1.0 + rng.normal(0, 0.012, G.size))
    a_fit, n_fit, r2 = power_law_fit(G, r_dat)
    print(f'[회귀 G] 시험점 6개 → r = {a_fit:.4f} G^{n_fit:.3f}  (참 0.0533 G^0.50, R^2={r2:.3f})')
    p = np.array([0.7, 1.0, 1.3, 1.6, 1.9, 2.2])
    r2d = 2.6 * p ** 0.35 * (1.0 + rng.normal(0, 0.02, p.size))
    a_p, n_p, r2_p = power_law_fit(p, r2d)
    print(f'[회귀 p] 시험점 6개 → r = {a_p:.3f} p^{n_p:.3f}  (참 2.6 p^0.35, R^2={r2_p:.3f})')

    # (5) 손계산 예제
    ex = hand_examples()
    print('-' * 78)
    print('[예제 1] Δt=30.0 µs, t_delay=13.0 µs, c=1470 m/s → L = %.3f mm' % ex['ex1_L_mm'])
    print('[예제 2] f_s=20 MHz → 분해능 c/(2f_s) = %.1f µm; 0.02 s 중앙차분 %.3f mm/s; 1 s 구간 %.4f mm/s'
          % (ex['ex2_res_um'], ex['ex2_rate_over_002s_mms'], ex['ex2_rate_over_1s_mms']))
    print('[예제 3] K_T=-3.23e-3/K, ΔT=+40 K → c=%.1f m/s (%.2f %%); 보정 없으면 두께 %.2f %% 과대. '
          'K_p: 1.2 MPa → c=%.1f (%.3f %%)'
          % (ex['ex3_c_at_333'], ex['ex3_dc_pct'], ex['ex3_L_overread_pct'], ex['ex3_c_at_1p2MPa'], ex['ex3_dc_p_pct']))
    print('[예제 4] Z: 강 %.1f · 페놀릭 %.2f · HTPB %.2f · 고온가스 %.4f MRayl'
          % (ex['Z_steel_MRayl'], ex['Z_phen_MRayl'], ex['Z_fuel_MRayl'], ex['Z_gas_MRayl']))
    print('         R(강→연료)=%.3f · R(페놀릭→연료)=%.3f · R(연료→고온가스)=%.5f (T=%.3f %%) · R(페놀릭→공기)=%.3f'
          % (ex['R_steel_fuel'], ex['R_phen_fuel'], ex['R_fuel_gas'], ex['T_fuel_gas_pct'], ex['R_air_gap']))
    print('[예제 5] A_b=%.2f cm², ṁ=%.3f g/s; F=250 N·p_c=1.2 MPa·C_F=1.45 → A_t=%.3f cm², D_t=%.2f mm, '
          'C*=%.0f m/s; D_t +%.1f mm → p_c=%.0f kPa'
          % (ex['ex5_Ab_cm2'], ex['ex5_mdot_g_s'], ex['ex5_At_cm2'], ex['ex5_Dt_mm'], ex['ex5_Cstar'],
             ex['ex5_Dt_plus_mm'], ex['ex5_pc_after_erosion_kPa']))

    # (6) CSV
    with open(args.csv, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['t_s', 't_echo_us', 'c_eff_m_s', 'L_true_mm', 'L_meas_mm', 'L_corr_mm'])
        for r in rows:
            w.writerow([f'{r[0]:.2f}', f'{r[1]:.4f}', f'{r[2]:.2f}', f'{r[3]:.4f}', f'{r[4]:.4f}', f'{r[5]:.4f}'])
    print(f'[CSV] {args.csv} — {len(rows)}행 × 6열')

    if args.figdir:
        info = make_figs(args.figdir, rows)
        if info:
            print('[그림] %s/fig_own_ascan.png · fig_own_bias.png · fig_own_law.png' % args.figdir)
    return 0


if __name__ == '__main__':
    sys.exit(main())
