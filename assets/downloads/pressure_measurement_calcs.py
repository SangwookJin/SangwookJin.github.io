# -*- coding: utf-8 -*-
"""
pressure_measurement_calcs.py
압력 계측 — 정압 탭 오차(d/δ*) · Rayleigh–Pitot · 도압관/공동 공명(헬름홀츠·1/4파장) ·
도압관 점성 지연(τ) · 5공 프로브 각도 계수 · 앨리어싱 · GUM RSS 불확도 합산 · 손계산 검증.

「바람과 불의 공학」 별책 2 · 1장 「압력 계측 — 벽면 정압 탭에서 고주파 압전·키엘·다공 프로브까지」
부속 스크립트 (2026-12-31)
Python 3 + numpy(필수). CSV는 표준 csv 모듈로 저장한다.

실행:
    python3 pressure_measurement_calcs.py                 # 콘솔 출력 + CSV 3종(현재 폴더)
    python3 pressure_measurement_calcs.py --outdir out    # CSV 저장 위치 지정

출력 CSV:
    pressure_calib_sample.csv       센서 교정 기록(상승·하강, 0~200 kPa, 11점 × 2방향)
    pressure_rayleigh_pitot.csv     M 1~10의 p_t2/p_1 · p_0/p_1 · p_t2/p_0 (γ=1.4)
    pressure_fivehole_calib.csv     5공 프로브 합성 교정 격자(α·β −20~+20°, 5° 간격)
"""
import argparse
import csv
import math
import os

import numpy as np

# --------------------------------------------------------------------------- #
# 1) 기준 물성 (근거는 본문 「주요 자료」)
# --------------------------------------------------------------------------- #
GAMMA = 1.4              # 공기 비열비 (NACA Report 1135)
R_AIR = 287.05           # J/(kg·K)
C_AIR = 340.3            # m/s, 15 °C 건조 공기 음속
MU_AIR = 1.81e-5         # Pa·s, 20 °C 공기 점성계수
P_ATM = 101325.0         # Pa

# 정압 탭 오차 실측점 — Gloss & Plentovich, NASA TM (1986), Fig 13 (M = 0.40, 평판)
# (d/δ*, ΔCp) — 그림에서 읽은 값
TAP_DATA = np.array([
    [0.92, 0.005],
    [2.81, 0.009],
    [5.62, 0.016],
    [11.23, 0.021],
])


# --------------------------------------------------------------------------- #
# 2) 등엔트로피·수직 충격파 — 피토관 (Rayleigh–Pitot)
# --------------------------------------------------------------------------- #
def isentropic_p0_over_p(M, g=GAMMA):
    """정체압/정압 = [1 + (γ−1)/2 · M²]^{γ/(γ−1)}  (아음속·초음속 무관한 정의)."""
    return (1.0 + 0.5 * (g - 1.0) * M * M) ** (g / (g - 1.0))


def rayleigh_pitot(M, g=GAMMA):
    """초음속 피토관이 읽는 압력비 p_t2/p_1 — NACA Report 1135 식 (100).

    p_t2/p_1 = [(γ+1)M²/2]^{γ/(γ−1)} · [(γ+1)/(2γM² − (γ−1))]^{1/(γ−1)}
    피토관 앞의 수직 충격파 뒤 정체압(전압)을 앞의 정압 p_1으로 나눈 값.
    """
    a = ((g + 1.0) * M * M / 2.0) ** (g / (g - 1.0))
    b = ((g + 1.0) / (2.0 * g * M * M - (g - 1.0))) ** (1.0 / (g - 1.0))
    return a * b


def pitot_pressure_ratio(M, g=GAMMA):
    """측정 압력비 — M < 1 이면 등엔트로피 p_0/p, M ≥ 1 이면 Rayleigh–Pitot p_t2/p_1."""
    return isentropic_p0_over_p(M, g) if M < 1.0 else rayleigh_pitot(M, g)


def total_pressure_loss(M, g=GAMMA):
    """수직 충격파 전후 전압비 p_t2/p_t1 — NACA 1135 식 (99)."""
    a = ((g + 1.0) * M * M / ((g - 1.0) * M * M + 2.0)) ** (g / (g - 1.0))
    b = ((g + 1.0) / (2.0 * g * M * M - (g - 1.0))) ** (1.0 / (g - 1.0))
    return a * b


def mach_from_pitot_ratio(ratio, g=GAMMA):
    """초음속에서 p_t2/p_1 → M 역산 (이분법). 아음속이면 등엔트로피 식."""
    lo, hi = 1.0, 30.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rayleigh_pitot(mid, g) < ratio:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- #
# 3) 정압 탭 오차 — d/δ* 거듭제곱 맞춤 (NASA TM 1986 Fig 13 데이터)
# --------------------------------------------------------------------------- #
def fit_tap_error():
    """ΔCp = a (d/δ*)^n — 로그-로그 최소제곱. → (a, n, R²)"""
    x = np.log(TAP_DATA[:, 0])
    y = np.log(TAP_DATA[:, 1])
    n, ln_a = np.polyfit(x, y, 1)
    a = math.exp(ln_a)
    yhat = ln_a + n * x
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return a, float(n), 1.0 - ss_res / ss_tot


def tap_error(delta_ratio, a=None, n=None):
    """d/δ* → ΔCp 추정."""
    if a is None or n is None:
        a, n, _ = fit_tap_error()
    return a * delta_ratio ** n


# --------------------------------------------------------------------------- #
# 4) 도압관·공동 — 1/4파장 공명 · 헬름홀츠 공명 · 점성 지연
# --------------------------------------------------------------------------- #
def quarter_wave_f1(c, L):
    """한쪽 끝(정압 탭) 열림·다른 끝 막힘 관의 기본 공명 f_1 = c/(4L)."""
    return c / (4.0 * L)


def helmholtz_f(c, d, h, V, end_corr=1.7):
    """리세스 공동 — 목 지름 d·깊이 h, 공동 부피 V. L_eff = h + 1.7 r (플랜지 없는 끝 보정)."""
    A = math.pi * (d / 2.0) ** 2
    L_eff = h + end_corr * (d / 2.0)
    return (c / (2.0 * math.pi)) * math.sqrt(A / (V * L_eff))


def tubing_tau(mu, L, V, d, p_abs):
    """저주파 점성 지연 τ = 128 μ L V / (π d⁴ p̄) — Bergh–Tijdeman 저주파 한계."""
    return 128.0 * mu * L * V / (math.pi * d ** 4 * p_abs)


def tubing_step_response(t, tau, f1, zeta=0.15, gain=1.0):
    """계단 입력 응답(합성): 1차 지연(RC) 뒤에 2차 공명 f1(감쇠비 ζ)을 곱한 근사.

    y(t) = gain · (1 − e^{−t/τ}) · [1 + A e^{−ζωt} sin(ω_d t)]
    """
    w = 2.0 * math.pi * f1
    wd = w * math.sqrt(max(1e-9, 1.0 - zeta ** 2))
    slow = 1.0 - np.exp(-np.asarray(t) / tau)
    ring = 1.0 + 0.55 * np.exp(-zeta * w * np.asarray(t)) * np.sin(wd * np.asarray(t))
    return gain * slow * ring


# --------------------------------------------------------------------------- #
# 5) 5공 프로브 — 합성 교정 모델(원뿔 반각 30°, 코사인 제곱 법칙)
# --------------------------------------------------------------------------- #
CONE_HALF_DEG = 30.0
PORT_POWER = 2.0        # p_i − p = η q (û·n_i)^m
ETA_CENTER = 0.95       # 정렬 시 중심 구멍 압력계수 (p_2 − p)/q


def _port_normals():
    """단위 법선 5개 — 2=중심(축), 3=+α(위), 1=−α(아래), 4=+β(옆), 5=−β(반대)."""
    cf, sf = math.cos(math.radians(CONE_HALF_DEG)), math.sin(math.radians(CONE_HALF_DEG))
    return {
        2: (1.0, 0.0, 0.0),
        3: (cf, 0.0, sf),
        1: (cf, 0.0, -sf),
        4: (cf, sf, 0.0),
        5: (cf, -sf, 0.0),
    }


def fivehole_pressures(alpha_deg, beta_deg):
    """합성 5공 압력계수 C_i = (p_i − p)/q — α(피치, +가 3번 구멍 쪽), β(요, +가 4번)."""
    a, b = math.radians(alpha_deg), math.radians(beta_deg)
    u = (math.cos(a) * math.cos(b), math.sin(b) * math.cos(a), math.sin(a))
    out = {}
    for k, n in _port_normals().items():
        dot = max(0.0, u[0] * n[0] + u[1] * n[1] + u[2] * n[2])
        eta = ETA_CENTER if k == 2 else 0.95
        out[k] = eta * dot ** PORT_POWER
    return out


def fivehole_coeffs(alpha_deg, beta_deg):
    """계수 — C_α = (p_3 − p_1)/(p_2 − p̄), C_β = (p_4 − p_5)/(p_2 − p̄), p̄ = 옆 4구멍 평균."""
    c = fivehole_pressures(alpha_deg, beta_deg)
    pbar = 0.25 * (c[1] + c[3] + c[4] + c[5])
    den = c[2] - pbar
    return (c[3] - c[1]) / den, (c[4] - c[5]) / den, den


def fivehole_invert(c_alpha, c_beta):
    """(C_α, C_β) → (α, β) — 격자 탐색 + 뉴턴 미세 보정."""
    grid = np.arange(-25.0, 25.01, 1.0)
    best = (0.0, 0.0)
    err = 1e9
    for a in grid:
        for b in grid:
            ca, cb, _ = fivehole_coeffs(a, b)
            e = (ca - c_alpha) ** 2 + (cb - c_beta) ** 2
            if e < err:
                err, best = e, (float(a), float(b))
    a, b = best
    for _ in range(30):
        ca, cb, _ = fivehole_coeffs(a, b)
        e0 = ca - c_alpha
        e1 = cb - c_beta
        h = 0.05
        da, db, _ = fivehole_coeffs(a + h, b)
        ea, eb, _ = fivehole_coeffs(a, b + h)
        J = np.array([[(da - ca) / h, (db - cb) / h],
                      [(ea - ca) / h, (eb - cb) / h]])
        try:
            d = np.linalg.solve(J, np.array([e0, e1]))
        except np.linalg.LinAlgError:
            break
        a -= d[0]
        b -= d[1]
        if abs(d[0]) + abs(d[1]) < 1e-9:
            break
    return a, b


# --------------------------------------------------------------------------- #
# 6) 샘플링 · 앨리어싱 · 불확도
# --------------------------------------------------------------------------- #
def alias_freq(f, fs):
    """샘플링 fs로 찍은 f Hz 사인파의 겉보기 주파수 — |f − N·fs|, N = round(f/fs)."""
    n = round(f / fs)
    return abs(f - n * fs)


def adc_lsb(fs_volt, bits):
    """±fs_volt 입력범위, bits 분해능일 때 1 LSB 전압."""
    return (2.0 * fs_volt) / (2 ** bits)


def gum_rss(items, k=2.0):
    """items: [(이름, 표준불확도)] → (합성 u_c, 확장 U=k·u_c, 기여도 % 목록)"""
    var = [u * u for _, u in items]
    tot = sum(var)
    uc = math.sqrt(tot)
    contrib = [(n, 100.0 * v / tot) for (n, _), v in zip(items, var)]
    return uc, k * uc, contrib


# --------------------------------------------------------------------------- #
# 7) 손계산 예제 5문항
# --------------------------------------------------------------------------- #
def hand_examples():
    out = {}

    # 예제 1 — 정압 탭 오차
    a, n, r2 = fit_tap_error()
    q1 = 38.5e3                      # Pa, M 0.8 · 해수면 표준 대기 동압
    dcp = tap_error(5.62, a, n)      # d/δ* = 5.62
    dp = dcp * q1
    out['ex1'] = dict(a=a, n=n, r2=r2, dcp=dcp, dp_pa=dp, dp_kpa=dp / 1e3)

    # 예제 2 — Rayleigh–Pitot (M 5)
    M = 5.0
    r = rayleigh_pitot(M)
    r_isen = isentropic_p0_over_p(M)
    loss = total_pressure_loss(M)
    m_inv = mach_from_pitot_ratio(r)
    out['ex2'] = dict(M=M, p02_p1=r, p0_p1_isen=r_isen, pt2_pt1=loss, M_inv=m_inv)

    # 예제 3 — 1 m × Ø1 mm 도압관 + 0.1 cm³ 변환기 캐비티
    L, d, V = 1.0, 1.0e-3, 1.0e-7
    f1 = quarter_wave_f1(C_AIR, L)
    tau = tubing_tau(MU_AIR, L, V, d, P_ATM)
    fc = 1.0 / (2.0 * math.pi * tau)
    fh = helmholtz_f(C_AIR, d, L, V)        # 한계 확인용(관 부피가 공동보다 큼 → 성립 안 함)
    out['ex3'] = dict(L=L, d=d, V=V, f1=f1, tau=tau, fc=fc, fh_lumped=fh)

    # 예제 4 — 리세스 장착 고주파 압전 센서의 헬름홀츠 공명
    d2, h2, V2 = 2.0e-3, 3.0e-3, 0.05e-6
    fH = helmholtz_f(C_AIR, d2, h2, V2)
    fH1 = helmholtz_f(C_AIR, 1.0e-3, 1.0e-3, 0.02e-6)
    out['ex4'] = dict(d=d2, h=h2, V=V2, fH=fH, fH_1mm=fH1)

    # 예제 5 — 5공 프로브 역산 + 앨리어싱 + GUM
    a_true, b_true = 7.5, -4.0
    ca, cb, den = fivehole_coeffs(a_true, b_true)
    a_fit, b_fit = fivehole_invert(ca, cb)
    out['ex5'] = dict(alpha=a_true, beta=b_true, C_alpha=ca, C_beta=cb, den=den,
                      alpha_fit=a_fit, beta_fit=b_fit)
    out['alias'] = dict(f=1000.0, fs=800.0, fa=alias_freq(1000.0, 800.0), lsb=adc_lsb(10.0, 16))
    items = [('변환기 정확도 0.05 % FS (200 kPa)', 0.10),
             ('기준기(사하중) 교정 0.02 %', 0.04),
             ('정압 탭 오차 ΔCp 0.009 (q 38.5 kPa)', 0.35),
             ('도압관·온도 드리프트', 0.05),
             ('DAQ 16비트', 0.02)]
    uc, U, contrib = gum_rss(items)
    out['gum'] = dict(uc=uc, U=U, contrib=contrib)
    return out


# --------------------------------------------------------------------------- #
# 8) CSV 3종
# --------------------------------------------------------------------------- #
def write_csvs(outdir):
    os.makedirs(outdir, exist_ok=True)

    # (a) 센서 교정 기록 — 0~200 kPa, 11점 상승·하강 (합성: 영점 0.05 kPa, 감도 5.000 mV/kPa, 히스테리시스)
    path = os.path.join(outdir, 'pressure_calib_sample.csv')
    rng = np.random.default_rng(7)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['p_ref_kPa', 'V_up_mV', 'V_down_mV', 'p_ind_up_kPa', 'p_ind_down_kPa'])
        S = 5.000           # mV/kPa
        V0 = 2.50           # mV, 영점
        for k in range(11):
            p = 20.0 * k
            h = 0.06 * (p / 200.0) * (1 - p / 200.0) * 4.0     # 최대 0.06 kPa 히스테리시스
            vup = V0 + S * p + h * S + rng.normal(0, 0.004)
            vdn = V0 + S * p - h * S + rng.normal(0, 0.004)
            w.writerow([f'{p:.1f}', f'{vup:.4f}', f'{vdn:.4f}', f'{(vup - V0) / S:.4f}', f'{(vdn - V0) / S:.4f}'])

    # (b) Rayleigh–Pitot 표
    path = os.path.join(outdir, 'pressure_rayleigh_pitot.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['M', 'p_pitot_over_p1', 'p0_isen_over_p1', 'pt2_over_pt1', 'ratio_pitot_to_isen'])
        for M in np.concatenate([np.arange(0.2, 1.0, 0.2), np.arange(1.0, 10.01, 0.25)]):
            rp = pitot_pressure_ratio(float(M))
            p0 = isentropic_p0_over_p(float(M))
            w.writerow([f'{M:.2f}', f'{rp:.5f}', f'{p0:.5f}', f'{total_pressure_loss(float(M)):.5f}', f'{rp / p0:.5f}'])

    # (c) 5공 프로브 합성 교정 격자
    path = os.path.join(outdir, 'pressure_fivehole_calib.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['alpha_deg', 'beta_deg', 'C_alpha', 'C_beta', 'q_over_qc'])
        for a in range(-20, 21, 5):
            for b in range(-20, 21, 5):
                ca, cb, den = fivehole_coeffs(float(a), float(b))
                w.writerow([a, b, f'{ca:.5f}', f'{cb:.5f}', f'{den:.5f}'])
    return ['pressure_calib_sample.csv', 'pressure_rayleigh_pitot.csv', 'pressure_fivehole_calib.csv']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--outdir', default='.')
    args = ap.parse_args()
    ex = hand_examples()

    a, n, r2 = fit_tap_error()
    print('== 정압 탭 오차 맞춤 (NASA TM 1986 · Fig 13) ==')
    print(f'   ΔCp = {a:.5f} · (d/δ*)^{n:.3f}   R² = {r2:.4f}')
    print('\n== Rayleigh–Pitot (γ=1.4) ==')
    for M in (1.0, 2.0, 3.0, 5.0, 7.0, 10.0):
        print(f'   M={M:4.1f}  p_t2/p_1={rayleigh_pitot(M):9.3f}   p_0/p_1(등엔트로피)={isentropic_p0_over_p(M):9.2f}   p_t2/p_t1={total_pressure_loss(M):.4f}')

    print('\n== 예제 1 — 정압 탭 오차 ==')
    print(f'   d/δ*=5.62 → ΔCp={ex["ex1"]["dcp"]:.4f}, q=38.5 kPa → Δp={ex["ex1"]["dp_kpa"]:.3f} kPa')
    print('\n== 예제 2 — Rayleigh–Pitot (M 5) ==')
    print(f'   p_t2/p_1={ex["ex2"]["p02_p1"]:.2f} (등엔트로피 p_0/p_1={ex["ex2"]["p0_p1_isen"]:.1f}), p_t2/p_t1={ex["ex2"]["pt2_pt1"]:.4f}')
    print(f'   역산 M={ex["ex2"]["M_inv"]:.3f}')
    print('\n== 예제 3 — 도압관 1 m × Ø1 mm + 0.1 cm³ ==')
    print(f'   f_1(1/4파장)={ex["ex3"]["f1"]:.1f} Hz, τ={ex["ex3"]["tau"]*1e3:.3f} ms, f_c={ex["ex3"]["fc"]:.1f} Hz  (헬름홀츠 한계식은 {ex["ex3"]["fh_lumped"]:.0f} Hz 이지만 관 부피≫공동이라 성립 안 함)')
    print('\n== 예제 4 — 리세스 Ø2 mm × 3 mm + 0.05 cm³ ==')
    print(f'   f_H={ex["ex4"]["fH"]/1e3:.2f} kHz   (Ø1 mm × 1 mm + 0.02 cm³ 이면 {ex["ex4"]["fH_1mm"]/1e3:.2f} kHz)')
    print('\n== 예제 5 — 5공 프로브 (α=7.5°, β=−4.0°) ==')
    print(f'   C_α={ex["ex5"]["C_alpha"]:.4f}, C_β={ex["ex5"]["C_beta"]:.4f} → 역산 α={ex["ex5"]["alpha_fit"]:.2f}°, β={ex["ex5"]["beta_fit"]:.2f}°')
    print('\n== 앨리어싱·분해능 ==')
    print(f'   1,000 Hz를 800 Hz로 찍으면 {ex["alias"]["fa"]:.0f} Hz로 보인다 · ±10 V 16비트 LSB={ex["alias"]["lsb"]*1e3:.3f} mV')
    print('\n== GUM RSS 불확도 예산 ==')
    print(f'   u_c={ex["gum"]["uc"]:.3f} kPa, U(k=2)={ex["gum"]["U"]:.3f} kPa')
    for nm, pc in ex['gum']['contrib']:
        print(f'      {nm:<38s} {pc:5.1f} %')

    names = write_csvs(args.outdir)
    print('\nCSV:', ', '.join(os.path.join(args.outdir, s) for s in names))


if __name__ == '__main__':
    main()
