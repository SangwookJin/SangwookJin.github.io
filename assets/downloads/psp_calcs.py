# -*- coding: utf-8 -*-
"""별책 2 · 02 PSP (감압 도료) — 계산 스크립트
Stern–Volmer 교정 · 온도 오차 · 확산 시간응답 · 충격파 계단응답(노출 컨볼루션) ·
광열화 보정 · 다항식 피팅 잔차 · GUM 불확도 예산 · 손계산 예제 5문항.

모든 값은 "가정한 대표값" 혹은 문헌에서 읽은 대표 범위를 바탕으로 한 계산이다.
원문 수치를 그대로 옮긴 것이 아닌 줄은 주석에 "가정"이라 밝혔다.
실행:  python3 psp_calcs.py            -> CSV 3종을 현재 폴더에 저장하고 예제 결과를 출력
"""
import math
import os

import numpy as np

# ----------------------------------------------------------------------------
# 0. 대표 물성 (가정 · 문헌 범위 참고)
#    문헌 범위 예: PtTFPP 폴리머 PSP 압력감도 0.5 %/kPa 전후(예: Chen et al. 2023,
#    두 색소 PSP의 PtTFPP 0.5 %/kPa), AA-PSP 0.33~0.51 %/kPa(예: Oka et al. 2022),
#    저압(1~10 kPa)에서는 4 %/kPa를 넘기도 함(Kasai et al. 2021).
# ----------------------------------------------------------------------------
PREf = 101.325  # kPa (표준 대기압)

# Stern–Volmer 1차식  R = I_ref/I = A + B (P/P_ref)  (P_ref = 101.325 kPa)
SV = {
    'polymer': dict(A=0.52, B=0.48),   # 폴리머 바인더 (PtTFPP 등)
    'pc-psp':  dict(A=0.35, B=0.65),   # 폴리머/세라믹 다공성
    'aa-psp':  dict(A=0.30, B=0.70),   # 양극산화 알루미늄 다공성
}

# 온도 계수: 고정 압력에서 dR/dT (R 단위/K) — 즉 R이 1 %/K만큼 변하면 0.01/K
TEMP_COEF = {'polymer': 0.0090, 'pc-psp': 0.0060, 'aa-psp': 0.0030}  # 가정 (0.3~0.9 %/K)

# 확산계수 D [m^2/s] 와 대표 두께 L [m]  (가정)
DIFF = {
    'polymer': dict(D=1.0e-10, L=5.0e-6),
    'pc-psp':  dict(D=2.0e-7,  L=30.0e-6),
    'aa-psp':  dict(D=1.0e-6,  L=5.0e-6),
}


# ----------------------------------------------------------------------------
# 1. Stern–Volmer
# ----------------------------------------------------------------------------
def sv_ratio(P_over_Pref, A, B, c2=0.0):
    """R = I_ref/I = A + B x + c2 x^2  (x = P/P_ref)."""
    x = np.asarray(P_over_Pref, dtype=float)
    return A + B * x + c2 * x * x


def sv_pressure(R, A, B):
    """1차식 역산: P/P_ref = (R - A)/B."""
    return (np.asarray(R, dtype=float) - A) / B


def pressure_sensitivity_pct_per_kPa(A, B, P=None):
    """압력감도 σ_P [%/kPa]: σ = (1/R) dR/dP × 100.
    P를 주지 않으면 P = P_ref(=1 atm).
    """
    P = PREf if P is None else P
    x = P / PREf
    R = A + B * x
    dR_dP = B / PREf
    return 100.0 * dR_dP / R


def temp_error(Delta_T, A, B, temp_coef, P=None):
    """온도 오차 ΔT [K]가 만드는 압력 오차.
    R이 ΔR = temp_coef·ΔT 만큼 변할 때, 이를 압력 오차로 잘못 읽는다:
      ΔP/P_ref = ΔR / B,  ΔP = P_ref·ΔR/B
    반환: (ΔP_kPa, ΔP_over_P_pct)
    """
    P = PREf if P is None else P
    dR = temp_coef * Delta_T
    dP = PREf * dR / B
    return dP, 100.0 * dP / P


# ----------------------------------------------------------------------------
# 2. 확산 시간응답
# ----------------------------------------------------------------------------
def diffusion_tau(L, D):
    """한쪽 면이 계단 압력에 노출된 두께 L 평판의 1차 모드 시정수 τ = 4L²/(π²D) [s]."""
    return 4.0 * L * L / (math.pi ** 2 * D)


def cutoff_freq(tau):
    """1차계 −3 dB 차단주파수 f_c = 1/(2πτ) [Hz]."""
    return 1.0 / (2.0 * math.pi * tau)


def step_response(t, tau):
    """1차계 계단응답 y(t) = 1 − exp(−t/τ) (0 ≤ t)."""
    t = np.asarray(t, dtype=float)
    return np.where(t >= 0, 1.0 - np.exp(-np.maximum(t, 0) / tau), 0.0)


def exposure_convolution(t, tau, t_exp):
    """노출시간 t_exp [s] 사각창으로 평균한 1차계 계단응답.
    y_exp(t) = (1/t_exp)∫_{t−t_exp}^{t} y(u) du  (t_exp → 0 이면 y(t)).
    """
    t = np.asarray(t, dtype=float)
    if t_exp <= 0:
        return step_response(t, tau)
    # 적분형: Y(t) = t − τ(1 − exp(−t/τ)) for t≥0
    def Y(s):
        s = np.maximum(s, 0.0)
        return s - tau * (1.0 - np.exp(-s / tau))
    return (Y(t) - Y(t - t_exp)) / t_exp


def rise_time_90(tau, t_exp=0.0, tmax=None):
    """10 %→90 % 상승시간 [s] (노출 컨볼루션 포함)."""
    tmax = (tmax if tmax is not None else max(20 * tau, 5 * t_exp + 20 * tau))
    t = np.linspace(0, tmax, 200001)
    y = exposure_convolution(t, tau, t_exp)
    # 10% 지점: t=0에서 이미 y(0) = y0 (노출이 길면 초기값이 0보다 큼)
    y0, y1 = y[0], y[-1]
    n = (y - y0) / (y1 - y0)
    t10 = t[np.argmax(n >= 0.10)]
    t90 = t[np.argmax(n >= 0.90)]
    return float(t90 - t10)


# ----------------------------------------------------------------------------
# 3. 광열화 보정
# ----------------------------------------------------------------------------
def photodegradation(t, tau_pd):
    """강도 감쇠 I(t)/I0 = exp(−t/τ_pd)."""
    t = np.asarray(t, dtype=float)
    return np.exp(-t / tau_pd)


def residual_error_no_refresh(Delta_I_over_I, A, B, P=None):
    """윈드오프 기준영상을 다시 찍지 않아 기준강도가 ΔI/I 만큼 바뀐 경우의 압력 오차."""
    P = PREf if P is None else P
    x = P / PREf
    R = A + B * x
    dR = R * Delta_I_over_I
    dP = PREf * dR / B
    return dP, 100.0 * dP / P


# ----------------------------------------------------------------------------
# 4. 다항식 피팅 잔차
# ----------------------------------------------------------------------------
def fit_poly(x, R, deg):
    """x = P/P_ref, R = I_ref/I. 최소제곱 다항식 계수(상수항부터)."""
    coef = np.polyfit(np.asarray(x, float), np.asarray(R, float), deg)
    return coef[::-1]  # c0 + c1 x + ...


def eval_poly(coef, x):
    r = 0.0
    for i, c in enumerate(coef):
        r = r + c * np.asarray(x, float) ** i
    return r


# ----------------------------------------------------------------------------
# 5. GUM 불확도 예산
# ----------------------------------------------------------------------------
def gum_budget(components, P=None):
    """components: list of (name, u_R_abs) — R=I_ref/I 절대 불확도.
    압력 불확도로 환산: u_P/P = u_R/(R − A) ≈ u_R/(B·P/P_ref) → P=P_ref면 u_R/B.
    여기서는 P = P_ref(=1 atm) 기준으로 환산한다.
    반환: list of (name, uP_Pct, uP_Pa), RSS(u_c), U(k=2)
    """
    P = PREf if P is None else P
    return _gum_impl(components, P)


def _gum_impl(components, P):
    # B는 AA-PSP가 아니라 기준 'pc-psp' B로 통일: 압력 불확도 변환계수 1/B
    B = SV['pc-psp']['B']
    rows = []
    s2 = 0.0
    for name, u_R in components:
        uP_rel = u_R / B
        uP_pct = 100.0 * uP_rel
        uP_Pa = uP_rel * P * 1000.0
        rows.append((name, uP_pct, uP_Pa))
        s2 += uP_rel ** 2
    uc_rel = math.sqrt(s2)
    return rows, uc_rel, 2.0 * uc_rel


# ----------------------------------------------------------------------------
# 6. 손계산 예제 5문항
# ----------------------------------------------------------------------------
def hand_examples():
    out = {}
    # 예제 1 — Stern–Volmer 역산 (pc-psp: A 0.35, B 0.65)
    A, B = SV['pc-psp']['A'], SV['pc-psp']['B']
    R = 1.48  # 측정된 I_ref/I (윈드온, 보정 후)
    x = (R - A) / B
    out['ex1'] = dict(R=R, A=A, B=B, x=float(x), P_kPa=float(x * PREf))
    # 예제 2 — 온도 오차 (polymer, 0.9 %/K → temp_coef=0.009/K), ΔT = 2 K, P = 101.325 kPa
    dP, dPpct = temp_error(2.0, SV['polymer']['A'], SV['polymer']['B'], TEMP_COEF['polymer'])
    out['ex2'] = dict(dT=2.0, dR=TEMP_COEF['polymer'] * 2.0, dP_kPa=dP, dP_pct=dPpct,
                      sens_pct_per_K=100 * TEMP_COEF['polymer'] / sv_ratio(1.0, SV['polymer']['A'], SV['polymer']['B']))
    # 예제 3 — 확산 시정수: AA-PSP(L=5 µm, D=1e-6) vs polymer(L=5 µm, D=1e-10)
    t_aa = diffusion_tau(DIFF['aa-psp']['L'], DIFF['aa-psp']['D'])
    t_poly = diffusion_tau(DIFF['polymer']['L'], DIFF['polymer']['D'])
    out['ex3'] = dict(tau_aa_s=t_aa, fc_aa_Hz=cutoff_freq(t_aa),
                      tau_poly_s=t_poly, fc_poly_Hz=cutoff_freq(t_poly),
                      tau_pc_s=diffusion_tau(DIFF['pc-psp']['L'], DIFF['pc-psp']['D']),
                      fc_pc_Hz=cutoff_freq(diffusion_tau(DIFF['pc-psp']['L'], DIFF['pc-psp']['D'])))
    # 예제 4 — 광열화: 300 s 노출로 강도 0.9 % 감소(ΔI/I=0.009) → 기준 재촬영 안 하면 오차
    dP4, dPpct4 = residual_error_no_refresh(0.009, SV['pc-psp']['A'], SV['pc-psp']['B'])
    # 재촬영(비율의 비)로 90 % 보정하면 잔차 10 %만 남음
    out['ex4'] = dict(dI_rel=0.009, dP_kPa_nowrite=dP4, dP_pct_nowrite=dPpct4,
                      dP_kPa_partial=0.1 * dP4, dP_pct_partial=0.1 * dPpct4,
                      tau_pd_s=-300.0 / math.log(1 - 0.009))
    # 예제 5 — GUM 예산
    comps = [('강도 잡음(100프레임 평균)', 0.0015), ('온도 불확도 0.5 K', 0.0060 * 0.5),
             ('교정 곡선(B 1 % 불확도)', 0.0040), ('광열화 잔차', 0.0020),
             ('영상 정합(등록) 잔차', 0.0010), ('기준압 탭 0.05 %', 0.0005 * 1.0 * SV['pc-psp']['B'])]
    rows, uc, U = gum_budget(comps)
    out['ex5'] = dict(rows=rows, uc_pct=100 * uc, uc_Pa=uc * PREf * 1000, U_pct=100 * U, U_Pa=U * PREf * 1000)
    return out


# ----------------------------------------------------------------------------
# 7. CSV 3종
# ----------------------------------------------------------------------------
def write_csvs(outdir='.'):
    rng = np.random.default_rng(20261231)
    # (1) Stern–Volmer 교정 데이터 (합성): P/P_ref 0.05~1.40, 12점, 노이즈 0.4 %
    xs = np.array([0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 1.00, 1.20, 1.40])
    lines = ['P_over_Pref,P_kPa,R_polymer,R_pcpsp,R_aapsp']
    for x in xs:
        vals = []
        for k in ('polymer', 'pc-psp', 'aa-psp'):
            R0 = sv_ratio(x, SV[k]['A'], SV[k]['B'])
            vals.append(R0 * (1 + rng.normal(0, 0.004)))
        lines.append(f'{x:.2f},{x*PREf:.2f},{vals[0]:.4f},{vals[1]:.4f},{vals[2]:.4f}')
    open(os.path.join(outdir, 'psp_stern_volmer_calib.csv'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')

    # (2) 온도 민감도·압력 오차: T 278~308 K, ΔT = T − 293 K
    lines = ['T_K,dT_K,R_polymer,R_pcpsp,R_aapsp,dP_polymer_pct,dP_pcpsp_pct,dP_aapsp_pct']
    for T in range(278, 309, 3):
        dT = T - 293.0
        Rv = [sv_ratio(1.0, SV[k]['A'], SV[k]['B']) + TEMP_COEF[k] * dT for k in ('polymer', 'pc-psp', 'aa-psp')]
        dPp = [-100.0 * TEMP_COEF[k] * dT / (SV[k]['B'] * 1.0) for k in ('polymer', 'pc-psp', 'aa-psp')]
        lines.append(f'{T},{dT:.0f},{Rv[0]:.4f},{Rv[1]:.4f},{Rv[2]:.4f},{dPp[0]:.3f},{dPp[1]:.3f},{dPp[2]:.3f}')
    open(os.path.join(outdir, 'psp_temp_sensitivity.csv'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')

    # (3) 시간응답: 두께 L 0.5~100 µm, 세 바인더
    lines = ['L_um,tau_polymer_s,fc_polymer_Hz,tau_pcpsp_s,fc_pcpsp_Hz,tau_aapsp_s,fc_aapsp_Hz']
    for L in [0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100]:
        row = [f'{L:g}']
        for k in ('polymer', 'pc-psp', 'aa-psp'):
            tau = diffusion_tau(L * 1e-6, DIFF[k]['D'])
            row += [f'{tau:.3e}', f'{cutoff_freq(tau):.3e}']
        lines.append(','.join(row))
    open(os.path.join(outdir, 'psp_time_response.csv'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
    return ['psp_stern_volmer_calib.csv', 'psp_temp_sensitivity.csv', 'psp_time_response.csv']


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    files = write_csvs(here)
    print('CSV:', files)
    h = hand_examples()
    print('\n[예제 1] R = %.2f → P/P_ref = %.4f → P = %.2f kPa' % (h['ex1']['R'], h['ex1']['x'], h['ex1']['P_kPa']))
    print('[예제 2] ΔT 2 K → ΔR = %.4f → ΔP = %.3f kPa (%.2f %%)' % (h['ex2']['dR'], h['ex2']['dP_kPa'], h['ex2']['dP_pct']))
    print('[예제 3] AA-PSP τ = %.2e s (f_c %.1f kHz) · PC-PSP τ = %.2e s (f_c %.1f Hz) · polymer τ = %.3f s (f_c %.2f Hz)'
          % (h['ex3']['tau_aa_s'], h['ex3']['fc_aa_Hz'] / 1e3, h['ex3']['tau_pc_s'], h['ex3']['fc_pc_Hz'], h['ex3']['tau_poly_s'], h['ex3']['fc_poly_Hz']))
    print('[예제 4] ΔI/I 0.9 %% → ΔP = %.3f kPa (%.2f %%) · 재촬영 90 %% 보정 잔차 %.3f kPa' % (h['ex4']['dP_kPa_nowrite'], h['ex4']['dP_pct_nowrite'], h['ex4']['dP_kPa_partial']))
    print('[예제 5] u_c = %.2f %% (%.0f Pa) · U(k=2) = %.2f %% (%.0f Pa)' % (h['ex5']['uc_pct'], h['ex5']['uc_Pa'], h['ex5']['U_pct'], h['ex5']['U_Pa']))
    for r in h['ex5']['rows']:
        print('    %-26s %6.2f %%  %6.0f Pa' % r)
