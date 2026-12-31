# -*- coding: utf-8 -*-
"""
별책 2 · 13 LITA · LIBS · 라만 분광 — 재현 계산 스크립트 (파이썬 3 표준 라이브러리만 사용)

  python3 lita_libs_raman_calcs.py                # 콘솔 출력 + out_csv/ 에 CSV 4종 저장
  python3 lita_libs_raman_calcs.py --csv DIR      # 저장 폴더 지정

기준값(가정)은 아래 상수에 모두 밝혔다. 문헌값을 바꾸려면 이 상수만 고치면 된다.
  · LITA  : 펌프 λ_p 532 nm, 교차 전각 θ (기본 2°), 공기 M 28.9647 g/mol, γ 1.4 (2원자 이상기체),
            R 8.314462618 J/(mol·K), j = 2 (비공명 전왜 격자)
  · LIBS  : Al I 396.152 nm (E = 3.1427 eV, g = 2, A = 9.80e7 s^-1)
            Al I 308.215 nm (E = 4.0215 eV, g = 4, A = 5.93e7 s^-1)   — NIST ASD 값
            Ga I 417.20 nm Stark 폭 파라미터 w = 0.00192 nm (N_ref = 1e16 cm^-3)
            McWhirter 기준 n_e >= 1.6e12 · T_e^0.5 · (ΔE[eV])^3  [cm^-3]
  · 라만  : N₂ Q-분지 2331 cm^-1, 레이저 532 nm (18796.8 cm^-1), hc/k = 1.4387769 cm·K
            O₂ 1555, H₂ 4156, H₂O 3657, CO₂ 1289/1387, CH₄ 2917 cm^-1 (대표값)
  · 불확도: GUM (JCGM 100:2008) — 상대표준불확도 성분의 제곱합
"""
import csv
import math
import os
import sys

# ------------------------------------------------------------------ 상수
R_GAS = 8.314462618          # J/(mol·K)
K_B = 1.380649e-23           # J/K
H_PLANCK = 6.62607015e-34    # J·s
C_LIGHT = 2.99792458e8       # m/s
HC_K_CM = 1.4387769          # cm·K  (hc/k_B)
R_AIR = 287.05               # J/(kg·K)
GAMMA_AIR = 1.4              # 2원자 이상기체 (300 K 대표)
M_AIR = 0.0289647            # kg/mol
M_N2 = 0.0280134
M_H2 = 0.00201588
GAMMA_H2 = 1.40
GAMMA_N2 = 1.40

LAMBDA_PUMP = 532e-9         # m
THETA_FULL_DEG = 2.0         # 두 펌프 빔 교차 전각 [deg]
J_ORDER = 2                  # 비공명(전왜) 격자 j = 2

# LIBS — Al I (NIST ASD)
AL_396 = dict(name='Al I 396.152 nm', lam_nm=396.152, E_eV=3.1427, g=2, A=9.80e7)
AL_308 = dict(name='Al I 308.215 nm', lam_nm=308.215, E_eV=4.0215, g=4, A=5.93e7)
GA_417 = dict(lam_nm=417.20, w_nm=0.00192, N_ref=1e16)   # Stark 폭 파라미터

# 라만
NU_L_CM = 1e7 / 532.0        # 532 nm 레이저 파수 [cm^-1]
RAMAN_N2 = 2331.0            # cm^-1
RAMAN_O2 = 1555.0
RAMAN_H2 = 4156.0
RAMAN_H2O = 3657.0
RAMAN_CO2a, RAMAN_CO2b = 1289.0, 1387.0
RAMAN_CH4 = 2917.0
B_N2_CM = 1.998             # N₂ 회전 상수 [cm^-1]


# ------------------------------------------------------------------ LITA
def grating_spacing(theta_full_deg=THETA_FULL_DEG, lam=LAMBDA_PUMP):
    """두 펌프 빔 교차 전각 θ → 열격자 간격 Λ = λ_p / (2 sin(θ/2)) [m]."""
    th = math.radians(theta_full_deg)
    return lam / (2.0 * math.sin(th / 2.0))


def acoustic_freq(T, theta_full_deg=THETA_FULL_DEG, lam=LAMBDA_PUMP, gamma=GAMMA_AIR,
                  M=M_AIR, j=J_ORDER):
    """LITA 신호 주파수 f_a = j·c_s/Λ [Hz]. 비공명 j = 2, 공명 j = 1."""
    return j * sound_speed(T, gamma, M) / grating_spacing(theta_full_deg, lam)


def sound_speed(T, gamma=GAMMA_AIR, M=M_AIR):
    """기체 음속 c_s = √(γ R T / M) [m/s]."""
    return math.sqrt(gamma * R_GAS * T / M)


def temperature_from_cs(c_s, gamma=GAMMA_AIR, M=M_AIR):
    """음속 → 정적 온도 T = c_s² M / (γ R) [K]."""
    return c_s ** 2 * M / (gamma * R_GAS)


def temperature_sensitivity(T, gamma=GAMMA_AIR, M=M_AIR):
    """T ∝ c_s² 이므로 dT/dc_s = 2T/c_s [K/(m/s)]."""
    return 2.0 * T / sound_speed(T, gamma, M)


def doppler_shift(u, theta_full_deg=THETA_FULL_DEG, lam=LAMBDA_PUMP, beta_deg=0.0):
    """LITA 도플러 이동 Δf_D = U·cosβ / Λ [Hz]."""
    return u * math.cos(math.radians(beta_deg)) / grating_spacing(theta_full_deg, lam)


def sideband_freqs(T, u, theta_full_deg=THETA_FULL_DEG, lam=LAMBDA_PUMP, gamma=GAMMA_AIR,
                   M=M_AIR, j=J_ORDER, beta_deg=0.0):
    """f± = (j c_s ± U cosβ)/Λ [Hz] — 두 음향파 산란 성분의 주파수."""
    L = grating_spacing(theta_full_deg, lam)
    cs = sound_speed(T, gamma, M)
    du = u * math.cos(math.radians(beta_deg))
    return (j * cs + du) / L, (j * cs - du) / L


def thermal_grating_decay(T=300.0, theta_full_deg=THETA_FULL_DEG, lam=LAMBDA_PUMP,
                          k_th=0.0262, cp=1005.0, rho=1.184):
    """열격자 감쇠 시간 τ_th = 1/(D_T q²), q = 2π/Λ, D_T = k/(ρ c_p) [s]."""
    L = grating_spacing(theta_full_deg, lam)
    q = 2.0 * math.pi / L
    D = k_th / (rho * cp)
    return 1.0 / (D * q * q), q, D


def lita_signal(t, T=300.0, tau_ac=0.6e-6, tau_th=None):
    """LITA 신호 모형 I(t) = I0·exp(-t/τ_ac)·cos(2π f_a t) + I_th·exp(-t/τ_th)."""
    fa = acoustic_freq(T)
    if tau_th is None:
        tau_th, _, _ = thermal_grating_decay(T)
    return (math.exp(-t / tau_ac) * math.cos(2 * math.pi * fa * t) * 0.5
            + math.exp(-t / tau_th))


# ------------------------------------------------------------------ LIBS
def boltzmann_ratio(T_e, line_hi=AL_308, line_lo=AL_396):
    """두 Al I 선의 세기 비 I_hi/I_lo = (gA/λ)_hi/(gA/λ)_lo · exp(-(E_hi-E_lo)/kT)."""
    ghi = line_hi['g'] * line_hi['A'] / line_hi['lam_nm']
    glo = line_lo['g'] * line_lo['A'] / line_lo['lam_nm']
    dE = (line_hi['E_eV'] - line_lo['E_eV'])
    return (ghi / glo) * math.exp(-dE / (K_B * T_e / 1.602176634e-19)), dE


def boltzmann_T_from_ratio(ratio, line_hi=AL_308, line_lo=AL_396):
    """세기 비 → T_e [K]: T = ΔE / (k · ln(G/R)), G = (gA/λ)_hi/(gA/λ)_lo."""
    ghi = line_hi['g'] * line_hi['A'] / line_hi['lam_nm']
    glo = line_lo['g'] * line_lo['A'] / line_lo['lam_nm']
    dE_J = (line_hi['E_eV'] - line_lo['E_eV']) * 1.602176634e-19
    return dE_J / (K_B * math.log((ghi / glo) / ratio))


def stark_ne(fwhm_nm, w_nm=0.00192, N_ref=1e16):
    """n_e = N_ref · Δλ_FWHM / (2 w)  (중성선, 단순형) [cm^-3]."""
    return N_ref * fwhm_nm / (2.0 * w_nm)


def stark_fwhm(ne, w_nm=0.00192, N_ref=1e16):
    return 2.0 * w_nm * ne / N_ref


def mcwhirter_ne(T_e, dE_eV=3.1427):
    """LTE(국소 열평형) 최소 전자밀도 n_e >= 1.6e12 T^0.5 (ΔE)^3 [cm^-3]."""
    return 1.6e12 * math.sqrt(T_e) * dE_eV ** 3


def debye_length(T_e, ne):
    """드바이 길이 λ_D = √(ε0 k T / (n_e e²)) [m] (n_e cm^-3)."""
    eps0 = 8.8541878128e-12
    e = 1.602176634e-19
    return math.sqrt(eps0 * K_B * T_e / (ne * 1e6 * e * e))


def lod_3sigma(sigma_B, slope):
    """검출한계 LOD = 3σ_B / s (σ_B: 공백 신호의 표준편차, s: 검량선 기울기)."""
    return 3.0 * sigma_B / slope


def curve_of_growth(tau):
    """광학 두께 τ에서 선 세기 ∝ 1 - e^-τ (자기흡수 포함), 선형 대비 비율."""
    return 1.0 - math.exp(-tau)


# ------------------------------------------------------------------ 라만
def raman_shift(laser_nm, shift_cm):
    """라만 이동 Δν̃ [cm^-1]일 때 산란 파장 [nm]."""
    nu0 = 1e7 / laser_nm
    return 1e7 / (nu0 - shift_cm)


def stokes_antistokes_ratio(T, shift_cm=RAMAN_N2, laser_nm=532.0):
    """R = I_S/I_AS = (ν_S/ν_AS)^4 · exp(hcΔν̃/kT)  (플랑크-Boltzmann + ν⁴)."""
    nu0 = 1e7 / laser_nm
    nuS = nu0 - shift_cm
    nuAS = nu0 + shift_cm
    dE = HC_K_CM * shift_cm
    return (nuS / nuAS) ** 4 * math.exp(dE / T)


def raman_T_sensitivity(T, shift_cm=RAMAN_N2):
    """d ln R / dT = ΔE/T² [1/K] — 상대 민감도."""
    return HC_K_CM * shift_cm / T ** 2


def raman_dT_for_noise(T, rel_noise, shift_cm=RAMAN_N2):
    """비율의 상대오차 δR/R → 온도 오차 δT = (δR/R)·T²/ΔE [K]."""
    return rel_noise * T ** 2 / (HC_K_CM * shift_cm)


def rot_energy_cm(J, B=B_N2_CM):
    """N₂ 회전 준위 E_J = B·J(J+1) [cm^-1]."""
    return B * J * (J + 1)


def rot_boltzmann_peak_J(T, B=B_N2_CM):
    """회전 라만 점유 최대 J_max ≈ √(kT/(2Bhc)) − 1/2."""
    return math.sqrt(T / (2.0 * HC_K_CM * B)) - 0.5


def rot_line_shift(J, B=B_N2_CM):
    """S-분지 ΔJ=+2 라인 이동 Δν̃ = B(4J+6) [cm^-1]."""
    return B * (4 * J + 6)


# ------------------------------------------------------------------ 불확도
def gum(components):
    """components: [(이름, u_i[%], 민감도 c_i)] → (u_c %, U %, 표)."""
    rows = []
    s = 0.0
    for name, ui, ci in components:
        contrib = ui * ci
        s += contrib ** 2
        rows.append((name, ui, ci, contrib, contrib ** 2))
    uc = math.sqrt(s)
    return uc, 2.0 * uc, rows


LITA_UBUDGET = [
    ('음속 반복 재현성 (c_s)', 0.15, 2.0),
    ('신호 주파수 피팅 f_a', 0.10, 2.0),
    ('격자 간격 Λ 교정', 0.05, 2.0),
    ('비열비 γ (공기 조성·온도)', 0.50, 1.0),
    ('몰질량 M (조성)', 0.10, 1.0),
    ('진동 완화 보정 (고온)', 0.30, 1.0),
    ('도플러·창 정렬', 0.05, 2.0),
]


# ------------------------------------------------------------------ CSV
def write_csv(path, header, rows):
    with open(path, 'w', encoding='utf-8-sig', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            w.writerow(r)


def main():
    outdir = 'out_csv'
    if '--csv' in sys.argv:
        outdir = sys.argv[sys.argv.index('--csv') + 1]
    os.makedirs(outdir, exist_ok=True)

    print('=' * 72)
    print('LITA — 열격자 간격 · 음향 주파수 · 음속 · 온도')
    for th in (1.0, 2.0, 4.0):
        L = grating_spacing(th)
        print(f'  교차 전각 {th:>4.1f}° → Λ = {L*1e6:7.3f} µm')
    L = grating_spacing()
    for T in (300.0, 1000.0, 2000.0):
        cs = sound_speed(T)
        fa = acoustic_freq(T)
        print(f'  T = {T:6.0f} K → c_s = {cs:7.2f} m/s, f_a(j=2) = {fa/1e6:7.2f} MHz, '
              f'dT/dc_s = {temperature_sensitivity(T):.3f} K/(m/s)')
    tau_th, q, D = thermal_grating_decay(300)
    print(f'  q = {q:.3e} m^-1, D_T = {D:.3e} m²/s, τ_th = {tau_th*1e6:.3f} µs')
    for u in (100.0, 500.0, 1000.0):
        print(f'  U = {u:5.0f} m/s → Δf_D = {doppler_shift(u)/1e6:7.2f} MHz '
              f'(1 m/s = {doppler_shift(1):.2f} Hz)')
    fp, fm = sideband_freqs(1000.0, 500.0)
    print(f'  T 1000 K · U 500 m/s → f+ = {fp/1e6:.2f} MHz, f− = {fm/1e6:.2f} MHz')

    print('=' * 72)
    print('LIBS — Boltzmann · Stark · McWhirter')
    for Te in (6000.0, 8000.0, 10000.0, 12000.0):
        r, dE = boltzmann_ratio(Te)
        print(f'  T_e = {Te:6.0f} K → I(308.215)/I(396.152) = {r:.4f} · '
              f'McWhirter n_e ≥ {mcwhirter_ne(Te):.2e} cm^-3')
    print(f'  역산: ratio 0.44 → T_e = {boltzmann_T_from_ratio(0.44):.0f} K')
    print(f'  Ga I 417.20 nm: Δλ_FWHM 0.135 nm → n_e = {stark_ne(0.135):.2e} cm^-3')
    print(f'  n_e 1e17 cm^-3 → Δλ_FWHM = {stark_fwhm(1e17):.4f} nm · '
          f'λ_D(8000 K) = {debye_length(8000, 1e17)*1e9:.3f} nm')
    print(f'  LOD (σ_B 15, s 1.2 /ppm) = {lod_3sigma(15, 1.2):.2f} ppm')

    print('=' * 72)
    print('라만 — Stokes/Anti-Stokes 비 · 회전 라만')
    print(f'  N₂ Q-분지 2331 cm⁻¹: 스토크스 {raman_shift(532, 2331):.2f} nm · '
          f'안티스토크스 {raman_shift(532, -2331):.2f} nm · ΔE/k = {HC_K_CM*2331:.1f} K')
    for T in (300.0, 1000.0, 1500.0, 2000.0):
        r = stokes_antistokes_ratio(T)
        print(f'  T = {T:6.0f} K → I_S/I_AS = {r:10.3f} · 민감도 {raman_T_sensitivity(T)*100:.4f} %/K · '
              f'δT(1 %) = {raman_dT_for_noise(T, 0.01):.2f} K · J_max = {rot_boltzmann_peak_J(T):.1f}')
    print(f'  N₂ S-분지 J=0 → {rot_line_shift(0):.2f} cm^-1, J=6 → {rot_line_shift(6):.2f} cm^-1')

    print('=' * 72)
    print('GUM — LITA 온도 불확도 예산')
    uc, U, rows = gum(LITA_UBUDGET)
    print(f'  u_c = {uc:.3f} % · U(k=2) = {U:.3f} %  →  1000 K에서 ±{1000*U/100:.1f} K')
    uc2, U2, _ = gum([(a, b / 2 if a.startswith('비열비') else b, c) for a, b, c in LITA_UBUDGET])
    print(f'  γ 불확도 절반 → u_c = {uc2:.3f} % · U = {U2:.3f} %')

    # ---------------------------------------------------------------- CSV 1
    rows = []
    for th in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0):
        Lm = grating_spacing(th)
        rows.append(['%.1f' % th, '%.3f' % (Lm * 1e6), '%.2f' % (acoustic_freq(300.0, th) / 1e6),
                     '%.2f' % (acoustic_freq(1000.0, th) / 1e6), '%.2f' % (acoustic_freq(2000.0, th) / 1e6),
                     '%.1f' % (doppler_shift(1.0, th)), '%.2f' % (doppler_shift(500.0, th) / 1e6)])
    write_csv(os.path.join(outdir, 'spectro_lita_design.csv'),
              ['theta_full_deg', 'Lambda_um', 'f_a_300K_MHz', 'f_a_1000K_MHz', 'f_a_2000K_MHz',
               'df_per_ms_Hz', 'df_500ms_MHz'], rows)

    # ---------------------------------------------------------------- CSV 2
    rows = []
    for Te in range(5000, 15001, 1000):
        r, dE = boltzmann_ratio(float(Te))
        rows.append([Te, '%.4f' % r, '%.3e' % mcwhirter_ne(float(Te)), '%.4f' % stark_fwhm(1e17),
                     '%.3f' % (debye_length(float(Te), 1e17) * 1e9), '%.1f' % (dE * 11604.518)])
    write_csv(os.path.join(outdir, 'spectro_libs_plasma.csv'),
              ['Te_K', 'Al_308_396_ratio', 'McWhirter_ne_min_cm3', 'Ga417_FWHM_at_1e17_nm',
               'Debye_length_nm', 'dE_K'], rows)

    # ---------------------------------------------------------------- CSV 3
    rows = []
    for T in range(300, 3001, 100):
        rows.append([T, '%.4f' % stokes_antistokes_ratio(float(T)),
                     '%.5f' % (raman_T_sensitivity(float(T)) * 100),
                     '%.3f' % raman_dT_for_noise(float(T), 0.01),
                     '%.2f' % rot_boltzmann_peak_J(float(T))])
    write_csv(os.path.join(outdir, 'spectro_raman_thermo.csv'),
              ['T_K', 'N2_IS_IAS_ratio', 'sensitivity_pct_per_K', 'dT_for_1pct_K', 'rot_Jmax'], rows)

    # ---------------------------------------------------------------- CSV 4
    rows = []
    for name, ui, ci in LITA_UBUDGET:
        c = ui * ci
        rows.append([name, '%.2f' % ui, '%.1f' % ci, '%.3f' % c, '%.5f' % (c * c)])
    rows.append(['합성표준불확도 u_c', '', '', '%.3f' % uc, '%.5f' % (uc * uc)])
    rows.append(['확장불확도 U (k=2)', '', '', '%.3f' % U, ''])
    write_csv(os.path.join(outdir, 'spectro_uncertainty_budget.csv'),
              ['component', 'u_i_pct', 'sensitivity_ci', 'contribution_pct', 'variance_pct2'], rows)
    print('CSV written to', outdir)


if __name__ == '__main__':
    main()
