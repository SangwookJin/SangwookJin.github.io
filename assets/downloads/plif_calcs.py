# -*- coding: utf-8 -*-
"""별책 2 · 11 PLIF (평면 레이저 유도 형광) — 손계산·그림 재현 스크립트.

실행:  python3 plif_calcs.py            (콘솔에 핵심 수치 출력 + CSV 4종 저장)
       python3 plif_calcs.py --csv DIR  (CSV 저장 위치 지정)

기준값(문헌 대표값·가정을 머리말에 모두 밝힌다)
- OH A²Σ⁺–X²Π(1,0) Q1(8) 여기선 λ = 283.55 nm (문헌 283.55~283.64 nm), M(OH) = 17.007 g/mol
- OH X²Π 회전상수 B = 18.91 cm⁻¹, E(J) = B·J(J+1)·hc  (스핀-궤도·Λ-갈림은 무시한 1차 근사)
- OH(A, v′=0) 복사 수명 τ_rad = 0.7 µs (A21 = 1/τ_rad)
- 대표 흡수 단면 σ_peak = 2.5×10⁻¹⁶ cm² (OH Q1(8), 283.55 nm, 도플러 폭 중심)
- 소광 속도상수 k_q (300 K, cm³ molecule⁻¹ s⁻¹): H2O 4.5e-10, CO2 3.3e-10, CH4 2.3e-10,
  O2 7.0e-11, N2 2.0e-11, Ar 5.0e-12  (문헌 대표값, 온도 의존은 무시)
- 시트 예: 펄스 에너지 3 mJ · 시트 55 mm × 0.4 mm (문헌의 전형적 OH-PLIF 조건)
- 2선 온도계: OH 회전 두 선 J″ = 3.5 (E″ ≈ 428 K) · J″ = 11.5 (E″ ≈ 3908 K), ΔE/k ≈ 3480 K
- GUM(JCGM 100:2008) 합성·확장 불확도(k = 2)
"""
import csv
import math
import os
import sys

h = 6.62607015e-34
c = 299792458.0
kB = 1.380649e-23
NA = 6.02214076e23
Rg = 8.314462618
Patm = 101325.0

LAM_OH = 283.55e-9
M_OH = 17.007e-3          # kg/mol
B_OH_CM = 18.91           # cm^-1
TAU_RAD = 0.7e-6          # s
SIGMA_PEAK = 2.5e-16      # cm^2
LN2 = math.log(2.0)

KQ = {  # cm^3 molecule^-1 s^-1
    'H2O': 4.5e-10, 'CO2': 3.3e-10, 'CH4': 2.3e-10,
    'O2': 7.0e-11, 'N2': 2.0e-11, 'Ar': 5.0e-12,
}

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'out_csv')


# ---------------------------------------------------------------- 1. 광자·선폭
def photon_energy(lam=LAM_OH):
    nu = c / lam
    return nu, h * nu, h * c / lam / 1.602176634e-19  # Hz, J, eV


def doppler_fwhm(nu0, T, M_kg_mol):
    """Δν_D(FWHM) = ν0·sqrt(8 k_B T ln2 / (m c²)), m = M/NA."""
    m = M_kg_mol / NA
    return nu0 * math.sqrt(8.0 * kB * T * LN2 / (m * c * c))


def doppler_fwhm_cm(nu0_cm, T, M_g=17.007):
    """간이식 Δν̃_D = 7.1623e-7·ν̃0·sqrt(T/M)."""
    return 7.1623e-7 * nu0_cm * math.sqrt(T / M_g)


# ---------------------------------------------------------------- 2. 포화(LIPF)
def f_sat(lam=LAM_OH, sigma=SIGMA_PEAK):
    """2준위 포화 플루언스 F_sat = hν/(2σ)  [J/cm²]."""
    _, eph, _ = photon_energy(lam)
    return eph / (2.0 * sigma)             # σ[cm²] 이므로 결과는 J/cm²


def saturation_fraction(F, Fs):
    """f = F/(F + F_sat): 형광이 포화값의 몇 할인가 (S/S_∞)."""
    return F / (F + Fs)


# ---------------------------------------------------------------- 3. 소광
def quantum_yield(comp, T, P_atm):
    """Φ = A21 / (A21 + Σ k_q,i·n_i), n_i = x_i·P/(k_B T)."""
    n_tot_m3 = P_atm * Patm / (kB * T)
    n_tot_cm3 = n_tot_m3 / 1e6
    kq = sum(KQ[s] * x for s, x in comp.items())
    A21 = 1.0 / TAU_RAD
    q = kq * n_tot_cm3
    return A21 / (A21 + q), q


def tau_eff(comp, T, P_atm):
    phi, _ = quantum_yield(comp, T, P_atm)
    return TAU_RAD * phi


# ---------------------------------------------------------------- 4. 볼츠만·2선
def oh_level_E_K(J, B_cm=B_OH_CM):
    return 1.438776877 * B_cm * J * (J + 1.0)


def rot_population(J, T, Jmax=25.0, step=0.5):
    """2J+1 곱한 회전 점유율(단일 Π 스핀-궤도 성분, Λ-갈림 무시)."""
    js = [j for j in frange(0.5, Jmax, step)]
    Q = sum((2 * j + 1) * math.exp(-oh_level_E_K(j) / T) for j in js)
    return (2 * J + 1) * math.exp(-oh_level_E_K(J) / T) / Q


def frange(a, b, s):
    x = a
    while x <= b + 1e-9:
        yield x
        x += s


def two_line(J1=3.5, J2=11.5):
    dE = oh_level_E_K(J2) - oh_level_E_K(J1)
    return dE


def ratio_R(T, dE):
    return math.exp(-dE / T)


def sensitivity(dE, T):
    """σ_T = (1/R)·dR/dT = ΔE/T²  [1/K]."""
    return dE / T ** 2


def dT_for_ratio_noise(dE, T, rel_noise=0.01):
    return T ** 2 / dE * rel_noise


# ---------------------------------------------------------------- 5. 흡수
def tau_absorption(N_cm3, L_cm, sigma=SIGMA_PEAK):
    return sigma * N_cm3 * L_cm


def number_density(x, T, P_atm):
    return x * P_atm * Patm / (kB * T) / 1e6   # cm^-3


# ---------------------------------------------------------------- 6. 신호 예산
def signal_budget(E_J=3e-3, sheet_mm=(55.0, 0.4), T=2000.0, P_atm=1.0, x_OH=0.003,
                  J=7.5, phi=None, fnum=2.8, tau_opt=0.30, qe=0.20, n_px=400 * 400,
                  lam=LAM_OH):
    """OH-PLIF 한 장의 광전자 수 어림. 시트 55 mm × 0.4 mm, 빔 진행 방향 두께 0.4 mm."""
    _, eph, _ = photon_energy(lam)
    n_ph = E_J / eph
    F = E_J / (sheet_mm[0] / 10.0 * sheet_mm[1] / 10.0)   # J/cm²
    vol = sheet_mm[0] / 10.0 * sheet_mm[1] / 10.0 * sheet_mm[1] / 10.0  # cm³
    N_OH = number_density(x_OH, T, P_atm)
    fJ = rot_population(J, T)
    N_level = N_OH * fJ
    Fs = f_sat(lam)
    f_exc = 0.5 * saturation_fraction(F, Fs)              # 2준위 포화 모형의 들뜬 비율
    linear_photons_per_mol = SIGMA_PEAK * F / eph         # 약-여기 한계의 흡수 광자/분자
    if phi is None:
        comp = {'N2': 0.72, 'H2O': 0.18, 'CO2': 0.10}
        phi, _ = quantum_yield(comp, T, P_atm)
    n_em = N_level * vol * f_exc * phi
    omega = math.pi / (4.0 * fnum ** 2)
    frac = omega / (4.0 * math.pi)
    n_el = n_em * frac * tau_opt * qe
    return dict(F_mJ=F * 1e3, vol_cm3=vol, N_OH=N_OH, fJ=fJ, N_level=N_level,
                f_exc=f_exc, lin_ph_per_mol=linear_photons_per_mol, phi=phi,
                n_em=n_em, frac=frac, n_el=n_el, n_px=n_px,
                el_per_px=n_el / n_px, n_ph=n_ph)


# ---------------------------------------------------------------- 7. GUM
def gum(rss):
    """rss: list of (이름, 상대표준불확도 %, 민감도계수, 기여 %) → 합성 %."""
    items = []
    s = 0.0
    for name, u, ci in rss:
        contrib = ci * u
        items.append((name, u, ci, contrib, contrib ** 2))
        s += contrib ** 2
    uc = math.sqrt(s)
    return items, uc


# ---------------------------------------------------------------- CSV
def write_csvs(outdir):
    os.makedirs(outdir, exist_ok=True)

    # (1) 2선 온도계
    dE = two_line()
    with open(os.path.join(outdir, 'plif_two_line.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['T_K', 'E_level1_K', 'E_level2_K', 'deltaE_K', 'R_rel', 'sensitivity_perK', 'sensitivity_pct_perK', 'dT_for_1pct_K'])
        for T in [300, 500, 800, 1000, 1200, 1500, 1800, 2000, 2200, 2500, 2800, 3000]:
            w.writerow([T, round(oh_level_E_K(3.5), 1), round(oh_level_E_K(11.5), 1), round(dE, 1),
                        round(ratio_R(T, dE), 5), round(sensitivity(dE, T), 6),
                        round(sensitivity(dE, T) * 100, 4), round(dT_for_ratio_noise(dE, T, 0.01), 2)])

    # (2) 소광·양자수율
    comps = {
        'N2_1atm_300K': ({'N2': 1.0}, 300.0),
        'air_1atm_300K': ({'N2': 0.79, 'O2': 0.21}, 300.0),
        'CH4_air_flame_2000K': ({'N2': 0.72, 'H2O': 0.18, 'CO2': 0.10}, 2000.0),
        'H2_air_flame_2400K': ({'N2': 0.70, 'H2O': 0.30}, 2400.0),
        'CH4_air_flame_H2O_rich': ({'N2': 0.65, 'H2O': 0.25, 'CO2': 0.10}, 2000.0),
    }
    with open(os.path.join(outdir, 'plif_quenching.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['case', 'T_K', 'P_atm', 'quench_rate_per_s', 'quantum_yield', 'tau_eff_ns', 'phi_rel_1atm_flame'])
        base = quantum_yield(comps['CH4_air_flame_2000K'][0], 2000.0, 1.0)[0]
        for name, (comp, T) in comps.items():
            for P in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0]:
                phi, q = quantum_yield(comp, T, P)
                w.writerow([name, T, P, '%.3e' % q, '%.5f' % phi, round(tau_eff(comp, T, P) * 1e9, 2), round(phi / base, 3)])

    # (3) 포화 곡선
    Fs = f_sat()
    with open(os.path.join(outdir, 'plif_saturation.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['fluence_mJ_per_cm2', 'F_over_Fsat', 'S_fraction_of_saturated', 'S_over_linear_estimate'])
        for Fm in [0.05, 0.1, 0.2, 0.5, 1.0, 1.4, 2.0, 3.0, 5.0, 7.0, 10.0, 13.6, 20.0, 30.0, 50.0]:
            F = Fm * 1e-3
            fr = saturation_fraction(F, Fs)
            w.writerow([Fm, round(F / Fs, 3), round(fr, 4), round(fr / (F / Fs + 1e-12), 4)])

    # (4) GUM 불확도 예산 (농도 N 반환 — 신호 S ∝ N·σ·Φ·F_gate ... 상대 % 예산)
    budget = [
        ('레이저 펄스 에너지 요동 (샷 모니터 보정 후)', 0.8, 1.0),
        ('시트 프로파일 보정 잔차', 1.2, 1.0),
        ('소광(양자수율 모형) 불확도', 3.0, 1.0),
        ('흡수(Beer–Lambert) 보정 잔차', 0.8, 1.0),
        ('포화도(LIPF) 모형 오차', 1.5, 1.0),
        ('검출기 플랫필드·선형성', 1.0, 1.0),
        ('게이트 배경 잔차', 0.5, 1.0),
        ('샷 노이즈 (400×400 px, 150 e⁻/px)', 1.5, 1.0),
        ('온도 의존 볼츠만 인자 (T 2000±30 K)', 1.0, 1.0),
    ]
    items, uc = gum(budget)
    with open(os.path.join(outdir, 'plif_uncertainty_budget.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['component', 'relative_std_pct', 'sensitivity', 'contribution_pct', 'variance_pct2'])
        for name, u, ci, contrib, var in items:
            w.writerow([name, u, ci, round(contrib, 3), round(var, 4)])
        w.writerow(['combined_uc', '', '', round(uc, 3), round(uc ** 2, 4)])
        w.writerow(['expanded_U_k2', '', '', round(2 * uc, 3), ''])


# ---------------------------------------------------------------- main
def main():
    outdir = OUT
    if '--csv' in sys.argv:
        outdir = sys.argv[sys.argv.index('--csv') + 1]
    write_csvs(outdir)

    nu, eph, eev = photon_energy()
    print('== 광자 ==')
    print('  λ = %.2f nm, ν0 = %.4e Hz, hν = %.4e J = %.3f eV, ν̃0 = %.1f cm^-1' % (LAM_OH * 1e9, nu, eph, eev, 1e7 / (LAM_OH * 1e9)))
    for T in (300, 1000, 2000, 2500):
        print('  Δν_D(OH, %d K) = %.3f GHz = %.4f cm^-1' % (T, doppler_fwhm(nu, T, M_OH) / 1e9, doppler_fwhm_cm(1e7 / (LAM_OH * 1e9), T)))
    print('  레이저 선폭 0.4 cm^-1 = %.2f GHz' % (0.4 * 29.9792458))

    print('== 포화 ==')
    Fs = f_sat()
    E = 3e-3
    A_sheet = 5.5 * 0.04  # cm²
    F = E / A_sheet
    print('  F_sat = %.2f mJ/cm² · 시트 55×0.4 mm 에 3 mJ → F = %.2f mJ/cm² · F/F_sat = %.1f · S/S∞ = %.3f' % (
        Fs * 1e3, F * 1e3, F / Fs, saturation_fraction(F, Fs)))
    print('  약-여기 한계 흡수 광자/분자 = σF/hν = %.2f (포화 모형 들뜸 비율 %.3f)' % (SIGMA_PEAK * F / photon_energy()[1], 0.5 * saturation_fraction(F, Fs)))

    print('== 소광(Stern–Volmer) ==')
    for name, comp, T, P in [
        ('N2 1 atm 300 K', {'N2': 1.0}, 300.0, 1.0),
        ('air 1 atm 300 K', {'N2': 0.79, 'O2': 0.21}, 300.0, 1.0),
        ('CH4/air flame 2000 K 1 atm', {'N2': 0.72, 'H2O': 0.18, 'CO2': 0.10}, 2000.0, 1.0),
        ('CH4/air flame 2000 K 5 atm', {'N2': 0.72, 'H2O': 0.18, 'CO2': 0.10}, 2000.0, 5.0),
        ('CH4/air flame 2000 K 10 atm', {'N2': 0.72, 'H2O': 0.18, 'CO2': 0.10}, 2000.0, 10.0),
        ('H2/air flame 2400 K 1 atm', {'N2': 0.70, 'H2O': 0.30}, 2400.0, 1.0),
    ]:
        phi, q = quantum_yield(comp, T, P)
        print('  %-28s q = %.3e s^-1, Φ = %.5f, τ_eff = %.1f ns' % (name, q, phi, tau_eff(comp, T, P) * 1e9))

    print('== OH 회전 준위·2선 온도계 ==')
    for J in (0.5, 1.5, 3.5, 5.5, 7.5, 9.5, 11.5, 13.5):
        print('  J″=%4.1f  E″=%6.0f K  x(1000K)=%.4f  x(2000K)=%.4f' % (
            J, oh_level_E_K(J), rot_population(J, 1000), rot_population(J, 2000)))
    dE = two_line()
    print('  ΔE(J=3.5→11.5) = %.0f K' % dE)
    for T in (1000, 1500, 2000, 2500):
        print('  T=%d K: R=%.4f, σ_T=%.4f %%/K, 1 %% 잡음 → δT=%.1f K' % (
            T, ratio_R(T, dE), sensitivity(dE, T) * 100, dT_for_ratio_noise(dE, T, 0.01)))
    for pair, d in [('ΔE=1500 K', 1500), ('ΔE=3480 K', 3480), ('ΔE=5000 K', 5000)]:
        print('  %s @2000K: σ_T = %.4f %%/K, 1%% → %.1f K' % (pair, sensitivity(d, 2000) * 100, dT_for_ratio_noise(d, 2000)))

    print('== 흡수(Beer–Lambert) ==')
    for P, x, T, L, J in [(1.0, 0.001, 2000.0, 2.0, 7.5), (1.0, 0.003, 2000.0, 2.0, 7.5),
                          (1.0, 0.003, 2000.0, 5.0, 7.5), (10.0, 0.003, 2000.0, 2.0, 7.5),
                          (1.0, 0.003, 1500.0, 2.0, 7.5)]:
        N = number_density(x, T, P) * rot_population(J, T)
        tau = tau_absorption(N, L)
        print('  P=%4.1f atm, x_OH=%.3f, T=%4.0f K, L=%3.0f cm, J″=%.1f: N_J=%.3e cm^-3, τ=%.4f, 투과 %.2f %%, 보정 %.2f %%' % (
            P, x, T, L, J, N, tau, math.exp(-tau) * 100, (1 / math.exp(-tau) - 1) * 100))

    print('== 신호 예산(광전자) ==')
    sb = signal_budget()
    for k, v in sb.items():
        if isinstance(v, float):
            print('  %-12s %.4g' % (k, v))
    print('  → 시트 전체 %.3e e⁻, 화소당 %.1f e⁻ (400×400 가정)' % (sb['n_el'], sb['el_per_px']))

    print('== GUM 불확도 ==')
    budget = [
        ('레이저 펄스 에너지 요동', 0.8, 1.0), ('시트 프로파일 보정 잔차', 1.2, 1.0),
        ('소광(양자수율 모형)', 3.0, 1.0), ('흡수(Beer–Lambert) 보정 잔차', 0.8, 1.0),
        ('포화도(LIPF) 모형 오차', 1.5, 1.0), ('검출기 플랫필드·선형성', 1.0, 1.0),
        ('게이트 배경 잔차', 0.5, 1.0), ('샷 노이즈', 1.5, 1.0),
        ('온도 의존 볼츠만 인자', 1.0, 1.0),
    ]
    items, uc = gum(budget)
    for name, u, ci, contrib, var in items:
        print('  %-28s u=%4.1f %%  기여 %5.2f %%' % (name, u, contrib))
    print('  u_c = %.2f %%, U(k=2) = %.2f %%' % (uc, 2 * uc))
    print('CSV →', outdir)


if __name__ == '__main__':
    main()
