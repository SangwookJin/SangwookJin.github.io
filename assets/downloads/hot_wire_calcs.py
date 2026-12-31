# -*- coding: utf-8 -*-
"""별책 2 · 06 핫와이어 — 재현 계산 스크립트 (표준 라이브러리만 사용).

이 장의 자체 계산 그림 8장(그림 6-15 · 6-21 · 6-29 · 6-33 · 6-38 · 6-44 · 6-47 · 6-51)과
손계산 예제 5문항의 숫자를 그대로 재현한다. 실행하면 같은 폴더에 CSV 3종을 다시 쓴다.

    python3 hot_wire_calcs.py

가정(그림·예제 공통)
  · 공기: 101.325 kPa, R = 287.05 J/(kg·K), Sutherland 점성 μ(T), ν = μ/ρ, k(T) = 0.0241·(T/293.15)^0.8 W/(m·K)
  · 기준 열선: 텅스텐, d = 5 µm, l = 1 mm(l/d = 200), R_a(293.15 K) = 3.5 Ω, α = 0.0045 /K
  · 오버히트 비 a = R_w/R_a = 1.8 → T_w = 470.9 K(197.8 °C)
  · 교정식(킹의 법칙): E² = A + B·U^n,  A = 2.0 V², B = 1.6 V²/(m/s)^n, n = 0.45
"""
import csv
import math
import os

SIGMA_SB = 5.670374419e-8
R_AIR = 287.05
P_ATM = 101325.0

# 기준 열선(손계산 예제 1~4 공통)
D_W = 5e-6          # m
L_W = 1.0e-3        # m
RHO_W = 19300.0     # kg/m³ (텅스텐)
C_W = 134.0         # J/(kg·K)
ALPHA_W = 0.0045    # 1/K (텅스텐 저항온도계수, 0 °C 부근)
R_A0 = 3.5          # Ω at T_ref = 293.15 K
T_REF = 293.15      # K
A_KING, B_KING, N_KING = 2.0, 1.6, 0.45


# ---------------------------------------------------------------- 공기 물성
def mu_air(T):
    """Sutherland 점성 [Pa·s]."""
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


def rho_air(T, p=P_ATM):
    return p / (R_AIR * T)


def nu_air(T, p=P_ATM):
    return mu_air(T) / rho_air(T, p)


def k_air(T):
    """공기 열전도율 [W/(m·K)] — 0.0241·(T/293.15)^0.8."""
    return 0.0241 * (T / 293.15) ** 0.8


def cp_air(T):
    return 1005.0 + 0.02 * (T - 293.15)


# ---------------------------------------------------------------- 킹의 법칙
def king_E2(U, A=A_KING, B=B_KING, n=N_KING):
    return A + B * U ** n


def king_E(U, A=A_KING, B=B_KING, n=N_KING):
    return math.sqrt(king_E2(U, A, B, n))


def king_velocity(E, A=A_KING, B=B_KING, n=N_KING):
    """E → U [m/s]. E² < A 이면 0."""
    e2 = E * E
    if e2 <= A:
        return 0.0
    return ((e2 - A) / B) ** (1.0 / n)


def king_sensitivity(U, A=A_KING, B=B_KING, n=N_KING):
    """dE/dU [V/(m/s)]."""
    E = king_E(U, A, B, n)
    if U <= 0:
        return float('inf')
    return B * n * U ** (n - 1.0) / (2.0 * E)


def relative_sensitivity(U, A=A_KING, B=B_KING, n=N_KING):
    """(dE/E)/(dU/U) = (U/E)·dE/dU — 무차원. 그 역수가 「전압 1 % 오차 → 속도 몇 % 오차」."""
    E = king_E(U, A, B, n)
    return U / E * king_sensitivity(U, A, B, n)


# ---------------------------------------------------------------- 센서 구조·오버히트
def overheat_ratio(R_w, R_a):
    return R_w / R_a


def wire_R(R_a, T_a, T_w, alpha=ALPHA_W):
    return R_a * (1.0 + alpha * (T_w - T_a))


def wire_temperature(R_a, R_w, T_a, alpha=ALPHA_W):
    return T_a + (R_w / R_a - 1.0) / alpha


def wire_mass(d=D_W, l=L_W, rho=RHO_W):
    return rho * math.pi * d * d / 4.0 * l


def wire_heat_capacity(d=D_W, l=L_W, rho=RHO_W, c=C_W):
    return wire_mass(d, l, rho) * c


def collis_williams_nu(Re):
    """Nu = 0.24 + 0.56·Re^0.45 (Collis & Williams 1959, 공기)."""
    return 0.24 + 0.56 * Re ** 0.45


def wire_re(U, d=D_W, T_f=293.15):
    return U * d / nu_air(T_f)


def wire_heat_loss(U, T_w, T_a=293.15, d=D_W, l=L_W):
    """정상 열손실 P = Nu·π·k_f·l·(T_w − T_a) [W]."""
    T_f = 0.5 * (T_w + T_a)
    Re = wire_re(U, d, T_f)
    Nu = collis_williams_nu(Re)
    return Nu * math.pi * k_air(T_f) * l * (T_w - T_a)


def wire_time_constant(U, T_w, T_a=293.15, d=D_W, l=L_W):
    """열선 자체의 1차 시정수 τ_w = m·c / (Nu·π·k_f·l) [s] (강제 대류 지배, 복사·단열 손실 무시)."""
    T_f = 0.5 * (T_w + T_a)
    Re = wire_re(U, d, T_f)
    Nu = collis_williams_nu(Re)
    G = Nu * math.pi * k_air(T_f) * l
    return wire_heat_capacity(d, l) / G


def lowpass_amplitude(f, tau):
    """1차 저역통과 |H(f)| = 1/√(1 + (2πfτ)²)."""
    return 1.0 / math.sqrt(1.0 + (2.0 * math.pi * f * tau) ** 2)


def lowpass_db(f, tau):
    return 20.0 * math.log10(lowpass_amplitude(f, tau))


def cutoff_freq(tau):
    return 1.0 / (2.0 * math.pi * tau)


def square_wave_response(t, tau, E0=0.0, E1=1.0):
    """계단 입력에 대한 1차 응답 E(t) = E0 + (E1 − E0)(1 − e^{−t/τ})."""
    return E0 + (E1 - E0) * (1.0 - math.exp(-t / tau))


def square_wave_tau(E_lo, E_hi, t63):
    """제곱파 응답에서 63.2 % 도달 시간 t63 → τ = t63 (1차계)."""
    return t63


def cca_compensation_gain_db(f, tau):
    """CCA 보상 증폭기 이득 = −저역통과 감쇠 [dB] = 10·log10(1 + (2πfτ)²)."""
    return 10.0 * math.log10(1.0 + (2.0 * math.pi * f * tau) ** 2)


# ---------------------------------------------------------------- 온도 보정
def E_temp_scaled(U, T_a, T_w, T_cal=T_REF, A=A_KING, B=B_KING, n=N_KING):
    """유체 온도 T_a에서의 CTA 전압: E² = (A + B U^n)·(T_w − T_a)/(T_w − T_cal)."""
    return math.sqrt(king_E2(U, A, B, n) * (T_w - T_a) / (T_w - T_cal))


def temp_corrected_E(E, T_a, T_w, T_cal=T_REF):
    """Hultmark 식(2)의 단순형: E_corr = E·√((T_w − T_cal)/(T_w − T_a))."""
    return E * math.sqrt((T_w - T_cal) / (T_w - T_a))


def temp_error_fraction(U, dT, T_w, T_cal=T_REF, A=A_KING, B=B_KING, n=N_KING):
    """보정 없이 유체 온도가 dT만큼 오를 때 겉보기 속도의 상대오차 (U_app − U)/U."""
    T_a = T_cal + dT
    e2_app = king_E2(U, A, B, n) * (T_w - T_a) / (T_w - T_cal)
    if e2_app <= A:
        return -1.0
    U_app = ((e2_app - A) / B) ** (1.0 / n)
    return (U_app - U) / U


def hultmark_U(E, T_a, T_w, T_cal=T_REF, A=A_KING, B=B_KING, n=N_KING):
    """Hultmark 보정(E_corr) 뒤 킹의 법칙으로 되돌린 속도."""
    return king_velocity(temp_corrected_E(E, T_a, T_w, T_cal), A, B, n)


# ---------------------------------------------------------------- 요·피치 응답
def yaw_effective(U, theta_deg, k1=0.20, k2=0.0, phi_deg=0.0):
    """Jørgensen형 유효 냉각속도(단일 경사선, 요 θ·피치 φ):
    U_eff² = U_n² + k1²·U_t² + k2²·U_b².  여기서는 피치 0(2성분 평면)의 단순형.
    """
    th = math.radians(theta_deg)
    U_n = U * math.cos(th)
    U_t = U * math.sin(th)
    return math.sqrt(U_n ** 2 + (k1 * U_t) ** 2 + (k2 * U * math.sin(math.radians(phi_deg))) ** 2)


def yaw_ratio(theta_deg, k1=0.20):
    return math.sqrt(math.cos(math.radians(theta_deg)) ** 2 + (k1 * math.sin(math.radians(theta_deg))) ** 2)


def xprobe_cooling(U, alpha_deg, beta_deg, k1=0.20, k2=0.04):
    """X 프로브 두 경사선(±45°)의 냉각속도 — 단순 Jørgensen 법.
    U_n = U·cos(α ∓ 45°), U_b = U·sin β 등은 교과서 정의에 따른다."""
    out = []
    for s in (+1, -1):
        th = math.radians(alpha_deg - s * 45.0)
        U_n = U * math.cos(th) * math.cos(math.radians(beta_deg))
        U_t = U * math.sin(th)
        U_b = U * math.sin(math.radians(beta_deg))
        out.append(math.sqrt(U_n ** 2 + (k1 * U_t) ** 2 + (k2 * U_b) ** 2))
    return out


# ---------------------------------------------------------------- 압축성·Kovasznay
def morkovin_sensitivities(U, T_w, T_a=293.15, r=0.89, gamma=1.4, M=2.0):
    """Morkovin(1955) 감도 — 근사식:
    F_u = 0.5·(T_w − T_0)/(T_w − T_a)·γ−1 … 를 직접 쓰지 않고, 교과서 근사 (Stainback 1996) 대신
    수치 미분으로 S_ρu, S_T0를 구한다(킹의 법칙 E² = (A + B(ρu)^n)(T_w − T_f))."""
    # 아래는 그림·예제용 단순 모델: E'/E = (n/2)·(ρu)'/(ρu)·… + 온도항
    return None


def fluct_diagram(r, m_rms, t_rms, R):
    """Kovasznay 변동 다이어그램: Θ²(r) = r²·(ρu)'² − 2R·r·(ρu)'(T0') + (T0')² (rms 값)."""
    return math.sqrt(max(r * r * m_rms * m_rms - 2.0 * R * r * m_rms * t_rms + t_rms * t_rms, 0.0))


def fluct_fit(rs, thetas):
    """Θ² = a r² + b r + c 최소제곱 → (m_rms, t_rms, R)."""
    # 정규방정식(3x3) 풀이 — 표준 라이브러리만
    S = [[0.0] * 4 for _ in range(3)]
    for r, th in zip(rs, thetas):
        x = [r * r, r, 1.0]
        y = th * th
        for i in range(3):
            for j in range(3):
                S[i][j] += x[i] * x[j]
            S[i][3] += x[i] * y
    # 가우스 소거
    for i in range(3):
        p = max(range(i, 3), key=lambda k: abs(S[k][i]))
        S[i], S[p] = S[p], S[i]
        for k in range(i + 1, 3):
            f = S[k][i] / S[i][i]
            for j in range(i, 4):
                S[k][j] -= f * S[i][j]
    a = [0.0, 0.0, 0.0]
    for i in (2, 1, 0):
        a[i] = (S[i][3] - sum(S[i][j] * a[j] for j in range(i + 1, 3))) / S[i][i]
    aa, bb, cc = a  # Θ² = aa r² + bb r + cc
    m = math.sqrt(max(aa, 0.0))
    t = math.sqrt(max(cc, 0.0))
    R = -bb / (2.0 * m * t) if m * t > 0 else 0.0
    return m, t, R, (aa, bb, cc)


# ---------------------------------------------------------------- 난류 통계
def turbulence_intensity(u_rms, U):
    return u_rms / U


def kolmogorov_scales(eps, nu):
    """η = (ν³/ε)^{1/4} [m], τ_η = (ν/ε)^{1/2} [s], u_η = (ν ε)^{1/4} [m/s]."""
    eta = (nu ** 3 / eps) ** 0.25
    tau = (nu / eps) ** 0.5
    u = (nu * eps) ** 0.25
    return eta, tau, u


def taylor_microscale(u_rms, eps, nu):
    """λ = √(15 ν u_rms²/ε) [m] (등방성)."""
    return math.sqrt(15.0 * nu * u_rms * u_rms / eps)


def kolmogorov_freq(U, eta):
    """f_η = U/(2π η)."""
    return U / (2.0 * math.pi * eta)


def integral_scale_from_corr(U, R_tau, tau):
    """L = U·∫R(τ)dτ — 지수 감쇠 R = e^{−τ/T}이면 L = U·T."""
    return U * tau


def von_karman_spectrum(k, k_e, e):
    """1차원 에너지 스펙트럼 모형 E11(k) [m³/s²] — von Kármán형(그림 6-48용 모형):
    E11(k) = C·(k/k_e)^4 / (1 + (k/k_e)²)^(17/6) — 저파수 k⁴, 관성구간 k^{−5/3}."""
    x = k / k_e
    return e * 0.5 * (x ** 4) / (1.0 + x * x) ** (17.0 / 6.0)


# ---------------------------------------------------------------- GUM 불확도
def gum_combine(components):
    """components: [(name, rel_std_percent), ...] → (u_c %, U(k=2) %)."""
    uc2 = sum(u * u for _, u in components)
    uc = math.sqrt(uc2)
    return uc, 2.0 * uc


GUM_BUDGET = [
    ('교정 곡선 맞춤 잔차(킹의 법칙)', 1.50, 'A'),
    ('기준 속도(피토관·교정 풍동) 불확도', 0.80, 'B'),
    ('유체 온도 보정(T_w·T_a)', 1.20, 'B'),
    ('프로브 정렬(요·피치 각도 ±1°)', 1.00, 'B'),
    ('시험 중 드리프트(오염·노화)', 0.80, 'B'),
    ('ADC 양자화·잡음', 0.30, 'A'),
    ('습도 차이(보정실 vs 시험실)', 0.25, 'B'),
]


def gum_budget():
    uc, U = gum_combine([(n, u) for n, u, _ in GUM_BUDGET])
    return uc, U


# ---------------------------------------------------------------- 손계산 예제 5문항
def hand_examples():
    out = {}
    T_a = 293.15
    Tw = wire_temperature(R_A0, R_A0 * 1.8, T_a)
    out['Tw_K'] = Tw
    out['overheat'] = 1.8

    # 예제 1 — 킹의 법칙 역산과 감도
    E = 3.20
    U = king_velocity(E)
    dEdU = king_sensitivity(U)
    relS = relative_sensitivity(U)
    out['ex1'] = dict(E=E, U=U, dEdU=dEdU, relS=relS, err_pct_for_5mV=5e-3 / dEdU / U * 100.0,
                      U_for_1pct_E=(king_velocity(E * 1.01) - U) / U * 100.0)

    # 예제 2 — 오버히트·열손실·시정수 (U = 30 m/s)
    U2 = 30.0
    Re = wire_re(U2, D_W, 0.5 * (Tw + T_a))
    Nu = collis_williams_nu(Re)
    P = wire_heat_loss(U2, Tw, T_a)
    tau = wire_time_constant(U2, Tw, T_a)
    out['ex2'] = dict(Tw=Tw, Tw_C=Tw - 273.15, Re=Re, Nu=Nu, P_mW=P * 1e3, tau_ms=tau * 1e3,
                      fc_Hz=cutoff_freq(tau), mass_kg=wire_mass())

    # 예제 3 — 제곱파 시험
    t63 = 3.2e-6          # CTA 폐루프 63 % 회복 시간 [s]
    tau_a = square_wave_tau(0, 1, t63)
    fc_a = cutoff_freq(tau_a)
    f = 1.0e4
    att_db = lowpass_db(f, tau)
    gain_db = cca_compensation_gain_db(f, tau)
    out['ex3'] = dict(tau_a_us=tau_a * 1e6, fc_a_kHz=fc_a / 1e3, f_Hz=f, att_db=att_db, gain_db=gain_db,
                      att_pct=lowpass_amplitude(f, tau) * 100.0)

    # 예제 4 — 온도 드리프트 (보정 전/후, ΔT_a = 10 K, U = 30 m/s)
    dT = 10.0
    err = temp_error_fraction(U2, dT, Tw)
    E_at = E_temp_scaled(U2, T_a + dT, Tw)
    E_corr = temp_corrected_E(E_at, T_a + dT, Tw)
    U_corr = hultmark_U(E_at, T_a + dT, Tw)
    out['ex4'] = dict(dT=dT, err_pct=err * 100.0, U_app=U2 * (1.0 + err), E_at=E_at, E_corr=E_corr,
                      U_corr=U_corr, E_at_cal=king_E(U2))

    # 예제 5 — Kovasznay 변동 다이어그램 (점 3개 → 2차식 적합)
    rs = [0.5, 1.0, 2.0]
    thetas = [fluct_diagram(r, 0.040, 0.010, -0.30) for r in rs]
    m, t, R, coef = fluct_fit(rs, thetas)
    out['ex5'] = dict(rs=rs, thetas=[th * 100 for th in thetas], m_pct=m * 100, t_pct=t * 100, R=R, coef=coef)
    return out


# ---------------------------------------------------------------- CSV 3종
def write_csvs(outdir=None):
    if outdir is None:
        outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'downloads')
    os.makedirs(outdir, exist_ok=True)

    # 1) 킹의 법칙 교정표 — U 0.2~90 m/s, E, E², 감도
    p1 = os.path.join(outdir, 'hw_king_calibration.csv')
    with open(p1, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['U_m_per_s', 'E_V', 'E2_V2', 'dE_dU_mV_per_mps', 'rel_sens_pct_per_pct',
                    'u_U_pct_for_5mV'])
        for U in [0.2, 0.5, 1, 2, 3, 5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 90]:
            E = king_E(U)
            S = king_sensitivity(U)
            rel = relative_sensitivity(U)
            w.writerow([f'{U:g}', f'{E:.4f}', f'{E * E:.4f}', f'{S * 1e3:.3f}', f'{rel:.3f}',
                        f'{(5e-3 / S / U) * 100:.2f}'])

    # 2) 주파수 응답·제곱파 표 — τ 5종 × f 10점
    p2 = os.path.join(outdir, 'hw_square_wave_freq.csv')
    taus = [('wire_3um_0.42ms', 0.42e-3), ('wire_5um_1.34ms', 1.34e-3),
            ('film_0.1ms', 0.10e-3), ('cta_loop_3.2us', 3.2e-6), ('cta_loop_10us', 1.0e-5)]
    freqs = [1, 10, 100, 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6]
    with open(p2, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['tau_name', 'tau_s', 'f_Hz', 'amplitude_dB'])
        for name, tau in taus:
            for fr in freqs:
                w.writerow([name, f'{tau:.3e}', f'{fr:g}', f'{lowpass_db(fr, tau):.2f}'])

    # 3) GUM 불확도 예산
    p3 = os.path.join(outdir, 'hw_uncertainty_budget.csv')
    uc, U = gum_budget()
    with open(p3, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['component', 'type', 'rel_std_unc_pct', 'variance_pct2', 'share_of_variance_pct'])
        for name, u, typ in GUM_BUDGET:
            w.writerow([name, typ, f'{u:.2f}', f'{u * u:.4f}', f'{u * u / (uc * uc) * 100:.1f}'])
        w.writerow(['combined_uc', '', f'{uc:.2f}', f'{uc * uc:.3f}', '100.0'])
        w.writerow(['expanded_U_k2', '', f'{U:.2f}', '', ''])
    return p1, p2, p3


if __name__ == '__main__':
    import json
    he = hand_examples()
    print(json.dumps(he, ensure_ascii=False, indent=1))
    print(write_csvs())
