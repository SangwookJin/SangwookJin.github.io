# -*- coding: utf-8 -*-
"""별책 2 · 05 열유속 (Heat Flux) — 자체 계산 모듈.

표준 라이브러리만으로 동작한다(그림을 그릴 때만 matplotlib 사용).
  · MATERIALS                              대표 재료 열물성 (k, ρ, c, α, β)
  · effusivity(), alpha_of()               열활동도 β = √(ρck), 열확산 α = k/(ρc)
  · semi_inf_dT(), semi_inf_time()         반무한 고체 계단 열유속 응답 ΔT(t) ↔ t
  · duhamel_integral(), cook_felderman()   1D 열유속 역산 (듀아멜 적분 · Cook–Felderman 이산식)
  · forward_temp()                         주어진 q(t)에서 반무한 표면 온도 이력 T(t) (수치 합성)
  · slug_heat_flux(), thin_skin_flux()     열량계 q'' = ρcL dT/dt
  · gardon_dT_center(), gardon_tau()       가든 게이지 중심 온도 상승·시정수
  · gardon_sensitivity()                   가든 게이지 감도 [V/(W/m²)]
  · sb_sensitivity()                       슈미트-보엘터 열전퇴 감도
  · harmonic_dT_amp()                      주기 열유속 표면 온도 진폭 (ΔT = q/(β√ω))
  · q_conv(), q_rad()                      대류·복사 열유속
  · blackbody_flux()                       흑체 캐비티 교정 열유속 (형상계수)
  · gum_budget()                           GUM 불확도 예산 (상대 %)
  · hand_examples()                        손계산 예제 5문항의 값
  · write_csv()                            CSV 3종 출력
"""
import csv
import math
import os
import random

SIGMA = 5.670374419e-8          # 스테판–볼츠만 상수 [W/(m²·K⁴)]
PI = math.pi

# --------------------------------------------------------------------------- #
# 재료 물성 (상온 대표 문헌값; k [W/(m·K)], rho [kg/m³], c [J/(kg·K)])
# --------------------------------------------------------------------------- #
MATERIALS = {
    '스테인리스 304': {'k': 16.2, 'rho': 7900.0, 'c': 500.0},
    '알루미늄 6061': {'k': 167.0, 'rho': 2700.0, 'c': 896.0},
    '구리 (OFHC)': {'k': 398.0, 'rho': 8960.0, 'c': 385.0},
    '티타늄 Ti-6Al-4V': {'k': 6.7, 'rho': 4430.0, 'c': 560.0},
    '콘스탄탄': {'k': 21.17, 'rho': 8920.0, 'c': 393.1},      # Zhang 2020 Table 1
    '크로멜': {'k': 19.25, 'rho': 8730.0, 'c': 447.5},         # Zhang 2020 Table 1
    '석영 (용융 SiO₂)': {'k': 1.38, 'rho': 2200.0, 'c': 740.0},
    '보로실리케이트 유리': {'k': 1.14, 'rho': 2230.0, 'c': 830.0},
    '마코르 (Macor)': {'k': 1.46, 'rho': 2520.0, 'c': 1000.0},
    '폴리이미드 (Kapton)': {'k': 0.12, 'rho': 1420.0, 'c': 1090.0},
    '물 (20 °C)': {'k': 0.60, 'rho': 998.0, 'c': 4182.0},
    '공기 (300 K)': {'k': 0.0262, 'rho': 1.177, 'c': 1006.0},
}


def alpha_of(k, rho, c):
    """열확산계수 α = k/(ρc) [m²/s]."""
    return k / (rho * c)


def effusivity(k, rho, c):
    """열활동도 β = √(ρck) [W·s^½/(m²·K)]."""
    return math.sqrt(rho * c * k)


def mat_beta(name):
    m = MATERIALS[name]
    return effusivity(m['k'], m['rho'], m['c'])


def mat_alpha(name):
    m = MATERIALS[name]
    return alpha_of(m['k'], m['rho'], m['c'])


# --------------------------------------------------------------------------- #
# 반무한 고체 — 계단 열유속
# --------------------------------------------------------------------------- #
def semi_inf_dT(q, beta, t):
    """q [W/m²] 계단 열유속을 받은 반무한 고체 표면의 ΔT(t) [K]: 2q√t/(β√π)."""
    return 2.0 * q * math.sqrt(t) / (beta * math.sqrt(PI))


def semi_inf_time(dT, q, beta):
    """ΔT에 도달하는 시간 t [s] (계단 열유속)."""
    return (dT * beta * math.sqrt(PI) / (2.0 * q)) ** 2


def semi_inf_flux(dT, beta, t):
    """한 순간의 ΔT(t)에서 역산한 계단 열유속 q [W/m²]."""
    return beta * dT * math.sqrt(PI) / (2.0 * math.sqrt(t))


# --------------------------------------------------------------------------- #
# 듀아멜 적분 · Cook–Felderman
# --------------------------------------------------------------------------- #
def duhamel_integral(T, t, beta):
    """T(t) 이력에서 q(t) [W/m²] — 후방 차분(Riemann) 듀아멜 적분.
    q(t_n) = β/√π ∫0^t (dT/dτ)/√(t−τ) dτ 를 구간별 선형 T로 해석 적분."""
    n = len(T)
    q = [0.0] * n
    c = beta / math.sqrt(PI)
    for k in range(1, n):
        s = 0.0
        for i in range(1, k + 1):
            slope = (T[i] - T[i - 1]) / (t[i] - t[i - 1])
            # ∫_{t_{i-1}}^{t_i} dτ/√(t_k−τ) = 2(√(t_k−t_{i-1}) − √(t_k−t_i))
            s += slope * 2.0 * (math.sqrt(t[k] - t[i - 1]) - math.sqrt(t[k] - t[i]))
        q[k] = c * s
    return q


def cook_felderman(T, t, beta):
    """Cook–Felderman 이산 역산: q_n = 2β/√π Σ (T_i − T_{i−1})/(√(t_n−t_{i−1}) + √(t_n−t_i))."""
    n = len(T)
    q = [0.0] * n
    c = 2.0 * beta / math.sqrt(PI)
    for k in range(1, n):
        s = 0.0
        for i in range(1, k + 1):
            s += (T[i] - T[i - 1]) / (math.sqrt(t[k] - t[i - 1]) + math.sqrt(t[k] - t[i]))
        q[k] = c * s
    return q


def forward_temp(q, t, beta, n_sub=1):
    """q(t) [W/m²] (배열) → 반무한 표면 온도 T(t) [K] (구간 일정 q의 해석 합).
    T(t_n) = (1/(β√π)) Σ_i q_i · 2(√(t_n−t_{i−1}) − √(t_n−t_i))  (구간 i에서 q 일정)."""
    n = len(q)
    T = [0.0] * n
    c = 2.0 / (beta * math.sqrt(PI))
    for k in range(1, n):
        # q_i는 구간 (t_{i-1}, t_i] 에서 일정
        s = 0.0
        for i in range(1, k + 1):
            s += q[i - 1] * (math.sqrt(t[k] - t[i - 1]) - math.sqrt(t[k] - t[i]))
        T[k] = c * s
    return T


# --------------------------------------------------------------------------- #
# 열량계 (슬러그 · 박막 스킨)
# --------------------------------------------------------------------------- #
def slug_heat_flux(rho, c, L, dTdt):
    """슬러그/박막 스킨 열량계 q'' = ρcL dT/dt [W/m²]."""
    return rho * c * L * dTdt


def slug_temp_rise(q, rho, c, L, t):
    """열손실 없는 슬러그 온도 상승 ΔT(t) = q t/(ρcL) [K]."""
    return q * t / (rho * c * L)


def slug_loss_temp(q, rho, c, L, h_loss, t):
    """뒤·옆면 열손실 h_loss [W/(m²K)]를 넣은 슬러그 온도: (q/h)(1−e^{−t/τ}), τ=ρcL/h."""
    if h_loss <= 0:
        return slug_temp_rise(q, rho, c, L, t)
    tau = rho * c * L / h_loss
    return (q / h_loss) * (1.0 - math.exp(-t / tau))


# --------------------------------------------------------------------------- #
# 가든 게이지 (원형 호일)
# --------------------------------------------------------------------------- #
def gardon_dT_center(q, R, t, k):
    """가든 게이지 정상 중심 온도 상승 ΔT_c = q R²/(4 k t) [K] (R 호일 반지름, t 두께)."""
    return q * R * R / (4.0 * k * t)


def gardon_tau(rho, c, R, k):
    """가든 게이지 시정수 τ = R²/(α j₀₁²) = 0.1729 ρcR²/k [s] (j₀₁ = 2.4048)."""
    j01 = 2.4048255577
    alpha = k / (rho * c)
    return R * R / (alpha * j01 * j01)


def gardon_sensitivity(S_seebeck, R, t, k):
    """감도 S_g = S·R²/(4 k t) [V/(W/m²)] (S: 구리–콘스탄탄 제벡계수 ~41 µV/K)."""
    return S_seebeck * R * R / (4.0 * k * t)


# --------------------------------------------------------------------------- #
# 슈미트-보엘터 (열전퇴)
# --------------------------------------------------------------------------- #
def sb_sensitivity(N, S_seebeck, L, k_eff):
    """열전퇴 감도 S_g = N·S·L/k_eff [V/(W/m²)] (N쌍, 두께 L의 열저항층, k_eff)."""
    return N * S_seebeck * L / k_eff


def schmidt_boelter_flux(k_eff, L, dT):
    """q'' = (k_eff/L)·ΔT [W/m²]."""
    return k_eff * dT / L


# --------------------------------------------------------------------------- #
# 주기(사인) 열유속 · TSP/IR
# --------------------------------------------------------------------------- #
def harmonic_dT_amp(q_amp, beta, f):
    """사인 열유속 q_amp [W/m²], 주파수 f [Hz]일 때 표면 온도 진폭 [K]: q/(β√(2πf))."""
    return q_amp / (beta * math.sqrt(2.0 * PI * f))


# --------------------------------------------------------------------------- #
# 방사 · 대류 · 흑체 교정
# --------------------------------------------------------------------------- #
def q_conv(h, T_r, T_w):
    """대류 열유속 h(T_r − T_w) [W/m²]."""
    return h * (T_r - T_w)


def q_rad(eps, T_w, T_sur):
    """복사 열유속 εσ(T_w⁴ − T_sur⁴) [W/m²] (T_sur: 주변·반사 온도)."""
    return eps * SIGMA * (T_w ** 4 - T_sur ** 4)


def blackbody_flux(T_bb, T_0, eps_bb=0.99, F=1.0):
    """흑체 캐비티가 시편에 주는 복사 열유속 [W/m²]: F·ε_bb·σ(T_bb⁴ − T_0⁴)."""
    return F * eps_bb * SIGMA * (T_bb ** 4 - T_0 ** 4)


# --------------------------------------------------------------------------- #
# GUM 불확도 예산 (상대 표준불확도 %, 제곱합)
# --------------------------------------------------------------------------- #
def gum_budget(comps=None):
    """comps: [(이름, 기호, 상대표준불확도 %, 구분)] → u_c, U(k=2) [%] 와 기여."""
    if comps is None:
        # Li 2023 (Electronics 12 3582) Table 1 — 가든 게이지 교정의 불확도 성분
        comps = [
            ('가든 게이지 교정(제조사 감도)', 'S_g', 1.5, 'A'),
            ('선형 맞춤 편차', 'lin', 1.853, 'A'),
            ('복사원 불균일·시간 안정도', 'BB', 0.25, 'B'),
            ('위치 정렬', 'pos', 0.4, 'B'),
            ('흑체 도료(방사율)', 'ε', 2.105, 'B'),
            ('취득 장비', 'DAQ', 0.001, 'A'),
        ]
    tot = 0.0
    rows = []
    for name, sym, u, typ in comps:
        tot += u * u
        rows.append((name, sym, u, typ))
    uc = math.sqrt(tot)
    return {'comps': rows, 'uc': uc, 'U': 2.0 * uc}


# --------------------------------------------------------------------------- #
# 손계산 예제 5문항
# --------------------------------------------------------------------------- #
def hand_examples():
    ex = {}
    # 예제 1 — 반무한 고체: 스테인리스 304 (β=8000), q = 500 kW/m²
    b_ss = mat_beta('스테인리스 304')
    b_qz = mat_beta('석영 (용융 SiO₂)')
    q1 = 5.0e5
    ex['ex1'] = {
        'beta_ss': b_ss, 'beta_sq': b_qz, 'q': q1,
        'dT_ss_05ms': semi_inf_dT(q1, b_ss, 0.5e-3),
        'dT_ss_1ms': semi_inf_dT(q1, b_ss, 1e-3),
        'dT_ss_10ms': semi_inf_dT(q1, b_ss, 10e-3),
        'dT_qz_1ms': semi_inf_dT(q1, b_qz, 1e-3),
        'Fo_ss_10ms_L10mm': mat_alpha('스테인리스 304') * 10e-3 / (10e-3) ** 2,
    }
    # 예제 2 — 가든 게이지: R = 1.0 mm, t = 25 µm, 콘스탄탄 호일, S_Cu-Con = 41 µV/K
    m = MATERIALS['콘스탄탄']
    R, t = 1.0e-3, 25e-6
    S = 41e-6
    ex['ex2'] = {
        'R_mm': 1.0, 't_um': 25.0,
        'dT_center_500kW': gardon_dT_center(5.0e5, R, t, m['k']),
        'dT_center_1MW': gardon_dT_center(1.0e6, R, t, m['k']),
        'tau_ms': gardon_tau(m['rho'], m['c'], R, m['k']) * 1e3,
        'sens_mV_per_kW': gardon_sensitivity(S, R, t, m['k']) * 1e6,  # mV/(kW/m²)
        'V_500kW_mV': gardon_sensitivity(S, R, t, m['k']) * 5.0e5 * 1e3,
        'tau_ms_R25': gardon_tau(m['rho'], m['c'], 2.5e-3, m['k']) * 1e3,
        't_for_300K_at_1MW_um': (1.0e6 * R * R / (4.0 * m['k'] * 300.0)) * 1e6,
    }
    # 예제 3 — 박막 스킨(스테인리스 0.2 mm) · 구리 슬러그(10 mm)
    m3 = MATERIALS['스테인리스 304']
    L_skin = 0.2e-3
    q3 = slug_heat_flux(m3['rho'], m3['c'], L_skin, 50.0)
    cu = MATERIALS['구리 (OFHC)']
    q3b = slug_heat_flux(cu['rho'], cu['c'], 10e-3, 2.5)
    ex['ex3'] = {
        'skin_q': q3, 'skin_Fo_1s': mat_alpha('스테인리스 304') * 1.0 / L_skin ** 2,
        'slug_q': q3b,
        'skin_dT_1s': q3 * 1.0 / (m3['rho'] * m3['c'] * L_skin),
        'slug_dT_10s': slug_temp_rise(q3b, cu['rho'], cu['c'], 10e-3, 10.0),
    }
    # 예제 4 — 동축 열전대(크로멜 β=8672): 충격파 풍동 1 MW/m², t = 1 ms · 50 ms
    b_cr = mat_beta('크로멜')
    a_cr = mat_alpha('크로멜')
    q4 = 1.0e6
    dT1 = semi_inf_dT(q4, b_cr, 1e-3)
    # 10 kHz 샘플링 10점(1 ms) 합성 온도 이력 → Cook–Felderman(선형 T 램프 검산)
    ts = [i * 1e-4 for i in range(1, 11)]
    Ts = [semi_inf_dT(q4, b_cr, ti) for ti in ts]
    rampt = [i * 1e-5 for i in range(0, 101)]
    rampT = [1000.0 * x for x in rampt]
    cf_ramp = cook_felderman(rampT, rampt, b_cr)[-1]
    ex['ex4'] = {
        'beta_cr': b_cr, 'dT_1ms': dT1, 'dT_50ms': semi_inf_dT(q4, b_cr, 50e-3),
        'q_from_dT_1ms': semi_inf_flux(dT1, b_cr, 1e-3),
        'Fo_1ms_d1mm': a_cr * 1e-3 / (1e-3) ** 2,
        'Fo_50ms': a_cr * 50e-3 / (1e-3) ** 2,
        'Fo_100ms': a_cr * 100e-3 / (1e-3) ** 2,
        'T_last_10kHz': Ts[-1],
        'ramp_q_1ms': 2.0 * b_cr * 1000.0 * math.sqrt(1e-3) / math.sqrt(PI),
        'CF_ramp_1ms': cf_ramp,
    }
    # 예제 5 — GUM 불확도 예산 (가든 게이지 교정)
    ex['ex5'] = gum_budget()
    return ex


# --------------------------------------------------------------------------- #
# CSV 출력
# --------------------------------------------------------------------------- #
def write_csv(outdir):
    os.makedirs(outdir, exist_ok=True)
    # 1) 재료 열물성
    rows = []
    for name, m in MATERIALS.items():
        rows.append([name, m['k'], m['rho'], m['c'],
                     '%.3e' % alpha_of(m['k'], m['rho'], m['c']),
                     round(effusivity(m['k'], m['rho'], m['c']), 1)])
    with open(os.path.join(outdir, 'hf_material_properties.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['material', 'k_W_per_mK', 'rho_kg_per_m3', 'c_J_per_kgK', 'alpha_m2_per_s', 'effusivity_beta'])
        w.writerows(rows)

    # 2) 반무한 고체 계단 응답 ΔT(t) — q = 1 MW/m²
    mats = ['스테인리스 304', '알루미늄 6061', '구리 (OFHC)', '석영 (용융 SiO₂)', '폴리이미드 (Kapton)']
    ts = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0]
    rows = []
    for name in mats:
        b = mat_beta(name)
        for t in ts:
            rows.append([name, '%.0e' % t, round(semi_inf_dT(1.0e6, b, t), 4)])
    with open(os.path.join(outdir, 'hf_semi_infinite_step.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['material', 't_s', 'dT_K_at_1MW_per_m2'])
        w.writerows(rows)

    # 3) 가든 게이지 설계표 — 콘스탄탄 호일, S = 41 µV/K
    m = MATERIALS['콘스탄탄']
    rows = []
    for D_mm in (1.0, 2.0, 3.0, 5.0):
        R = D_mm * 0.5e-3
        for t_um in (10.0, 25.0, 50.0):
            t = t_um * 1e-6
            rows.append([D_mm, t_um,
                         round(gardon_dT_center(1.0e6, R, t, m['k']), 1),
                         round(gardon_tau(m['rho'], m['c'], R, m['k']) * 1e3, 1),
                         round(gardon_sensitivity(41e-6, R, t, m['k']) * 1e6, 4),
                         round(4.0 * m['k'] * t * 300.0 / (R * R) / 1e3, 1)])
    with open(os.path.join(outdir, 'hf_gardon_design.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['chamber_diameter_2R_mm', 'foil_thickness_um', 'dT_center_K_at_1MW_per_m2',
                    'time_constant_tau_ms', 'sensitivity_mV_per_kW_per_m2', 'q_at_dT400K_kW_per_m2'])
        w.writerows(rows)
    return ['hf_material_properties.csv', 'hf_semi_infinite_step.csv', 'hf_gardon_design.csv']


if __name__ == '__main__':
    ex = hand_examples()
    for k, v in ex.items():
        print('==', k)
        if k == 'ex5':
            for c in v['comps']:
                print('   ', c)
            print('    u_c = %.3f %%   U(k=2) = %.3f %%' % (v['uc'], v['U']))
        else:
            for kk, vv in v.items():
                print('   %-26s %s' % (kk, round(vv, 5) if isinstance(vv, float) else vv))
    print(write_csv('/workspace/tmp-meas-ch05-pdf/assets/downloads'))
