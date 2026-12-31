# -*- coding: utf-8 -*-
"""별책 2 · 03 열전대 · RTD — 재현용 계산 스크립트 (Python 3 · 표준 라이브러리만)

이 파일 하나로 이 장의 자체 계산 그림 8장(own1~own8)과 손계산 예제 5문항의 숫자,
CSV 3종(thermocouple_its90_table.csv · thermocouple_cjc_error.csv · rtd_pt100_cvd.csv)이
모두 재현된다. 입력값·가정은 각 함수 머리말에 적었다.

데이터 출처
  · 열전대 기준 함수(기전력 EMF, mV): NIST ITS-90 Thermocouple Database(SRD 60, NIST Monograph 175)
    — Types B, E, J, K, N, R, S, T의 구간별 다항식 계수(공개·미국 정부 간행물). Type K의 0~1372 °C
    구간에는 가우스 항 a0·exp[a1(t−a2)²]가 더해진다.
  · 허용차: IEC 60584-1:2013(열전대), IEC 60751:2022(Pt100·Pt1000)의 공표 식.
  · Pt100 캘렌다–반 뒤센 계수: A = 3.9083e-3, B = −5.775e-7, C = −4.183e-12 (IEC 60751).

단위 약속
  · 온도 t [°C], 기전력 [mV], 제벡계수 [µV/K], 저항 [Ω], 전류 [mA], 전력 [mW], 시정수 [s].
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------------------
# 1. NIST ITS-90 기준 함수 — 타입별 구간 (t_min, t_max, [c0, c1, ...], exp)
#    E(t) = sum c_i * t^i  [mV],  K의 0 °C 이상은 + a0*exp(a1*(t-a2)^2)
# ---------------------------------------------------------------------------
COEFF = {
    'B': [
        (0.0, 630.615, [0,-0.00024650818346,5.9040421171e-06,-1.3257931636e-09,1.5668291901e-12,-1.694452924e-15,6.2990347094e-19]),
        (630.615, 1820.0, [-3.8938168621,0.02857174747,-8.4885104785e-05,1.5785280164e-07,-1.6835344864e-10,1.1109794013e-13,-4.4515431033e-17,9.8975640821e-21,-9.3791330289e-25]),
    ],
    'E': [
        (-270.0, 0.0, [0,0.058665508708,4.5410977124e-05,-7.7998048686e-07,-2.5800160843e-08,-5.9452583057e-10,-9.3214058667e-12,-1.0287605534e-13,-8.0370123621e-16,-4.3979497391e-18,-1.6414776355e-20,-3.9673619516e-23,-5.5827328721e-26,-3.4657842013e-29]),
        (0.0, 1000.0, [0,0.05866550871,4.5032275582e-05,2.8908407212e-08,-3.3056896652e-10,6.502440327e-13,-1.9197495504e-16,-1.2536600497e-18,2.1489217569e-21,-1.4388041782e-24,3.5960899481e-28]),
    ],
    'J': [
        (-210.0, 760.0, [0,0.050381187815,3.047583693e-05,-8.568106572e-08,1.3228195295e-10,-1.7052958337e-13,2.0948090697e-16,-1.2538395336e-19,1.5631725697e-23]),
        (760.0, 1200.0, [296.45625681,-1.4976127786,0.0031787103924,-3.1847686701e-06,1.5720819004e-09,-3.0691369056e-13]),
    ],
    'K': [
        (-270.0, 0.0, [0,0.039450128025,2.3622373598e-05,-3.2858906784e-07,-4.9904828777e-09,-6.7509059173e-11,-5.7410327428e-13,-3.1088872894e-15,-1.0451609365e-17,-1.9889266878e-20,-1.6322697486e-23]),
        (0.0, 1372.0, [-0.017600413686,0.038921204975,1.8558770032e-05,-9.9457592874e-08,3.1840945719e-10,-5.6072844889e-13,5.6075059059e-16,-3.2020720003e-19,9.7151147152e-23,-1.2104721275e-26], (0.1185976, -0.0001183432, 126.9686)),
    ],
    'N': [
        (-270.0, 0.0, [0,0.026159105962,1.0957484228e-05,-9.3841111554e-08,-4.6412039759e-11,-2.6303357716e-12,-2.2653438003e-14,-7.6089300791e-17,-9.3419667835e-20]),
        (0.0, 1300.0, [0,0.025929394601,1.571014188e-05,4.3825627237e-08,-2.5261169794e-10,6.4311819339e-13,-1.0063471519e-15,9.9745338992e-19,-6.0863245607e-22,2.0849229339e-25,-3.0682196151e-29]),
    ],
    'R': [
        (-50.0, 1064.18, [0,0.00528961729765,1.39166589782e-05,-2.38855693017e-08,3.56916001063e-11,-4.62347666298e-14,5.00777441034e-17,-3.73105886191e-20,1.57716482367e-23,-2.81038625251e-27]),
        (1064.18, 1664.5, [2.95157925316,-0.00252061251332,1.59564501865e-05,-7.64085947576e-09,2.05305291024e-12,-2.93359668173e-16]),
        (1664.5, 1768.1, [152.232118209,-0.268819888545,0.000171280280471,-3.45895706453e-08,-9.34633971046e-15]),
    ],
    'S': [
        (-50.0, 1064.18, [0,0.00540313308631,1.2593428974e-05,-2.32477968689e-08,3.22028823036e-11,-3.31465196389e-14,2.55744251786e-17,-1.25068871393e-20,2.71443176145e-24]),
        (1064.18, 1664.5, [1.32900444085,0.00334509311344,6.54805192818e-06,-1.64856259209e-09,1.29989605174e-14]),
        (1664.5, 1768.1, [146.628232636,-0.258430516752,0.000163693574641,-3.30439046987e-08,-9.43223690612e-15]),
    ],
    'T': [
        (-270.0, 0.0, [0,0.038748106364,4.4194434347e-05,1.1844323105e-07,2.0032973554e-08,9.0138019559e-10,2.2651156593e-11,3.6071154205e-13,3.8493939883e-15,2.8213521925e-17,1.4251594779e-19,4.8768662286e-22,1.079553927e-24,1.3945027062e-27,7.9795153927e-31]),
        (0.0, 400.0, [0,0.038748106364,3.329222788e-05,2.0618243404e-07,-2.1882256846e-09,1.0996880928e-11,-3.0815758772e-14,4.547913529e-17,-2.7512901673e-20]),
    ],}

TYPE_NAMES = {
    'K': 'K형 (크로멜 + / 알루멜 −)',
    'J': 'J형 (철 + / 콘스탄탄 −)',
    'T': 'T형 (구리 + / 콘스탄탄 −)',
    'E': 'E형 (크로멜 + / 콘스탄탄 −)',
    'N': 'N형 (니크로실 + / 니실 −)',
    'S': 'S형 (Pt-10%Rh + / Pt −)',
    'R': 'R형 (Pt-13%Rh + / Pt −)',
    'B': 'B형 (Pt-30%Rh + / Pt-6%Rh −)',
}
TYPE_RANGE = {'K': (-270, 1372), 'J': (-210, 1200), 'T': (-270, 400), 'E': (-270, 1000),
              'N': (-270, 1300), 'S': (-50, 1768), 'R': (-50, 1768), 'B': (0, 1820)}
# IEC 60584-1:2013 허용차 — (구간 상한 °C, 고정항 °C, 비례항, 구간 하한) 목록
TOL_60584 = {
    'K': {'1': [(-40, 375, 1.5, 0.004), (375, 1000, 0.0, 0.004)],
          '2': [(-40, 333, 2.5, 0.0075), (333, 1200, 0.0, 0.0075)]},
    'J': {'1': [(-40, 375, 1.5, 0.004), (375, 750, 0.0, 0.004)],
          '2': [(-40, 333, 2.5, 0.0075), (333, 750, 0.0, 0.0075)]},
    'T': {'1': [(-40, 125, 0.5, 0.004), (125, 350, 0.0, 0.004)],
          '2': [(-40, 133, 1.0, 0.0075), (133, 350, 0.0, 0.0075)]},
    'E': {'1': [(-40, 375, 1.5, 0.004), (375, 800, 0.0, 0.004)],
          '2': [(-40, 333, 2.5, 0.0075), (333, 900, 0.0, 0.0075)]},
    'N': {'1': [(-40, 375, 1.5, 0.004), (375, 1000, 0.0, 0.004)],
          '2': [(-40, 333, 2.5, 0.0075), (333, 1200, 0.0, 0.0075)]},
    'S': {'1': [(0, 1100, 1.0, 0.0), (1100, 1600, 1.0, 0.003)],
          '2': [(0, 600, 1.5, 0.0), (600, 1600, 0.0, 0.0025)]},
    'R': {'1': [(0, 1100, 1.0, 0.0), (1100, 1600, 1.0, 0.003)],
          '2': [(0, 600, 1.5, 0.0), (600, 1600, 0.0, 0.0025)]},
    'B': {'2': [(600, 1700, 0.0, 0.0025)],
          '3': [(600, 1700, 4.0, 0.005)]},
}
# IEC 60751:2022 — Pt100/Pt1000 허용차 (°C) = ±(a + b·|t|), (wire 유효 범위, film 유효 범위)
RTD_TOL = {
    'AA': (0.10, 0.0017, (-50, 250), (0, 150)),
    'A':  (0.15, 0.0020, (-100, 450), (-30, 300)),
    'B':  (0.30, 0.0050, (-196, 600), (-50, 500)),
    'C':  (0.60, 0.0100, (-196, 600), (-50, 600)),
}
CVD_A, CVD_B, CVD_C = 3.9083e-3, -5.775e-7, -4.183e-12


# ---------------------------------------------------------------------------
# 2. 열전대 — 기준 함수와 역함수
# ---------------------------------------------------------------------------
def _poly(coeffs, t):
    s = 0.0
    for c in reversed(coeffs):
        s = s * t + c
    return s


def emf_mV(tp, t):
    """ITS-90 기준 함수: 0 °C 냉접점에서 온도 t [°C]의 열전대 기전력 [mV]."""
    for r in COEFF[tp]:
        if t < r[0] or t > r[1]:
            continue
        e = _poly(r[2], t)
        if len(r) > 3:
            a0, a1, a2 = r[3]
            e += a0 * math.exp(a1 * (t - a2) ** 2)
        return e
    raise ValueError(f'{tp}형: t = {t} °C가 기준 함수 범위 밖')


def seebeck_uV_per_K(tp, t, dt=0.25):
    """미소 감도 S(t) = dE/dt [µV/K] — 중심차분(구간 끝에서는 한쪽 차분)."""
    lo, hi = TYPE_RANGE[tp]
    t1, t2 = max(lo, t - dt), min(hi, t + dt)
    return (emf_mV(tp, t2) - emf_mV(tp, t1)) / (t2 - t1) * 1000.0


def temp_from_emf(tp, mv):
    """역함수 — 기전력 [mV] → 온도 [°C]. 단조 구간에서 이분법(오차 < 1e-6 °C)."""
    lo, hi = TYPE_RANGE[tp]
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if emf_mV(tp, mid) < mv:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def cold_junction_emf(tp, t_meas, t_cj):
    """측정 접합 t_meas, 냉접점 t_cj일 때 계측기가 읽는 기전력 [mV] = E(t_meas) − E(t_cj)."""
    return emf_mV(tp, t_meas) - emf_mV(tp, t_cj)


def tc_temperature(tp, mv_measured, t_cj=0.0):
    """CJC 합성(식 2): E(t,0) = E(t,t_cj) + E(t_cj,0) → 역함수."""
    return temp_from_emf(tp, mv_measured + emf_mV(tp, t_cj))


def cjc_ignored_error(tp, t_hot, t_cj):
    """냉접점 보상을 무시했을 때의 읽음 오차 [°C] = (오인 판독 − 참값). 음수면 낮게 읽는다."""
    mv = cold_junction_emf(tp, t_hot, t_cj)
    apparent = temp_from_emf(tp, mv)
    return apparent - t_hot


def tolerance_60584(tp, t, cls='1'):
    """IEC 60584-1 허용차 [°C] — 고정항과 비례항 중 큰 값."""
    for lo, hi, fixed, coef in TOL_60584[tp][cls]:
        if lo <= t <= hi:
            return max(fixed, coef * abs(t))
    return None


# ---------------------------------------------------------------------------
# 3. RTD — 캘렌다–반 뒤센, 2/3/4선, 자기발열
# ---------------------------------------------------------------------------
def rtd_R(t, R0=100.0):
    """캘렌다–반 뒤센(IEC 60751): R(t) [Ω]."""
    if t >= 0:
        return R0 * (1 + CVD_A * t + CVD_B * t * t)
    return R0 * (1 + CVD_A * t + CVD_B * t * t + CVD_C * (t - 100.0) * t ** 3)


def rtd_T(R, R0=100.0):
    """역함수 R → t [°C] (이분법)."""
    lo, hi = -200.0, 850.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if rtd_R(mid, R0) < R:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def rtd_sensitivity(t, R0=100.0, dt=0.05):
    """감도 dR/dt [Ω/K]."""
    return (rtd_R(t + dt, R0) - rtd_R(t - dt, R0)) / (2 * dt)


def rtd_linear_alpha(R0=100.0):
    """공칭 온도계수 α = (R100 − R0)/(100·R0) [1/K]."""
    return (rtd_R(100.0, R0) - R0) / (100.0 * R0)


def rtd_lead_error_2wire(t_true, R_lead, R0=100.0):
    """2선식: 도선 저항 R_lead(한 가닥) ×2가 더해져 온도를 어떻게 읽는가 (읽음 − 참값) [°C]."""
    R_meas = rtd_R(t_true, R0) + 2.0 * R_lead
    return rtd_T(R_meas, R0) - t_true


def rtd_lead_error_3wire(t_true, r1, r2, r3, R0=100.0):
    """3선식의 불평형 잔차: R_meas = R(T) + r1 − r2 (r3는 전압 측정 가지).
    r1 = r2면 리드 저항이 완전히 지워진다."""
    return rtd_T(rtd_R(t_true, R0) + (r1 - r2), R0) - t_true


def rtd_self_heating(sh_coef_C_per_mW, I_mA, R_ohm):
    """자기발열 ΔT [°C] = S·I²R. S = 자기발열계수 [°C/mW], I [mA], R [Ω] → I²R [mW]."""
    return sh_coef_C_per_mW * (I_mA ** 2) * R_ohm / 1000.0


# ---------------------------------------------------------------------------
# 4. 동적 응답 · 오차 — 1차계, 회복계수, 복사 오차, 동축 열유속
# ---------------------------------------------------------------------------
def tau_sphere(rho, cp, d, h):
    """구 접합의 시정수 τ = ρ·c·V/(h·A) = ρ·c·d/(6h) [s]."""
    return rho * cp * d / (6.0 * h)


def step_response(t, tau, dT):
    """계단 입력에 대한 1차계 응답 T(t) − T0 = ΔT(1 − e^{−t/τ})."""
    return dT * (1.0 - math.exp(-t / tau))


def h_ransz_marshall(d, k, Re, Pr):
    """구 주위 대류 열전달계수 h [W/(m²·K)] — Nu = 2 + 0.6·Re^0.5·Pr^(1/3), h = Nu·k/d."""
    Nu = 2.0 + 0.6 * math.sqrt(Re) * Pr ** (1.0 / 3.0)
    return Nu * k / d


def recovery_temperature(T_static, M, gamma, r):
    """초음속 유동의 접합 온도 T_j = T_s·[1 + r·(γ−1)/2·M²] [K]."""
    return T_static * (1.0 + r * (gamma - 1.0) / 2.0 * M * M)


def recovery_error(T_static, M, gamma, r):
    """총온도 T0와의 차이 T_j − T0 [K] (음수 = 낮게 읽음)."""
    T0 = T_static * (1.0 + (gamma - 1.0) / 2.0 * M * M)
    return recovery_temperature(T_static, M, gamma, r) - T0


def radiation_error(T_j, T_wall, eps, h):
    """복사–대류 정상 오차 T_g − T_j = ε·σ·(T_j⁴ − T_wall⁴)/h [K] (T_j·T_wall [K])."""
    sigma = 5.670374419e-8
    return eps * sigma * (T_j ** 4 - T_wall ** 4) / h


def coaxial_heat_flux(t, T, beta):
    """동축 열전대 표면온도 T(t) [K] → 열유속 q(t) [W/m²] (Cook–Felderman 적분).
    q(t) = β/√π · ∫0^t (dT/dτ)/√(t−τ) dτ,  β = √(ρ·c·k) [W·s^0.5/(m²·K)]."""
    n = len(t)
    q = [0.0] * n
    for i in range(1, n):
        s = 0.0
        for j in range(1, i + 1):
            dT = (T[j] - T[j - 1]) / (t[j] - t[j - 1])
            s += dT * (math.sqrt(t[i] - t[j - 1]) - math.sqrt(t[i] - t[j]))
        q[i] = beta / math.sqrt(math.pi) * 2.0 * s
    return q


def correlation_uncertainty(a, b, rho=0.0):
    """두 불확도 성분의 상관을 반영한 합: sqrt(a² + b² + 2·rho·a·b)."""
    return math.sqrt(a * a + b * b + 2.0 * rho * a * b)


def gum_budget(contribs, k=2.0):
    """GUM 합성·확장 불확도. contribs: [(이름, u_i °C, 분포계수 c_i)] → (u_c, U, 표)."""
    rows = []
    for name, u, c in contribs:
        rows.append((name, u, c, c * u, (c * u) ** 2))
    uc = math.sqrt(sum(r[4] for r in rows))
    return uc, k * uc, rows


# ---------------------------------------------------------------------------
# 5. 손계산 예제 5문항 — 본문 숫자와 1:1
# ---------------------------------------------------------------------------
def hand_examples():
    ex = {}
    # 예제 1 — K형, 냉접점 25 °C, 읽은 전압 20.000 mV
    t_cj = 25.0
    mv = 20.000
    e_cj = emf_mV('K', t_cj)
    t_hot = tc_temperature('K', mv, t_cj)
    apparent = temp_from_emf('K', mv)
    ex['ex1'] = dict(t_cj=t_cj, mv=mv, E_cj_mV=e_cj, E_total_mV=mv + e_cj,
                     T_hot=t_hot, T_if_ignored=apparent, error_if_ignored=apparent - t_hot)
    # 예제 2 — T형·J형 200 °C 출력과 감도(평균·미분)
    ex['ex2'] = dict(
        T=200.0,
        E_T=emf_mV('T', 200.0), E_J=emf_mV('J', 200.0),
        S_T_avg=emf_mV('T', 200.0) / 200.0 * 1000, S_J_avg=emf_mV('J', 200.0) / 200.0 * 1000,
        S_T_100=seebeck_uV_per_K('T', 100.0), S_J_100=seebeck_uV_per_K('J', 100.0),
        S_K_100=seebeck_uV_per_K('K', 100.0), S_E_100=seebeck_uV_per_K('E', 100.0))
    # 예제 3 — Pt100 2·3·4선, 리드 저항 0.5 Ω (100 °C)
    ex['ex3'] = dict(
        R100=rtd_R(100.0), dRdT_100=rtd_sensitivity(100.0),
        R_lead=0.5, err2=rtd_lead_error_2wire(100.0, 0.5),
        err3=rtd_lead_error_3wire(100.0, 0.50, 0.55, 0.50),
        err2_pt1000=rtd_lead_error_2wire(100.0, 0.5, R0=1000.0),
        alpha=rtd_linear_alpha())
    # 예제 4 — 초음속 총온도 오차(Mach 4, T_s 250 K)와 복사 오차(1000 K·벽 800 K)
    ex['ex4'] = dict(
        M=4.0, Ts=250.0, gamma=1.4,
        T0=recovery_temperature(250.0, 4.0, 1.4, 1.0),
        Tj_068=recovery_temperature(250.0, 4.0, 1.4, 0.68),
        Tj_090=recovery_temperature(250.0, 4.0, 1.4, 0.90),
        err_068=recovery_error(250.0, 4.0, 1.4, 0.68),
        err_090=recovery_error(250.0, 4.0, 1.4, 0.90),
        dT_rad_040=radiation_error(1000.0, 800.0, 0.40, 250.0),
        dT_rad_020=radiation_error(1000.0, 800.0, 0.20, 250.0),
        dT_rad_h500=radiation_error(1000.0, 800.0, 0.40, 500.0))
    # 예제 5 — GUM: K형 500 °C (교정 전 Class 1 허용차 vs 교정 후)
    #   허용차 ±2.0 °C(0.4 %×500) → 직사각형 u = 2.0/√3
    tol = tolerance_60584('K', 500.0, '1')
    u_tol = tol / math.sqrt(3.0)
    comps_before = [
        ('소선 허용차(Class 1 ±2.0 °C, 직사각형)', u_tol, 1.0),
        ('CJC 센서 정확도 ±0.5 °C', 0.5 / math.sqrt(3.0), 1.0),
        ('CJC 열적 기울기 0.2 °C', 0.2 / math.sqrt(3.0), 1.0),
        ('ADC 전압 오프셋 10 µV', 10.0 / seebeck_uV_per_K('K', 500.0), 1.0),
        ('선형화 잔차 ±0.05 °C', 0.05 / math.sqrt(3.0), 1.0),
        ('소선 열화(연 0.5 °C)', 0.5 / math.sqrt(3.0), 1.0),
        ('잡음(100표본 평균) 0.1 °C', 0.1 / math.sqrt(6.0), 1.0),
    ]
    uc_b, U_b, rows_b = gum_budget(comps_before)
    comps_after = [
        ('개별 교정 불확도 0.3 °C (k=2 → 0.15)', 0.3 / 2.0, 1.0),
        ('CJC 센서 정확도 ±0.5 °C', 0.5 / math.sqrt(3.0), 1.0),
        ('CJC 열적 기울기 0.2 °C', 0.2 / math.sqrt(3.0), 1.0),
        ('ADC 전압 오프셋 10 µV', 10.0 / seebeck_uV_per_K('K', 500.0), 1.0),
        ('선형화 잔차 ±0.05 °C', 0.05 / math.sqrt(3.0), 1.0),
        ('소선 열화(연 0.5 °C)', 0.5 / math.sqrt(3.0), 1.0),
        ('잡음(100표본 평균) 0.1 °C', 0.1 / math.sqrt(6.0), 1.0),
    ]
    uc_a, U_a, rows_a = gum_budget(comps_after)
    ex['ex5'] = dict(tol=tol, uc_before=uc_b, U_before=U_b, rows_before=rows_b,
                     uc_after=uc_a, U_after=U_a, rows_after=rows_a)
    return ex


# ---------------------------------------------------------------------------
# 6. CSV 3종
# ---------------------------------------------------------------------------
def write_csv(outdir=HERE):
    os.makedirs(outdir, exist_ok=True)
    # (1) ITS-90 기준 함수 표 — 타입 × 온도
    path = os.path.join(outdir, 'thermocouple_its90_table.csv')
    grid = {'K': range(-200, 1301, 10), 'J': range(-200, 1201, 10), 'T': range(-200, 401, 10),
            'E': range(-200, 1001, 10), 'N': range(-200, 1301, 10), 'S': range(0, 1701, 10),
            'R': range(0, 1701, 10), 'B': range(0, 1821, 10)}
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['Type', 'T_C', 'EMF_mV_0C', 'Seebeck_uV_per_K'])
        for tp in ['K', 'J', 'T', 'E', 'N', 'S', 'R', 'B']:
            for t in grid[tp]:
                w.writerow([tp, t, f'{emf_mV(tp, t):.4f}', f'{seebeck_uV_per_K(tp, t):.2f}'])
    # (2) 냉접점 보상 무시·오차 — T_cj 0~60 °C
    path = os.path.join(outdir, 'thermocouple_cjc_error.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['T_cj_C', 'T_hot_C'] + [f'err_{tp}_C' for tp in ['K', 'J', 'T', 'E']] +
                   [f'EMF_{tp}_mV' for tp in ['K', 'J', 'T', 'E']])
        for tcj in range(0, 61, 5):
            row = [tcj, 200]
            for tp in ['K', 'J', 'T', 'E']:
                row.append(f'{cjc_ignored_error(tp, 200.0, tcj):.3f}')
            for tp in ['K', 'J', 'T', 'E']:
                row.append(f'{cold_junction_emf(tp, 200.0, tcj):.4f}')
            w.writerow(row)
    # (3) Pt100/Pt1000 캘렌다–반 뒤센 — −200~600 °C
    path = os.path.join(outdir, 'rtd_pt100_cvd.csv')
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['T_C', 'R_Pt100_ohm', 'R_Pt1000_ohm', 'dR_dT_Pt100_ohm_per_K',
                    'dev_from_linear_C', 'err_2wire_0p5ohm_C', 'err_2wire_Pt1000_0p5ohm_C'])
        for t in range(-200, 601, 10):
            R = rtd_R(t, 100.0)
            lin = 100.0 * (1 + rtd_linear_alpha() * t)
            # 선형 근사(R0(1+αt))로 역산했을 때의 온도 오차
            dev = (lin - R) / rtd_sensitivity(t) if t != 0 else 0.0
            w.writerow([t, f'{R:.3f}', f'{rtd_R(t, 1000.0):.2f}', f'{rtd_sensitivity(t):.4f}',
                        f'{dev:.3f}', f'{rtd_lead_error_2wire(t, 0.5):.3f}',
                        f'{rtd_lead_error_2wire(t, 0.5, 1000.0):.3f}'])
    return 3


if __name__ == '__main__':
    ex = hand_examples()
    for k, v in ex.items():
        print('==', k)
        for kk, vv in v.items():
            if kk.startswith('rows'):
                for r in vv:
                    print('   ', r[0], 'u=%.3f c=%.1f -> %.3f' % (r[1], r[2], r[3]))
            elif isinstance(vv, float):
                print('   ', kk, round(vv, 4))
            else:
                print('   ', kk, vv)
    print('CSV written:', write_csv())
