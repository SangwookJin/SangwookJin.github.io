# -*- coding: utf-8 -*-
"""별책 2 · 04 IR 열화상 (적외선 열화상 · 고온계) — 자체 계산 모듈.

표준 라이브러리만으로 동작한다(그림을 그릴 때만 matplotlib 사용).
  · planck_L(), planck_exitance()          플랑크 흑체 복사(분광 복사휘도·방출량)
  · wien_peak_um(), stefan_exitance()      빈 변위·스테판–볼츠만
  · band_fraction(), band_radiance()       光谱带 적분 몫과 대역 복사휘도
  · T_from_radiance(), apparent_T()        복사휘도 → 온도(역플랑크), 겉보기 온도
  · displayed_T()                           방사율 오설정·반사 온도 오류 시 표시 온도
  · two_color_ratio(), T_from_ratio()      2색(비율) 고온계 비와 온도
  · netd_to_temp_noise()                   NETD → 다른 온도에서의 온도 잡음
  · ifov_fov(), spot_size()                IFOV·FOV·스폿 크기·D:S
  · atm_transmittance()                    간이 LOWTRAN 대기 투과율(건조·표준 조건)
  · heat_flux_duhamel()                    1차원 비정상 열전도 열유속 역산(듀아멜)
  · gum_budget()                           GUM 불확도 예산
  · hand_examples()                        손계산 예제 5문항의 값
  · write_csv()                            CSV 3종 출력

상수(2019 SI): h = 6.62607015e-34 J·s, c = 2.99792458e8 m/s, k_B = 1.380649e-23 J/K
  → c2 = hc/k_B = 1.438776877e-2 m·K, c1L = 2hc² = 1.191042972e-16 W·m²/sr
  → σ = 2π⁵k_B⁴/(15h³c²) = 5.670374419e-8 W/(m²·K⁴)
"""
import csv
import math
import os

H = 6.62607015e-34
C = 2.99792458e8
KB = 1.380649e-23
C2 = H * C / KB                    # 1.438776877e-2 m·K (제2 복사상수)
C1L = 2 * H * C ** 2               # 1.191042972e-16 W·m²/sr (제1 복사상수, 휘도 기준)
SIGMA = 2 * math.pi ** 5 * KB ** 4 / (15 * H ** 3 * C ** 2)   # 5.670374419e-8 W/(m²·K⁴)
WIEN_B = 2897.771955               # µm·K (2.897771955e-3 m·K)


# --------------------------------------------------------------------------- #
# 흑체 복사
# --------------------------------------------------------------------------- #
def planck_L(lam_um, T):
    """분광 복사휘도 L_λ(T) [W/(m²·sr·µm)] (파장 lam_um [µm], 온도 T [K])."""
    lam = lam_um * 1e-6
    x = C2 / (lam * T)
    if x > 700:
        return 0.0
    return C1L / (lam ** 5 * math.expm1(x)) * 1e-6


def planck_exitance(lam_um, T):
    """분광 방출량 M_λ(T) = π·L_λ [W/(m²·µm)] (흑체 반구 방출)."""
    return math.pi * planck_L(lam_um, T)


def wien_peak_um(T):
    """빈 변위 법칙 — 최대 방출 파장 [µm]."""
    return WIEN_B / T


def stefan_exitance(T):
    """흑체 전대역 방출량 [W/m²]."""
    return SIGMA * T ** 4


def band_radiance(lam1_um, lam2_um, T, n=400):
    """대역 복사휘도 ∫L_λ dλ [W/(m²·sr)] — 사다리꼴 적분."""
    if n % 2:
        n += 1
    h = (lam2_um - lam1_um) / n
    s = planck_L(lam1_um, T) + planck_L(lam2_um, T)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * planck_L(lam1_um + i * h, T)
    return s * h / 3.0


def band_fraction(lam1_um, lam2_um, T):
    """흑체 복사 중 [lam1, lam2] 대역이 차지하는 몫 (0~1)."""
    return band_radiance(lam1_um, lam2_um, T) / (SIGMA * T ** 4 / math.pi)


def T_from_radiance(L_band, lam1_um, lam2_um, lo=100.0, hi=6000.0):
    """대역 복사휘도 [W/(m²·sr)] → 온도 [K] (단조 증가 이분법)."""
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if band_radiance(lam1_um, lam2_um, mid) < L_band:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def apparent_T(eps, T_obj_C, T_refl_C, tau=1.0, T_atm_C=20.0, band=(8.0, 14.0)):
    """회색 표면·대기 1층 모델의 겉보기 흑체 온도 [°C].
    L_meas = τ·ε·L(T_obj) + τ·(1−ε)·L(T_refl) + (1−τ)·L(T_atm)."""
    To, Tr, Ta = T_obj_C + 273.15, T_refl_C + 273.15, T_atm_C + 273.15
    Lb = lambda T: band_radiance(band[0], band[1], T)
    L = tau * eps * Lb(To) + tau * (1 - eps) * Lb(Tr) + (1 - tau) * Lb(Ta)
    return T_from_radiance(L, band[0], band[1]) - 273.15


def displayed_T(eps_set, eps_true, T_obj_C, T_refl_set=20.0, T_refl_true=20.0,
                tau_set=1.0, tau_true=1.0, T_atm_C=20.0, band=(8.0, 14.0)):
    """카메라 설정(ε_set·T_refl_set·τ_set)으로 실제 장면(ε_true·T_refl_true·τ_true)을
    볼 때 화면에 표시되는 온도 [°C].
    실제 장면: L_meas = τ·ε_true·L(T_obj) + τ·(1−ε_true)·L(T_refl_true) + (1−τ)·L(T_atm).
    카메라 모델: L_meas = τ_set·ε_set·L(T_disp) + τ_set·(1−ε_set)·L(T_refl_set) + (1−τ_set)·L(T_atm)."""
    To = T_obj_C + 273.15
    Trt, Trs, Ta = T_refl_true + 273.15, T_refl_set + 273.15, T_atm_C + 273.15
    Lb = lambda T: band_radiance(band[0], band[1], T)
    Lm = tau_true * eps_true * Lb(To) + tau_true * (1 - eps_true) * Lb(Trt) + (1 - tau_true) * Lb(Ta)
    Ld = (Lm - tau_set * (1 - eps_set) * Lb(Trs) - (1 - tau_set) * Lb(Ta)) / (tau_set * eps_set)
    if Ld <= 0:
        return float('nan')
    return T_from_radiance(Ld, band[0], band[1]) - 273.15


# --------------------------------------------------------------------------- #
# 2색(비율) 고온계
# --------------------------------------------------------------------------- #
TWO_BANDS = ((1.35, 1.58), (1.62, 1.80))   # µm, InGaAs 2색 열화상(Schwarzkopf 2023)의 대역


def two_color_ratio(T, bands=TWO_BANDS):
    """두 대역의 복사휘도 비 R(T) = L_band1(T) / L_band2(T) (ε1 = ε2 가정)."""
    L1 = band_radiance(bands[0][0], bands[0][1], T)
    L2 = band_radiance(bands[1][0], bands[1][1], T)
    return L1 / L2


def T_from_ratio(R, bands=TWO_BANDS, lo=400.0, hi=6000.0):
    """비 R → 온도 [K] (이분법). R은 온도에 따라 증가."""
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if two_color_ratio(mid, bands) < R:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ratio_temperature_error(T_true, eps_ratio=0.95, bands=TWO_BANDS):
    """ε1/ε2 ≠ 1일 때 2색 고온계가 읽는 온도와 오차 [K].
    ε1/ε2 < 1이면 R_meas = (ε1/ε2)·R(T)가 작아져 온도를 낮게 읽는다."""
    R = two_color_ratio(T_true, bands) * eps_ratio
    return T_from_ratio(R, bands) - T_true


# --------------------------------------------------------------------------- #
# 성능 지표
# --------------------------------------------------------------------------- #
def netd_to_temp_noise(T_K, netd_K=0.04, T_cal_K=300.0, band=(8.0, 14.0)):
    """NETD(40 mK @ 300 K)를 복사휘도 잡음으로 바꿔 다른 온도에서의 온도 잡음 [K]로.
    σ_L = NETD · dL/dT|_{T_cal} 을 일정한 복사휘도 잡음으로 보고 ΔT(T) = σ_L / (dL/dT|_T)."""
    def dLdT(T, d=0.05):
        return (band_radiance(band[0], band[1], T + d) - band_radiance(band[0], band[1], T - d)) / (2 * d)
    return netd_K * dLdT(T_cal_K) / dLdT(T_K)


def ifov_fov(pitch_um, f_mm, nx=640, ny=512):
    """IFOV [mrad], FOV [°] (nx × ny 픽셀, pitch [µm], 초점거리 f [mm])."""
    ifov = pitch_um / f_mm                   # mrad  (pitch [µm] / f [mm] = mrad)
    fov_x = 2 * math.degrees(math.atan(nx * pitch_um * 1e-3 / (2 * f_mm)))
    fov_y = 2 * math.degrees(math.atan(ny * pitch_um * 1e-3 / (2 * f_mm)))
    return ifov, (fov_x, fov_y)


def spot_size(ifov_mrad, dist_m):
    """IFOV [mrad]와 거리 [m]에서 1픽셀이 덮는 폭 [mm]."""
    return ifov_mrad * 1e-3 * dist_m * 1000.0


# --------------------------------------------------------------------------- #
# 대기 투과율 (Minkina·Dudzik 간이 모델, JSSS 5, 17, 2016)
# --------------------------------------------------------------------------- #
ATM_COEF = {'SW': (0.393, 0.00049), 'LW': (0.008, 0.0)}   # 2~5 µm / 8~12 µm, 15 °C·RH 50 %


def atm_transmittance(d_m, band='LW', d_cal=1.0):
    """τ_atm(d) = exp[−α(√d − √d_cal) − β(d − d_cal)]."""
    a, b = ATM_COEF[band]
    return math.exp(-a * (math.sqrt(d_m) - math.sqrt(d_cal)) - b * (d_m - d_cal))


# --------------------------------------------------------------------------- #
# 1차원 비정상 열전도 — 표면 열유속 역산(듀아멜 적분)
# --------------------------------------------------------------------------- #
def heat_flux_duhamel(t, T, beta):
    """q''(t_n) = (2β/√π)·Σ [(T_i − T_{i−1})/(√(t_n−t_{i−1}) + √(t_n−t_i))] [W/m²].
    Cook–Felderman / 카파운티스 근사식. beta = √(ρ c k) [W·s^1/2/(m²·K)]."""
    q = [0.0] * len(t)
    for n in range(1, len(t)):
        s = 0.0
        for i in range(1, n + 1):
            s += (T[i] - T[i - 1]) / (math.sqrt(t[n] - t[i - 1]) + math.sqrt(max(t[n] - t[i], 1e-12)))
        q[n] = 2 * beta / math.sqrt(math.pi) * s
    return q


# --------------------------------------------------------------------------- #
# GUM 불확도 예산
# --------------------------------------------------------------------------- #
def gum_budget(eps=0.85, u_eps=0.02, T_obj_C=500.0, T_refl_C=25.0, u_Trefl=3.0,
               tau=0.99, u_tau=0.005, u_cal=1.5, u_netd=0.05, u_drift=0.5,
               band=(8.0, 14.0)):
    """복사 온도 측정 한 점의 GUM 예산. 입력 표준불확도는 모두 k=1 기준의 절대값.
    민감계수는 「측정된 복사휘도 L_meas는 그대로 두고」 카메라 설정이 틀렸을 때
    표시 온도가 얼마나 흔들리는가로 수치 미분한다."""
    def disp(eps_set=eps, Tr_set=T_refl_C, tau_set=tau):
        return displayed_T(eps_set, eps, T_obj_C, T_refl_set=Tr_set, T_refl_true=T_refl_C,
                           tau_set=tau_set, tau_true=tau, band=band)
    d = 1e-4
    c_eps = (disp(eps_set=eps + d) - T_obj_C) / d
    dT = 0.05
    c_tr = (disp(Tr_set=T_refl_C + dT) - T_obj_C) / dT
    dt = 1e-5
    c_tau = (disp(tau_set=tau + dt) - T_obj_C) / dt
    comps = [
        ('방사율 ε', '—', c_eps, u_eps, abs(c_eps) * u_eps),
        ('반사 겉보기 온도 T_refl', '°C', c_tr, u_Trefl, abs(c_tr) * u_Trefl),
        ('대기 투과율 τ', '—', c_tau, u_tau, abs(c_tau) * u_tau),
        ('교정(흑체로·SiTF)', '°C', 1.0, u_cal, u_cal),
        ('NETD(시간 잡음)', '°C', 1.0, u_netd, u_netd),
        ('드리프트·안정도', '°C', 1.0, u_drift, u_drift),
    ]
    uc = math.sqrt(sum(c[4] ** 2 for c in comps))
    return {'T_indicated': T_obj_C, 'comps': comps, 'uc': uc, 'U': 2 * uc,
            'sensitivity': {'eps': c_eps, 'Trefl': c_tr, 'tau': c_tau}}


# --------------------------------------------------------------------------- #
# 손계산 예제 5문항
# --------------------------------------------------------------------------- #
def hand_examples():
    ex = {}
    # 예제 1 — 플랑크·빈·대역 몫 (T = 1000 K)
    T = 1000.0
    ex['ex1'] = {
        'T_K': T, 'lam_peak_um': wien_peak_um(T),
        'M_total_kW_m2': stefan_exitance(T) / 1e3,
        'f_3_5': band_fraction(3, 5, T), 'f_8_14': band_fraction(8, 14, T),
        'f_0_5': band_fraction(0.1, 5, T),
        'L_4um': planck_L(4.0, T), 'L_10um': planck_L(10.0, T),
    }
    # 예제 2 — 강판 500 °C, ε_true 0.70, 카메라 설정 ε 0.90, T_refl 25 °C
    ex['ex2'] = {
        'T_true': 500.0, 'eps_true': 0.70, 'eps_set': 0.90, 'T_refl': 25.0,
        'T_disp': displayed_T(0.90, 0.70, 500.0, T_refl_set=25.0, T_refl_true=25.0),
        'T_app_eps1': apparent_T(0.70, 500.0, 25.0),
    }
    ex['ex2']['err'] = ex['ex2']['T_disp'] - 500.0
    # 예제 3 — 2색 고온계: 1200 K, λ 대역 1.35~1.58 / 1.62~1.80 µm, ε1/ε2 = 0.95
    ex['ex3'] = {
        'T_true_K': 1200.0, 'ratio': two_color_ratio(1200.0),
        'T_read_K': T_from_ratio(two_color_ratio(1200.0)),
        'T_epsratio_K': T_from_ratio(two_color_ratio(1200.0) * 0.95),
        'err_epsratio_K': ratio_temperature_error(1200.0, 0.95),
        'err_epsratio2_K': ratio_temperature_error(1200.0, 1.05),
    }
    # 예제 4 — IFOV·FOV·스폿·NETD (640×512, 12 µm, f 25 mm, 거리 5 m)
    ifov, fov = ifov_fov(12.0, 25.0, 640, 512)
    ex['ex4'] = {
        'ifov_mrad': ifov, 'fov_x': fov[0], 'fov_y': fov[1],
        'spot_5m_mm': spot_size(ifov, 5.0), 'spot_1m_mm': spot_size(ifov, 1.0),
        'DS_ratio': 1000.0 / ifov,
        'noise_300K': netd_to_temp_noise(300.0, 0.04),
        'noise_800K': netd_to_temp_noise(800.0, 0.04),
        'noise_1200K': netd_to_temp_noise(1200.0, 0.04),
    }
    # 예제 5 — GUM 예산
    ex['ex5'] = gum_budget()
    return ex


# --------------------------------------------------------------------------- #
# CSV 출력
# --------------------------------------------------------------------------- #
def write_csv(outdir):
    os.makedirs(outdir, exist_ok=True)
    rows = []
    for T in list(range(200, 1001, 50)) + list(range(1100, 3001, 100)):
        rows.append([T, round(wien_peak_um(T), 3), round(stefan_exitance(T), 1),
                     round(band_fraction(3, 5, T), 5), round(band_fraction(8, 14, T), 5),
                     round(band_radiance(3, 5, T), 5), round(band_radiance(8, 14, T), 5)])
    with open(os.path.join(outdir, 'ir_blackbody_band_fraction.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['T_K', 'lambda_peak_um', 'M_total_W_per_m2', 'fraction_3_5um', 'fraction_8_14um',
                    'L_band_3_5um_W_per_m2_sr', 'L_band_8_14um_W_per_m2_sr'])
        w.writerows(rows)

    rows = []
    for T in (100, 200, 300, 500, 800):
        for eps in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
            Td = displayed_T(1.0, eps, T, T_refl_set=25.0, T_refl_true=25.0)
            rows.append([T, eps, 25.0, round(apparent_T(eps, T, 25.0), 3), round(Td, 3), round(Td - T, 3)])
    for eps in (0.1, 0.2, 0.5, 0.9):
        for trefl in (10, 20, 30, 50, 80, 150):
            Td = displayed_T(eps, eps, 500, T_refl_set=20.0, T_refl_true=trefl)
            rows.append([500, eps, trefl, round(apparent_T(eps, 500, trefl), 3), round(Td, 3), round(Td - 500, 3)])
    with open(os.path.join(outdir, 'ir_emissivity_reflected_error.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['T_true_C', 'eps_true', 'T_refl_true_C', 'T_apparent_eps1_C',
                    'T_displayed_eps_set_eps_true_C', 'error_C'])
        w.writerows(rows)

    rows = []
    for T in (450, 600, 800, 1000, 1200, 1500, 2000):
        rows.append([T, round(two_color_ratio(T), 5), round(T_from_ratio(two_color_ratio(T)), 3),
                     round(ratio_temperature_error(T, 0.95), 3), round(ratio_temperature_error(T, 0.90), 3),
                     round(ratio_temperature_error(T, 1.05), 3)])
    with open(os.path.join(outdir, 'ir_two_color_ratio.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['T_true_K', 'ratio_L1350_1580_over_L1620_1800', 'T_from_ratio_K',
                    'err_K_epsratio_0.95', 'err_K_epsratio_0.90', 'err_K_epsratio_1.05'])
        w.writerows(rows)

    rows = []
    for name, pitch, f, nx, ny in [('320x240 / 17um / f12', 17, 12, 320, 240),
                                   ('640x512 / 12um / f25', 12, 25, 640, 512),
                                   ('640x480 / 17um / f50', 17, 50, 640, 480),
                                   ('1280x1024 / 10um / f50', 10, 50, 1280, 1024),
                                   ('320x256 / 30um / f100', 30, 100, 320, 256)]:
        ifov, fov = ifov_fov(pitch, f, nx, ny)
        rows.append([name, pitch, f, nx, ny, round(ifov, 3), round(fov[0], 2), round(fov[1], 2),
                     round(spot_size(ifov, 1.0), 3), round(spot_size(ifov, 5.0), 2),
                     round(1000.0 / ifov, 1)])
    with open(os.path.join(outdir, 'ir_camera_ifov_fov.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['camera', 'pitch_um', 'focal_mm', 'nx', 'ny', 'IFOV_mrad', 'FOV_x_deg', 'FOV_y_deg',
                    'spot_1m_mm', 'spot_5m_mm', 'distance_to_spot_ratio'])
        w.writerows(rows)
    return ['ir_blackbody_band_fraction.csv', 'ir_emissivity_reflected_error.csv',
            'ir_two_color_ratio.csv', 'ir_camera_ifov_fov.csv']


if __name__ == '__main__':
    ex = hand_examples()
    for k, v in ex.items():
        print('==', k)
        for kk, vv in v.items():
            if kk == 'comps':
                for c in vv:
                    print('   %-24s u=%s → %s %s' % (c[0], c[3], round(c[4], 3), c[1]))
            elif kk == 'sensitivity':
                print('  ', kk, {a: round(b, 1) for a, b in vv.items()})
            else:
                print('  ', kk, vv)
    print(write_csv('/workspace/tmp-meas-ch04-pdf/assets/downloads'))
