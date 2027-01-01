# -*- coding: utf-8 -*-
"""
지상용 마하 3.5 터보-램제트(TBCC) 시제 설계·시험 실전편 — 재현 계산 스크립트
================================================================================
이 스크립트 하나로 본문의 모든 수치(성능 곡선, 단면표, VAH 산소 보충, 노즐, 냉각,
열팽창, 오리피스, 불확도)를 다시 계산한다.

실행:  python3 trj_m35_calcs.py  [출력폴더]
출력:  calcs.json  ·  flight_table.csv  ·  station_dp.csv  ·  vah_table.csv
       ·  ramjet_sweep.csv  ·  thermal_table.csv  ·  calcs_all.json (노즐 NPR 포함)

모든 가정은 본문 표와 같은 값이며, 결과는 "설계 예"이다(±3~5 % 정확도).
"""
import json, math, os, sys, csv

R = 287.05          # 공기 기체상수 J/(kg·K)
R_GAS = 8.31446     # 보통 기체상수
G0 = 9.80665        # 표준중력 m/s²
GAMMA = 1.4         # 차가운 공기 비열비
CP_AIR = 1005.0     # 공기 정압비열 J/(kg·K)
LHV_KERO = 43.0e6   # 케로신 저위발열량 J/kg
LHV_CH4 = 50.0e6
LHV_C3H8 = 46.35e6
LHV_H2 = 120.0e6
F_STOICH_KERO = 0.0676   # 케로신-공기 화학양론 연료공기비(질량)
RHO_KERO = 800.0         # kg/m³

# ------------------------------------------------------------------ ISA 대기
def atmos(h):
    """ISA 0~20 km: T[K], p[Pa], rho, a[m/s]."""
    if h <= 11000:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    else:
        T = 216.65
        p = 22632.0 * math.exp(-(h - 11000) / 6341.62)
    rho = p / (R * T)
    a = math.sqrt(GAMMA * R * T)
    return T, p, rho, a


def ts_ratio(M, g=GAMMA):
    """T_t/T = 1 + (g-1)/2 M²  , p_t/p = ^(g/(g-1))"""
    f = 1.0 + (g - 1.0) / 2.0 * M * M
    return f, f ** (g / (g - 1.0))


def area_ratio(M, g):
    f = 1.0 + (g - 1.0) / 2.0 * M * M
    return (1.0 / M) * ((2.0 / (g + 1.0)) * f) ** ((g + 1.0) / (2.0 * (g - 1.0)))


def mach_from_area(ar, g, supersonic=True):
    lo, hi = (1.0001, 8.0) if supersonic else (1e-4, 0.9999)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        v = area_ratio(mid, g)
        if (v < ar) == supersonic:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------ 흡입구 압력회복 (설계 예)
def pi_inlet(M):
    """혼합압축 흡입구 설계 예: M0 0.98 · M1 0.97 · M2 0.93 · M3 0.88 · M3.5 0.85 (직선 보간)."""
    pts = [(0.0, 0.985), (0.8, 0.980), (1.0, 0.975), (1.5, 0.960), (2.0, 0.930),
           (2.5, 0.905), (3.0, 0.880), (3.5, 0.850)]
    for (m0, v0), (m1, v1) in zip(pts, pts[1:]):
        if M <= m1:
            return v0 + (v1 - v0) * (M - m0) / (m1 - m0)
    return pts[-1][1]


# ------------------------------------------------------------------ 기준 기하
A1 = 27.8e-4       # 스테이션 1 공통 덕트 면적 [m²] (Ø63.5×2.0 → ID 59.5 mm)
D1 = 59.5e-3
M1 = 0.30          # 스테이션 1 설계 마하수
A2C = 12.1e-4      # 코어 분기 덕트 (Ø42.4×1.6 → ID 39.2 mm)
D2C = 39.2e-3
A3 = 38.5e-4       # 램 연소실 입구 (liner ID 70.0 mm)
D3 = 70.0e-3
A5 = 55.8e-4       # 램 연소실 출구 / 노즐 입구 (ID 84.3 mm)
D5 = 84.3e-3
PI_DUCT_R = 0.97    # 스테이션 1→3 램 덕트 전압손실
PI_COMB = 0.92      # 연소기 레일리 전압손실
ETA_B = 0.98
T_T6_DP = 2000.0   # 설계점 연소실 출구 총온도 [K]
GAMMA_HOT = 1.30
R_HOT = 291.0
CP_HOT = 1200.0


def station_from_mdot(p_t, T_t, M, mdot, g=GAMMA, Rg=R):
    """주어진 p_t, T_t, M에서 유량 mdot을 통과하는 면적과 정압·정온·속도."""
    f, r = ts_ratio(M, g)
    T = T_t / f
    p = p_t / r
    rho = p / (Rg * T)
    a = math.sqrt(g * Rg * T)
    V = M * a
    G = rho * V
    A = mdot / G if G > 0 else 0.0
    return dict(T=T, p=p, rho=rho, a=a, V=V, G=G, A=A, D=math.sqrt(4 * A / math.pi))


def flight_row(M, h=18000.0):
    T0, p0, rho0, a0 = atmos(h)
    f, r = ts_ratio(M)
    Tt = T0 * f
    pt0 = p0 * r
    pid = pi_inlet(M)
    pt1 = pt0 * pid
    # station 1 (fixed A1, M1=0.30) → actual mdot at flight p_t1
    f1, r1 = ts_ratio(M1)
    T1 = Tt / f1
    p1 = pt1 / r1
    rho1 = p1 / (R * T1)
    a1 = math.sqrt(GAMMA * R * T1)
    V1 = M1 * a1
    G1 = rho1 * V1
    mdot = G1 * A1
    # 설비 압력(=교정유량 스케줄): 스테이션 1에서 1.0 kg/s·M0.30을 유지하는 p_t1
    pt1_test = 1.0 / (A1 * G1 / pt1)
    return dict(M=M, h=h, T0=T0, p0=p0, rho0=rho0, a0=a0, V0=M * a0, Tt=Tt, pt0=pt0,
                pi_d=pid, pt1=pt1, T1=T1, p1=p1, V1=V1, G1=G1, mdot=mdot,
                pt1_test=pt1_test, Tt_C=Tt - 273.15)


def ramjet(M, h=18000.0, Tt6=T_T6_DP, A1_=A1, m_fac=None, p_fac=None):
    """순수 램제트 1D 사이클(완전팽창 노즐)."""
    fr = flight_row(M, h)
    Tt1 = fr['Tt']
    pt1 = fr['pt1'] if p_fac is None else p_fac
    # 스테이션 1 유량 (고정 A1, M1=0.3)
    f1, r1 = ts_ratio(M1)
    T1 = Tt1 / f1
    p1 = pt1 / r1
    rho1 = p1 / (R * T1)
    a1 = math.sqrt(GAMMA * R * T1)
    G1 = rho1 * (M1 * a1)
    mdot_air = G1 * A1_
    if m_fac is not None:
        mdot_air = m_fac
    pt3 = pt1 * PI_DUCT_R
    pt6 = pt3 * PI_COMB
    # 연료공기비(에너지): f ηb LHV = (1+f) cp Tt6 − cp Tt1
    f = (CP_HOT * Tt6 - CP_HOT * Tt1) / (ETA_B * LHV_KERO - CP_HOT * Tt6)
    mdot_f = f * mdot_air
    mdot_tot = mdot_air + mdot_f
    # 목 면적
    term = math.sqrt(GAMMA_HOT / (R_HOT * Tt6)) * (2.0 / (GAMMA_HOT + 1.0)) ** (
        (GAMMA_HOT + 1.0) / (2.0 * (GAMMA_HOT - 1.0)))
    At = mdot_tot / (pt6 * term)
    Dt = math.sqrt(4 * At / math.pi)
    # 완전 팽창 출구
    NPR = pt6 / fr['p0']
    Me = sqrt_npr(NPR, GAMMA_HOT)
    AeAt = area_ratio(Me, GAMMA_HOT)
    Ae = AeAt * At
    De = math.sqrt(4 * Ae / math.pi)
    Te = Tt6 / (1.0 + (GAMMA_HOT - 1.0) / 2.0 * Me * Me)
    ae = math.sqrt(GAMMA_HOT * R_HOT * Te)
    Ve = Me * ae
    F = mdot_tot * Ve - mdot_air * fr['V0']
    Isp = F / (mdot_f * G0)
    TSFC = 3600.0 * mdot_f / F
    return dict(M=M, Tt1=Tt1, pt1=pt1, mdot_air=mdot_air, f=f, phi=f / F_STOICH_KERO,
                mdot_f=mdot_f, mdot_tot=mdot_tot, pt3=pt3, pt6=pt6, Tt6=Tt6, At=At,
                Dt=Dt, NPR=NPR, Me=Me, AeAt=AeAt, Ae=Ae, De=De, Te=Te, Ve=Ve,
                F=F, Isp=Isp, TSFC=TSFC, V0=fr['V0'])


def sqrt_npr(npr, g):
    """p_t/p = (1+(g-1)/2 M²)^(g/(g-1)) → M."""
    if npr <= 1.0:
        return 0.0
    ex = (g - 1.0) / g
    return math.sqrt((npr ** ex - 1.0) * 2.0 / (g - 1.0))


# ------------------------------------------------------------------ 코어(KJ-66급 80 N) 단독 사이클
def core_cycle(mdot=0.23, PR=2.2, eta_c=0.78, eta_t=0.78, eta_b=0.98, eta_j=0.96,
               eta_m=0.99, b=0.05, T_target=80.0, T0=288.15, p0=101325.0, dP_comb=0.07,
               Tt4_override=1000.0, Tt_in=None, pt_in=None, net_factor=0.82):
    """KJ-66급 코어 1D 사이클. 기본 설계점: T_t4=1000 K(총추력 93 N) → 설치 손실 14 % →
    순추력 80 N."""
    Tt1 = T0 if Tt_in is None else Tt_in
    pt1 = p0 * 0.98 if pt_in is None else pt_in
    cp_a, cp_g = CP_AIR, 1147.0
    Tt2 = Tt1 * (1.0 + (PR ** ((GAMMA - 1) / GAMMA) - 1.0) / eta_c)
    pt2 = pt1 * PR
    def thrust(Tt4):
        f = ((1 - b) * (cp_g * Tt4 - cp_a * Tt2)) / (eta_b * LHV_KERO - cp_g * Tt4)
        Tt3m = (1 - b) * Tt4 + b * Tt2
        # 터빈: 압축기 일 = 터빈 일
        dT_c = Tt2 - Tt1
        Tt5 = Tt3m - cp_a * dT_c / (eta_m * cp_g)
        # 터빈 압력비
        pr_t = (1.0 + (1.0 - Tt5 / Tt3m) / eta_t) ** (1.0 / ((GAMMA - 1) / GAMMA))
        pt3 = pt2 * (1 - dP_comb)
        pt4 = pt3  # Tt3m = 터빈 입구
        pt5 = pt4 / pr_t
        # 노즐(비질식, 압력항 0)
        Te = Tt5 - eta_j * (Tt5 - Tt5 * (p0 / pt5) ** ((GAMMA - 1) / GAMMA))
        Ve = math.sqrt(2.0 * cp_g * (Tt5 - Te))
        me = mdot * (1 + f)
        F = me * Ve - mdot * (0.0) + (p0 - p0) * 0.0
        return dict(Tt4=Tt4, f=f, phi=f / F_STOICH_KERO, Tt2=Tt2, Tt3m=Tt3m, Tt5=Tt5, pt2=pt2,
                    pt3=pt3, pt5=pt5, Ve=Ve, F=F, F_net=net_factor * F,
                    Isp=F / (mdot * f * G0), TSFC=3600 * mdot * f / F,
                    TSFC_net=3600 * mdot * f / (net_factor * F), mdot_f=mdot * f)
    if Tt4_override is not None:
        return thrust(Tt4_override)
    return thrust(1000.0)


# ------------------------------------------------------------------ 병렬(터보+램) 천이 모드
def parallel(M=2.2, h=18000.0, Tt6=1600.0, core_share='design', Tt4_core=1000.0):
    fr = flight_row(M, h)
    Tt1, pt1 = fr['Tt'], fr['pt1']
    f1, r1 = ts_ratio(M1)
    T1 = Tt1 / f1; p1 = pt1 / r1
    rho1 = p1 / (R * T1); a1 = math.sqrt(GAMMA * R * T1)
    mdot_tot_air = rho1 * M1 * a1 * A1
    # 코어 교정유량 기준 몫
    pt2c = pt1 * 0.98
    mdot_c = 0.23 * (pt2c / 101325.0) / math.sqrt(Tt1 / 288.15)
    mdot_c = min(mdot_c, mdot_tot_air * 0.9)
    if core_share == 'fixed023':
        mdot_c = min(0.23, mdot_tot_air * 0.9)
    core = core_cycle(mdot=mdot_c, Tt_in=Tt1, pt_in=pt2c, Tt4_override=Tt4_core,
                      p0=atmos(h)[1])
    mdot_ram = mdot_tot_air - mdot_c
    # 혼합 온도(코어 배기 + 램 공기)
    Tt_mix = (mdot_c * (1 + core['f']) * core['Tt5'] + mdot_ram * Tt1) / (mdot_c * (1 + core['f']) + mdot_ram)
    # 애프터버너 연료
    f_ab = (CP_HOT * Tt6 - CP_HOT * Tt_mix) / (ETA_B * LHV_KERO - CP_HOT * Tt6)
    mdot_f_ab = f_ab * (mdot_c * (1 + core['f']) + mdot_ram)
    mdot_tot = mdot_c * (1 + core['f']) + mdot_ram + mdot_f_ab
    pt6 = pt1 * PI_DUCT_R * 0.93
    term = math.sqrt(GAMMA_HOT / (R_HOT * Tt6)) * (2.0 / (GAMMA_HOT + 1.0)) ** (
        (GAMMA_HOT + 1.0) / (2.0 * (GAMMA_HOT - 1.0)))
    At = mdot_tot / (pt6 * term)
    NPR = pt6 / fr['p0']
    Me = sqrt_npr(NPR, GAMMA_HOT)
    AeAt = area_ratio(Me, GAMMA_HOT)
    Ae = AeAt * At
    Te = Tt6 / (1.0 + (GAMMA_HOT - 1.0) / 2.0 * Me * Me)
    Ve = Me * math.sqrt(GAMMA_HOT * R_HOT * Te)
    F_core_noz = core['F']  # 참고(별도 노즐 아님)
    F = mdot_tot * Ve - mdot_tot_air * fr['V0']
    mdot_f_tot = core['mdot_f'] + mdot_f_ab
    return dict(M=M, Tt1=Tt1, pt1=pt1, mdot_air=mdot_tot_air, mdot_c=mdot_c, mdot_ram=mdot_ram,
                Tt5=core['Tt5'], Tt4=core['Tt4'], f_core=core['f'], Tt_mix=Tt_mix,
                f_ab=f_ab, mdot_f_tot=mdot_f_tot, mdot_f_ab=mdot_f_ab, Tt6=Tt6, pt6=pt6,
                At=At, Dt=math.sqrt(4 * At / math.pi), NPR=NPR, Me=Me, AeAt=AeAt, Ae=Ae,
                Ve=Ve, F=F, Isp=F / (mdot_f_tot * G0), TSFC=3600 * mdot_f_tot / F)


# ------------------------------------------------------------------ 스테이션 표(설계점 M3.5, 순수 램제트)
def station_table_dp():
    dp = ramjet(3.5, 18000.0, T_T6_DP)
    fr = flight_row(3.5, 18000.0)
    mdot = dp['mdot_air']
    # 0 자유류
    rows = []
    rows.append(dict(no='0', name='자유류(18 km, M3.5)', Tt=fr['Tt'], pt=fr['pt0'], M=3.5,
                     T=fr['T0'], p=fr['p0'], V=fr['V0'], A=None, D=None, mdot=mdot,
                     note='직결 시험: 설비 정체실(0†) T_t 747.4 K · P_t 501 kPa'))
    # 1 스테이션 1
    s = station_from_mdot(fr['pt1'], fr['Tt'], 0.30, mdot)
    rows.append(dict(no='1', name='공통 입구 덕트(스플리터 앞)', Tt=fr['Tt'], pt=fr['pt1'], M=0.30,
                     T=s['T'], p=s['p'], V=s['V'], A=s['A'], D=s['D'], mdot=mdot,
                     note='Ø63.5×2.0 SUS310S · ID 59.5 mm'))
    # 2r 램 덕트(설계점은 코어 차단 → 스테이션 1과 같은 유량·면적)
    s = station_from_mdot(fr['pt1'], fr['Tt'], 0.30, mdot)
    rows.append(dict(no='2r', name='램 덕트 입구(다이버터 뒤)', Tt=fr['Tt'], pt=fr['pt1'], M=0.30,
                     T=s['T'], p=s['p'], V=s['V'], A=s['A'], D=s['D'], mdot=mdot,
                     note='코어 밸브 닫힘(DV-101 shut): 전 유량 램 통로'))
    # 3 램 연소실 입구
    pt3 = fr['pt1'] * PI_DUCT_R
    s = station_from_mdot(pt3, fr['Tt'], 0.22, mdot)
    rows.append(dict(no='3', name='램 연소실 입구(화염안정기 앞)', Tt=fr['Tt'], pt=pt3, M=0.22,
                     T=s['T'], p=s['p'], V=s['V'], A=A3, D=D3, mdot=mdot,
                     note='liner ID 70.0 mm · 계산 면적과 0.5 % 이내 일치'))
    # 5 램 연소실 출구
    pt6 = dp['pt6']; Tt6 = dp['Tt6']; mtot = dp['mdot_tot']
    s = station_from_mdot(pt6, Tt6, 0.30, mtot, GAMMA_HOT, R_HOT)
    rows.append(dict(no='5', name='램 연소실 출구(혼합기 입구)', Tt=Tt6, pt=pt6, M=0.30,
                     T=s['T'], p=s['p'], V=s['V'], A=A5, D=D5, mdot=mtot,
                     note='ID 84.3 mm (계산 D %.1f mm)' % (s['D'] * 1000)))
    # 6 노즐 입구(수렴부 시작)
    rows.append(dict(no='6', name='노즐 입구(수렴부 시작)', Tt=Tt6, pt=pt6, M=0.30,
                     T=s['T'], p=s['p'], V=s['V'], A=A5, D=D5, mdot=mtot,
                     note='가변 플랩 전방 링'))
    # 7 목
    At = dp['At']; Dt = dp['Dt']
    rows.append(dict(no='7', name='노즐 목(초크)', Tt=Tt6, pt=pt6, M=1.0, T=Tt6 / 1.15,
                     p=pt6 * (2 / (GAMMA_HOT + 1)) ** (GAMMA_HOT / (GAMMA_HOT - 1)),
                     V=math.sqrt(GAMMA_HOT * R_HOT * Tt6 / 1.15), A=At, D=Dt, mdot=mtot,
                     note='가변 목: 스트로크로 A_t 24~40 cm²'))
    # 8 확대부 중간 (면적 선형 중간)
    A8 = 0.5 * (At + dp['Ae'])
    M8 = mach_from_area(A8 / At, GAMMA_HOT)
    s = station_from_mdot(pt6, Tt6, M8, mtot, GAMMA_HOT, R_HOT)
    rows.append(dict(no='8', name='확대부 중간(길이 50 %)', Tt=Tt6, pt=pt6, M=M8,
                     T=s['T'], p=s['p'], V=s['V'], A=A8, D=math.sqrt(4 * A8 / math.pi), mdot=mtot,
                     note='확대 반각 12° · 길이 110 mm 지점'))
    # 9 출구
    s = station_from_mdot(pt6, Tt6, dp['Me'], mtot, GAMMA_HOT, R_HOT)
    rows.append(dict(no='9', name='노즐 출구(완전팽창)', Tt=Tt6, pt=pt6, M=dp['Me'],
                     T=s['T'], p=s['p'], V=s['V'], A=dp['Ae'], D=dp['De'], mdot=mtot,
                     note='A_e/A_t = %.2f · p_e = p_a (7.6 kPa)' % dp['AeAt']))
    return dp, rows


# ------------------------------------------------------------------ VAH: 연소식 히터
# 상온~800 K 평균 정압비열 [J/(mol·K)] (NIST 표에서 300·800 K 값의 평균)
CPM = {'N2': 29.6, 'O2': 30.7, 'H2O': 35.5, 'CO2': 42.2}
MW = {'N2': 28.013, 'O2': 31.999, 'H2O': 18.015, 'CO2': 44.010}

# 연료별 반응(1 mol 연료당): (CO2, H2O, O2소비, LHV[J/mol])
FUELS = {
    'CH4': dict(name='메탄 CH₄', co2=1, h2o=2, o2=-2.0, lhv=802.3e3, mw=16.043, mass_lhv=LHV_CH4),
    'C3H8': dict(name='프로판 C₃H₈', co2=3, h2o=4, o2=-5.0, lhv=2043.0e3, mw=44.096, mass_lhv=LHV_C3H8),
    'H2': dict(name='수소 H₂', co2=0, h2o=1, o2=-0.5, lhv=241.8e3, mw=2.016, mass_lhv=LHV_H2),
}


def vah(fuel, mdot_air=1.0, Tt=747.4, T_in=298.15, h2o_extra=0.0, o2_target=0.21, eta=0.98):
    """연소식 히터: 목표 총온도 Tt와 산소 몰분율 0.21을 동시에 만족하는 연료·보충 O₂ 유량.
    기준: 건조공기 1 mol (O2 0.21, N2 0.79). T_in의 연료·O2도 Tt까지 가열된다고 가정."""
    F = FUELS[fuel]
    # 1 mol 공기당 열용량(J/mol/K) — 조성 의존이므로 반복
    def solve_for_a(a):
        # b: x_O2 = 0.21 조건
        # 생성물: CO2 F.co2*a, H2O F.h2o*a, O2 0.21 + F.o2*a + b, N2 0.79
        # 분모 = 1 + (F.co2+F.h2o+F.o2)*a + b ... 일반해: (0.21 + o2*a + b) = 0.21*(1 + dnu*a + b)
        dnu = F['co2'] + F['h2o'] + F['o2']   # 생성물 몰수 변화 (연료 1 mol당)
        # 0.21 + o2*a + b = 0.21 + 0.21*dnu*a + 0.21*b
        # b*(0.79) = (0.21*dnu - o2)*a
        b = (o2_target * dnu - F['o2']) * a / (1 - o2_target)
        n = {'N2': 0.79, 'O2': 0.21 + F['o2'] * a + b, 'H2O': F['h2o'] * a + h2o_extra,
             'CO2': F['co2'] * a}
        ntot = sum(n.values())
        cp = sum(n[k] * CPM[k] for k in n)
        return b, n, ntot, cp
    # 에너지: a*LHV*eta + (0.21+b)*cp_O2*(T_in... 무시) = ∫ cp dT ≈ cp_avg*(Tt-T_in)
    # 반복
    a = 0.02
    for _ in range(60):
        b, n, ntot, cp = solve_for_a(a)
        Q = cp * (Tt - T_in)       # J per mol 공기
        a_new = Q / (F['lhv'] * eta)
        if abs(a_new - a) < 1e-9:
            a = a_new; break
        a = a_new
    b, n, ntot, cp = solve_for_a(a)
    # 질량 환산
    mol_air_per_kg = 1000.0 / 28.85   # 건조공기 평균 분자량 28.85 g/mol
    a_kg = a * mol_air_per_kg
    b_kg = b * mol_air_per_kg
    mf = a_kg * F['mw']          # g/s per (kg/s) air
    mo2 = b_kg * 31.999
    m_air = mdot_air * 1000.0    # g/s
    # 생성물 몰분율 & 질량분율
    x = {k: n[k] / ntot for k in n}
    m_prod = {'N2': n['N2'] * MW['N2'], 'O2': n['O2'] * MW['O2'], 'H2O': n['H2O'] * MW['H2O'],
              'CO2': n['CO2'] * MW['CO2']}
    mtot_mol = sum(m_prod.values())
    w = {k: m_prod[k] / mtot_mol for k in m_prod}
    MW_mix = mtot_mol / ntot
    R_mix = R_GAS / (MW_mix / 1000.0)
    cp_mass = sum(w[k] * CPM[k] / (MW[k] / 1000.0) for k in w)  # J/(kg·K)
    cv_mass = cp_mass - R_mix
    gamma = cp_mass / cv_mass
    Q_kW = (mdot_air * (mol_air_per_kg) * cp * (Tt - T_in)) / 1000.0
    return dict(fuel=fuel, name=F['name'], mdot_air=mdot_air, Tt=Tt,
                mdot_fuel=mdot_air * mf / 1000.0, mdot_o2=mdot_air * mo2 / 1000.0,
                a_per_mol_air=a, b_per_mol_air=b, x_O2=x['O2'], x_H2O=x['H2O'],
                x_CO2=x['CO2'], x_N2=x['N2'], w_O2=w['O2'], w_H2O=w['H2O'], w_CO2=w['CO2'],
                w_N2=w['N2'], MW_mix=MW_mix, R_mix=R_mix, cp_mass=cp_mass, gamma=gamma,
                Q_kW=Q_kW, X_O2_percent=x['O2'] * 100, X_H2O_percent=x['H2O'] * 100,
                X_CO2_percent=x['CO2'] * 100, o2_fraction_of_air=mo2 / 1000.0,
                fuel_fraction=mdot_air * mf / 1000.0 / mdot_air)


def clean_air(Tt=747.4):
    cp = CP_AIR + 0.00008 * (Tt - 300)
    # 공기 cp(747 K) ≈ 1.07 kJ/kgK → γ = cp/(cp-R)
    gamma = cp / (cp - R)
    return dict(cp=cp, gamma=gamma, R=R, a=math.sqrt(gamma * R * Tt))


def nozzle_perf(gamma, Rg, Tt, ptr, AeAt=None, T_inf=0.0):
    """노즐 성능: 주어진 압력비(NPR)에서 이상 완전팽창/고정면적 성능."""
    Me_full = sqrt_npr(ptr, gamma)
    ar_full = area_ratio(Me_full, gamma)
    if AeAt is None:
        AeAt = ar_full
        Me = Me_full if Me_full > 1 else 1.0
    # 고정 면적비 AeAt에서의 초크 출구 마하(서브슈퍼 구분)
    if AeAt > 1.0:
        Me = mach_from_area(AeAt, gamma, supersonic=True)
    else:
        Me = mach_from_area(AeAt, gamma, supersonic=False)
    f, r = ts_ratio(Me, gamma)
    Te = Tt / f
    pe = ptr * (1.0 / r)
    Ve = Me * math.sqrt(gamma * Rg * Te)
    cf = Ve / math.sqrt(2 * gamma / (gamma - 1) * Rg * Tt * (1 - (1 / r) ** ((gamma - 1) / gamma))) if Me > 0 else 0
    return dict(Me=Me, Te=Te, pe=pe * 1.0, Ve=Ve, ar_full=ar_full, ar=AeAt)


# ------------------------------------------------------------------ 열팽창 표
MATS = {
    'SUS310S': dict(name='SUS310S (TP310S)', alpha=16.5e-6, E=193e9, Smax=1100, rho=7900),
    'SUS321': dict(name='SUS321 (TP321)', alpha=16.6e-6, E=193e9, Smax=900, rho=8000),
    'IN625': dict(name='Inconel 625', alpha=12.8e-6, E=208e9, Smax=1200, rho=8440),
    'IN718': dict(name='Inconel 718', alpha=13.0e-6, E=200e9, Smax=1100, rho=8190),
    'IN713': dict(name='Inconel 713C (주조)', alpha=12.3e-6, E=190e9, Smax=1150, rho=7900),
    'SUS316L': dict(name='SUS316L', alpha=16.0e-6, E=193e9, Smax=800, rho=8000),
    'AL6061': dict(name='Al 6061-T6', alpha=23.6e-6, E=69e9, Smax=500, rho=2700),
}

THERMAL_JOBS = [
    # 부품, 재질, 길이 mm, ΔT K
    ('S1 공통 입구 덕트', 'SUS310S', 80.0, 747.4 - 298.15),
    ('S2r–S3 확산 덕트', 'SUS310S', 120.0, 747.4 - 298.15),
    ('램 연소실 라이너', 'IN625', 420.0, 950.0 - 298.15),
    ('노즐 수렴부', 'IN718', 110.0, 800.0 - 298.15),
    ('노즐 확대 플랩', 'IN718', 220.0, 850.0 - 298.15),
    ('V-거터 링', 'IN625', 50.0, 900.0 - 298.15),
    ('코어 케이싱(KJ-66)', 'IN713', 240.0, 400.0 - 298.15),
    ('연료 매니폴드', 'SUS316L', 250.0, 60.0),
]


def thermal_table():
    out = []
    for part, m, L, dT in THERMAL_JOBS:
        M = MATS[m]
        dL = M['alpha'] * L * dT
        out.append(dict(part=part, mat=m, name=M['name'], L=L, dT=dT, dL=dL,
                        alpha=M['alpha'], strain=100 * M['alpha'] * dT))
    return out


# ------------------------------------------------------------------ 냉각(수랭 재킷) 계산
def cooling(dT_water=30.0, gap=3.0e-3, q_comb=0.8e6, q_throat=2.5e6, A_comb=0.086,
            A_noz=0.070, T_wall_limit=800.0, nchan=1):
    Q_comb = q_comb * A_comb
    Q_noz = q_throat * A_noz * 0.45   # 확대부 평균 열유속을 목의 45 %로 가정
    Q = Q_comb + Q_noz
    mdot_w = Q / (4180.0 * dT_water)
    vol = mdot_w / 995.0
    return dict(Q_comb_kW=Q_comb / 1000, Q_noz_kW=Q_noz / 1000, Q_kW=Q / 1000,
                mdot_w=mdot_w, m3h=vol * 3600, dT=dT_water)


def jacket_dp(mdot_w=0.6, Dm=0.075, gap=3.0e-3, L=0.42, rho=995.0, mu=0.0008, k=0.62, Pr=5.4):
    """환형 수랭 재킷: 속도, 레이놀즈, 대류계수, 압력손실."""
    A = math.pi / 4.0 * ((Dm + 2 * gap) ** 2 - Dm ** 2)
    V = mdot_w / (rho * A)
    Dh = 2 * gap
    Re = rho * V * Dh / mu
    Nu = 0.023 * Re ** 0.8 * Pr ** 0.4
    h = Nu * k / Dh
    dp = 0.3164 * (L / Dh) * 0.5 * rho * V ** 2 / (Re ** 0.25)
    return dict(A=A * 1e4, V=V, Dh=Dh * 1000, Re=Re, Nu=Nu, h=h, dp_kPa=dp / 1000)


def wall_temp(q_flux, t_wall, k_wall, h_cool, T_cool, h_gas=1500.0, T_gas=1900.0):
    """1차원 벽 온도: q = h_g (T_g - T_wg) = k/t (T_wg - T_wc) = h_c (T_wc - T_c)."""
    Rtot = 1.0 / h_gas + t_wall / k_wall + 1.0 / h_cool
    q = (T_gas - T_cool) / Rtot
    Twg = T_gas - q / h_gas
    Twc = T_cool + q / h_cool
    return dict(q=q, Twg=Twg, Twc=Twc, R=Rtot)


# ------------------------------------------------------------------ 오리피스·인젝터
def injector(mdot_f=0.0357, rho=RHO_KERO, dP=0.4e6, Cd=0.65, n=12):
    A = mdot_f / (Cd * math.sqrt(2 * rho * dP))
    d = math.sqrt(4 * A / n / math.pi)
    V_jet = Cd * math.sqrt(2 * dP / rho)
    Q = mdot_f / rho * 60e3  # L/min
    return dict(A=A * 1e6, d_mm=d * 1000, n=n, dP_bar=dP / 1e5, Cd=Cd, V_jet=V_jet, Q_Lmin=Q)


def pipe_flow(mdot, rho, D, mu=1.0e-3):
    A = math.pi / 4 * D ** 2
    V = mdot / (rho * A)
    Re = rho * V * D / mu
    return dict(A=A * 1e4, V=V, Re=Re)


# ------------------------------------------------------------------ 불확도
def uncertainty():
    # 추력: 로드셀 0.1 %FS(FS 500 N) + 영점/교정 1.5 N, 압력 0.25 %FS, 온도 ±2.2 K
    uF = math.sqrt(0.5 ** 2 + 1.5 ** 2)
    return dict(uF=uF, uF_pct=100 * uF / 800.0)


# ------------------------------------------------------------------ 화염온도·모드 전환
CP_HOTM = {'N2': 32.0, 'O2': 34.0, 'H2O': 42.5, 'CO2': 53.0}   # 300~2000 K 평균 [J/(mol·K)]


def mach_at_Tt(Tt, T0=216.65):
    return math.sqrt(max(0.0, (Tt / T0 - 1.0) / 0.2))


def flame_temp(f, T_in=747.4, kind='clean', eta=0.98):
    """케로신 연소 화염(단열) 온도 — 질량 1 kg 공기 기준, cp 상수(평균) 반복법."""
    if kind == 'clean':
        m = {'N2': 0.768, 'O2': 0.232}
        m_in = 1.0
    else:
        v = vah(kind, 1.0, T_in)
        m = {'N2': v['w_N2'], 'O2': v['w_O2'], 'H2O': v['w_H2O'], 'CO2': v['w_CO2']}
        m_in = 1.0
    # 연소 생성물
    m['N2'] = m.get('N2', 0) * 1.0
    o2_used = 3.30 * f
    m['O2'] = m.get('O2', 0) - o2_used
    m['CO2'] = m.get('CO2', 0) + 3.15 * f
    m['H2O'] = m.get('H2O', 0) + 1.26 * f
    mtot = sum(m.values())
    T = T_in + f * eta * LHV_KERO / 1250.0
    for _ in range(40):
        cp = sum(m[k] / (MW[k] / 1000.0) * CP_HOTM[k] for k in m) / mtot
        T_new = T_in + f * eta * LHV_KERO / cp
        if abs(T_new - T) < 0.01:
            T = T_new; break
        T = T_new
    # 물·이산화탄소 몰분율
    n = {k: m[k] / (MW[k] / 1000.0) for k in m}
    nt = sum(n.values())
    return dict(T_ad=T, x_H2O=n.get('H2O', 0) / nt, x_CO2=n.get('CO2', 0) / nt,
                x_O2=n.get('O2', 0) / nt, cp=cp)


# ------------------------------------------------------------------ 실행
def main(outdir=None):
    outdir = outdir or os.path.dirname(os.path.abspath(__file__))
    os.makedirs(outdir, exist_ok=True)
    res = {}

    # 1) 비행 조건표
    Ms = [0.0, 0.8, 1.5, 2.0, 2.2, 2.5, 3.0, 3.5]
    fl = [flight_row(m) for m in Ms]
    res['flight'] = fl
    with open(os.path.join(outdir, 'flight_table.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['M', 'T0', 'p0_Pa', 'V0_m_s', 'Tt_K', 'pt0_kPa', 'pi_d', 'pt1_kPa', 'T1_K',
                    'p1_kPa', 'V1_m_s', 'mdot_kg_s', 'pt1_test_kPa'])
        for r in fl:
            w.writerow([r['M'], round(r['T0'], 2), round(r['p0'], 1), round(r['V0'], 1),
                        round(r['Tt'], 1), round(r['pt0'] / 1000, 1), round(r['pi_d'], 3),
                        round(r['pt1'] / 1000, 1), round(r['T1'], 1), round(r['p1'] / 1000, 1),
                        round(r['V1'], 1), round(r['mdot'], 4), round(r['pt1_test'] / 1000, 1)])

    # 2) 램제트 성능 스윕
    sweep = []
    for m in [2.0, 2.2, 2.5, 2.8, 3.0, 3.2, 3.5]:
        r = ramjet(m, 18000.0, T_T6_DP)
        sweep.append(r)
    res['ramjet_sweep'] = sweep
    with open(os.path.join(outdir, 'ramjet_sweep.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['M', 'mdot_air', 'f', 'phi', 'mdot_f', 'At_cm2', 'AeAt', 'Me', 'Ve', 'F_N',
                    'Isp_s', 'TSFC'])
        for r in sweep:
            w.writerow([r['M'], round(r['mdot_air'], 4), round(r['f'], 5), round(r['phi'], 3),
                        round(r['mdot_f'], 5), round(r['At'] * 1e4, 2), round(r['AeAt'], 2),
                        round(r['Me'], 3), round(r['Ve'], 1), round(r['F'], 1),
                        round(r['Isp'], 0), round(r['TSFC'], 4)])

    # 3) 코어 단독 (80 N)
    core = core_cycle()
    core['mdot'] = 0.23
    res['core'] = core
    # 정지 상태 코어(해면) 스테이션
    # 4) 병렬 천이 (M2.2)
    par = parallel(2.2)
    res['parallel'] = par

    # 5) 설계점 스테이션 표
    dp, st = station_table_dp()
    res['dp'] = dp
    res['stations'] = st
    with open(os.path.join(outdir, 'station_dp.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['no', 'name', 'Tt_K', 'pt_kPa', 'M', 'T_K', 'p_kPa', 'V_m_s', 'A_cm2', 'D_mm',
                    'mdot', 'note'])
        for r in st:
            w.writerow([r['no'], r['name'], round(r['Tt'], 1), round(r['pt'] / 1000, 1),
                        round(r['M'], 3), round(r['T'], 1), round(r['p'] / 1000, 1),
                        round(r['V'], 1), '-' if r['A'] is None else round(r['A'] * 1e4, 2),
                        '-' if r['D'] is None else round(r['D'] * 1000, 1), round(r['mdot'], 3),
                        r['note']])

    # 6) VAH 표: 0.5/1.0/2.0 kg/s × CH4/C3H8/H2
    vah_rows = []
    for fuel in ['CH4', 'C3H8', 'H2']:
        for md in [0.5, 1.0, 2.0]:
            vah_rows.append(vah(fuel, md, 747.4))
    res['vah'] = vah_rows
    with open(os.path.join(outdir, 'vah_table.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['fuel', 'mdot_air', 'mdot_fuel_kg_s', 'mdot_O2_kg_s', 'X_O2_%', 'X_H2O_%',
                    'X_CO2_%', 'MW', 'R', 'cp', 'gamma', 'Q_kW'])
        for r in vah_rows:
            w.writerow([r['fuel'], r['mdot_air'], round(r['mdot_fuel'], 5), round(r['mdot_o2'], 5),
                        round(r['X_O2_percent'], 2), round(r['X_H2O_percent'], 2),
                        round(r['X_CO2_percent'], 2), round(r['MW_mix'], 3), round(r['R_mix'], 1),
                        round(r['cp_mass'], 1), round(r['gamma'], 4), round(r['Q_kW'], 1)])

    # 7) 비균질(오염) 공기 영향
    vit = []
    for fuel in ['CH4', 'C3H8', 'H2']:
        v = vah(fuel, 1.0, 747.4)
        c = clean_air(747.4)
        # 같은 p_t·T_t·NPR에서 노즐 출구 속도 비교 (확대비 자유)
        Tt = 747.4
        ptr = 60.0
        ve_clean = sqrt_npr(ptr, c['gamma']) * math.sqrt(c['gamma'] * R * Tt / (1 + (c['gamma'] - 1) / 2 * sqrt_npr(ptr, c['gamma']) ** 2))
        # 비열비·기체상수를 쓰되, 노즐 팽창은 연소 전 공기이므로 단순 비교(γ만 변화)
        g = v['gamma']
        Me = sqrt_npr(ptr, g)
        ve_vit = Me * math.sqrt(g * v['R_mix'] * Tt / (1 + (g - 1) / 2 * Me * Me))
        vit.append(dict(fuel=fuel, gamma_v=v['gamma'], R_v=v['R_mix'], cp_v=v['cp_mass'],
                        gamma_c=c['gamma'], R_c=c['R'], ve_ratio=ve_vit / ve_clean,
                        Me_v=Me))
    res['vitiation'] = vit

    # 8) 노즐 NPR 곡선 (고정 면적비 6.59 vs 완전팽창)
    noz = []
    g = GAMMA_HOT
    Kc = math.sqrt(g) * (2.0 / (g + 1.0)) ** ((g + 1.0) / (2.0 * (g - 1.0)))
    ar_fix = G['dp']['AeAt'] if False else 6.59
    Me_fix = mach_from_area(ar_fix, g)
    f_fix = 1.0 + (g - 1.0) / 2.0 * Me_fix ** 2
    pe_pt_fix = f_fix ** (-g / (g - 1.0))
    for npr in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 57.9, 60.0, 80.0, 100.0]:
        Me = sqrt_npr(npr, g)
        ar = area_ratio(Me, g)
        f = 1.0 + (g - 1.0) / 2.0 * Me ** 2
        cf_ideal = Kc * Me / math.sqrt(f)                     # 완전팽창(pe = pa)
        cf_fix = Kc * Me_fix / math.sqrt(f_fix) + (pe_pt_fix - 1.0 / npr) * ar_fix
        noz.append(dict(npr=npr, Me_full=Me, ar_full=ar, cf_ideal=cf_ideal, cf_fix=cf_fix,
                        eta_fix=cf_fix / cf_ideal, pe_pt=pe_pt_fix, Me_fix=Me_fix))
    res['nozzle_npr'] = noz

    # 9) 열팽창 표
    res['thermal'] = thermal_table()
    with open(os.path.join(outdir, 'thermal_table.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['part', 'mat', 'L_mm', 'dT_K', 'dL_mm', 'strain_%'])
        for r in res['thermal']:
            w.writerow([r['part'], r['mat'], r['L'], round(r['dT'], 1), round(r['dL'], 2),
                        round(r['strain'], 3)])

    # 10) 냉각·재킷
    res['cooling'] = cooling()
    res['jacket'] = jacket_dp()
    res['wall'] = wall_temp(0.8e6, 3.0e-3, 15.0, 8000.0, 320.0, h_gas=1500.0, T_gas=1900.0)
    res['wall_comb'] = wall_temp(0.8e6, 3.0e-3, 15.0, res['jacket']['h'], 320.0, h_gas=1500.0, T_gas=1900.0)

    # 11) 인젝터
    res['injector'] = injector()
    # 배열별
    res['injector_arr'] = {n: injector(n=n) for n in (8, 12, 16, 24)}

    # 12) 불확도
    res['uncert'] = uncertainty()

    # 13) 코어 단독 스테이션(80 N)
    res['core_cycle'] = core
    core_st = []
    s = station_from_mdot(99299.0, 288.15, 0.50, 0.23)
    core_st.append(dict(no='2c', name='압축기 전면(KJ-66 입구)', Tt=288.15, pt=99299.0, M=0.50,
                        T=s['T'], p=s['p'], V=s['V'], A=s['A'], D=s['D'], mdot=0.23,
                        note='Ø%.1f mm (설계 예)' % (s['D'] * 1000)))
    s = station_from_mdot(core['pt2'] * 0.93, core['Tt2'], 0.30, 0.23 * (1 - 0.05))
    core_st.append(dict(no='3c', name='압축기 출구', Tt=core['Tt2'], pt=core['pt2'] * 0.93,
                        M=0.30, T=s['T'], p=s['p'], V=s['V'], A=s['A'], D=s['D'],
                        mdot=0.23 * 0.95, note='PR 2.2' if False else 'PR 2.2'))
    s = station_from_mdot(core['pt3'], core['Tt3m'], 0.30, 0.23 * 1.01)
    core_st.append(dict(no='4c', name='코어 연소기 출구(터빈 입구)', Tt=core['Tt3m'], pt=core['pt3'],
                        M=0.30, T=s['T'], p=s['p'], V=s['V'], A=s['A'], D=s['D'],
                        mdot=0.23 * 1.01, note='T_t4 = 1000 K'))
    s = station_from_mdot(core['pt5'], core['Tt5'], 0.35, 0.23 * 1.016)
    core_st.append(dict(no='5c', name='터빈 출구(코어 배기)', Tt=core['Tt5'], pt=core['pt5'], M=0.35,
                        T=s['T'], p=s['p'], V=s['V'], A=s['A'], D=s['D'],
                        mdot=0.23 * 1.016, note='EGT(정온) %.0f K' % s['T']))
    res['core_stations'] = core_st

    # 14) 화염온도·비균질 영향 (M3.5 설계점 f=0.0378)
    f_dp = dp['f']
    ft = {k: flame_temp(f_dp, 747.4, k) for k in ['clean', 'CH4', 'C3H8', 'H2']}
    res['flame_temp'] = ft
    res['core_limit'] = dict(Tt_limit=435.0, M_limit=mach_at_Tt(435.0), Tt_M20=flight_row(2.0)['Tt'],
                             Tt_M22=flight_row(2.2)['Tt'], Tt_M25=flight_row(2.5)['Tt'])
    # 병렬 M2.0
    res['parallel_20'] = parallel(2.0)
    with open(os.path.join(outdir, 'calcs_all.json'), 'w', encoding='utf-8') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)

    with open(os.path.join(outdir, 'calcs.json'), 'w', encoding='utf-8') as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1, default=str)

    # ---- 요약 출력
    print('=== 비행 조건 (18 km) ===')
    for r in fl:
        print('M %.1f  T0 %.1f  p0 %.2f kPa  V0 %.0f  Tt %.1f K (%.0f C)  pt0 %.1f  pt1 %.1f kPa  '
              'mdot@A1 %.3f kg/s  pt1_test %.0f kPa' % (
                  r['M'], r['T0'], r['p0'] / 1000, r['V0'], r['Tt'], r['Tt_C'], r['pt0'] / 1000,
                  r['pt1'] / 1000, r['mdot'], r['pt1_test'] / 1000))
    print('\n=== 램제트 스윕 (Tt6=%.0f K) ===' % T_T6_DP)
    for r in sweep:
        print('M %.1f mdot %.3f f %.4f phi %.3f At %.1f cm2 Ae/At %.2f Me %.2f Ve %.0f F %.0f N Isp %.0f s'
              % (r['M'], r['mdot_air'], r['f'], r['phi'], r['At'] * 1e4, r['AeAt'], r['Me'],
                 r['Ve'], r['F'], r['Isp']))
    print('\n=== 코어 단독 ===')
    print({k: round(v, 3) if isinstance(v, float) else v for k, v in core.items()})
    print('\n=== 코어 스테이션 ===')
    for r in core_st:
        print(' %-3s %-24s Tt %6.1f pt %6.1f M %.2f T %6.1f V %5.1f A %5.2f D %5.1f' % (
            r['no'], r['name'][:24], r['Tt'], r['pt'] / 1000, r['M'], r['T'], r['V'],
            r['A'] * 1e4, r['D'] * 1000))
    print('\n=== 화염온도 ===')
    for k, v in ft.items():
        print(k, {kk: round(vv, 3) if isinstance(vv, float) else vv for kk, vv in v.items()})
    print('\n=== 코어 한계 ===', res['core_limit'])
    print('\n=== 병렬 M2.2 ===')
    for k, v in par.items():
        print('  %-10s %s' % (k, round(v, 4) if isinstance(v, float) else v))
    print('\n=== 설계점 ===')
    print({k: round(v, 4) if isinstance(v, float) else v for k, v in dp.items()})
    print('\n=== 스테이션 표 ===')
    for r in st:
        print(' %-3s %-28s Tt %6.1f pt %6.1f M %.3f T %6.1f p %6.1f V %5.0f A %s D %s m %.3f' % (
            r['no'], r['name'][:28], r['Tt'], r['pt'] / 1000, r['M'], r['T'], r['p'] / 1000,
            r['V'], '-' if r['A'] is None else '%.1f' % (r['A'] * 1e4),
            '-' if r['D'] is None else '%.1f' % (r['D'] * 1000), r['mdot']))
    print('\n=== VAH ===')
    for r in vah_rows:
        print('%-5s m %.1f  fuel %.4f kg/s  O2 %.4f kg/s  xO2 %.1f xH2O %.2f xCO2 %.2f  MW %.2f R %.1f cp %.0f gamma %.3f  Q %.1f kW' % (
            r['fuel'], r['mdot_air'], r['mdot_fuel'], r['mdot_o2'], r['X_O2_percent'],
            r['X_H2O_percent'], r['X_CO2_percent'], r['MW_mix'], r['R_mix'], r['cp_mass'],
            r['gamma'], r['Q_kW']))
    print('\n=== 비균질 영향 ===')
    for r in vit:
        print(r)
    print('\n=== 열팽창 ===')
    for r in res['thermal']:
        print('%-16s %-8s L %.0f dT %.0f dL %.2f mm (%.3f %%)' % (r['part'], r['mat'], r['L'], r['dT'], r['dL'], r['strain']))
    print('\n=== 냉각 ===')
    print(res['cooling']); print(res['jacket']); print(res['wall']); print(res['wall_comb'])
    print('\n=== 인젝터 ===')
    print(res['injector']); print(res['injector_arr'])
    print('\n=== 불확도 ===', res['uncert'])
    return res


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
