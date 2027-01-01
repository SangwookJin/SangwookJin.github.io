# -*- coding: utf-8 -*-
"""
vg_inlet_nozzle_calcs.py
『TRJ · DMRJ 겸용 가변 흡입구 · 가변 노즐 상세 설계 · 제작 · 시험 실전편』
재현 계산 스크립트 — 본문·표·그래프의 모든 수치를 이 스크립트 하나로 계산한다.

기준 사양
  - 총 공기유량 1.0 kg/s (참고 축소안 0.5 kg/s는 같은 식에 질량유량만 절반)
  - 운용점 9개: M 0.0 / 0.8 / 1.5 / 2.2 / 3.0 / 3.5 / 4.5 / 5.5 / 6.0
  - 2D 직사각형 가변 흡입구(폭 W = 100 mm, 3단 힌지 램프 75/65/60 mm, 고정 코울 + 블리드 슬롯 + 바이패스 도어)
  - 2D 가변 C-D 노즐(수렴 플랩 + 목 블록 + 발산 플랩, 3모드: TRJ 코어 ↔ 램제트 아음속 ↔ DMRJ 초음속)

산출: calcs/calcs_all.json, calcs/*.csv, calcs/summary.txt
실행: python3 vg_inlet_nozzle_calcs.py
"""
import json, math, os, csv

WORK = os.path.dirname(os.path.abspath(__file__))
G0 = 9.80665
R = 287.05          # 공기 기체상수 [J/(kg K)]
GAM_A = 1.4         # 공기 비열비
CP_A = 1005.0       # 공기 비열 [J/(kg K)]
M_DOT = 1.0         # 기준 총 공기유량 [kg/s]

# 노즐(연소가스) 물성
GAM_N = 1.30
R_N = 300.0         # 연소가스 기체상수 [J/(kg K)]
CP_N = GAM_N * R_N / (GAM_N - 1.0)   # 1300 J/(kg K)

W_IN = 0.100        # 흡입구 폭 [m] = 100 mm
W_NOZ = 0.100       # 노즐 폭 [m] = 100 mm
L_RAMP = [0.075, 0.065, 0.060]       # 1·2·3단 램프 길이 [m]
L_COWL = 0.210      # 코울 내부 수축부 길이 [m]
L_NOZ = 0.180       # 노즐 전체 길이 [m] (수렴 40 + 목 20 + 발산 120)
L_FLAP = 0.120      # 발산 플랩 길이 [m]
LHV = 43.0e6        # 케로신 저위발열량 [J/kg]
CP_G = 1250.0       # 연소가스 평균 비열 [J/(kg K)]
ETA_B = 0.92        # 연소 효율
H_AIR = 11000.0     # 대류권 계면 [m]


# ------------------------------------------------------------------ ISA 대기
def isa(h_m):
    """국제표준대기(ISA) — T[K], p[Pa], rho[kg/m3]"""
    h = h_m
    if h <= H_AIR:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    elif h <= 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - H_AIR) / (R * 216.65))
    else:
        T = 216.65 + 0.001 * (h - 20000.0)
        p20 = 22632.06 * math.exp(-G0 * 9000.0 / (R * 216.65))
        p = p20 * (216.65 / T) ** (G0 / (R * 0.001))
    rho = p / (R * T)
    return T, p, rho


def isen_T(T0, M, gam=GAM_A):
    return T0 / (1.0 + (gam - 1.0) / 2.0 * M * M)


def isen_p(p0, M, gam=GAM_A):
    return p0 * (1.0 + (gam - 1.0) / 2.0 * M * M) ** (-gam / (gam - 1.0))


def area_ratio(M, gam=GAM_A):
    """A/A* — 등엔트로피 면적비"""
    if M <= 0:
        return 1e9
    return (1.0 / M) * ((2.0 / (gam + 1.0)) * (1.0 + (gam - 1.0) / 2.0 * M * M)) ** (
        (gam + 1.0) / (2.0 * (gam - 1.0)))


def mfp(M, gam=GAM_A):
    """질량유량 함수 f(M) = M (1+(g-1)/2 M^2)^(-(g+1)/(2(g-1)))"""
    return M * (1.0 + (gam - 1.0) / 2.0 * M * M) ** (-(gam + 1.0) / (2.0 * (gam - 1.0)))


def k_mass(gam=GAM_A, Rg=R):
    """ṁ = K p_t A / sqrt(T_t) 의 K"""
    return math.sqrt(gam / Rg) * (2.0 / (gam + 1.0)) ** ((gam + 1.0) / (2.0 * (gam - 1.0)))


K_AIR = k_mass(GAM_A, R)
K_GAS = k_mass(GAM_N, R_N)


# ------------------------------------------------------------------ 경사충격파
def beta_theta_M(theta_deg, M, gam=GAM_A):
    """θ-β-M 관계 — 약충격파 해 β[deg] (bisection)"""
    th = math.radians(theta_deg)
    if theta_deg <= 1e-9:
        return math.degrees(math.asin(1.0 / M)) if M > 1 else float('nan')
    lo = math.asin(1.0 / M) + 1e-6
    hi = math.radians(65.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        t = 2.0 / math.tan(mid) * (M * M * math.sin(mid) ** 2 - 1.0) / (
            M * M * (gam + math.cos(2.0 * mid)) + 2.0)
        if t < th:
            lo = mid
        else:
            hi = mid
    return math.degrees(0.5 * (lo + hi))


def obl_shift(M, theta_deg, gam=GAM_A):
    """경사충격파 뒤 상태 — (M2, p2/p1, T2/T1, p_t2/p_t1, beta[deg])"""
    beta = beta_theta_M(theta_deg, M, gam)
    b = math.radians(beta)
    Mn1 = M * math.sin(b)
    p21 = 1.0 + 2.0 * gam / (gam + 1.0) * (Mn1 * Mn1 - 1.0)
    rho21 = (gam + 1.0) * Mn1 * Mn1 / ((gam - 1.0) * Mn1 * Mn1 + 2.0)
    T21 = p21 / rho21
    Mn2 = math.sqrt((1.0 + (gam - 1.0) / 2.0 * Mn1 * Mn1) / (gam * Mn1 * Mn1 - (gam - 1.0) / 2.0))
    pt21 = (((gam + 1.0) * Mn1 * Mn1) / ((gam - 1.0) * Mn1 * Mn1 + 2.0)) ** (gam / (gam - 1.0)) * \
           ((gam + 1.0) / (2.0 * gam * Mn1 * Mn1 - (gam - 1.0))) ** (1.0 / (gam - 1.0))
    M2 = Mn2 / math.sin(b - math.radians(theta_deg))
    return M2, p21, T21, pt21, beta


def norm_shock(M, gam=GAM_A):
    """수직충격파 — (M2, p2/p1, T2/T1, p_t2/p_t1)"""
    p21 = 1.0 + 2.0 * gam / (gam + 1.0) * (M * M - 1.0)
    rho21 = (gam + 1.0) * M * M / ((gam - 1.0) * M * M + 2.0)
    T21 = p21 / rho21
    M2 = math.sqrt((1.0 + (gam - 1.0) / 2.0 * M * M) / (gam * M * M - (gam - 1.0) / 2.0))
    pt21 = (((gam + 1.0) * M * M) / ((gam - 1.0) * M * M + 2.0)) ** (gam / (gam - 1.0)) * \
           ((gam + 1.0) / (2.0 * gam * M * M - (gam - 1.0))) ** (1.0 / (gam - 1.0))
    return M2, p21, T21, pt21


def cr_kantrowitz(M, gam=GAM_A):
    """Kantrowitz 시동 한계 수축비 (A_c/A_t) — 입구 수직충격파 가정"""
    if M <= 1.0:
        return float('nan')
    _, _, _, pt21 = norm_shock(M, gam)
    return pt21 * mfp(1.0, gam) / mfp(M, gam)


# ------------------------------------------------------------------ 운용점 정의
POINTS = [
    # M,   h[km], mode,  δe[deg], M_i(목/격리부 입구 마하), T_t7[K], Ae/At, π_boost, π_b, bleed%
    (0.0, 0.0,  'TRJ',   0.0, 0.00, 1050.0, 1.20, 2.00, 0.96, 0.5),
    (0.8, 3.0,  'TRJ',   2.0, 0.00, 1150.0, 1.35, 1.90, 0.96, 0.8),
    (1.5, 8.0,  'TRJ',   4.0, 0.00, 1350.0, 1.70, 1.50, 0.96, 1.5),
    (2.2, 11.0, 'TRJ',   8.0, 1.00, 1600.0, 2.00, 1.15, 0.95, 2.5),
    (3.0, 15.0, 'TRJ',  11.0, 1.00, 1850.0, 2.30, 1.00, 0.94, 3.5),
    (3.5, 18.0, 'TRJ↔DMRJ', 13.0, 1.00, 2000.0, 2.60, 1.00, 0.93, 4.0),
    (4.5, 19.0, 'DMRJ', 14.0, 1.00, 2150.0, 3.40, 1.00, 0.90, 4.5),
    (5.5, 20.0, 'DMRJ', 14.0, 2.00, 2350.0, 4.80, 1.00, 0.88, 5.0),
    (6.0, 21.0, 'DMRJ', 14.0, 2.30, 2500.0, 6.20, 1.00, 0.87, 5.0),
]
RAMP_FRAC = (0.34, 0.33, 0.33)   # 3단 램프 꺾임 분배 (δ1, δ2, δ3)


def flight_points():
    out = []
    for (M, hkm, mode, de, Mi, Tt7, eps, pib, pib_boost, bleed) in POINTS:
        h = hkm * 1000.0
        T0, p0, rho0 = isa(h)
        a0 = math.sqrt(GAM_A * R * T0)
        V0 = M * a0
        q0 = 0.5 * rho0 * V0 * V0
        Tt = T0 * (1.0 + (GAM_A - 1.0) / 2.0 * M * M)
        pt = p0 * (1.0 + (GAM_A - 1.0) / 2.0 * M * M) ** (GAM_A / (GAM_A - 1.0))
        # 캡처 면적: 비행 시 무유출(zero spillage) 질량포획 1.0 kg/s
        if M >= 0.30:
            Ac = M_DOT / (rho0 * V0)
            note_cap = 'ρ₀V₀ 포획'
        else:
            Mface = 0.50      # 정지: 벨마우스 면 마하 0.50 가정
            Ac = M_DOT / (rho0 * a0 * Mface)
            note_cap = '벨마우스 M 0.50 가정'
        # ---- 램프 압축 (외압축)
        Mloc = M
        p_loc = p0
        T_loc = T0
        pt_ratio = 1.0
        shocks = []
        cum = 0.0
        if M >= 1.05 and de > 0:
            for i, fr in enumerate(RAMP_FRAC):
                d = de * fr
                cum += d
                M2, p21, T21, pt21, beta = obl_shift(Mloc, d)
                p_loc = p_loc * p21
                T_loc = T_loc * T21
                pt_ratio *= pt21
                shocks.append(dict(panel=i + 1, delta=d, cum=cum, beta=beta, M_in=Mloc,
                                   Mn=Mloc * math.sin(math.radians(beta)), p_ratio=p21,
                                   T_ratio=T21, pt_ratio=pt21, M_out=M2,
                                   p_static=p_loc, T_static=T_loc))
                Mloc = M2
        else:
            # 아음속 — 램프는 사실상 압축하지 않음 (확산 손실만)
            pt_ratio = 1.0 if M < 0.05 else 0.998
            Mloc = M
        # ---- 내부 등엔트로피 압축 → 목(또는 격리부 입구)
        Mi_eff = Mi if Mi > 1.0 else 1.0
        A_over_Astar = area_ratio(Mi_eff) if M > 1.0 else 1.0
        # 목 면적 (연속방정식: ṁ = K p_t A* / √T_t, 뒤에 A/A*(Mi)를 곱)
        p_t1 = pt * pt_ratio
        Astar = M_DOT * math.sqrt(Tt) / (K_AIR * p_t1)
        At = Astar * A_over_Astar
        h_c = Ac / W_IN
        h_t = At / W_IN
        CR = Ac / At
        CRK = cr_kantrowitz(M) if M > 1.0 else float('nan')
        CRisen = area_ratio(M) if M > 1.0 else float('nan')
        # 압력회복률: 램프 경사충격 + (초음속이면 격리부 충격파열) / (아음속이면 확산부)
        if M <= 1.0:
            pi_d = 0.995 if M < 0.05 else 0.990
            pi_iso = float('nan')
        elif Mi <= 1.0:
            pi_iso = 0.99 * 0.98 * 0.96   # 목 종단충격파(약) + 아음속 확산 + 블리드·경계층 손실
            if M <= 1.6:
                pi_iso = 0.985            # 약한 수렴 확산(충격 손실 거의 없음)
            pi_d = pt_ratio * pi_iso
        else:
            pi_iso = 0.92 * 0.98            # 격리부 충격파열 + 블리드·경계층 손실
            pi_d = pt_ratio * pi_iso
        # 시동(가변 목) — 0.85 CR_K로 열었다 닫음
        if M > 1.0:
            CRst = 0.85 * CRK
            At_st = Ac / CRst
            h_tst = At_st / W_IN
        else:
            CRst = 1.0
            At_st = At
            h_tst = h_t
        # 블리드 — 포획 유량의 bleed%를 목 앞 램프/코울 다공 슬롯에서 뺌
        m_bleed = M_DOT * bleed / 100.0
        # 블리드 유량: 목 직전 총압의 정압(마하 1.0) 슬롯·다공 (Cd 0.70, 개공률 0.62)
        p_bl = p_t1 * (1.0 + 0.2) ** (-3.5)
        T_bl = Tt
        a_bl = math.sqrt(GAM_A * R * T_bl)
        V_bl = a_bl
        rho_bl = p_bl / (R * T_bl)
        A_bleed = m_bleed / (0.70 * rho_bl * V_bl) / 0.62   # 다공 개공률 0.62
        out.append(dict(M=M, h_km=hkm, mode=mode, T0=T0, p0=p0, rho0=rho0, a0=a0, V0=V0, q0=q0,
                        Tt0=Tt, pt0=pt, Ac=Ac, h_c=h_c, note_cap=note_cap,
                        delta_e=de, deltas=[de * f for f in RAMP_FRAC], shocks=shocks,
                        M_ramp_out=Mloc, pi_ramp=pt_ratio, Mi=Mi, pi_iso=pi_iso, pi_d=pi_d,
                        p_t1=p_t1, Astar=Astar, At=At, h_t=h_t, CR=CR, CRK=CRK, CRisen=CRisen,
                        CR_start=CRst, At_start=At_st, h_t_start=h_tst,
                        throat_stroke=(h_tst - h_t) * 1000.0,
                        bleed_pct=bleed, m_bleed=m_bleed, A_bleed=A_bleed,
                        T_t7=Tt7, eps=eps, pi_boost=pib_boost, pi_b=pib_boost and pib,
                        bleed_pct_=bleed))
    return out


# ------------------------------------------------------------------ 노즐
def nozzle_point(M, mode_pt, Tt7, eps, pib_boost, pib, bleed_pct=0.0):
    """가변 C-D 노즐 1D 성능 — 목 면적·NPR·CF·추력·분리 판정"""
    Tt0 = mode_pt['Tt0']
    pt0 = mode_pt['pt0']
    T0 = mode_pt['T0']
    p0 = mode_pt['p0']
    V0 = mode_pt['V0']
    pi_d = mode_pt['pi_d']
    # 연료비 — 블리드로 빠진 공기를 뺀 엔진 통과 유량 기준
    mdot_air = M_DOT * (1.0 - bleed_pct / 100.0)
    f = CP_G * (Tt7 - Tt0) / (ETA_B * LHV - CP_G * Tt7)
    f = max(f, 0.0)
    mdot7 = mdot_air * (1.0 + f)
    pt7 = pt0 * pi_d * pib * pib_boost
    A8 = mdot7 * math.sqrt(Tt7) / (K_GAS * pt7)
    Ae = A8 * eps
    NPR = pt7 / p0
    NPR_crit = ((GAM_N + 1.0) / 2.0) ** (GAM_N / (GAM_N - 1.0))
    choked = NPR >= NPR_crit
    # 출구 마하(초음속 해)
    Me = 3.5
    for _ in range(80):
        lo, hi = 1.0001, 6.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if area_ratio(mid, GAM_N) < eps:
                lo = mid
            else:
                hi = mid
        Me = 0.5 * (lo + hi)
        break
    Te = isen_T(Tt7, Me, GAM_N)
    pe = pt7 * isen_p(1.0, Me, GAM_N)
    ve = Me * math.sqrt(GAM_N * R_N * Te)
    ve_ideal = math.sqrt(2.0 * CP_N * Tt7 * (1.0 - (1.0 / NPR) ** ((GAM_N - 1.0) / GAM_N)))
    # 완전팽창 면적비 (NPR)
    if NPR > 1.0:
        Me_id = math.sqrt((NPR ** ((GAM_N - 1.0) / GAM_N) - 1.0) * 2.0 / (GAM_N - 1.0))
        eps_id = area_ratio(Me_id, GAM_N)
    else:
        eps_id = 1.0
        Me_id = 1.0
    # 박리 판정(Summerfield): 벽면 정압이 0.4 p_a 아래로 떨어지면 박리
    separated = False
    if pe < 0.4 * p0 and eps > 1.0:
        separated = True
    # 추력계수 (부착 가정)
    pe_over_pt = pe / pt7
    padj = (sorted([pe_over_pt, 1.0 / NPR])[0] if NPR > 1 else min(pe_over_pt, 1.0 / NPR))
    # CF = momentum term + pressure term
    CF = 0.0
    if NPR > 1.0:
        # F/(pt At) = gam*Me^2*(pe/pt)*eps + (pe/pt - 1/NPR)*eps  (운동량+압력)
        CF = GAM_N * Me * Me * pe_over_pt * eps + (pe_over_pt - 1.0 / NPR) * eps
        if separated:
            # 박리 모사: 박리점 벽면압 0.4 p_a 가 되는 면적비까지 팽창, 그 뒤는 기저압=p_a
            # p/pt = 0.4/NPR 에 해당하는 M_sep
            ratio = 0.4 / NPR if NPR > 1 else 0.5
            ratio = max(min(ratio, 0.999), 1e-6)
            Msep = math.sqrt((ratio ** (-(GAM_N - 1.0) / GAM_N) - 1.0) * 2.0 / (GAM_N - 1.0))
            Msep = max(Msep, 1.0001)
            eps_s = area_ratio(Msep, GAM_N)
            pe_s = 0.4 * p0
            CF_sep = GAM_N * Msep * Msep * (pe_s / pt7) * eps_s + (pe_s - p0) / pt7 * eps_s
            CF = max(CF_sep, 0.0)
        F = CF * pt7 * A8
    else:
        F = 0.0
    # 수정: 추력 = 운동량식으로도 계산해 대조
    F_mom = mdot7 * ve - M_DOT * V0 + (pe - p0) * Ae
    if separated:
        ratio = max(min(0.4 / NPR, 0.999), 1e-6) if NPR > 1 else 0.5
        Msep = max(math.sqrt((ratio ** (-(GAM_N - 1.0) / GAM_N) - 1.0) * 2.0 / (GAM_N - 1.0)), 1.0001)
        eps_s = area_ratio(Msep, GAM_N)
        Te_s = isen_T(Tt7, Msep, GAM_N)
        ve_s = Msep * math.sqrt(GAM_N * R_N * Te_s)
        F_mom = mdot7 * ve_s - M_DOT * V0 + (0.4 * p0 - p0) * (A8 * eps_s)
    mfuel = mdot7 - mdot_air     # 연료 유량 [kg/s]
    Isp = F_mom / (mfuel * G0) if mfuel > 1e-9 else 0.0
    TSFC = 3600.0 * mfuel / F_mom if F_mom > 0 else 0.0
    h8 = A8 / W_NOZ
    he = Ae / W_NOZ
    theta_flap = math.degrees(math.asin(max(min((he - h8) / L_FLAP, 0.999), -0.999)))
    return dict(f=f, mdot7=mdot7, mdot_air=mdot_air, mfuel=mdot7 - mdot_air, pt7=pt7,
                h8=h8, he=he, theta_flap=theta_flap, A8=A8, Ae=Ae, eps=eps, NPR=NPR, NPR_crit=NPR_crit, choked=choked, Me=Me, Te=Te, pe=pe,
                ve=ve, ve_ideal=ve_ideal, eps_ideal=eps_id, separated=separated,
                CF=CF, F=F_mom, F_CF=CF * pt7 * A8, Isp=Isp, TSFC=TSFC,
                Tt7=Tt7, pe_over_pa=pe / p0)


def nozzle_schedule(pts):
    rows = []
    for i, p in enumerate(pts):
        M, hkm, mode, de, Mi, Tt7, eps, pib, pib_boost, bleed = POINTS[i]
        n = nozzle_point(M, p, Tt7, eps, pib_boost, pib, bleed)
        rows.append(n)
    return rows


# ------------------------------------------------------------------ 하중·기구
def load_calc(pts, noz):
    """램프·발산 플랩 공력 하중과 액추에이터 힘 (설계점 M3.5, M6 등)"""
    out = []
    for i, p in enumerate(pts):
        M = p['M']
        q0 = p['q0']
        # 램프 패널별 정압(외부 램프면) — 경사충격 뒤 정압, 패널 윗면(노즐 쪽)은 목 정압
        p_throat = p['p_t1'] * (1.0 + 0.2 * 1.0) ** (-3.5) if M > 1 else p['pt0'] * 0.98
        # 각 패널의 평균 정압: 전단 패널은 자유류 정압, 충격파를 지난 패널은 그 뒤 정압
        p_out = []
        p_prev = p['p0']
        for sh in p['shocks']:
            p_out.append(0.5 * (p_prev + sh['p_static']))
            p_prev = sh['p_static']
        while len(p_out) < 3:
            p_out.append(p['p0'] if M < 1 else p['p0'] * 1.0)
        if M < 1.0 or not p['shocks']:
            # 아음속: 램프면 정압은 거의 정압 수준 (다만 정체 압력의 일부)
            p_out = [p['p0'] * 1.02, p['p0'] * 1.05, p['p0'] * 1.08]
        # 플랜지·실 등으로 뒤쪽(내부) 기준압: 목 정압보다 낮은 초킹 전 압력 평균
        Fn = []       # 패널 수직력 [N]
        Mh = []       # 힌지 모멘트 [N m]
        for k in range(3):
            L = L_RAMP[k]
            A = W_IN * L
            # 압력차: 외부(램프 윗면)는 p_out, 뒤쪽은 코울 내부 압력(대략 p0~p_throat의 평균)
            dp = p_out[k] - p['p0'] if M > 1 else (p_out[k] - p['p0'])
            F = dp * A
            arm = L / 2.0
            Fn.append(F)
            Mh.append(F * arm)
        # 액추에이터: 3단 램프를 링크(지레비 r=25 mm)로 구동, 합 모멘트 + 실 마찰(50 N·m/패널 환산)
        M_tot = sum(Mh)
        F_seal = 120.0   # 실 마찰·베어링 마찰 등가 힘 [N] (지레 팔에 환산)
        F_act = (M_tot / 0.025 + F_seal) if M > 0.3 else F_seal
        SF = 1.5
        # ---- 발산 플랩 하중: 목~출구 등엔트로피 정압 분포를 20개 조각으로 수치 적분
        nz = noz[i]
        L_flap = L_FLAP
        n_strip = 20
        dx = L_flap / n_strip
        F_flap = 0.0
        M_flap = 0.0
        eps_n = nz['eps']
        Apr = 1.0
        # 플랩을 따라 면적비 1 → eps로 선형 증가, 각 조각의 등엔트로피 정압(또는 박리압 0.4 p0)
        for k in range(n_strip):
            ar = 1.0 + (eps_n - 1.0) * (k + 0.5) / n_strip
            lo, hi = 1.0001, 6.0
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                if area_ratio(mid, GAM_N) < ar:
                    lo = mid
                else:
                    hi = mid
            Mk = 0.5 * (lo + hi)
            pk = nz['pt7'] * (1.0 + (GAM_N - 1.0) / 2.0 * Mk * Mk) ** (-GAM_N / (GAM_N - 1.0))
            if nz['separated']:
                pk = max(pk, 0.4 * p['p0'])
            xk = (k + 0.5) * dx
            dF = max(pk - p['p0'], 0.0) * W_NOZ * dx
            F_flap += dF
            M_flap += dF * xk
        F_act_n = M_flap / 0.050 + 80.0
        out.append(dict(M=M, q0=q0, p_throat=p_throat, p_panel=p_out, Fn=Fn, Mh=Mh,
                        M_hinge=M_tot, F_act=F_act, F_act_design=F_act * SF,
                        F_flap=F_flap, M_flap=M_flap, F_act_noz=F_act_n,
                        F_act_noz_design=F_act_n * SF))
    return out


# ------------------------------------------------------------------ 열·냉각
def bartz(Tt, pt, At, mdot, Dt, gamma=GAM_N, Rg=R_N, cp=CP_N, Tw=900.0, sigma=0.6):
    """Bartz 목 열전달 계수 [W/(m²K)] (SI 간이형)"""
    mu = 6.5e-5 * (Tt / 2000.0) ** 0.65          # 점성 근사 [Pa s]
    Pr = 0.88
    G = mdot / At
    hg = 0.026 * (mu ** 0.2 * cp / Pr ** 0.6) * G ** 0.8 * Dt ** (-0.2) * sigma
    Taw = Tt * 0.95
    q = hg * (Taw - Tw)
    return hg, q, Taw, mu


def thermal_calc(pts, noz):
    rows = []
    for i, p in enumerate(pts):
        nz = noz[i]
        At = nz['A8']
        mdot = nz['mdot7']
        # 수력직경: 2D 슬롯 목 (폭 100 mm × 높이 h) → Dh = 4A/P ≈ 2h (h<<W)
        h = At / W_NOZ
        Dh = 4.0 * At / (2.0 * (W_NOZ + h))
        Tt = nz['Tt7']
        pt = nz['pt7']
        Tw = 850.0 + 0.06 * Tt      # 1차 벽면온도 가정 (재료별 검토는 5부)
        hg, q, Taw, mu = bartz(Tt, pt, At, mdot, Dh, Tw=Tw)
        # 냉각수: 재킷 통로 2 mm×8 mm × (목 둘레), 유량은 열량에서
        Q = q * At * 3.0            # 목 부근 열부하(목 면적 × 3배 확장 가정) [W]
        dTw = 25.0
        cp_w = 4180.0
        mdot_w = Q / (cp_w * dTw)
        # 대류 열전달 (물): 채널 Dh=4 mm, Nu=0.023 Re^0.8 Pr^0.4
        Ach = 2.0e-3 * 8.0e-3
        Dh_w = 4.0 * Ach / (2.0 * (2.0e-3 + 8.0e-3))
        mu_w = 4.0e-4
        k_w = 0.65
        Pr_w = 3.0
        V_w = mdot_w / (1000.0 * Ach)
        Re = 1000.0 * V_w * Dh_w / mu_w
        Nu = 0.023 * Re ** 0.8 * Pr_w ** 0.4
        hc = Nu * k_w / Dh_w
        # 벽면 온도 (기체 hg, 벽 재질·두께, 냉각 hc)
        # M 4.5 이하: Inconel 718 3.0 mm (k=20 W/mK), M 5.5 이상: TZM 2.5 mm (k=120 W/mK)
        if p['M'] >= 5.0:
            tw, kw, wmat = 0.0025, 120.0, 'TZM 2.5 mm'
        else:
            tw, kw, wmat = 0.003, 20.0, 'Inconel 718 3.0 mm'
        Tcool = 333.15     # 냉각수 기준 60 °C
        Rtot = 1.0 / hg + tw / kw + 1.0 / hc
        q1 = (Taw - Tcool) / Rtot
        Twall_gas = Taw - q1 / hg
        Twall_water = Tcool + q1 / hc
        # 압력강하 (채널 길이 0.25 m)
        Lc = 0.25
        fD = 0.3164 * Re ** (-0.25) if Re > 2000 else 64.0 / max(Re, 1.0)
        dp = fD * Lc / Dh_w * 0.5 * 1000.0 * V_w ** 2
        rows.append(dict(M=p['M'], Dh=Dh, hg=hg, q=q, Taw=Taw, Q=Q, mdot_w=mdot_w, Re=Re, hc=hc,
                         Twall_gas=Twall_gas, Twall_water=Twall_water, dp=dp, V_w=V_w,
                         Tw_guess=Tw, wmat=wmat, q_wall=q1))
    return rows


def thermal_expansion():
    """재질별 열팽창 — 목 높이 10 mm(기준 M3.5)에 대한 ΔL, 간극"""
    mats = [('Inconel 718', 13.0e-6, 1000.0), ('SUS316L', 16.0e-6, 800.0),
            ('TZM (Mo 합금)', 5.3e-6, 1300.0), ('C-SiC 복합재', 4.5e-6, 1400.0),
            ('Hastelloy X', 14.5e-6, 1100.0), ('Ti-6Al-4V', 9.0e-6, 600.0)]
    out = []
    L = 0.100   # 대표 길이 100 mm
    for name, alpha, Tmax in mats:
        dT = Tmax - 293.0
        dL = alpha * L * dT
        out.append(dict(mat=name, alpha=alpha * 1e6, Tmax=Tmax, dT=dT, dL_mm=dL * 1000.0))
    return out


# ------------------------------------------------------------------ 모드 전환 트랜지언트
def transient_calc(pts, noz):
    """M3.5 전환: 노즐 목을 서보로 닫/열 때 연소실 압력 피크 (0D 체적 평형)"""
    i = 5   # M3.5
    p = pts[i]
    nz = noz[i]
    # 체적: 격리부 + 연소실 = 6.5 L
    V = 8.0e-3
    # 전환 전(램제트 아음속, T_t7 1,700 K) → 전환 후(DMRJ, T_t7 2,000 K)
    T_before = 1700.0
    T_after = 2000.0
    # 유입은 흡입구 목에서 초킹: ṁ_in = K_AIR p_t1 At_in / √Tt
    mdot_in = M_DOT
    pt_in = p['p_t1'] * p['pi_ramp'] if p['shocks'] else p['p_t1']
    # 전환 전후 정상 노즐 목 면적: T가 오르면 A8 ∝ √T (같은 p_t, mdot) 
    A8_before = nz['A8'] * math.sqrt(T_before / T_after)
    A8_after = nz['A8']
    # 시나리오: 히터(연소) T_t 가 0.15 s 동안 T_before→T_after로 오르는데,
    # 노즐 목은 서보가 정해진 시간 τ_slew 동안 A8_before→A8_after로 직선 이동
    # 0D 지배방식: V/(R T) dp/dt = ṁ_in − ṁ_out,  ṁ_out = K_GAS p A8(t)/√T
    Rg = R_N
    dt = 1e-4
    results = {}
    for tau_slew in (0.05, 0.15, 0.30, 0.60, 1.20):
        t = 0.0
        pch = 1.0   # p_t / p_t_nom
        pmax = 1.0
        tmax = 0.0
        # 정상 상태 압력: ṁ_in √T / (K_GAS A8_after)
        p_nom = mdot_in * math.sqrt(T_after) / (K_GAS * A8_after)
        pch = 1.0
        hist = []
        while t < 1.5:
            T = T_before + (T_after - T_before) * min(t / 0.15, 1.0)
            if t < tau_slew:
                A8 = A8_before + (A8_after - A8_before) * (t / tau_slew)
            else:
                A8 = A8_after
            pabs = pch * p_nom
            mdot_out = K_GAS * pabs * A8 / math.sqrt(T) if t > 0.02 else mdot_in
            dpdt = (mdot_in - mdot_out) * Rg * T / V
            pch += dpdt / p_nom * dt
            if pch > pmax:
                pmax = pch
                tmax = t
            if abs(t - round(t, 1)) < dt / 2:
                hist.append([round(t, 2), round(pch, 3)])
            t += dt
        results[f'{tau_slew:.2f}'] = dict(tau=tau_slew, pmax=pmax, tmax=tmax,
                                          p_rise_pct=(pmax - 1.0) * 100.0, hist=hist)
    return dict(A8_before=A8_before, A8_after=A8_after, p_nom=p_nom, V=V,
                T_before=T_before, T_after=T_after, cases=results,
                dp=dict(A8_before=A8_before * 1e4, A8_after=A8_after * 1e4))


# ------------------------------------------------------------------ 손계산 예제(계산기 검산용)
def handcalc(pts, noz, th, ld):
    hc = {}
    p = pts[5]   # M3.5
    n = noz[5]
    # 예제 1: M3.5 램프각 → 경사충격파 압력회복
    hc['ex1'] = dict(M=3.5, delta1=p['deltas'][0], delta2=p['deltas'][1], delta3=p['deltas'][2],
                     betas=[s['beta'] for s in p['shocks']],
                     pt_ratios=[s['pt_ratio'] for s in p['shocks']],
                     pi_ramp=p['pi_ramp'], pi_d=p['pi_d'],
                     CRK=p['CRK'], CR=p['CR'], CRisen=p['CRisen'])
    # 예제 2: M5.0 (보간 대신 별도 계산: h 19 km)
    T0, p0, rho = isa(19000.0)
    M = 5.0
    Tt = T0 * (1 + 0.2 * M * M)
    pt = p0 * (1 + 0.2 * M * M) ** 3.5
    V0 = M * math.sqrt(GAM_A * R * T0)
    Ac = M_DOT / (rho * V0)
    de = 14.0
    Mloc = M
    ptr = 1.0
    sh = []
    for fr in RAMP_FRAC:
        Mloc2, p21, T21, pt21, beta = obl_shift(Mloc, de * fr)
        sh.append(dict(delta=de * fr, beta=beta, pt=pt21, Mout=Mloc2))
        ptr *= pt21
        Mloc = Mloc2
    CRK = cr_kantrowitz(M)
    CRis = area_ratio(M)
    pi_d = ptr * 0.92
    A_t = M_DOT * math.sqrt(Tt) / (K_AIR * pt * ptr) * area_ratio(2.0)
    hc['ex2'] = dict(T0=T0, p0=p0, Tt=Tt, pt=pt, V0=V0, Ac=Ac, h_c=Ac / W_IN,
                     de=de, shocks=sh, pi_ramp=ptr, pi_d=pi_d, CRK=CRK, CRisen=CRis,
                     CR=Ac / A_t, At=A_t, h_t=A_t / W_IN, M_after=Mloc)
    # 예제 3: Kantrowitz 시동 한계 (M3.5) 및 시동 목 높이
    hc['ex3'] = dict(M=3.5, CRK=p['CRK'], CR_start=p['CR_start'], At_start=p['At_start'],
                     h_t_start=p['h_t_start'], h_t=p['h_t'], stroke=p['throat_stroke'])
    # 예제 4: 램프 힌지 모멘트·액추에이터 힘 (M3.5)
    l = ld[5]
    hc['ex4'] = dict(M=3.5, p_panel=l['p_panel'], Fn=l['Fn'], Mh=l['Mh'], M_hinge=l['M_hinge'],
                     F_act=l['F_act'], F_act_design=l['F_act_design'])
    # 예제 5: 노즐 목 면적·NPR·추력계수 (M3.5)
    hc['ex5'] = dict(M=3.5, pt7=n['pt7'], Tt7=n['Tt7'], f=n['f'], mdot7=n['mdot7'], A8=n['A8'],
                     NPR=n['NPR'], eps=n['eps'], Me=n['Me'], pe=n['pe'], CF=n['CF'],
                     F=n['F'], Isp=n['Isp'], eps_ideal=n['eps_ideal'], separated=n['separated'])
    # 예제 6: Bartz 목 열유속과 냉각수 유량 (M5.0 별도)
    At5 = M_DOT * math.sqrt(2500.0) / (K_GAS * (pt * ptr * 0.90 * 0.90)) if False else None
    # M3.5 기준으로 간이 검산
    t = th[5]
    hc['ex6'] = dict(M=3.5, hg=t['hg'], q=t['q'], Taw=t['Taw'], Q=t['Q'], mdot_w=t['mdot_w'],
                     hc=t['hc'], Twall_gas=t['Twall_gas'], dp=t['dp'])
    return hc


# ------------------------------------------------------------------ CSV
def write_csv(name, rows, cols):
    path = os.path.join(WORK, name)
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow(r)
    return path


def main():
    pts = flight_points()
    noz = nozzle_schedule(pts)
    ld = load_calc(pts, noz)
    th = thermal_calc(pts, noz)
    te = thermal_expansion()
    tr = transient_calc(pts, noz)
    hcv = handcalc(pts, noz, th, ld)

    D = dict(K_AIR=K_AIR, K_GAS=K_GAS, W_IN=W_IN, W_NOZ=W_NOZ, L_RAMP=L_RAMP,
             L_COWL=L_COWL, L_NOZ=L_NOZ, M_DOT=M_DOT,
             points=pts, nozzle=noz, loads=ld, thermal=th, expansion=te,
             transient=tr, handcalc=hcv,
             zero=dict(
                 A8_M35_cm2=noz[5]['A8'] * 1e4, At_M35_cm2=pts[5]['At'] * 1e4,
                 CR_M35=pts[5]['CR'], pi_d_M35=pts[5]['pi_d'],
                 h_c_M35_mm=pts[5]['h_c'] * 1000, h_t_M35_mm=pts[5]['h_t'] * 1000,
                 F_M35=noz[5]['F'], Isp_M35=noz[5]['Isp'], NPR_M35=noz[5]['NPR']))
    json.dump(D, open(os.path.join(WORK, 'calcs_all.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

    # CSV 1 — 운용점·흡입구
    rows = []
    for p, n in zip(pts, noz):
        rows.append([p['M'], p['h_km'], p['mode'], round(p['T0'], 1), round(p['p0'] / 1000, 2),
                     round(p['V0'], 0), round(p['q0'] / 1000, 1), round(p['Tt0'], 1),
                     round(p['pt0'] / 1000, 1), round(p['Ac'] * 1e4, 1), round(p['h_c'] * 1000, 1),
                     round(p['deltas'][0], 2), round(p['deltas'][1], 2), round(p['deltas'][2], 2),
                     round(p['pi_ramp'], 4), round(p['pi_d'], 4),
                     round(p['CRK'], 3) if p['CRK'] == p['CRK'] else '',
                     round(p['CRisen'], 2) if p['CRisen'] == p['CRisen'] else '',
                     round(p['CR'], 3), round(p['At'] * 1e4, 2), round(p['h_t'] * 1000, 2),
                     round(p['CR_start'], 3), round(p['At_start'] * 1e4, 2),
                     round(p['h_t_start'] * 1000, 2), round(p['throat_stroke'], 2),
                     p['bleed_pct'], round(p['m_bleed'] * 1000, 1), round(p['A_bleed'] * 1e4, 2)])
    write_csv('flight_inlet.csv', rows,
              ['M', 'h_km', 'mode', 'T0_K', 'p0_kPa', 'V0_mps', 'q0_kPa', 'Tt0_K', 'pt0_kPa',
               'Ac_cm2', 'hc_mm', 'd1_deg', 'd2_deg', 'd3_deg', 'pi_ramp', 'pi_d', 'CR_K',
               'CR_isen', 'CR_design', 'At_cm2', 'ht_mm', 'CR_start', 'At_start_cm2',
               'ht_start_mm', 'stroke_mm', 'bleed_pct', 'mdot_bleed_gs', 'A_bleed_cm2'])

    # CSV 2 — 노즐
    rows = []
    for p, n in zip(pts, noz):
        rows.append([p['M'], p['mode'], round(n['Tt7'], 0), round(n['pt7'] / 1000, 1),
                     round(n['f'], 4), round(n['mdot7'], 4), round(n['A8'] * 1e4, 2),
                     round(n['eps'], 2), round(n['Ae'] * 1e4, 2), round(n['NPR'], 1),
                     round(n['Me'], 2), round(n['Te'], 0), round(n['pe'] / 1000, 1),
                     round(n['eps_ideal'], 2), round(n['CF'], 3), round(n['F'], 0),
                     round(n['Isp'], 0), round(n['h8'] * 1000, 2), round(n['he'] * 1000, 2), round(n['theta_flap'], 2),
                     'Y' if n['separated'] else 'N'])
    write_csv('nozzle_schedule.csv', rows,
              ['M', 'mode', 'Tt7_K', 'pt7_kPa', 'f', 'mdot7', 'A8_cm2', 'eps', 'Ae_cm2', 'NPR',
               'Me', 'Te_K', 'pe_kPa', 'eps_ideal', 'CF', 'F_N', 'Isp_s', 'h8_mm', 'he_mm', 'theta_flap_deg', 'separated'])

    # CSV 3 — 하중
    rows = []
    for p, l in zip(pts, ld):
        rows.append([p['M'], round(p['q0'] / 1000, 1), round(l['M_hinge'], 2),
                     round(l['F_act'], 1), round(l['F_act_design'], 1),
                     round(l['M_flap'], 2), round(l['F_act_noz'], 1), round(l['F_act_noz_design'], 1)])
    write_csv('loads.csv', rows,
              ['M', 'q0_kPa', 'M_hinge_Nm', 'F_act_N', 'F_act_design_N', 'M_flap_Nm',
               'F_act_noz_N', 'F_act_noz_design_N'])

    # CSV 4 — 열
    rows = []
    for t in th:
        rows.append([t['M'], round(t['Dh'] * 1000, 2), round(t['hg'], 0), round(t['q'] / 1e6, 3),
                     round(t['Taw'], 0), round(t['Q'] / 1000, 1), round(t['mdot_w'], 3),
                     round(t['Re'], 0), round(t['hc'], 0), round(t['Twall_gas'], 0),
                     round(t['Twall_water'], 0), round(t['dp'] / 1000, 2)])
    write_csv('thermal.csv', rows,
              ['M', 'Dh_mm', 'hg_Wm2K', 'q_MWm2', 'Taw_K', 'Q_kW', 'mdot_w_kgs', 'Re', 'hc_Wm2K',
               'Twall_gas_K', 'Twall_water_K', 'dp_kPa'])

    # summary
    with open(os.path.join(WORK, 'summary.txt'), 'w', encoding='utf-8') as f:
        f.write('== 운용점·흡입구 ==\n')
        f.write(' M   hkm  mode      Tt0   pt0kPa   Ac_cm2 hc_mm  de  d1/d2/d3    pi_d   CRK   CRis   CR    At_cm2 ht_mm stroke  bleed%  Abl_cm2\n')
        for p in pts:
            f.write('%4.1f %5.1f %-9s %6.1f %7.1f %7.1f %6.1f %4.1f %4.1f/%4.1f/%4.1f %6.3f %5.2f %6.2f %5.2f %7.2f %6.2f %6.2f %5.1f %6.2f\n' % (
                p['M'], p['h_km'], p['mode'], p['Tt0'], p['pt0'] / 1000, p['Ac'] * 1e4, p['h_c'] * 1000,
                p['delta_e'], *p['deltas'], p['pi_d'], p['CRK'] if p['CRK'] == p['CRK'] else -1,
                p['CRisen'] if p['CRisen'] == p['CRisen'] else -1, p['CR'], p['At'] * 1e4, p['h_t'] * 1000,
                p['throat_stroke'], p['bleed_pct'], p['A_bleed'] * 1e4))
        f.write('\n== 노즐 ==\n')
        f.write(' M   mode       Tt7   pt7kPa   A8_cm2  eps    Ae_cm2  NPR    Me   Te   pe_kPa eps_id  CF    F_N   Isp  sep choked  h8_mm he_mm theta\n')
        for p, n in zip(pts, noz):
            f.write('%4.1f %-9s %6.0f %8.1f %7.2f %5.2f %7.2f %6.1f %5.2f %5.0f %7.1f %6.2f %5.3f %5.0f %5.0f %s %6.2f %5.2f %5.2f\n' % (
                p['M'], p['mode'], n['Tt7'], n['pt7'] / 1000, n['A8'] * 1e4, n['eps'], n['Ae'] * 1e4,
                n['NPR'], n['Me'], n['Te'], n['pe'] / 1000, n['eps_ideal'], n['CF'], n['F'], n['Isp'],
                ('Y' if n['separated'] else 'N' + ('  ' if n['choked'] else ' UNCHOKED')), n['h8'] * 1000, n['he'] * 1000, n['theta_flap']))
        f.write('\n== 하중 ==\n')
        for p, l in zip(pts, ld):
            f.write(' M%4.1f M_hinge %7.1f Nm  F_act %7.1f N  design %7.1f N  M_flap %7.1f Nm  F_noz %7.1f N  design %7.1f N\n' % (
                p['M'], l['M_hinge'], l['F_act'], l['F_act_design'], l['M_flap'], l['F_act_noz'], l['F_act_noz_design']))
        f.write('\n== 열 ==\n')
        for t in th:
            f.write(' M%4.1f Dh %5.2f mm hg %6.0f hc %7.0f q %5.2f MW/m2 Q %6.1f kW mdot_w %5.3f kg/s Tw_g %5.0f K Tw_w %4.0f K dp %5.1f kPa  %s\n' % (
                t['M'], t['Dh'] * 1000, t['hg'], t['hc'], t['q'] / 1e6, t['Q'] / 1000, t['mdot_w'], t['Twall_gas'], t['Twall_water'], t['dp'] / 1000.0, t['wmat']))
        f.write('\n== 전환 트랜지언트 ==\n')
        for k, v in tr['cases'].items():
            f.write(' slew %s s : pmax %.3f (+%.1f%%) at %.2f s\n' % (k, v['pmax'], v['p_rise_pct'], v['tmax']))
        f.write('   A8 %.2f -> %.2f cm2, h8 %.2f -> %.2f mm (Δh %.2f mm)\n' % (tr['A8_before']*1e4, tr['A8_after']*1e4, tr['A8_before']/W_NOZ*1000, tr['A8_after']/W_NOZ*1000, (tr['A8_after']-tr['A8_before'])/W_NOZ*1000))
        f.write('\nK_AIR %.6f  K_GAS %.6f\n' % (K_AIR, K_GAS))
    print(open(os.path.join(WORK, 'summary.txt'), encoding='utf-8').read())


if __name__ == '__main__':
    main()
