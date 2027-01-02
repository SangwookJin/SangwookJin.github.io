# -*- coding: utf-8 -*-
"""챌린지 2 — 날개 면적 S 확대(k_S) 기체 스케일 재설계 트레이드오프 (2027-01-02)

기준 앵커(조합안 미적용): S0 = 1.0375 m2, m0 = 528.0 kg (W/S 508.9 kg/m2), 마진 -112 m/s,
건조 257.43 kg, AR 1.65, C_D0 0.0325, mu 0.025, rot 1.5 s, 정지 AB 3.4 kN,
타이어 <= 427 km/h, 이륙 중단 <= 3.5 km (mu_brake 0.3 보수 / 0.4 낙관), T/W >= 0.55.

날개 면적 배율 k_S = S/S0 만큼 날개를 키울 때 물리적으로 반드시 치러야 하는 대가:
 (1) 날개 구조 질량 증가 dm_wing = w_s * (S - S0),  w_s = 15 / 25 / 35 kg/m2 (낙관/중앙/보수).
     35 kg/m2 는 재진입 동압 285 kPa 열방호(TPS) 추가분(양면 ~10 kg/m2)을 포함한 상단.
     이 질량은 건조 질량에 더해지고, (a) 로켓 구간 질량비(점화·연소종료 질량 모두 증가),
     (b) 공기흡입 상승 구간 운반 손실(k_asc = 1.0815 m/s/kg)에 그대로 걸린다.
 (2) 항력 증가(dv_drag): C_D0 기준 면적 S0 중 날개 몫 f_w = 0.30 을 가정해
     A_D0(k_S) = S0*C_D0*[(1-f_w) + f_w*k_S] (절대 항력 면적), C_D0'(k_S) = C_D0[(1-f_w)/k_S + f_w].
     같은 양력(무게)로 비행하면 유도항력은 K W^2/(q S) 로 1/k_S 감소하므로 순 항력 변화는
       dD/D = beta*f_w*(k_S-1) - (1-beta)*(1 - 1/k_S),  beta = D0/(D0+Di) = 0.87 (q~35 kPa, CL~0.13)
     상승 구간의 총 항력 dv 손실 L_D0 = 500 m/s (C_D 항력계수 ±10 % -> ±50 m/s 민감도 앵커)에 곱한다.
 (3) 활주 스노우볼: 키운 S, 바뀐 C_D0'(k_S), 늘어난 질량으로 RK4 활주를 다시 풀어
     활주 연료 ΔF = flow*t_lof - 5.0 을 반복 수렴(5.2·5.3절과 같은 fixed point).

목표: ① 마진 0 (+112 m/s + 날개 대가), ② 마진 +50 (+162 + 날개 대가),
      ③ Isp 1,500 s 캡 (+341 + 날개 대가).  참고: 현실 문헌 중앙값(+500~+650) 판정.
"""
import math, json, sys
import os as _os; sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from takeoff_calc import simulate, v_stall, S_REF, G, CLMAX, K_IND

S0 = S_REF                 # 1.0375 m2
M0_BASE = 528.0
DRY0 = 257.43
AR0 = 1.65
CD0_0 = 0.0325
MU_ROLL = 0.025
CL_ROLL = 0.15
T_ROT = 1.5
DT = 0.002
F_AB = 3400.0

VE = 330.0 * 9.80665
O_F = 2.5
RHO_JP7 = 0.793
RHO_LOX = 1.141
TANK_FRAC = 0.10
K_ASC = 15.0 / 13.87
JP7_AIR = 87.47
JP7_TO_BASE = 5.0
RP_BASE = 172.8
M_IGN0 = M0_BASE - (JP7_AIR + JP7_TO_BASE)      # 435.53
M_BURN0 = M_IGN0 - RP_BASE                       # 262.73
FLOW = 1.68e-4 * F_AB                            # 0.5712 kg/s
T_REACTION = 1.0
MU_BRAKE_HI = 0.30   # 보수
MU_BRAKE_LO = 0.40   # 낙관
V_TIRE_MAX = 427.0 / 3.6                         # 118.611 m/s
RUNWAY_MAX_KM = 3.5
TW_MIN = 0.55

# --- 날개 확대 대가 모델 상수 ---
F_WING = 0.30        # C_D0 중 날개 몫 (fuselage wetted ~6.9 m2 vs wing 양면 ~2.08 m2 -> 0.23~0.35)
BETA = 0.87          # 기준 상승 통로(q~35 kPa, CL~0.13)에서 양력 0(마찰/기생) 항력 몫
L_D0 = 500.0         # 상승 구간 총 항력 dv 손실 [m/s] (±10 % C_D -> ±50 m/s 앵커)
KW = {'opt': 15.0, 'mid': 25.0, 'con': 35.0}
KW_LABEL = {'opt': '낙관 15', 'mid': '중앙 25', 'con': '보수 35'}
TARGETS = [
    ('sc1', '① 모델 기준 마진 0', 112.0, -112.0),
    ('sc2', '② 모델 기준 마진 +50', 162.0, -112.0),
    ('sc3', '③ Isp 1,500 s 캡 + 마진 0', 341.0, -341.0),
]
KS_MAIN = [1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60]


def mix_vol(P):
    return (P / (1.0 + O_F)) / RHO_JP7 + (P * O_F / (1.0 + O_F)) / RHO_LOX


def cd0_scaled(kS, fw=F_WING):
    """새 기준면적 S=S0*kS 로 정의한 C_D0 (절대 항력 면적은 (1-fw)+fw*kS 배)."""
    return CD0_0 * ((1.0 - fw) / kS + fw)


def drag_frac(kS, fw=F_WING, beta=BETA, mode='net'):
    """같은 q·무게에서 날개 면적 배율 kS 에 따른 총 항력의 상대 변화 dD/D.
    mode='net' : 기생(마찰·파) 항력 증가 + 고정 양력의 유도항력 감소(1/kS) 반영.
    mode='zl'  : 기생 항력 증가만(유도항력 감소는 인정하지 않는 보수 상한).
    """
    zl = beta * fw * (kS - 1.0)
    if mode == 'zl':
        return zl
    return zl - (1.0 - beta) * (1.0 - 1.0 / kS)


def dv_drag(kS, fw=F_WING, beta=BETA, mode='net'):
    return -L_D0 * drag_frac(kS, fw, beta, mode)


def recovery_parts(P, kS, dm_wing, mode='net'):
    """P(로켓 추진제 JP-7+LOX), 날개 질량 dm_wing, 면적 배율 kS 에 대한 회복 dv 성분."""
    St = TANK_FRAC * P
    m_ign = M_IGN0 + dm_wing + P + St
    m_burn = M_BURN0 + dm_wing + St
    dv_rock = VE * math.log(m_ign / m_burn) - VE * math.log(M_IGN0 / M_BURN0)
    dv_carry = -K_ASC * (dm_wing + P + St)
    dv_drag_pen = dv_drag(kS, mode=mode)
    return dict(dv_rock=dv_rock, dv_carry=dv_carry, dv_drag=dv_drag_pen,
                total=dv_rock + dv_carry + dv_drag_pen, S_tank=St)


def recovery(P, kS, dm_wing, mode='net'):
    return recovery_parts(P, kS, dm_wing, mode)['total']


def solve_P(target, kS, dm_wing, mode='net'):
    """recovery(P) = target 이 되는 P [kg] (단조 증가 구간). 없으면 None."""
    f0 = recovery(0.0, kS, dm_wing, mode)
    if f0 >= target:
        return 0.0
    if recovery(400.0, kS, dm_wing, mode) < target:
        return None
    lo, hi = 0.0, 400.0
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if recovery(mid, kS, dm_wing, mode) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def takeoff_fixed_point(P, kS, dm_wing, m0_guess=None):
    S = S0 * kS
    cd0 = cd0_scaled(kS)
    St = TANK_FRAC * P
    dF = 6.0 if m0_guess is None else max(m0_guess - (M0_BASE + dm_wing + P + St), 0.0)
    m0 = M0_BASE + dm_wing + P + St + dF
    r = None
    hist = 0
    for it in range(120):
        r = simulate(m=m0, F0=F_AB, mu=MU_ROLL, cd0=cd0, cl_roll=CL_ROLL, t_rot=T_ROT,
                     dt=DT, clmax=CLMAX, k_ind=K_IND, s=S)
        fuel_req = FLOW * r['t_lof']
        dF_new = max(fuel_req - JP7_TO_BASE, 0.0)
        m0_new = M0_BASE + dm_wing + P + St + dF_new
        hist = it + 1
        if abs(m0_new - m0) < 1e-7:
            m0 = m0_new
            r = simulate(m=m0, F0=F_AB, mu=MU_ROLL, cd0=cd0, cl_roll=CL_ROLL, t_rot=T_ROT,
                         dt=DT, clmax=CLMAX, k_ind=K_IND, s=S)
            fuel_req = FLOW * r['t_lof']
            dF_new = max(fuel_req - JP7_TO_BASE, 0.0)
            break
        m0 = m0_new
    v = r['v_lof']
    stop_lo = v * T_REACTION + v * v / (2.0 * MU_BRAKE_LO * G)
    stop_hi = v * T_REACTION + v * v / (2.0 * MU_BRAKE_HI * G)
    return dict(m0=m0, S=S, cd0=cd0, dF=dF_new, fuel_req=fuel_req, sim=r,
                x_roll=r['x_roll'], t_roll=r['t_roll'], rot_time=r['rot_time'],
                x_lof=r['x_lof'], t_lof=r['t_lof'], v_stall=r['v_stall'], v_lof=v,
                accel_stop_lo=r['x_lof'] + stop_lo, accel_stop_hi=r['x_lof'] + stop_hi,
                brake_lo=stop_lo, brake_hi=stop_hi, iterations=hist)


def evaluate(kS, kw, target, base_margin=-112.0, tag='', name='', m0_guess=None, mode='net'):
    dm = kw * S0 * (kS - 1.0)
    P = solve_P(target, kS, dm, mode)
    if P is None:
        return None
    parts = recovery_parts(P, kS, dm, mode)
    t = takeoff_fixed_point(P, kS, dm, m0_guess=m0_guess)
    m0 = t['m0']
    jp7 = P / (1.0 + O_F)
    lox = P * O_F / (1.0 + O_F)
    ws = m0 / (S0 * kS)
    tw = F_AB / (m0 * G)
    d = dict(tag=tag, name=name, kS=kS, S=S0 * kS, dS=S0 * (kS - 1.0), kw=kw, dm_wing=dm,
             target=target, base_margin=base_margin, P=P, jp7=jp7, lox=lox,
             vol=mix_vol(P), S_tank=parts['S_tank'],
             dv_rock=parts['dv_rock'], dv_carry=parts['dv_carry'], dv_drag=parts['dv_drag'],
             recovery=parts['total'], margin=base_margin + parts['total'],
             m0=m0, dm_total=m0 - M0_BASE, ws=ws, tw=tw,
             v_stall=t['v_stall'], v_lof=t['v_lof'], v_lof_kmh=t['v_lof'] * 3.6,
             cd0=t['cd0'], x_roll=t['x_roll'], t_roll=t['t_roll'], x_lof=t['x_lof'],
             x_lof_km=t['x_lof'] / 1000.0, t_lof=t['t_lof'], dF=t['dF'], fuel_req=t['fuel_req'],
             accel_stop_lo_km=t['accel_stop_lo'] / 1000.0,
             accel_stop_hi_km=t['accel_stop_hi'] / 1000.0,
             iterations=t['iterations'])
    d['ok_tire'] = d['v_lof'] <= V_TIRE_MAX + 1e-9
    d['ok_runway_hi'] = d['accel_stop_hi_km'] <= RUNWAY_MAX_KM + 1e-9
    d['ok_runway_lo'] = d['accel_stop_lo_km'] <= RUNWAY_MAX_KM + 1e-9
    d['ok_tw'] = tw >= TW_MIN
    d['ok_all_hi'] = d['ok_tire'] and d['ok_runway_hi'] and d['ok_tw']
    d['ok_all_lo'] = d['ok_tire'] and d['ok_runway_lo'] and d['ok_tw']
    return d


def evaluate_p0(kS, kw, mode='net'):
    """추진제 증량 없이(P=0) 날개만 키운 경우."""
    dm = kw * S0 * (kS - 1.0)
    parts = recovery_parts(0.0, kS, dm, mode)
    t = takeoff_fixed_point(0.0, kS, dm)
    m0 = t['m0']
    d = dict(kS=kS, kw=kw, dm_wing=dm, P=0.0,
             dv_rock=parts['dv_rock'], dv_carry=parts['dv_carry'], dv_drag=parts['dv_drag'],
             recovery=parts['total'], margin=-112.0 + parts['total'],
             m0=m0, ws=m0 / (S0 * kS), tw=F_AB / (m0 * G),
             v_stall=t['v_stall'], v_lof_kmh=t['v_lof'] * 3.6,
             x_lof_km=t['x_lof'] / 1000.0, t_lof=t['t_lof'],
             accel_stop_lo_km=t['accel_stop_lo'] / 1000.0,
             accel_stop_hi_km=t['accel_stop_hi'] / 1000.0)
    d['ok_tire'] = t['v_lof'] <= V_TIRE_MAX + 1e-9
    d['ok_runway_hi'] = d['accel_stop_hi_km'] <= RUNWAY_MAX_KM + 1e-9
    d['ok_runway_lo'] = d['accel_stop_lo_km'] <= RUNWAY_MAX_KM + 1e-9
    d['ok_tw'] = d['tw'] >= TW_MIN
    d['ok_all_hi'] = d['ok_tire'] and d['ok_runway_hi'] and d['ok_tw']
    return d


def g(x, fmt='%.1f'):
    return fmt % x


def main():
    out = dict(meta=dict(
        S0=S0, M0=M0_BASE, DRY0=DRY0, AR=AR0, CD0=CD0_0, F_AB=F_AB, MU_ROLL=MU_ROLL,
        CL_ROLL=CL_ROLL, T_ROT=T_ROT, DT=DT, FLOW=FLOW, VE=VE, TANK_FRAC=TANK_FRAC,
        K_ASC=K_ASC, M_IGN0=M_IGN0, M_BURN0=M_BURN0, V_TIRE_MAX_KMS=V_TIRE_MAX,
        RUNWAY_MAX_KM=RUNWAY_MAX_KM, TW_MIN=TW_MIN,
        F_WING=F_WING, BETA=BETA, L_D0=L_D0, KW=KW))

    # --- 0) 검증: k_S=1(날개 변화 없음)에서 5.3절 값 재현 ---
    chk = {}
    for tag, name, target, bm in TARGETS:
        c = evaluate(1.0, 0.0, target, base_margin=bm, tag='check_%s' % tag, name=name)
        chk[tag] = {k: c[k] for k in ('P', 'm0', 'ws', 'v_lof_kmh', 'x_lof', 'accel_stop_lo_km',
                                       'accel_stop_hi_km', 'tw', 'dF', 'fuel_req')}
    out['check_k1'] = chk

    # --- 1) 항력 대가 민감도(f_w) ---
    dsens = {}
    for kS in KS_MAIN:
        dsens['%.2f' % kS] = dict(fw023=dv_drag(kS, 0.23), fw030=dv_drag(kS, 0.30),
                                   fw035=dv_drag(kS, 0.35),
                                   frac030=drag_frac(kS),
                                   zl030=dv_drag(kS, mode='zl'),
                                   frac030_zl=drag_frac(kS, mode='zl'))
    out['drag_sens'] = dsens

    # --- 2) 본 표: k_S 1.0~1.6 × 목표 ①②③, 중앙 25 kg/m2 ---
    main_tables = {}
    for tag, name, target, bm in TARGETS:
        rows = []
        for kS in KS_MAIN:
            m0g = rows[-1]['m0'] if rows else None
            c = evaluate(kS, KW['mid'], target, base_margin=bm, tag='%s_k%02d' % (tag, round(kS * 100)),
                         name=name, m0_guess=m0g)
            rows.append(c)
        main_tables[tag] = rows
    out['main_mid'] = main_tables

    # --- 3) 질량 민감도 15/25/35: k_S 격자 전체 ---
    sens = {}
    for tag, name, target, bm in TARGETS:
        sens[tag] = {}
        for wk in ('opt', 'mid', 'con'):
            rows = []
            for kS in KS_MAIN:
                m0g = rows[-1]['m0'] if rows else None
                rows.append(evaluate(kS, KW[wk], target, base_margin=bm,
                                     tag='%s_%s_k%02d' % (tag, wk, round(kS * 100)), name=name,
                                     m0_guess=m0g))
            sens[tag][wk] = rows
    out['sens'] = sens

    # --- 4) P=0 (날개만 키움, 추진제 증량 없음) ---
    p0 = {'mid': []}
    for kS in KS_MAIN:
        p0['mid'].append(evaluate_p0(kS, KW['mid']))
    out['p0'] = p0

    # --- 5) 연속 탐색(0.01 간격): 제약을 모두 만족하는 k_S 창(window) ---
    windows = {}
    for tag, name, target, bm in TARGETS:
        windows[tag] = {}
        for wk in ('opt', 'mid', 'con'):
            feas_hi, feas_lo, feas_tw = [], [], []
            rows_all = []
            m0g = None
            for i in range(0, 61):
                kS = round(1.0 + 0.01 * i, 2)
                c = evaluate(kS, KW[wk], target, base_margin=bm, tag='%s_%s_scan' % (tag, wk),
                             name=name, m0_guess=m0g)
                m0g = c['m0']
                rows_all.append(c)
                if c['ok_all_hi']:
                    feas_hi.append(c)
                if c['ok_all_lo']:
                    feas_lo.append(c)
                if c['ok_tire'] and c['ok_runway_hi'] and c['ok_runway_lo'] and c['ok_tw']:
                    pass
            def pack(lst):
                if not lst:
                    return None
                ks = [r['kS'] for r in lst]
                best = min(lst, key=lambda r: r['m0'])
                return dict(lo=min(ks), hi=max(ks), n=len(ks),
                            best_kS=best['kS'],
                            best={k: best[k] for k in ('kS', 'P', 'm0', 'ws', 'tw', 'v_lof_kmh',
                                                        'x_lof', 'accel_stop_lo_km',
                                                        'accel_stop_hi_km', 'dm_wing', 'dv_drag')})
            windows[tag][wk] = dict(all_hi=pack(feas_hi), all_lo=pack(feas_lo),
                                    scan=rows_all)
    out['windows'] = windows

    # --- 5b) 보수적 항력 모드(유도항력 감소 미인정, 'zl') 중앙 민감도 창 ---
    windows_zl = {}
    for tag, name, target, bm in TARGETS:
        rows_all = []
        m0g = None
        for i in range(0, 61):
            kS = round(1.0 + 0.01 * i, 2)
            c = evaluate(kS, KW['mid'], target, base_margin=bm, tag='%s_zl_scan' % tag,
                         name=name, m0_guess=m0g, mode='zl')
            m0g = c['m0']
            rows_all.append(c)
        feas = [c for c in rows_all if c['ok_all_hi']]
        best = min(feas, key=lambda r: r['m0']) if feas else None
        windows_zl[tag] = dict(
            lo=min(c['kS'] for c in feas) if feas else None,
            hi=max(c['kS'] for c in feas) if feas else None,
            n=len(feas),
            best=None if best is None else {k: best[k] for k in (
                'kS', 'P', 'm0', 'ws', 'tw', 'v_lof_kmh', 'accel_stop_lo_km', 'accel_stop_hi_km',
                'dm_wing', 'dv_drag')},
            scan=rows_all)
    out['windows_zl'] = windows_zl

    # --- 5c) 정확한 창 경계(중앙 25, net): 아래끝 = 중단 3.5 km 교차(①②), 위끝 = T/W 0.55 교차 ---
    exact = {}
    def find_lo(tag, target, bm):
        name = dict((t[0], t[1]) for t in TARGETS)[tag]
        def ok(kS):
            c = evaluate(kS, KW['mid'], target, base_margin=bm, tag='exact_lo', name=name)
            return c['ok_all_hi'], c
        # 1.0 NG → 1.4 OK 가정; 경계를 이분 탐색
        lo, hi = 1.0, 1.40
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            if ok(mid)[0]:
                hi = mid
            else:
                lo = mid
        return ok(hi)[1]
    def find_hi(tag, target, bm):
        name = dict((t[0], t[1]) for t in TARGETS)[tag]
        def tw_ok(kS):
            c = evaluate(kS, KW['mid'], target, base_margin=bm, tag='exact_hi', name=name)
            return c['ok_all_hi'], c
        lo, hi = 1.50, 3.00
        # T/W 가 m0 와 함께 커지는지 먼저 확인: lo OK 라면 위쪽에서 실패로 떨어지는 교차 탐색
        oklo = tw_ok(lo)[0]
        okhi = tw_ok(hi)[0]
        if not oklo:
            return None
        if okhi:
            return None
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            if tw_ok(mid)[0]:
                lo = mid
            else:
                hi = mid
        return tw_ok(lo)[1]
    for tag, name, target, bm in (TARGETS[0], TARGETS[1]):
        exact[tag] = dict(lo=find_lo(tag, target, bm), hi=find_hi(tag, target, bm))
    out['exact_window_mid'] = exact

    # --- 5d) sc3 세밀 탐색(0.005): opt/mid/con × net/zl ---
    sc3_fine = {}
    for wk in ('opt', 'mid', 'con'):
        for mode in ('net', 'zl'):
            feas = []
            for i in range(0, 121):
                kS = round(1.0 + 0.005 * i, 3)
                c = evaluate(kS, KW[wk], 341.0, base_margin=-341.0, tag='sc3_fine', name='sc3', mode=mode)
                if c['ok_all_hi']:
                    feas.append(c)
            sc3_fine['%s_%s' % (wk, mode)] = dict(
                n=len(feas), lo=min([c['kS'] for c in feas]) if feas else None,
                hi=max([c['kS'] for c in feas]) if feas else None,
                best=None if not feas else {k: min(feas, key=lambda r: r['m0'])[k] for k in (
                    'kS', 'P', 'm0', 'ws', 'tw', 'v_lof_kmh', 'accel_stop_lo_km', 'accel_stop_hi_km')})
    out['sc3_fine'] = sc3_fine

    # --- 5e) 설계 검토점 표: ①·② × w_s × k_S=1.25·1.30·1.35 ---
    dp = {}
    for tag, name, target, bm in (TARGETS[0], TARGETS[1]):
        dp[tag] = {}
        for wk in ('opt', 'mid', 'con'):
            for kS in (1.25, 1.30, 1.35):
                c = evaluate(kS, KW[wk], target, base_margin=bm, tag='dp', name=name)
                dp[tag]['%s_%.2f' % (wk, kS)] = c
    out['design_points'] = dp

    # --- 5f) 기체 전체 비례 스케일링(참고) ---
    fs = {}
    for lam in (1.2, 1.3, 1.5):
        for n in (2.2, 2.5, 3.0):
            fs['lam%.1f_n%.1f' % (lam, n)] = dict(
                lam=lam, n=n, m_ratio=lam ** n, S_ratio=lam ** 2, vol_ratio=lam ** 3,
                ws_ratio=lam ** (n - 2), vstall_ratio=lam ** ((n - 2) / 2.0),
                tw_ratio=lam ** (2 - n), takeoff_x_ratio=lam ** (2 * n - 4),
                cf_ratio=lam ** -0.2, m0_kg=M0_BASE * lam ** n)
    out['full_scale'] = fs

    # --- 6) 문헌 현실 중앙값(−500~−650 m/s) 판정 ---
    lit = {}
    for tgt in (500.0, 650.0):
        res = {}
        for wk in ('mid',):
            feas = []
            for i in range(0, 61, 2):
                kS = round(1.0 + 0.01 * i, 2)
                c = evaluate(kS, KW[wk], tgt, base_margin=-tgt,
                             tag='lit%d_%s_scan' % (int(tgt), wk), name='현실 중앙값 가정 +%.0f' % tgt)
                if c is not None:
                    feas.append(c)
            best_m0 = min(feas, key=lambda r: r['m0']) if feas else None
            ok_any = [c for c in feas if c['ok_all_hi']]
            ok_tw = [c for c in feas if c['ok_tw']]
            res[wk] = dict(any_ok=bool(ok_any),
                           min_tw=min(c['tw'] for c in feas) if feas else None,
                           min_m0=best_m0['m0'] if best_m0 else None,
                           at_kS=best_m0['kS'] if best_m0 else None,
                           P_at_min_m0=best_m0['P'] if best_m0 else None,
                           v_kmh_at_min_m0=best_m0['v_lof_kmh'] if best_m0 else None,
                           stop_hi_at_min_m0=best_m0['accel_stop_hi_km'] if best_m0 else None,
                           n_tw_pass=len(ok_tw))
        lit['%d' % tgt] = res
    out['lit_median'] = lit

    json.dump(out, open(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'wing_scale_results.json'), 'w'),
              ensure_ascii=False, indent=1, default=str)

    # ================= 출력 =================
    print('=== 0) k_S=1 검증 (5.3절 재현) ===')
    for tag, name, target, bm in TARGETS:
        c = chk[tag]
        print('%-4s P %6.2f m0 %6.1f W/S %5.1f V %6.1f km/h x %.0f m stop %.2f~%.2f T/W %.3f dF %.2f' % (
            tag, c['P'], c['m0'], c['ws'], c['v_lof_kmh'], c['x_lof'], c['accel_stop_lo_km'],
            c['accel_stop_hi_km'], c['tw'], c['dF']))
    print()
    print('=== 1) 항력 대가 dv_drag [m/s] (f_w 0.23 / 0.30 / 0.35) ===')
    for kS in KS_MAIN:
        s = dsens['%.2f' % kS]
        print('k_S %.2f  dD/D %+.4f  dv_drag %+6.1f / %+6.1f / %+6.1f' % (
            kS, s['frac030'], s['fw023'], s['fw030'], s['fw035']))
    print()
    for tag, name, target, bm in TARGETS:
        print('=== 2) %s (중앙 25 kg/m2) ===' % name)
        print('%-5s %6s %6s %7s %7s %7s %6s %5s %6s %6s %6s %6s %5s %11s %5s %s' % (
            'k_S', 'dm_w', 'P', 'm0', 'W/S', 'Vkmh', 'x_m', 't_s', 'stop', 'dF', 'T/W', 'xroll', 't_s', 'stop', '미터', 'flags'))
        for c in main_tables[tag]:
            print('%-5.2f %6.2f %6.2f %7.1f %7.1f %7.1f %6.0f %5.2f %6.3f~%.3f %5.2f %6.3f %6.0f %5.1f %5s %s' % (
                c['kS'], c['dm_wing'], c['P'], c['m0'], c['ws'], c['v_lof_kmh'], c['x_lof'], c['t_lof'],
                c['accel_stop_lo_km'], c['accel_stop_hi_km'], c['dF'], c['tw'], c['x_roll'], c['t_roll'],
                '',
                ('T' if c['ok_tire'] else 't') + ('H' if c['ok_runway_hi'] else 'h') +
                ('L' if c['ok_runway_lo'] else 'l') + ('W' if c['ok_tw'] else 'w')))
        print()

    print('=== 3) 민감도 요약: 각 (목표, w_s) 에서 제약 동시 만족 k_S 창 ===')
    for tag, name, target, bm in TARGETS:
        for wk in ('opt', 'mid', 'con'):
            w = windows[tag][wk]['all_hi']
            wl = windows[tag][wk]['all_lo']
            if w is None:
                print('%-4s %-3s : μ0.3 만족 k_S 없음 (1.00~1.60)' % (tag, wk))
            else:
                b = w['best']
                print('%-4s %-3s : k_S %.2f~%.2f (%d점) 최적 %.2f -> P %.2f m0 %.1f W/S %.1f %.1f km/h stop %.2f~%.2f T/W %.3f' % (
                    tag, wk, w['lo'], w['hi'], w['n'], b['kS'], b['P'], b['m0'], b['ws'], b['v_lof_kmh'],
                    b['accel_stop_lo_km'], b['accel_stop_hi_km'], b['tw']))
    print()
    print('=== 4) P=0 (날개만 키움, 중앙 25) ===')
    for c in p0['mid']:
        print('k %.2f dm %5.2f dv_rock %+6.1f carry %+6.1f drag %+6.1f -> margin %+7.1f m0 %.1f W/S %.1f %.1f km/h stop %.2f~%.2f T/W %.3f %s' % (
            c['kS'], c['dm_wing'], c['dv_rock'], c['dv_carry'], c['dv_drag'], c['margin'], c['m0'],
            c['ws'], c['v_lof_kmh'], c['accel_stop_lo_km'], c['accel_stop_hi_km'], c['tw'],
            'OK' if c['ok_all_hi'] else 'NG'))
    print()
    print('=== 6) 문헌 현실 중앙값 ===')
    print(json.dumps(lit, ensure_ascii=False, indent=1)[:2000])
    print()
    print('=== 7) 보수 zl 창(중앙) / 정확 경계 / sc3 fine ===')
    for tag in ('sc1', 'sc2', 'sc3'):
        z = windows_zl[tag]
        print('zl %-4s lo %s hi %s n %d best %s' % (tag, z['lo'], z['hi'], z['n'],
              None if z['best'] is None else '%.2f P %.2f m0 %.1f %.1f km/h stop %.2f~%.2f tw %.3f' % (
                  z['best']['kS'], z['best']['P'], z['best']['m0'], z['best']['v_lof_kmh'],
                  z['best']['accel_stop_lo_km'], z['best']['accel_stop_hi_km'], z['best']['tw'])))
    for tag in ('sc1', 'sc2'):
        e = exact[tag]
        lo, hi = e['lo'], e['hi']
        print('%s exact lo kS %.4f -> P %.2f m0 %.1f stop %.3f v %.1f tw %.3f | hi kS %s' % (
            tag, lo['kS'], lo['P'], lo['m0'], lo['accel_stop_hi_km'], lo['v_lof_kmh'], lo['tw'],
            None if hi is None else '%.3f (P %.1f m0 %.1f tw %.3f)' % (hi['kS'], hi['P'], hi['m0'], hi['tw'])))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != 'best'} for k, v in sc3_fine.items()}, ensure_ascii=False))
    print()
    print('=== 8) 설계점(①·②, kS=1.25/1.30/1.35, w 민감도) ===')
    for tag in ('sc1', 'sc2'):
        for wk in ('opt', 'mid', 'con'):
            for kS in (1.25, 1.30, 1.35):
                c = dp[tag]['%s_%.2f' % (wk, kS)]
                print('%-4s %-3s k %.2f dm %5.2f P %5.2f m0 %6.1f W/S %5.1f %5.1f km/h stop %.3f~%.3f T/W %.3f %s' % (
                    tag, wk, kS, c['dm_wing'], c['P'], c['m0'], c['ws'], c['v_lof_kmh'],
                    c['accel_stop_lo_km'], c['accel_stop_hi_km'], c['tw'], 'OK' if c['ok_all_hi'] else 'NG'))
    print()
    print('=== 9) 전체 스케일링 ===')
    for k, v in fs.items():
        print('%-14s m x%.3f S x%.2f vol x%.2f W/S x%.3f V x%.3f T/W x%.3f x_TO x%.3f Cf x%.3f m0 %.0f kg' % (
            k, v['m_ratio'], v['S_ratio'], v['vol_ratio'], v['ws_ratio'], v['vstall_ratio'],
            v['tw_ratio'], v['takeoff_x_ratio'], v['cf_ratio'], v['m0_kg']))


if __name__ == '__main__':
    main()
