# -*- coding: utf-8 -*-
"""챌린지 2 최종 검증 — 별도 장 ⑤ (2027-01-02) : 뮤우 5대 지적 완결

이 폴더 안의 파일만으로 실행된다 (표준 라이브러리만 사용 · numpy/matplotlib 불필요).
  python3 run_verify.py            → results.json · report.md 생성 (약 2~3분)
  (그림은 별도: python3 make_chart.py — matplotlib 필요)

무엇을 계산하는가
 1) 뮤우 5대 지적을 하나씩 반영한 사다리:
      L0  ch23 게재 ③ 이중램 최대 안 (D −15 kg · 예비 없음 · h 2 km M 0.30 에서 시작)
      L1  + 예비·미기재 10.515 kg 복원            (D −15 · h 2 km 시작)
      L2  + 건조 절감 D = 0 kg                    (예비 복원 · h 2 km 시작)
      L3  + 0 km 활주 이륙부터 연속 3-DOF 적분     (D 0 · 예비 복원 · 최종 엄격 기준선 B0)
 2) 기준선 B0: 활주 종료(h=0, V=v_lof)부터 h=2 km → TRJ M 3.2 → 로켓 킥 → DMRJ → 로켓 상단 → 정점 → 재진입 → 착지
 3) D 대조군: D = −15 / −10 / 0 kg (예비 복원 · 연속 상승), ③ 파라미터와 최종 해 F 파라미터 양쪽
 4) D = 0 · 예비 복원 · 연속 상승에서 목표(M ≥ 10.0 · h ≥ 60 km)를 닫는 3-DOF 해:
      F      표준 타이어 360 km/h 통과 — kS 1.75 · 이륙 고양력(플랩 CLmax 0.94) · 유로/AB ×1.45 · JP-7 +95 kg · 로켓 +190 kg
      F2~F4  설계 창 대조 — 같은 8종 민감도를 모두 통과하는 인접 설계점 3개
      G      대차 전용 400 km/h급 타이어 해 — 플랩 없이 kS 1.95 · ×1.45 · JP-7 +100 kg · 로켓 +195 kg
    각 해 × 8종 보수 민감도 + 명목 = 9케이스 3-DOF 재적분 (이륙 제약도 민감도마다 재검사)
 5) 타이어 360 km/h 해 탐색 — 날개만 확대(kS 1.85~2.20) 격자 27회 + 플랩 해 + 400급 대차 타이어 비교
 6) 초기 상승 0→2 km 상세(시간 · 거리 · JP-7) · 수치 수렴(dt 0.25 → 0.125 s) · 1 kg 질량 장부
 7) results.json · report.md 저장, SHA-256 다이제스트 기록

엔진 구성 고정: AB 터보젯(TRJ) → 로켓 킥(M 3.5) → 이중램(DMRJ) → 로켓 상단 — 3엔진 4모드 (LFRJ 없음)
연료: JP-7 / LOX (JP-7 단독 탄화수소)
"""
import os
import sys
import json
import math
import time
import hashlib
import platform

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import traj3_mod as T
from takeoff_calc import simulate, G, CLMAX, K_IND
import wing_scale_tradeoff as W

OUT_JSON = os.path.join(HERE, 'results.json')
OUT_MD = os.path.join(HERE, 'report.md')
AERO_CSV = os.path.join(HERE, 'aero_db_v0.1.csv')

BASE = T.load_cfg()
ENG = T.Engine(BASE['engine'])
T.ENG = ENG
VEH = BASE['vehicle']

# ------------------------------------------------------------------ 고정 곡선 · 상수
# 실측 반영 DMRJ 곡선 (p21-ch20 계승 · 메인)
DMRJ_CURVE = [(3.5, 1000.0), (4.0, 967.0), (4.5, 880.0), (5.0, 800.0),
              (5.2, 800.0), (5.5, 800.0), (6.0, 790.0), (6.5, 750.0)]
TRJ_CURVE = [(2.5, 1980.0), (3.2, 1900.0)]

STAGE_NAMES4 = {0: 'AB 터보젯', 1: '터보램제트', 2: '로켓 킥', 3: '이중램', 4: '로켓 상단',
                5: '무추력 정점', 6: '재진입 활공', 7: '드로그 낙하산', 8: '메인 낙하산'}
POWERED = (0, 1, 2, 3, 4)
CUTOFF_M = 10.15
M_TARGET = 10.0
H_TARGET_KM = 60.0
STOP_LIMIT_KM = 3.5
TW_MIN = 0.55
TIRE_STD_KMH = 360.0      # 통상 정격 (뮤우 지적)
TIRE_DOLLY_KMH = 400.0    # 분리형 대차 전용 고속 타이어 급 (Concorde 250 mph = 402 km/h 급)
TIRE_CH23_KMH = 427.0     # ch20·ch23 자체 관문

# 예비 · 미기재 (p21-ch23 감사에서 찾은 누락 10.515 kg)
RESERVE_KG = VEH['reserve_kg']                                   # 9.6
UNEXPLAINED_KG = 0.915                                          # 503.8 − (233.013 + 87.472 + 172.8 + 9.6)
RESERVE_TOTAL_KG = round(RESERVE_KG + UNEXPLAINED_KG, 3)        # 10.515

# 1 kg 통합 질량 장부 (p21-ch23 §2 계승)
PARTS_KG = VEH['parts_kg']
SUBTOTAL_KG = sum(v for k, v in PARTS_KG.items() if k != 'margin')
GROWTH_MARGIN = PARTS_KG['margin']
GROWTH_ALLOC = {'TVC': 3.65, 'TPS_delta': 0.87, 'variable_inlet': 8.12,
                'TRJ_derivative_parts': 5.75, 'dolly_hardpoint': 2.00}
GROWTH_ALLOC_TOTAL = round(sum(GROWTH_ALLOC.values()), 3)        # 20.39
GROWTH_RESIDUAL = round(GROWTH_MARGIN - GROWTH_ALLOC_TOTAL, 3)   # 0.793

# 건조 절감 D 대조군의 '예시' 항목 (검증되지 않은 설계 예시 — 표에는 예시라고 표기)
D_ITEMS_EXAMPLE = [
    ('하부 동체·배기 덕트 복합재(CFRP) 전환', -4.0),
    ('추진제 탱크 격벽 일체화(구조 겸용)', -3.0),
    ('분리형 대차 외장화로 기체 착륙장치 생략', -5.0),
    ('TPS 국부 저밀도 탄소-페놀 적용', -2.0),
    ('배선·액추에이터 소형화', -1.0),
]

# 8종 보수 민감도 (p21-ch23 과 동일)
SENS_CASES = [
    dict(key='nominal', label='1. 명목(Nominal)', over={}),
    dict(key='cd_p10', label='2. 항력 C_D +10%', over=dict(cd_scale=1.10)),
    dict(key='ab_18', label='3. AB 터보젯 비질량 보수 18 kg/kN', over=dict(eng_kg_per_kn=18.0)),
    dict(key='rk_4', label='4. 로켓 비질량 보수 4 kg/kN', over=dict(rock_kg_per_kn=4.0)),
    dict(key='tps_35', label='5. 날개 구조/TPS 보수 35 kg/m²', over=dict(kw=35.0)),
    dict(key='dmrj_m10', label='6. DMRJ Isp −10%', over=dict(dmrj_isp_scale=0.90)),
    dict(key='kick_355', label='7. 킥 종료 마하수 보수 M 3.55', over=dict(M_kick_end=3.55)),
    dict(key='combined', label='8. 복합 보수 (C_D +5%, TPS 30, 로켓 +5 kg)',
         over=dict(cd_scale=1.05, kw=30.0, dR_extra=5.0)),
]

# ③ 이중램 최대 안 (p21-ch23 게재 파라미터)
C3 = dict(key='C3', label='③ 이중램 최대 안 (ch23 파라미터)', kS=1.65, eng_scale=1.30,
          F_rock_kn=9.0, Isp=345.0, dR=5.0, D=-15.0, P=120.0, jp7_add=40.0, mh=5.0,
          clmax_takeoff=0.70, flap_dcd0=0.0, flap_M=0.0)

# 최종 해 후보 (모두 D=0 · 예비 10.515 kg 포함 · 0 km 연속 상승)
# F  : 표준 타이어 360 km/h 통과 — kS 1.75 · 이륙 플랩 CLmax 0.94 · 유로/AB ×1.45 · JP-7 +95 kg · 로켓 +190 kg
# F2~F4 : F 와 함께 8종 민감도를 모두 통과하는 설계 창(창의 폭을 보이기 위한 대조)
# G  : 대차 전용 400 km/h급 타이어 해 — 플랩 없이 kS 1.95 · ×1.45 · JP-7 +100 kg · 로켓 +195 kg
F_SOL = dict(key='F', label='F · 표준 타이어 360 km/h 최종 해',
             kS=1.75, eng_scale=1.45, F_rock_kn=9.0, Isp=345.0, dR=5.0, D=0.0,
             P=190.0, jp7_add=95.0, mh=5.0, clmax_takeoff=0.94, flap_dcd0=0.015, flap_M=0.35)
F2_SOL = dict(key='F2', label='F2 · 설계 창 대조 (CLmax 0.96 · JP-7 +100 · 로켓 +200)',
              kS=1.75, eng_scale=1.45, F_rock_kn=9.0, Isp=345.0, dR=5.0, D=0.0,
              P=200.0, jp7_add=100.0, mh=5.0, clmax_takeoff=0.96, flap_dcd0=0.015, flap_M=0.35)
F3_SOL = dict(key='F3', label='F3 · 설계 창 대조 (kS 1.80 · ×1.50 · JP-7 +100 · 로켓 +200)',
              kS=1.80, eng_scale=1.50, F_rock_kn=9.0, Isp=345.0, dR=5.0, D=0.0,
              P=200.0, jp7_add=100.0, mh=5.0, clmax_takeoff=0.94, flap_dcd0=0.015, flap_M=0.35)
F4_SOL = dict(key='F4', label='F4 · 설계 창 대조 (kS 1.85 · ×1.50 · JP-7 +105 · 로켓 +210)',
              kS=1.85, eng_scale=1.50, F_rock_kn=9.0, Isp=345.0, dR=5.0, D=0.0,
              P=210.0, jp7_add=105.0, mh=5.0, clmax_takeoff=0.94, flap_dcd0=0.015, flap_M=0.35)
G_SOL = dict(key='G', label='G · 대차 전용 400 km/h급 타이어 해',
             kS=1.95, eng_scale=1.45, F_rock_kn=9.0, Isp=345.0, dR=5.0, D=0.0,
             P=195.0, jp7_add=100.0, mh=5.0, clmax_takeoff=0.70, flap_dcd0=0.0, flap_M=0.0)


def interp_curve(pts, M):
    if M <= pts[0][0]:
        return pts[0][1]
    if M >= pts[-1][0]:
        return pts[-1][1]
    for i in range(len(pts) - 1):
        m0, v0 = pts[i]
        m1, v1 = pts[i + 1]
        if M <= m1:
            return v0 + (v1 - v0) * (M - m0) / (m1 - m0)
    return pts[-1][1]


# ============================================================================ 4모드 3-DOF 적분기 (연속 상승)
class Sim5(T.Sim):
    """traj3_mod.Sim 상속. stage 0~8. 활주 종료(h=0, V=v_lof, γ=0)부터 연속 적분.

    이륙 고양력(플랩) 모델 — stage 0 이고 M < flap_M 일 때만:
      CL_flap = r_f · CL_clean(M, α),  r_f = CLmax_takeoff / 0.70
      CD_flap = CD_clean(M, α) + K_IND (r_f² − 1) CL_clean² + ΔCD0_flap
    (같은 양력의 유도항력은 유지, 프로파일 항력만 ΔCD0_flap 0.015 증가 — Raymer 고양력 장치 추정)
    """

    def __init__(self, sc, base, aero):
        super().__init__(sc, base, aero)
        self.trj_lit = sc.get('trj_lit', TRJ_CURVE)
        self.dmrj_curve = sc.get('dmrj_lit', DMRJ_CURVE)
        self.M_turbo = sc.get('M_turbo', 2.5)
        self.M_kick_start = sc.get('M_kick_start', 3.2)
        self.M_kick_end = sc.get('M_kick_end', 3.5)
        self.cutoff_M = sc.get('cutoff_M', CUTOFF_M)
        self.dmrj_mode = 'lit_fuel'
        self.V0_lof = sc['V0_lof']
        self.clmax_takeoff = sc.get('clmax_takeoff', 0.70)
        self.r_flap = self.clmax_takeoff / 0.70
        self.flap_dcd0 = sc.get('flap_dcd0', 0.0)
        self.flap_M = sc.get('flap_M', 0.0)

    def flap_on(self, stage, M):
        return (stage == 0 and self.r_flap > 1.0 and M < self.flap_M)

    # ---- 유도 (p21-ch23 Sim4 와 동일 규칙) ----
    def guidance(self, stage, M, h, V, gam, Ttot, q, m, g):
        c = self.corr
        fl = {}
        if stage in POWERED:
            if stage == 0:
                hstar = c.turbo_h(M)
                d = 0.004
                Mlo = max(0.30, M - d)
                Mhi = min(2.5, M + d)
                dhdM = (c.turbo_h(Mhi) - c.turbo_h(Mlo)) / (Mhi - Mlo)
                dhdV = dhdM / T.isa(h)[3]
                tt = T.T_TRACK
            elif stage in (1, 2, 3):
                hstar = c.dmrj_h(M)
                d = 0.004
                dhdM = (c.dmrj_h(M + d) - c.dmrj_h(M - d)) / (2.0 * d)
                dhdV = dhdM / T.isa(h)[3]
                tt = T.T_TRACK
            else:
                hstar = c.rocket_h(V)
                dhdV = c.slope
                tt = T.T_TRACK_R
            rf = self.r_flap if self.flap_on(stage, M) else 1.0
            d_est = q * self.sc['S_ref'] * self.aero.CD(min(M, 12.0), 2.0) * (1.0 + 0.25 * (rf - 1.0))
            a_net = (Ttot * math.cos(math.radians(2.0)) - d_est) / max(m, 1.0) - g * math.sin(gam)
            a_net = max(0.0, a_net)
            gam_ff = math.atan(dhdV * a_net / max(V, 1.0))
            gam_cmd = gam_ff + math.atan((hstar - h) / tt)
            if stage == 0:
                gam_cmd = max(math.radians(-8.0), min(math.radians(30.0), gam_cmd))
            elif stage in (1, 2, 3):
                gam_cmd = max(math.radians(-5.0), min(math.radians(18.0), gam_cmd))
            else:
                gam_cmd = max(math.radians(-2.0), min(math.radians(20.0), gam_cmd))
            fl['hstar'] = hstar
        elif stage == 6:
            gam_cmd = T.GLIDE_GAMMA
            fl['hstar'] = h
        else:
            gam_cmd = 0.0
            fl['hstar'] = h
        if stage in (5, 7, 8):
            return 0.0, gam_cmd, fl
        gdot_cmd = T.K_GAMMA * (gam_cmd - gam)
        gdot_cmd = max(-T.GDOT_MAX, min(T.GDOT_MAX, gdot_cmd))
        need_n = m * V * (gdot_cmd + g * math.cos(gam) / max(V, 1.0))
        alpha = math.radians(2.0)
        sat = False
        cl_req = 0.0
        for _ in range(5):
            L_req = need_n - Ttot * math.sin(alpha)
            cl_req = L_req / max(q * self.sc['S_ref'], 1e-6)
            cl_nmax = T.N_MAX * m * g / (q * self.sc['S_ref']) if q > 1e-3 else 1e9
            rf = self.r_flap if self.flap_on(stage, M) else 1.0
            a_deg = self.aero.alpha_for_CL(M, min(cl_req / rf, cl_nmax / rf))
            alpha = math.radians(max(T.ALPHA_MIN, min(T.ALPHA_MAX, a_deg)))
            L_avail = q * self.sc['S_ref'] * rf * self.aero.CL(M, math.degrees(alpha))
            if L_avail + Ttot * math.sin(alpha) >= need_n - 1e-3:
                break
        rf = self.r_flap if self.flap_on(stage, M) else 1.0
        n_avail = (q * self.sc['S_ref'] * rf * self.aero.CL(M, T.ALPHA_MAX) +
                   Ttot * math.sin(math.radians(T.ALPHA_MAX))) / max(m * g, 1e-6)
        if abs(cl_req) > rf * self.aero.CL(M, T.ALPHA_MAX if cl_req > 0 else T.ALPHA_MIN) + 1e-6 and need_n > 0:
            if need_n / max(m * g, 1e-6) > n_avail + 1e-3:
                sat = True
        if sat:
            fl['sat'] = True
        fl['delta'] = 0.0
        return alpha, gam_cmd, fl

    def deriv(self, y, stage, fl):
        x, h, V, gam, m_jp7, m_rp = y
        sc = self.sc
        m = self.base_mass + m_jp7 + m_rp
        keep = fl
        fl = {}
        keep.clear()
        T_atm, p_atm, rho, a = T.isa(h)
        M = V / a
        q = 0.5 * rho * V * V
        g = T.grav(h)
        T_air = 0.0
        ff_air = 0.0
        mdot_air = 0.0
        thr = 0.0
        if stage == 0 and m_jp7 > 1e-9:
            st = ENG.turbo_state(M, h, sc['A_cap'], sc['A_core'])
            mdot_air = st['mdot_tot']
            alpha0 = math.radians(2.0)
            D0 = q * sc['S_ref'] * self.aero.CD(M, 2.0)
            T_req = (D0 + m * (self.a_t + g * math.sin(gam))) / max(math.cos(alpha0), 0.5)
            thr, T_air, ff_air = ENG.solve_throttle(st, False, T.LHV_JP7, T_req)
        elif stage in (1, 3) and m_jp7 > 1e-9:
            st = ENG.dmrj_state(M, h, sc['A_cap'])
            mdot_air = st['mdot']
            D0 = q * sc['S_ref'] * self.aero.CD(M, 2.0)
            T_req = (D0 + m * (self.a_d + g * math.sin(gam))) / max(math.cos(math.radians(2.0)), 0.5)
            thr, T_air, ff_air = ENG.solve_throttle(st, True, T.LHV_JP7, T_req)
            if ff_air > 1e-9:
                pts = self.trj_lit if stage == 1 else self.dmrj_curve
                isp_t = interp_curve(pts, M)
                ff_air = T_air / (max(isp_t, 1e-6) * T.G0)
        T_rock = 0.0
        ff_rock = 0.0
        if stage in (2, 4) and m_rp > 1e-9:
            T_rock = sc['F_rock']
            ff_rock = self.mdot_rock
        Ttot = T_air + T_rock
        alpha, gam_cmd, fl2 = self.guidance(stage, M, h, V, gam, Ttot, q, m, g)
        fl.update(fl2)
        fl['alpha'] = alpha
        fl['thr'] = thr
        fl['T_air'] = T_air
        fl['T_rock'] = T_rock
        fl['mdot_air'] = mdot_air
        fl['ff_air'] = ff_air
        fl['delta_deg'] = 0.0
        a_deg = math.degrees(alpha)
        flap = self.flap_on(stage, M)
        cl_c = self.aero.CL(M, a_deg)
        cl = cl_c * (self.r_flap if flap else 1.0)
        cd = self.aero.CD(M, a_deg)
        if flap:
            cd = cd + K_IND * (self.r_flap ** 2 - 1.0) * cl_c * cl_c + self.flap_dcd0
        L = q * sc['S_ref'] * cl
        D = q * sc['S_ref'] * cd
        if stage == 7:
            fr = min(1.0, max(0.0, (self.t_now - self.t_drogue) / T.T_DROGUE_RAMP)) ** 2
            D += q * (T.CDA_DROGUE0 + (T.CDA_DROGUE - T.CDA_DROGUE0) * fr)
            L = 0.0
        elif stage == 8:
            fr = min(1.0, max(0.0, (self.t_now - self.t_main) / T.T_MAIN_RAMP)) ** 2
            D += q * (T.CDA_MAIN0 + (T.CDA_MAIN - T.CDA_MAIN0) * fr)
            L = 0.0
        fl['D'] = D
        fl['L'] = L
        fl['cl'] = cl
        fl['cd'] = cd
        dx = V * math.cos(gam)
        dh = V * math.sin(gam)
        dV = (T_air * math.cos(alpha) + T_rock * math.cos(alpha) - D) / m - g * math.sin(gam)
        dgam = (T_air * math.sin(alpha) + T_rock * math.sin(alpha) + L) / (m * max(V, 1.0)) - (g / max(V, 1.0)) * math.cos(gam)
        dm_jp7 = -ff_air if (stage in (0, 1, 3) and m_jp7 > 0) else 0.0
        dm_rp = -ff_rock if (stage in (2, 4) and m_rp > 0) else 0.0
        keep.update(fl)
        return [dx, dh, dV, dgam, dm_jp7, dm_rp]

    def row(self, t, y, stage, fl):
        x, h, V, gam, m_jp7, m_rp = y
        sc = self.sc
        m = self.base_mass + m_jp7 + m_rp
        T_atm, p_atm, rho, a = T.isa(h)
        M = V / a
        q = 0.5 * rho * V * V
        g = T.grav(h)
        qw = T.K_SUTTON * math.sqrt(max(rho, 0.0) / T.R_NOSE) * V ** 3 if V > 1.0 else 0.0
        T0 = T_atm * (1.0 + 0.2 * M * M)
        Trad = (qw / (T.EPS_RAD * T.SIGMA)) ** 0.25 if qw > 0 else 0.0
        alpha = fl.get('alpha', 0.0)
        L = fl.get('L', 0.0)
        n = (L + fl.get('T_air', 0.0) * math.sin(alpha) + fl.get('T_rock', 0.0) * math.sin(alpha)) / max(m * g, 1e-6)
        return dict(t=t, x=x, h=h, V=V, M=M, gamma_deg=math.degrees(gam), alpha_deg=math.degrees(alpha),
                    q_Pa=q, m=m, m_jp7=m_jp7, m_rp=m_rp, T_N=fl.get('T_air', 0.0) + fl.get('T_rock', 0.0),
                    T_air_N=fl.get('T_air', 0.0), T_rock_N=fl.get('T_rock', 0.0), D_N=fl.get('D', 0.0),
                    L_N=L, n_g=n, CL=fl.get('cl', 0.0), CD=fl.get('cd', 0.0),
                    mdot_air=fl.get('mdot_air', 0.0), q_w_MWm2=qw / 1e6, T0_K=T0, T_rad_K=Trad,
                    stage=STAGE_NAMES4[stage], stage_idx=stage, throttle=fl.get('thr', 0.0))

    def run(self, air_start=True):
        sc = self.sc
        if air_start:
            y = [0.0, 0.0, self.V0_lof, 0.0, self.jp7_load, self.rp_load]
            H_start = 0.0
        else:
            T_atm, p_atm, rho0, a0 = T.isa(T.H0)
            y = [T.X0, T.H0, T.M0_START * a0, math.radians(T.GAMMA0), self.jp7_load, self.rp_load]
            H_start = T.H0
        stage = 0
        t = 0.0
        fl = {}
        rows = []
        self.deriv(y, stage, fl)
        rows.append(self.row(0.0, y, stage, fl))
        next_out = 1.0
        self.t_drogue = None
        self.t_main = None
        rec = dict(M_max=0.0, t_Mmax=0.0, h_Mmax=0.0, h_max=H_start, t_hmax=0.0, x_hmax=0.0,
                   q_max=0.0, t_qmax=0.0, h_qmax=0.0, M_qmax=0.0,
                   qw_max=0.0, t_qwmax=0.0, h_qwmax=0.0, M_qwmax=0.0,
                   T0_max=0.0, t_T0max=0.0, aero_sat_t=0.0, sat_hmin=1e9, sat_hmax=0.0,
                   rcs_t=0.0, t_drogue=None, t_main=None, t_land=None, x_land=None, V_land=None,
                   q_reentry_max=0.0, h_qreentry=0.0, t_qreentry=0.0,
                   t_h60=None, M_h60=None, h_at_M10=None, t_M10=None, x_M10=None,
                   boundaries={}, stages={}, ground_contact_t=0.0,
                   h1000=None, t2000=None, flap_off=None,
                   jp7_t0=self.jp7_load, rp_t0=self.rp_load)

        def init_stage(s, tt, yy):
            x, h, V, gam, mj, mr = yy
            Ta, pa, rho, a = T.isa(h)
            Mx = V / a
            qx = 0.5 * rho * V * V
            rec['stages'][s] = dict(idx=s, name=STAGE_NAMES4[s], t0=tt, t1=tt, M0=Mx, M1=Mx,
                                    V0=V, V1=V, h0=h, h1=h, h_min=h, h_max=h,
                                    q_max=qx, x0=x, x1=x,
                                    gam0=math.degrees(gam), gam1=math.degrees(gam),
                                    jp7_0=mj, jp7_1=mj, rp_0=mr, rp_1=mr,
                                    air_int=0.0, rock_int=0.0, thr_max=0.0, sat_t=0.0)
            rec['boundaries'][STAGE_NAMES4[s]] = dict(t=tt, x=x, h=h, V=V, M=Mx, q=qx,
                                                     m=self.base_mass + mj + mr, jp7=mj, rp=mr,
                                                     gamma_deg=math.degrees(gam))
            rows.append(self.row(tt, yy, s, fl))

        init_stage(0, 0.0, y)

        while t < T.T_MAX:
            self.t_now = t
            x, h, V, gam, m_jp7, m_rp = y
            Ta, pa, rho, a = T.isa(h)
            M = V / a
            q = 0.5 * rho * V * V
            new_stage = stage
            if stage == 0 and (M >= self.M_turbo or m_jp7 <= 1e-9):
                new_stage = 1
            elif stage == 1 and (M >= self.M_kick_start or m_jp7 <= 1e-9):
                new_stage = 2
            elif stage == 2 and (M >= self.M_kick_end or m_rp <= 1e-9):
                new_stage = 3
            elif stage == 3 and (M >= self.corr.M_hand or m_jp7 <= 1e-9):
                new_stage = 4
            elif stage == 4 and (M >= self.cutoff_M or m_rp <= 1e-9):
                new_stage = 5
            elif stage == 5 and gam < 0.0 and q >= T.Q_AERO:
                new_stage = 6
            elif stage == 6 and (M <= 1.0 and h <= 12000.0):
                new_stage = 7
            elif stage == 7 and h <= T.H_MAIN:
                new_stage = 8
            if new_stage != stage:
                stage = new_stage
                init_stage(stage, t, y)
                if stage == 7:
                    self.t_drogue = t
                    rec['t_drogue'] = t
                if stage == 8:
                    self.t_main = t
                    rec['t_main'] = t

            if stage == 2:
                dt = 0.05
            elif stage in POWERED:
                dt = T.DT
            elif stage >= 7:
                dt = 0.05
            else:
                dt = 0.15

            self.deriv(y, stage, fl)
            fl_pre = dict(fl)
            y = self.rk4(y, dt, stage, fl)
            t += dt
            x, h, V, gam, m_jp7, m_rp = y
            if h < 0.0:
                h = 0.0
                y[1] = 0.0
                if gam < 0.0:
                    y[3] = 0.0
                if air_start and t < 60.0:
                    rec['ground_contact_t'] += dt
            Ta, pa, rho, a = T.isa(h)
            M = V / a
            q = 0.5 * rho * V * V
            self.deriv(y, stage, fl)

            st = rec['stages'][stage]
            st['t1'] = t
            st['M1'] = M
            st['V1'] = V
            st['h1'] = h
            st['x1'] = x
            st['jp7_1'] = m_jp7
            st['rp_1'] = m_rp
            st['gam1'] = math.degrees(gam)
            st['h_min'] = min(st['h_min'], h)
            st['h_max'] = max(st['h_max'], h)
            st['q_max'] = max(st['q_max'], q)
            st['air_int'] += 0.5 * (fl_pre.get('T_air', 0.0) + fl.get('T_air', 0.0)) * dt
            st['rock_int'] += 0.5 * (fl_pre.get('T_rock', 0.0) + fl.get('T_rock', 0.0)) * dt
            st['thr_max'] = max(st['thr_max'], fl.get('thr', 0.0))
            if fl.get('sat'):
                st['sat_t'] += dt
                rec['aero_sat_t'] += dt
                rec['sat_hmin'] = min(rec['sat_hmin'], h)
                rec['sat_hmax'] = max(rec['sat_hmax'], h)
            rcs = 1 if (stage in (5, 6) and q < T.Q_AERO) else 0
            if rcs:
                rec['rcs_t'] += dt
            if M > rec['M_max']:
                rec['M_max'] = M
                rec['t_Mmax'] = t
                rec['h_Mmax'] = h
            if h > rec['h_max']:
                rec['h_max'] = h
                rec['t_hmax'] = t
                rec['x_hmax'] = x
            if q > rec['q_max']:
                rec['q_max'] = q
                rec['t_qmax'] = t
                rec['h_qmax'] = h
                rec['M_qmax'] = M
            qw = T.K_SUTTON * math.sqrt(rho / T.R_NOSE) * V ** 3 if V > 1.0 else 0.0
            if qw > rec['qw_max']:
                rec['qw_max'] = qw
                rec['t_qwmax'] = t
                rec['h_qwmax'] = h
                rec['M_qwmax'] = M
            T0 = Ta * (1.0 + 0.2 * M * M)
            if T0 > rec['T0_max']:
                rec['T0_max'] = T0
                rec['t_T0max'] = t
            if stage >= 6 and q > rec['q_reentry_max']:
                rec['q_reentry_max'] = q
                rec['h_qreentry'] = h
                rec['t_qreentry'] = t
            if rec['t_h60'] is None and h >= 60000.0:
                rec['t_h60'] = t
                rec['M_h60'] = M
            if rec['t_M10'] is None and M >= 10.0:
                rec['t_M10'] = t
                rec['h_at_M10'] = h
                rec['x_M10'] = x
            if air_start:
                if rec['h1000'] is None and h >= 1000.0:
                    rec['h1000'] = dict(t=t, x=x, jp7=m_jp7, V=V, M=M)
                if rec['t2000'] is None and h >= 2000.0:
                    rec['t2000'] = dict(t=t, x=x, jp7=m_jp7, V=V, M=M)
                if rec['flap_off'] is None and stage == 0 and self.flap_M > 0.0 and M >= self.flap_M:
                    rec['flap_off'] = dict(t=t, h=h, M=M)
            if t >= next_out:
                rows.append(self.row(t, y, stage, fl))
                while next_out <= t:
                    next_out += 1.0
            if h <= 0.0 and (stage == 8 or t > 10.0):
                rows.append(self.row(t, y, stage, fl))
                rec['t_land'] = t
                rec['x_land'] = x
                rec['V_land'] = V
                break

        rec['rp_used'] = self.rp_load - y[5]
        rec['jp7_used'] = self.jp7_load - y[4]
        rec['t_end'] = t
        rec['x_end'] = x
        rec['m_end'] = self.base_mass + y[4] + y[5]
        rec['states'] = dict(jp7_left=y[4], rp_left=y[5])
        return rec, rows


# ============================================================================ 질량 · 활주
def mass_breakdown(p, reserve=None, extra_dry=0.0):
    """건조 = 233.013 + D + dm_w + dEng + dR + dFr + extra + St + 예비·미기재(기본 10.515) + extra_dry"""
    if reserve is None:
        reserve = p.get('reserve', RESERVE_TOTAL_KG)
    kS = p['kS']
    eng_scale = p['eng_scale']
    F_rock_kn = p['F_rock_kn']
    D = p['D']
    P = p['P']
    jp7_add = p['jp7_add']
    dR = p['dR']
    eng_kg_per_kn = p.get('eng_kg_per_kn', 14.0)
    rock_kg_per_kn = p.get('rock_kg_per_kn', 2.0)
    kw = p.get('kw', 25.0)
    dR_extra = p.get('dR_extra', 0.0)
    F_ab_kn = 3.4 * eng_scale
    dEng = (F_ab_kn - 3.4) * eng_kg_per_kn
    dm_w = kw * VEH['S_ref_m2'] * (kS - 1.0)
    dFr = max(F_rock_kn - 4.8, 0.0) * rock_kg_per_kn
    St = 0.10 * (P + jp7_add)
    vol = (P / 3.5) / 0.793 + (P * 2.5 / 3.5) / 1.141 + jp7_add / 0.793
    extra = 0.10 * vol
    dry = VEH['dry_kg'] + D + dm_w + dEng + dR + dFr + extra + St + dR_extra + reserve
    rp_total = VEH['rp_load_kg'] + P
    jp7 = VEH['jp7_load_kg'] + jp7_add
    M0 = dry + jp7 + rp_total
    S_ref = VEH['S_ref_m2'] * kS
    S_wet = VEH['S_wet_m2'] * (1.0 + 0.30 * (kS - 1.0))
    L = VEH['L_m'] + vol / 1000.0 / 0.1521
    return dict(dry_base=VEH['dry_kg'], D=D, dm_w=dm_w, dEng=dEng, dR=dR, dFr=dFr, dR_extra=dR_extra,
                St=St, extra=extra, vol_L=vol, reserve=reserve, dry=dry, dry_wo_reserve=dry - reserve,
                jp7=jp7, jp7_add=jp7_add, jp7_base=VEH['jp7_load_kg'],
                rp_total=rp_total, rp_base=VEH['rp_load_kg'], P=P, M0=M0,
                S_ref=S_ref, S_wet=S_wet, L=L, kS=kS, eng_scale=eng_scale,
                F_ab_kn=F_ab_kn, F_rock_kn=F_rock_kn, Isp=p['Isp'], mh=p['mh'])


def _takeoff_result(tk, flow, M_br, M_lof, cd0):
    v = tk['v_lof']
    x = tk['x_lof']
    stop_lo = (x + v * W.T_REACTION + v * v / (2 * 0.40 * G)) / 1000.0
    stop_hi = (x + v * W.T_REACTION + v * v / (2 * 0.30 * G)) / 1000.0
    tw = tk['F0'] / (M_br * G)
    v_kmh = v * 3.6
    return dict(M_br=M_br, M_lof=M_lof, ground_fuel=tk['m'] * 0 + flow * tk['t_lof'], flow_kg_s=flow, cd0=cd0,
                v_lof_mps=v, v_lof_kmh=v_kmh, x_lof_m=x, t_lof_s=tk['t_lof'], x_roll_m=tk['x_roll'],
                t_roll_s=tk['t_roll'], rot_time_s=tk['rot_time'], v_stall_mps=tk['v_stall'],
                stop_lo_km=stop_lo, stop_hi_km=stop_hi, tw=tw,
                ok_tire_360=bool(v_kmh <= TIRE_STD_KMH + 1e-9),
                ok_tire_400=bool(v_kmh <= TIRE_DOLLY_KMH + 1e-9),
                ok_tire_427=bool(v_kmh <= TIRE_CH23_KMH + 1e-9),
                ok_stop=bool(stop_hi <= STOP_LIMIT_KM + 1e-9),
                ok_tw=bool(tw >= TW_MIN - 1e-12))


def takeoff_continuous(mb, p, cd_scale=1.0, clmax=None):
    """연속 상승용: 활주 시작(브레이크 해제) 질량 M_br = M0 (JP-7 만재).
    활주 중 연료 소모로 이륙 질량 M_lof = M0 − ground_fuel. 평균 질량으로 RK4 활주."""
    F_ab = mb['F_ab_kn'] * 1000.0
    flow = 1.68e-4 * F_ab
    cd0 = W.cd0_scaled(p['kS']) * cd_scale
    if clmax is None:
        clmax = p.get('clmax_takeoff', 0.70)
    M_br = mb['M0']
    m_avg = M_br
    tk = None
    for _ in range(80):
        tk = simulate(m=m_avg, F0=F_ab, mu=W.MU_ROLL, cd0=cd0, cl_roll=W.CL_ROLL,
                      t_rot=W.T_ROT, dt=0.005, clmax=clmax, k_ind=K_IND, s=mb['S_ref'])
        gf = flow * tk['t_lof']
        m_new = M_br - 0.5 * gf
        if abs(m_new - m_avg) < 1e-4:
            m_avg = m_new
            tk = simulate(m=m_avg, F0=F_ab, mu=W.MU_ROLL, cd0=cd0, cl_roll=W.CL_ROLL,
                          t_rot=W.T_ROT, dt=0.005, clmax=clmax, k_ind=K_IND, s=mb['S_ref'])
            gf = flow * tk['t_lof']
            break
        m_avg = m_new
    tk = dict(tk)
    tk['F0'] = F_ab
    r = _takeoff_result(tk, flow, M_br, M_br - gf, cd0)
    r['ground_fuel'] = gf
    r['clmax_takeoff'] = clmax
    r['stop_hi_km'] = (tk['x_lof'] + tk['v_lof'] * W.T_REACTION + tk['v_lof'] ** 2 / (2 * 0.30 * G)) / 1000.0
    r['ok_stop'] = bool(r['stop_hi_km'] <= STOP_LIMIT_KM + 1e-9)
    return r


def takeoff_jump(mb, p, cd_scale=1.0, clmax=None):
    """ch20·ch23 방식(대조용): 2 km 시작 질량 M0 에 활주 연료를 더해 활주 시작 (m0_to = M0 + flow·t_lof)."""
    F_ab = mb['F_ab_kn'] * 1000.0
    flow = 1.68e-4 * F_ab
    cd0 = W.cd0_scaled(p['kS']) * cd_scale
    if clmax is None:
        clmax = p.get('clmax_takeoff', 0.70)
    M0 = mb['M0']
    m0_to = M0 + 5.0
    tk = None
    for _ in range(80):
        tk = simulate(m=m0_to, F0=F_ab, mu=W.MU_ROLL, cd0=cd0, cl_roll=W.CL_ROLL,
                      t_rot=W.T_ROT, dt=0.005, clmax=clmax, k_ind=K_IND, s=mb['S_ref'])
        m0_n = M0 + flow * tk['t_lof']
        if abs(m0_n - m0_to) < 1e-4:
            m0_to = m0_n
            tk = simulate(m=m0_to, F0=F_ab, mu=W.MU_ROLL, cd0=cd0, cl_roll=W.CL_ROLL,
                          t_rot=W.T_ROT, dt=0.005, clmax=clmax, k_ind=K_IND, s=mb['S_ref'])
            break
        m0_to = m0_n
    tk = dict(tk)
    tk['F0'] = F_ab
    r = _takeoff_result(tk, flow, m0_to, M0, cd0)
    r['ground_fuel'] = m0_to - M0
    r['clmax_takeoff'] = clmax
    return r


# ============================================================================ 한 케이스 실행
def run_case(p, air_start=True, sens=None, reserve=None, extra_dry=0.0):
    sens = sens or dict(key='nominal', label='1. 명목(Nominal)', over={})
    over = sens.get('over', {})
    pf = dict(p)
    for k in ('eng_kg_per_kn', 'rock_kg_per_kn', 'kw', 'dR_extra'):
        if k in over:
            pf[k] = over[k]
    cd_scale = over.get('cd_scale', 1.0)
    dmrj_isp_scale = over.get('dmrj_isp_scale', 1.0)
    M_kick_end = over.get('M_kick_end', 3.5)

    mb = mass_breakdown(pf, reserve=reserve, extra_dry=extra_dry)
    clmax = pf.get('clmax_takeoff', 0.70)
    if air_start:
        tk = takeoff_continuous(mb, pf, cd_scale=cd_scale, clmax=clmax)
    else:
        tk = takeoff_jump(mb, pf, cd_scale=cd_scale, clmax=clmax)

    sc = dict(key='%s_%s' % (p.get('key', 'x'), sens['key']), name=sens['label'],
              M0=mb['M0'], dry=mb['dry'], jp7=mb['jp7'], rp=mb['rp_total'],
              F_rock=pf['F_rock_kn'] * 1000.0, Isp=pf['Isp'],
              A_cap=VEH['A_cap_m2'] * pf['eng_scale'], A_core=VEH['A_core_m2'] * pf['eng_scale'],
              L=mb['L'], S_ref=mb['S_ref'], S_wet=mb['S_wet'], extended=True,
              a_t=BASE['corridors']['throttle_targets_mps2']['turbo'],
              a_d=BASE['corridors']['throttle_targets_mps2']['dmrj'],
              cd_scale=cd_scale, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0,
              cutoff_M=CUTOFF_M, tvc=False, dmrj_mode='lit_fuel',
              dmrj_lit=[(m, isp * dmrj_isp_scale) for m, isp in DMRJ_CURVE],
              trj_lit=list(TRJ_CURVE), M_hand=pf['mh'], M_turbo=2.5, M_kick_start=3.2,
              M_kick_end=M_kick_end, V0_lof=tk['v_lof_mps'],
              clmax_takeoff=clmax, flap_dcd0=pf.get('flap_dcd0', 0.0), flap_M=pf.get('flap_M', 0.0))

    aero = T.AeroV02(AERO_CSV, mb['L'])
    aero.cd_scale = cd_scale
    sim = Sim5(sc, BASE, aero)
    if air_start:
        # 활주에서 소모한 JP-7 을 빼고 이륙 상태에서 출발
        sim.jp7_load = mb['jp7'] - tk['ground_fuel']
    sim.base_mass = sc['M0'] - mb['jp7'] - mb['rp_total']

    rec, rows = sim.run(air_start=air_start)
    timeline = []
    for s in sorted(rec['stages']):
        st = rec['stages'][s]
        dur = st['t1'] - st['t0']
        if dur <= 0.0:
            continue
        prop = (st['jp7_0'] - st['jp7_1']) + (st['rp_0'] - st['rp_1'])
        imp = st['air_int'] + st['rock_int']
        isp_mean = imp / (prop * T.G0) if prop > 1e-6 else None
        timeline.append(dict(
            idx=s, name=st['name'], t0=round(st['t0'], 2), t1=round(st['t1'], 2), dur=round(dur, 2),
            M0=round(st['M0'], 3), M1=round(st['M1'], 3),
            h0_km=round(st['h0'] / 1000.0, 2), h1_km=round(st['h1'] / 1000.0, 2),
            h_min_km=round(st['h_min'] / 1000.0, 2), h_max_km=round(st['h_max'] / 1000.0, 2),
            q_max_kPa=round(st['q_max'] / 1000.0, 2),
            jp7_used=round(st['jp7_0'] - st['jp7_1'], 2), rp_used=round(st['rp_0'] - st['rp_1'], 2),
            isp_mean_s=(round(isp_mean, 0) if isp_mean else None),
            thr_max=round(st['thr_max'], 3), sat_s=round(st.get('sat_t', 0.0), 1),
            x0_km=round(st['x0'] / 1000.0, 2), x1_km=round(st['x1'] / 1000.0, 2),
            m0=round(sim.base_mass + st['jp7_0'] + st['rp_0'], 1),
            m1=round(sim.base_mass + st['jp7_1'] + st['rp_1'], 1)))
    b = rec['boundaries']
    st_kick = rec['stages'].get(2, {})
    st_dmrj = rec['stages'].get(3, {})
    st_rocket = rec['stages'].get(4, {})
    dm_kick = (st_kick.get('rp_0', 0.0) - st_kick.get('rp_1', 0.0)) if st_kick else 0.0
    dmrj_by = ('JP-7 소진' if (st_dmrj and st_dmrj.get('jp7_1', 0) <= 1e-6) else 'M_hand 도달')
    rp_burnout = rec['states']['rp_left']
    rocket_by = ('로켓 추진제 소진' if rp_burnout <= 1e-6 else 'cutoff M 도달')

    # 초기 상승 0→1 km · 0→2 km
    ia = None
    if air_start:
        jp7_lof = rec['jp7_t0']
        h1 = rec['h1000']
        h2 = rec['t2000']
        ia = dict(jp7_at_liftoff=round(jp7_lof, 3),
                  h1000=None if h1 is None else dict(t=round(h1['t'], 2), x_km=round(h1['x'] / 1000.0, 3),
                                                     jp7=round(h1['jp7'], 3), fuel_kg=round(jp7_lof - h1['jp7'], 2),
                                                     V=round(h1['V'], 1), M=round(h1['M'], 3)),
                  h2000=None if h2 is None else dict(t=round(h2['t'], 2), x_from_lof_km=round(h2['x'] / 1000.0, 3),
                                                     x_from_brake_km=round((tk['x_lof_m'] + h2['x']) / 1000.0, 3),
                                                     jp7=round(h2['jp7'], 3), fuel_kg=round(jp7_lof - h2['jp7'], 2),
                                                     V=round(h2['V'], 1), M=round(h2['M'], 3)),
                  ground_roll=dict(t_lof_s=round(tk['t_lof_s'], 2), x_lof_km=round(tk['x_lof_m'] / 1000.0, 3),
                                   fuel_kg=round(tk['ground_fuel'], 2)),
                  total_to_2km=dict(t=round((tk['t_lof_s'] + (h2['t'] if h2 else 0.0)), 2),
                                    x_km=round((tk['x_lof_m'] + (h2['x'] if h2 else 0.0)) / 1000.0, 3),
                                    fuel_kg=round(tk['ground_fuel'] + (jp7_lof - h2['jp7'] if h2 else 0.0), 2)),
                  takeoff_ground_clamp_s=round(rec['ground_contact_t'], 2),
                  flap_off=None if not rec.get('flap_off') else dict(t=round(rec['flap_off']['t'], 2),
                                                                     h_km=round(rec['flap_off']['h'] / 1000.0, 3),
                                                                     M=round(rec['flap_off']['M'], 3)))

    ok_mission = (rec['M_max'] >= M_TARGET) and (rec['h_max'] >= H_TARGET_KM * 1000.0)
    ok_to_360 = tk['ok_tire_360'] and tk['ok_stop'] and tk['ok_tw']
    ok_to_400 = tk['ok_tire_400'] and tk['ok_stop'] and tk['ok_tw']
    ok_to_427 = tk['ok_tire_427'] and tk['ok_stop'] and tk['ok_tw']

    return dict(
        key=p.get('key', 'x'), label=p.get('label', ''), params=dict(pf), sens_key=sens['key'], sens_label=sens['label'],
        over=over, air_start=air_start, reserve=RESERVE_TOTAL_KG if reserve is None else reserve,
        extra_dry=extra_dry, mass=mb, takeoff=tk,
        M_max=round(rec['M_max'], 3), t_Mmax=round(rec['t_Mmax'], 1), h_at_Mmax_km=round(rec['h_Mmax'] / 1000.0, 2),
        h_max_km=round(rec['h_max'] / 1000.0, 2), t_hmax=round(rec['t_hmax'], 1),
        h_at_M10_km=(round(rec['h_at_M10'] / 1000.0, 2) if rec['h_at_M10'] is not None else None),
        t_M10=(round(rec['t_M10'], 1) if rec['t_M10'] is not None else None),
        M_at_h60=(round(rec['M_h60'], 3) if rec['M_h60'] is not None else None),
        t_h60=(round(rec['t_h60'], 1) if rec['t_h60'] is not None else None),
        dmrj_end_M=round(st_dmrj.get('M1', 0.0), 3), dmrj_end_by=dmrj_by,
        dmrj_dur=round(st_dmrj.get('t1', 0.0) - st_dmrj.get('t0', 0.0), 2) if st_dmrj else None,
        jp7_left_at_dmrj_end=round(st_dmrj.get('jp7_1', 0.0), 2) if st_dmrj else None,
        kick_M_end=round(st_kick.get('M1', 0.0), 3) if st_kick else None,
        kick_dur=round(st_kick.get('t1', 0.0) - st_kick.get('t0', 0.0), 2) if st_kick else None,
        kick_rp=round(dm_kick, 2),
        rocket_end_M=round(st_rocket.get('M1', 0.0), 3) if st_rocket else None,
        rocket_dur=round(st_rocket.get('t1', 0.0) - st_rocket.get('t0', 0.0), 2) if st_rocket else None,
        rocket_end_h_km=round(st_rocket.get('h1', 0.0) / 1000.0, 2) if st_rocket else None,
        rocket_end_by=rocket_by, rp_left_at_burnout=round(rp_burnout, 2),
        t_kick_start=round(b.get('로켓 킥', {}).get('t', 0.0), 2),
        t_kick_end=round(b.get('이중램', {}).get('t', 0.0), 2),
        t_dmrj_end=round(b.get('로켓 상단', {}).get('t', 0.0), 2),
        t_burnout=round(b.get('무추력 정점', {}).get('t', 0.0), 2),
        t_apex=round(rec['t_hmax'], 1), x_apex_km=round(rec['x_hmax'] / 1000.0, 1),
        t_land=round(rec['t_land'], 1) if rec['t_land'] is not None else None,
        x_land_km=round(rec['x_land'] / 1000.0, 1) if rec['x_land'] is not None else None,
        V_land=round(rec['V_land'], 1) if rec['V_land'] is not None else None,
        q_max_kPa=round(rec['q_max'] / 1000.0, 2), t_qmax=round(rec['t_qmax'], 1),
        h_qmax_km=round(rec['h_qmax'] / 1000.0, 2), M_qmax=round(rec['M_qmax'], 2),
        qw_max_MWm2=round(rec['qw_max'] / 1e6, 3), h_qwmax_km=round(rec['h_qwmax'] / 1000.0, 2),
        M_qwmax=round(rec['M_qwmax'], 2),
        T_rad_max_K=round((rec['qw_max'] / (T.EPS_RAD * T.SIGMA)) ** 0.25, 0) if rec['qw_max'] > 0 else None,
        T0_max_K=round(rec['T0_max'], 0), t_T0max=round(rec['t_T0max'], 1),
        q_reentry_max_kPa=(round(rec['q_reentry_max'] / 1000.0, 2) if rec['q_reentry_max'] > 0 else None),
        h_qreentry_km=(round(rec['h_qreentry'] / 1000.0, 2) if rec['q_reentry_max'] > 0 else None),
        aero_sat_s=round(rec['aero_sat_t'], 1), rcs_s=round(rec['rcs_t'], 1),
        jp7_used_total=round(rec['jp7_used'], 2), rp_used_total=round(rec['rp_used'], 2),
        jp7_left=round(rec['states']['jp7_left'], 2), rp_left=round(rec['states']['rp_left'], 2),
        initial_ascent=ia,
        ok_mission=bool(ok_mission), ok_takeoff_360=bool(ok_to_360), ok_takeoff_400=bool(ok_to_400),
        ok_takeoff_427=bool(ok_to_427), ok_all_360=bool(ok_mission and ok_to_360),
        ok_all_400=bool(ok_mission and ok_to_400), ok_all_427=bool(ok_mission and ok_to_427),
        timeline=timeline,
        _rows=rows,
    )


def compact_traj(rows):
    """플롯용 압축 궤적: [t, h(m), M, stage_idx]"""
    return [[round(r['t'], 1), round(r['h'], 0), round(r['M'], 3), int(r['stage_idx'])] for r in rows]


def strip_rows(r):
    r = dict(r)
    r.pop('_rows', None)
    return r


def verdict(d, tire='360'):
    if tire == '360':
        ok = d['ok_all_360']
    elif tire == '400':
        ok = d['ok_all_400']
    else:
        ok = d['ok_all_427']
    if ok:
        return 'PASS'
    return 'FAIL'


# ============================================================================ 본 계산
def main():
    t_start = time.time()
    R = dict(
        meta=dict(
            title='챌린지 2 최종 검증 — 별도 장 ⑤ : 뮤우 5대 지적 완결 (D=0 · 예비 10.515 kg 복원 · 0 km 연속 상승 · 타이어 360 km/h)',
            date='2027-01-02',
            script='ch2-standalone-20270102/run_verify.py',
            python=platform.python_version(),
            targets=dict(M_max=10.0, h_max_km=60.0),
            fuel='JP-7 / LOX (JP-7 단독)',
            engine_config='AB 터보젯(TRJ) → 로켓 킥(M 3.5) → 이중램(DMRJ) → 로켓 상단 — 3엔진 4모드 (LFRJ 없음)',
            dmrj_curve=DMRJ_CURVE, trj_curve=TRJ_CURVE, cutoff_M=CUTOFF_M,
            takeoff_limits=dict(tire_std_kmh=TIRE_STD_KMH, tire_dolly_kmh=TIRE_DOLLY_KMH,
                                tire_ch23_kmh=TIRE_CH23_KMH, stop_km_mu030=STOP_LIMIT_KM, tw_min=TW_MIN),
            dt=dict(powered=T.DT, kick=0.05, coast_glide=0.15, chute=0.05),
            initial_state='활주 종료(h=0 m, V=v_lof, γ=0)에서 연속 3-DOF 적분 (2 km M 0.30 공짜 점프 없음)',
            reserve_kg=RESERVE_TOTAL_KG,
            note='4모드 단계 번호: 0 AB 터보젯 · 1 터보램제트 · 2 로켓 킥 · 3 이중램 · 4 로켓 상단 · 5 무추력 정점 · 6 재진입 활공 · 7 드로그 · 8 메인',
        ),
        mass_ledger=dict(
            dry_base=VEH['dry_kg'], subtotal=round(SUBTOTAL_KG, 3), parts_kg=PARTS_KG,
            growth_margin=round(GROWTH_MARGIN, 3), allocations=GROWTH_ALLOC,
            allocated_total=GROWTH_ALLOC_TOTAL, residual_after_alloc=GROWTH_RESIDUAL,
            reserve_reserve_kg=RESERVE_KG, unexplainable_kg=UNEXPLAINED_KG,
            reserve_total_kg=RESERVE_TOTAL_KG,
            reserve_note=('p21-ch23 에서 기준 차량(닫힌 해 A 503.8 kg) 내역 dry 233.013 + JP-7 87.472 + RP 172.8 + 예비 9.6 = 502.885 kg 으로 미기재 0.915 kg. '
                          '이 장부터 예비 9.6 + 미기재 0.915 = 10.515 kg 을 기본 건조 질량에 포함한다.'),
            d_items_example=[dict(item=a, kg=b) for a, b in D_ITEMS_EXAMPLE],
            d_items_note='D −10/−15 kg 대조군에 병기하는 절감 항목 예시 — 설계 검증 전 가정값(미검증). D=0 이 엄격 기본선이다.',
            growth_alloc_note='성장 여유 21.183 kg 안에 이미 배분된 20.39 kg(TVC·TPS·가변 흡입구·TRJ 파생·대차 하드포인트)은 ch20·ch23 질량식에 다시 더하지 않았다(중복 0.000 kg, p21-ch23 검증).',
        ),
        solutions={}, sensitivity={}, ladder=[], d_contrast={}, tire_search={},
        initial_ascent={}, convergence={}, trajectories={},
    )

    # ---------------------------------------------------------------- 1) 사다리 L0~L3
    print('[1] 사다리 L0~L3')
    ladder_defs = [
        ('L0', 'L0 · p21-ch23 게재 ③ (D −15 kg · 예비 없음 · h 2 km M 0.30 시작)', C3, dict(D=-15.0, reserve=0.0), False),
        ('L1', 'L1 · + 예비·미기재 10.515 kg 복원 (D −15 · h 2 km 시작)', C3, dict(D=-15.0, reserve=RESERVE_TOTAL_KG), False),
        ('L2', 'L2 · + 건조 절감 D = 0 kg (예비 복원 · h 2 km 시작)', C3, dict(D=0.0, reserve=RESERVE_TOTAL_KG), False),
        ('L3', 'L3 · + 0 km 활주 이륙부터 연속 상승 (D 0 · 예비 복원) = 엄격 기준선 B0', C3, dict(D=0.0, reserve=RESERVE_TOTAL_KG), True),
    ]
    for key, label, p0, kw, air in ladder_defs:
        p = dict(p0)
        p.update({k: v for k, v in kw.items() if k in ('D',)})
        if key == 'L0':
            p['D'] = -15.0
        r = run_case(p, air_start=air, reserve=kw.get('reserve', RESERVE_TOTAL_KG))
        rows = r.pop('_rows')
        R['ladder'].append(dict(key=key, label=label, air_start=air, result=strip_rows(r)))
        if key == 'L3':
            R['solutions']['B0'] = strip_rows(r)
            R['trajectories']['B0'] = compact_traj(rows)
        print('  %s  M %.3f  h %.2f km  v %.1f km/h  stop %.2f  TW %.3f' % (
            key, r['M_max'], r['h_max_km'], r['takeoff']['v_lof_kmh'], r['takeoff']['stop_hi_km'], r['takeoff']['tw']))

    # ---------------------------------------------------------------- 2) 최종 해 F · G (명목 = 민감도 0번 케이스)
    #    + 설계 창 대조 F2/F3/F4 · 8종 민감도 (각 해 9케이스)
    print('[2-3] 최종 해 F · G + 설계 창 F2~F4 × 8종 민감도')
    for p in (F_SOL, G_SOL, F2_SOL, F3_SOL, F4_SOL):
        arr = []
        rows_nom = None
        for sens in SENS_CASES:
            r = run_case(p, air_start=True, sens=sens)
            rows = r.pop('_rows')
            if sens['key'] == 'nominal':
                rows_nom = rows
            arr.append(r)
        R['sensitivity'][p['key']] = arr
        nom = arr[0]
        worst = min(arr, key=lambda x: x['M_max'])
        if p['key'] in ('F', 'G'):
            R['solutions'][p['key']] = strip_rows(nom)
            R['trajectories'][p['key']] = compact_traj(rows_nom)
            R['initial_ascent'][p['key']] = nom['initial_ascent']
        print('  %s  nom %.3f h %.2f | worst %.3f (%s) | max-v %.1f  min-TW %.3f  max-stop %.2f' % (
            p['key'], nom['M_max'], nom['h_max_km'], worst['M_max'], worst['sens_key'],
            max(x['takeoff']['v_lof_kmh'] for x in arr), min(x['takeoff']['tw'] for x in arr),
            max(x['takeoff']['stop_hi_km'] for x in arr)))
    R['initial_ascent']['B0'] = R['solutions']['B0']['initial_ascent']
    # 설계 창 요약
    dw = []
    for p in (F_SOL, F2_SOL, F3_SOL, F4_SOL):
        arr = R['sensitivity'][p['key']]
        nom = arr[0]
        worst = min(arr, key=lambda x: x['M_max'])
        dw.append(dict(key=p['key'], label=p['label']+' · '+p['label'], params=dict(p),
                       M_max=nom['M_max'], h_max_km=nom['h_max_km'], v_lof_kmh=round(nom['takeoff']['v_lof_kmh'], 1),
                       stop_hi_km=round(nom['takeoff']['stop_hi_km'], 2), tw=round(nom['takeoff']['tw'], 3),
                       worst_M=worst['M_max'], worst_key=worst['sens_key'],
                       worst_h=round(min(x['h_max_km'] for x in arr), 2),
                       max_v=round(max(x['takeoff']['v_lof_kmh'] for x in arr), 1),
                       min_tw=round(min(x['takeoff']['tw'] for x in arr), 3),
                       max_stop=round(max(x['takeoff']['stop_hi_km'] for x in arr), 2),
                       n_pass_360=sum(1 for x in arr if x['ok_all_360']), n_cases=len(arr)))
    R['design_window'] = dw

    # ---------------------------------------------------------------- 4) D 대조 (③ 파라미터 · F 파라미터)
    print('[4] D 대조 (−15 / −10 / 0, 예비 복원 · 연속 상승)')
    for tag, base_p in (('C3_params', C3), ('F_params', F_SOL)):
        dc = {}
        for D in (-15.0, -10.0, 0.0):
            p = dict(base_p)
            p['D'] = D
            r = run_case(p, air_start=True)
            r.pop('_rows')
            dc['D%+.0f' % D] = strip_rows(r)
            print('  %s D %+.0f  M %.3f  h %.2f km  v %.1f  stop %.2f  TW %.3f' % (
                tag, D, r['M_max'], r['h_max_km'], r['takeoff']['v_lof_kmh'], r['takeoff']['stop_hi_km'], r['takeoff']['tw']))
        R['d_contrast'][tag] = dc

    # ---------------------------------------------------------------- 5) 타이어 360 해 탐색: 날개만 확대(kS) 격자
    print('[5] 타이어 360 km/h 탐색 — 날개 면적만 확대(kS) 격자')
    grid = []
    for kS in (1.85, 2.00, 2.20):
        for jp7 in (60.0, 80.0, 100.0):
            for P in (120.0, 150.0, 180.0):
                p = dict(C3)
                p.update(key='grid', label='kS %.2f jp7 +%d P +%d' % (kS, jp7, P), kS=kS, jp7_add=jp7, P=P, D=0.0,
                         clmax_takeoff=0.70, flap_dcd0=0.0, flap_M=0.0)
                r = run_case(p, air_start=True)
                r.pop('_rows')
                grid.append(dict(kS=kS, jp7_add=jp7, P=P, M_max=r['M_max'], h_max_km=r['h_max_km'],
                                 v_lof_kmh=round(r['takeoff']['v_lof_kmh'], 1),
                                 stop_hi_km=round(r['takeoff']['stop_hi_km'], 2), tw=round(r['takeoff']['tw'], 3),
                                 M0=round(r['mass']['M0'], 1),
                                 ok_to_360=r['ok_takeoff_360'], ok_mission=r['ok_mission'],
                                 ok_all_360=r['ok_all_360'],
                                 dmrj_end_M=r['dmrj_end_M'], jp7_left=r['jp7_left']))
        best = [g for g in grid if g['kS'] == kS and g['ok_to_360']]
        best_m = max(best, key=lambda g: g['M_max']) if best else None
        print('  kS %.2f : 360 통과 후보 %d / 9, 최고 M_max %s' % (
            kS, len(best), ('%.3f' % best_m['M_max']) if best else '없음'))
    R['tire_search']['ks_only_grid'] = grid
    summ = {}
    for kS in (1.85, 2.00, 2.20):
        g = [x for x in grid if x['kS'] == kS]
        ok = [x for x in g if x['ok_to_360']]
        okm = [x for x in ok if x['ok_mission']]
        best = max(ok, key=lambda x: x['M_max']) if ok else None
        summ['kS %.2f' % kS] = dict(n=len(g), n_ok_to_360=len(ok), n_ok_mission=len(okm),
                                    best=(best if best else None))
    R['tire_search']['ks_only_summary'] = summ
    R['tire_search']['flap_solutions'] = [
        dict(key='F', clmax_takeoff=F_SOL['clmax_takeoff'], kS=F_SOL['kS'], M_max=R['solutions']['F']['M_max'],
             h_max_km=R['solutions']['F']['h_max_km'], v_lof_kmh=round(R['solutions']['F']['takeoff']['v_lof_kmh'], 1),
             stop_hi_km=round(R['solutions']['F']['takeoff']['stop_hi_km'], 2), tw=round(R['solutions']['F']['takeoff']['tw'], 3)),
    ]
    R['tire_search']['dolly_400'] = dict(
        key='G', kS=G_SOL['kS'], M_max=R['solutions']['G']['M_max'], h_max_km=R['solutions']['G']['h_max_km'],
        v_lof_kmh=round(R['solutions']['G']['takeoff']['v_lof_kmh'], 1),
        stop_hi_km=round(R['solutions']['G']['takeoff']['stop_hi_km'], 2),
        tw=round(R['solutions']['G']['takeoff']['tw'], 3),
        literature=[
            'Dunlop DR24020T 47×15.75-22.1 32 ply — Concorde 메인기어 타이어, 정격 278 mph (447 km/h) [dmiaviation.com 제품 사양]',
            'Michelin NZG Concorde 타이어 — 385 km/h 다이나모미터 시험 통과, Concorde 이륙속도 약 400 km/h [concordereference.fr, BBC News 2001-06-07]',
            'ch23 자체 관문 427 km/h: 근거 문헌 없음(자체 기준). 통상 정격 약 360 km/h 와 함께 이중 기준으로 표기',
        ],
        note='대차 전용 고속 타이어(400 km/h급)를 쓰면 플랩 없이 G 해가 닫힌다. 표준 360 km/h 기준은 F 해(플랩 CLmax 0.92)가 닫는다.',
    )

    # ---------------------------------------------------------------- 6) 수치 수렴 (F, dt 0.125)
    print('[6] 수치 수렴 dt 0.25 → 0.125 (F)')
    dt0 = T.DT
    T.DT = 0.125
    rf = run_case(F_SOL, air_start=True)
    rf.pop('_rows')
    T.DT = dt0
    rn = R['solutions']['F']
    R['convergence']['F'] = dict(dt_coarse=dt0, dt_fine=0.125,
                                 M_max_coarse=rn['M_max'], M_max_fine=rf['M_max'],
                                 dM=round(rf['M_max'] - rn['M_max'], 4),
                                 h_max_coarse=rn['h_max_km'], h_max_fine=rf['h_max_km'],
                                 dh_km=round(rf['h_max_km'] - rn['h_max_km'], 3),
                                 t2000_coarse=rn['initial_ascent']['h2000']['t'],
                                 t2000_fine=rf['initial_ascent']['h2000']['t'])
    print('  F dt 0.125 : M %.4f (Δ%.4f)  h %.2f km (Δ%.3f)' % (
        rf['M_max'], R['convergence']['F']['dM'], rf['h_max_km'], R['convergence']['F']['dh_km']))

    # ---------------------------------------------------------------- 7) 다이제스트 · 저장
    digest_src = dict(
        ladder=[(x['key'], x['result']['M_max'], x['result']['h_max_km']) for x in R['ladder']],
        solutions={k: (v['M_max'], v['h_max_km'], round(v['takeoff']['v_lof_kmh'], 1)) for k, v in R['solutions'].items()},
        sens={k: [(s['sens_key'], s['M_max'], s['h_max_km']) for s in v] for k, v in R['sensitivity'].items()},
        asc={k: (v['h1000']['t'], v['h1000']['fuel_kg'], v['h2000']['t'], v['h2000']['fuel_kg']) for k, v in R['initial_ascent'].items()},
    )
    R['digest'] = hashlib.sha256(json.dumps(digest_src, sort_keys=True, ensure_ascii=False).encode('utf-8')).hexdigest()

    with open(OUT_JSON, 'w', encoding='utf-8') as f:
        json.dump(R, f, ensure_ascii=False, indent=1)
    write_report(R)
    print('\nsaved', OUT_JSON)
    print('saved', OUT_MD)
    print('digest', R['digest'])
    print('runtime %.1f s' % (time.time() - t_start))
    return R


# ============================================================================ Markdown 보고서
def _t(rows, header):
    out = ['| ' + ' | '.join(header) + ' |', '|' + '|'.join(['---'] * len(header)) + '|']
    for r in rows:
        out.append('| ' + ' | '.join('' if v is None else str(v) for v in r) + ' |')
    return '\n'.join(out)


def _sol_v(x):
    if x is None:
        return '–'
    return 'PASS' if x else 'FAIL'


def write_report(R):
    L = []
    A = L.append
    sol = R['solutions']
    F = sol['F']; G = sol['G']; B0 = sol['B0']
    sf = {s['sens_key']: s for s in R['sensitivity']['F']}
    sg = {s['sens_key']: s for s in R['sensitivity']['G']}
    iaB = R['initial_ascent']['B0']; iaF = R['initial_ascent']['F']; iaG = R['initial_ascent']['G']
    A('# 챌린지 2 최종 검증 보고서 — 별도 장 ⑤ : 뮤우 5대 지적 완결 (2027-01-02)')
    A('')
    A('- 스크립트 `run_verify.py` (표준 라이브러리만 · 약 1~2분) · 결과 `results.json` · 그림 `ch2-final-closed-20270102.png`')
    A('- 엔진 구성 고정: AB 터보젯(TRJ) → 로켓 킥(M 3.5) → 이중램(DMRJ) → 로켓 상단 (3엔진 4모드, LFRJ 없음) · 연료 JP-7/LOX')
    A('- 목표: M_max ≥ 10.0 · h_max ≥ 60.0 km · 이륙 3제약(타이어 · 보수 중단 ≤ 3.5 km · T/W ≥ 0.55)')
    A('- 질량 기본식: 건조 233.013 + D + dm_w + dEng + dR + dFr + extra + St + **예비·미기재 10.515 kg** (기본 포함)')
    A('')
    A('## 0. 한눈 결론')
    A('')
    A('1. **기준안 전환**: 기본안은 p21-ch23 의 **③ 이중램 최대 안**이며, 예비 9.6 + 미기재 0.915 = **10.515 kg 을 건조 질량에 기본 포함**한다(① 철회).')
    A('2. **엄격 기준선 B0** (③ 파라미터 · D=0 · 예비 복원 · 활주 이륙 h=0 부터 연속 적분): **불가** — JP-7 이 DMRJ 중 M %.3f 에서 소진, 로켓 추진제 소진 M %.3f @ %.2f km, 정점 M_max **%.3f** (< 10.0) · h_max %.2f km.' % (
        B0['dmrj_end_M'], B0['rocket_end_M'], B0['rocket_end_h_km'], B0['M_max'], B0['h_max_km']))
    A('3. **초기 상승 0→2 km (B0 기준)**: 활주 %.2f s · %.3f km · JP-7 %.2f kg → 이륙 직후(h=0)부터 0→1 km %.2f s (JP-7 %.2f kg) → 0→2 km **%.2f s · %.3f km · JP-7 %.2f kg** (이륙 질량 기준). 활주 포함 총 %.2f s · %.3f km · **%.2f kg** — 기존 2 km 시작(공짜 점프)에는 없던 몫이다. 최종 해 F 는 0→2 km **%.2f s · %.3f km · %.2f kg** (활주 포함 총 %.2f kg).' % (
        iaB['ground_roll']['t_lof_s'], iaB['ground_roll']['x_lof_km'], iaB['ground_roll']['fuel_kg'],
        iaB['h1000']['t'], iaB['h1000']['fuel_kg'], iaB['h2000']['t'], iaB['h2000']['x_from_lof_km'], iaB['h2000']['fuel_kg'],
        iaB['total_to_2km']['t'], iaB['total_to_2km']['x_km'], iaB['total_to_2km']['fuel_kg'],
        iaF['h2000']['t'], iaF['h2000']['x_from_lof_km'], iaF['h2000']['fuel_kg'], iaF['total_to_2km']['fuel_kg']))
    A('4. **D=0 에서 닫히는 3-DOF 해 (표준 타이어 360 km/h 통과) — 최종 해 F**: kS %.2f · 이륙 고양력 플랩 CLmax %.2f · 유로/AB ×%.2f · JP-7 +%.0f kg(총 %.1f) · 로켓 추진제 +%.0f kg(총 %.1f) · M_hand %.1f → **M_max %.3f · h_max %.2f km · 이륙 %.1f km/h · 보수 중단 %.2f km · T/W %.3f**, 8종 보수 민감도 최악 **%.3f** (%s) 전부 PASS.' % (
        F['params']['kS'], F['params']['clmax_takeoff'], F['params']['eng_scale'], F['params']['jp7_add'], F['mass']['jp7'],
        F['params']['P'], F['mass']['rp_total'], F['params']['mh'], F['M_max'], F['h_max_km'],
        F['takeoff']['v_lof_kmh'], F['takeoff']['stop_hi_km'], F['takeoff']['tw'],
        min(x['M_max'] for x in R['sensitivity']['F']), min(R['sensitivity']['F'], key=lambda x: x['M_max'])['sens_key']))
    A('5. **대차 전용 400 km/h급 타이어 해 G** (플랩 없음): kS %.2f · ×%.2f · JP-7 +%.0f · 로켓 +%.0f → **M_max %.3f · h_max %.2f km · 이륙 %.1f km/h · 중단 %.2f km · T/W %.3f**, 8종 최악 %.3f 전부 PASS.' % (
        G['params']['kS'], G['params']['eng_scale'], G['params']['jp7_add'], G['params']['P'], G['M_max'], G['h_max_km'],
        G['takeoff']['v_lof_kmh'], G['takeoff']['stop_hi_km'], G['takeoff']['tw'],
        min(x['M_max'] for x in R['sensitivity']['G'])))
    best_ks = max([g['M_max'] for g in R['tire_search']['ks_only_grid'] if g['ok_to_360']] or [0.0])
    A('6. **타이어 360 km/h 해 탐색**: 날개 면적만 확대한 kS 1.85 / 2.00 / 2.20 격자 27회 중 360 km/h·중단·T/W 를 만족하는 후보는 %d개, 그중 최고 M_max 는 **%.3f** (< 10.0) — **kS 만으로는 360 km/h 해가 없다**. 플랩(CLmax 0.94, Raymer 단일 슬롯 플랩 추정)을 붙인 F 가 360 km/h 를 닫는다. Concorde 메인기어 타이어는 정격 278 mph(447 km/h)·이륙 400 km/h 급 문헌이 있어, 400급 대차 타이어를 쓰면 G(플랩 없음)가 더 단순하다.' % (
        sum(1 for g in R['tire_search']['ks_only_grid'] if g['ok_to_360']), best_ks))
    A('7. **설계 창**: F 와 함께 F2~F4 세 설계점도 8종 민감도 9/9 통과(명목 %.3f~%.3f · 최악 %.3f~%.3f) — 한 점의 우연이 아니다.' % (
        min(d['M_max'] for d in R['design_window']), max(d['M_max'] for d in R['design_window']),
        min(d['worst_M'] for d in R['design_window']), max(d['worst_M'] for d in R['design_window'])))
    A('8. **수치 수렴** (F, dt 0.25→0.125 s): ΔM %+.4f · Δh %+.3f km. **다이제스트 SHA-256** `%s`.' % (
        R['convergence']['F']['dM'], R['convergence']['F']['dh_km'], R['digest']))
    A('')
    A('## 1. 뮤우 5대 지적 ↔ 조치 전/후 정량 Diff')
    A('')
    rows = []
    for x in R['ladder']:
        r = x['result']
        rows.append([x['key'], x['label'], '%.1f' % r['mass']['M0'], '%.1f' % r['mass']['dry'],
                     '%.1f' % r['takeoff']['v_lof_kmh'], '%.2f' % r['takeoff']['stop_hi_km'], '%.3f' % r['takeoff']['tw'],
                     '%.3f' % r['M_max'], '%.2f' % r['h_max_km'], '%.3f' % r['dmrj_end_M'], '%.2f' % r['rocket_end_M'],
                     '%.1f' % r['jp7_left'], '%.1f' % r['rp_left'], _sol_v(r['ok_all_360'])])
    A(_t(rows, ['단계', '내용', 'M0 kg', '건조 kg', '이륙 km/h', '중단 km', 'T/W', 'M_max', 'h_max km', 'DMRJ끝 M', '로켓끝 M', 'JP-7 잔', 'RP 잔', '360 판정']))
    A('')
    A('- L0 → L1 (뮤우 ①·예비): 예비·미기재 10.515 kg 복원 효과 ΔM %+.3f.' % (R['ladder'][1]['result']['M_max'] - R['ladder'][0]['result']['M_max']))
    A('- L1 → L2 (뮤우 ③ D=0): 건조 절감 D −15 → 0 kg 효과 ΔM %+.3f.' % (R['ladder'][2]['result']['M_max'] - R['ladder'][1]['result']['M_max']))
    A('- L2 → L3 (뮤우 ② 0→2 km 연속): 공짜 점프 제거 효과 ΔM %+.3f. **5대 지적을 모두 반영한 ③ 은 %.3f 로 목표 미달.**' % (
        R['ladder'][3]['result']['M_max'] - R['ladder'][2]['result']['M_max'], R['ladder'][3]['result']['M_max']))
    A('')
    A('뮤우 5대 지적 대응:')
    A('')
    A('| # | 뮤우 지적 | 조치 | 정량 결과 |')
    A('|---|---|---|---|')
    A('| ① | ① 권고 철회, ③ 기준 + 예비 복원 | 기준안 ③ · 예비 10.515 kg 기본 포함 | L0 %.3f → L1 %.3f (L2 %.3f) |' % (
        R['ladder'][0]['result']['M_max'], R['ladder'][1]['result']['M_max'], R['ladder'][2]['result']['M_max']))
    A('| ② | 0 km 활주 → 2 km M 0.30 공짜 점프 | 활주 종료 h=0·V=v_lof 부터 연속 3-DOF | 0→2 km %.2f s · %.3f km · JP-7 %.2f kg (L3 %.3f) |' % (
        iaB['h2000']['t'], iaB['h2000']['x_from_lof_km'], iaB['h2000']['fuel_kg'], R['ladder'][3]['result']['M_max']))
    A('| ③ | 건조 −15/−20 kg 근거 없음 | D=0 엄격 기본선 + D −10/−15 대조 + 닫힌 해 탐색 | F %.3f · G %.3f (8종 통과) |' % (F['M_max'], G['M_max']))
    A('| ④ | 타이어 360 vs 427 이중 기준 | 360 기준 재판정 + kS·플랩·400급 대차 비교 | B0 %.1f 탈락 · F %.1f 통과 · G %.1f(400급) |' % (
        B0['takeoff']['v_lof_kmh'], F['takeoff']['v_lof_kmh'], G['takeoff']['v_lof_kmh']))
    A('| ⑤ | 의존 파일 미공개로 실행 재현 불가 | 전 의존 파일 동봉 자립 번들 + 단독 실행 검증 | `ch2-standalone-20270102/` · 다이제스트 %s |' % R['digest'][:16])
    A('')
    A('## 2. 최종 해 한눈 요약 (D=0 · 예비 10.515 kg 포함 · 0 km 연속 상승 · 명목)')
    A('')
    rows = []
    for k, nm in (('B0', 'B0 · 엄격 기준선(③ 그대로)'), ('F', 'F · 표준 360 km/h 최종 해'), ('G', 'G · 400급 대차 타이어 해')):
        r = sol[k]
        rows.append([nm, '%.1f' % r['mass']['M0'], '%.1f' % r['mass']['dry'], '%.1f' % r['takeoff']['v_lof_kmh'],
                     '%.2f' % r['takeoff']['stop_hi_km'], '%.3f' % r['takeoff']['tw'],
                     '%.3f' % r['M_max'], '%.2f' % r['h_max_km'],
                     '%.2f / %.2f' % (r['jp7_left'], r['rp_left']),
                     _sol_v(r['ok_mission']), _sol_v(r['ok_takeoff_360']), _sol_v(r['ok_takeoff_400']), _sol_v(r['ok_takeoff_427'])])
    A(_t(rows, ['해', 'M0 kg', '건조 kg', '이륙 km/h', '중단 km', 'T/W', 'M_max', 'h_max km', 'JP-7/RP 잔 kg', '임무', '360', '400', '427']))
    A('')
    rows = []
    for k in ('F', 'G'):
        p = sol[k]['params']
        rows.append([k, '%.2f' % p['kS'], '%.2f' % p['clmax_takeoff'], '%.2f' % p['eng_scale'], '%.0f' % p['jp7_add'],
                     '%.0f' % p['P'], '%.1f' % p['mh'], '%.1f' % sol[k]['mass']['jp7'], '%.1f' % sol[k]['mass']['rp_total'],
                     '%.1f' % sol[k]['mass']['dm_w'], '%.1f' % sol[k]['mass']['dEng'], '%.1f' % sol[k]['mass']['St'],
                     '%.1f' % sol[k]['mass']['extra']])
    A(_t(rows, ['해', 'kS', 'CLmax 이륙', '엔진 배율', 'JP-7 증분', '로켓 증분', 'M_hand', 'JP-7 총', '로켓 총', 'dm_w', 'dEng', 'St', 'extra']))
    A('')
    A('**설계 창 (모두 D=0 · 예비 포함 · 0 km 연속 · 8종 민감도 9/9 통과)**')
    A('')
    rows = []
    for d in R['design_window']:
        p = d['params']
        rows.append([d['key'], '%.2f' % p['kS'], '%.2f' % p['clmax_takeoff'], '%.2f' % p['eng_scale'],
                     '%.0f / %.0f' % (p['jp7_add'], p['P']), '%.3f' % d['M_max'], '%.2f' % d['h_max_km'],
                     '%.1f' % d['v_lof_kmh'], '%.3f (%s)' % (d['worst_M'], d['worst_key']), '%.1f' % d['max_v'],
                     '%.3f' % d['min_tw'], '%.2f' % d['max_stop'], '%d/%d' % (d['n_pass_360'], d['n_cases'])])
    A(_t(rows, ['해', 'kS', 'CLmax', '엔진', 'JP-7+ / 로켓+', 'M_max', 'h_max km', '이륙 km/h', '민감도 최악 M_max', '최대 이륙 km/h', '최소 T/W', '최대 중단 km', '360 전체']))
    A('')
    A('## 3. 초기 상승 0→2 km 상세 (활주 종료 후 h=0, V=v_lof, γ=0 에서 연속 적분)')
    A('')
    rows = []
    for k in ('B0', 'F', 'G'):
        ia = R['initial_ascent'][k]
        r = sol[k]
        rows.append([k, '%.2f' % r['takeoff']['t_lof_s'], '%.3f' % ia['ground_roll']['x_lof_km'],
                     '%.2f' % ia['ground_roll']['fuel_kg'], '%.2f' % ia['h1000']['t'], '%.2f' % ia['h1000']['fuel_kg'],
                     '%.2f' % ia['h2000']['t'], '%.3f' % ia['h2000']['x_from_lof_km'], '%.2f' % ia['h2000']['fuel_kg'],
                     '%.1f' % ia['h2000']['V'], '%.3f' % ia['h2000']['M'], '%.2f' % ia['total_to_2km']['t'],
                     '%.3f' % ia['total_to_2km']['x_km'], '%.2f' % ia['total_to_2km']['fuel_kg'],
                     '%.2f' % ia['takeoff_ground_clamp_s'],
                     ('%.2f s @ %.2f km (M %.2f)' % (ia['flap_off']['t'], ia['flap_off']['h_km'], ia['flap_off']['M'])) if ia['flap_off'] else '–'])
    A(_t(rows, ['해', '활주 s', '활주 km', '활주 JP-7', '0→1 km s', '0→1 km JP-7', '0→2 km s', '0→2 km 거리(이륙후)', '0→2 km JP-7', 'V@2km', 'M@2km', '총(활주+0→2) s', '총 거리 km', '총 JP-7 kg', '지면접촉 s', '플랩 철회']))
    A('')
    A('- 이륙 직후에는 α 12° 포화(양력이 중량에 겨우 못 미치는 순간)이지만 추력의 sinα 성분까지 보태져 γ 가 0 에서 바로 커지므로 지면 재접촉(클램프)은 없다 — 지면 재접촉 시간 0.00 s.')
    A('- 이어서 AB 터보젯은 M 2.5 (통로 h* 19 km)까지, TRJ 는 M 3.2, 로켓 킥은 M 3.5, DMRJ 는 M_hand 5.0, 로켓 상단은 M 10.15 컷오프까지 같은 적분으로 이어진다.')
    A('')
    A('## 4. D = −15 / −10 / 0 kg 대조 (예비 복원 · 연속 상승)')
    A('')
    for tag, nm in (('C3_params', '③ 파라미터 (기준선)'), ('F_params', '최종 해 F 파라미터')):
        A('**%s**' % nm)
        A('')
        rows = []
        for dk in ('D-15', 'D-10', 'D+0'):
            r = R['d_contrast'][tag][dk]
            rows.append([dk, '%.1f' % r['mass']['dry'], '%.1f' % r['mass']['M0'], '%.3f' % r['M_max'], '%.2f' % r['h_max_km'],
                         '%.1f' % r['takeoff']['v_lof_kmh'], '%.2f' % r['takeoff']['stop_hi_km'], '%.3f' % r['takeoff']['tw'],
                         _sol_v(r['ok_mission']), _sol_v(r['ok_takeoff_360'])])
        A(_t(rows, ['D', '건조 kg', 'M0 kg', 'M_max', 'h_max km', '이륙 km/h', '중단 km', 'T/W', '임무', '360']))
        A('')
    A('D 절감 항목 예시(검증 전 가정): ' + ' · '.join('%s %.0f kg' % (a, b) for a, b in D_ITEMS_EXAMPLE) + ' = %.0f kg' % sum(b for a, b in D_ITEMS_EXAMPLE))
    A('')
    A('## 5. 8종 보수 민감도 감사 (3-DOF 재적분 · 이륙 제약도 케이스별 재검사)')
    A('')
    for k, nm in (('F', 'F · 표준 360 km/h 최종 해'), ('G', 'G · 400급 대차 타이어 해')):
        A('**%s**' % nm)
        A('')
        rows = []
        for s in R['sensitivity'][k]:
            tk = s['takeoff']
            rows.append([s['sens_label'], '%.1f' % s['mass']['M0'], '%.1f' % tk['v_lof_kmh'], '%.2f' % tk['stop_hi_km'],
                         '%.3f' % tk['tw'], '%.3f' % s['M_max'], '%.2f' % s['h_max_km'],
                         '%.3f' % s['dmrj_end_M'], '%.1f / %.1f' % (s['jp7_left'], s['rp_left']),
                         _sol_v(s['ok_mission']), _sol_v(s['ok_takeoff_360']), _sol_v(s['ok_takeoff_400']),
                         _sol_v(s['ok_all_360']), _sol_v(s['ok_all_400'])])
        A(_t(rows, ['케이스', 'M0 kg', '이륙 km/h', '중단 km', 'T/W', 'M_max', 'h_max km', 'DMRJ끝 M', 'JP-7/RP 잔', '임무', '360', '400', '360 전체', '400 전체']))
        A('')
    A('## 6. 타이어 360 km/h 해 탐색 — kS 격자 + 플랩 + 400급 대차 타이어')
    A('')
    rows = []
    for g in R['tire_search']['ks_only_grid']:
        rows.append(['%.2f' % g['kS'], '%.0f' % g['jp7_add'], '%.0f' % g['P'], '%.1f' % g['M0'], '%.1f' % g['v_lof_kmh'],
                     '%.2f' % g['stop_hi_km'], '%.3f' % g['tw'], '%.3f' % g['M_max'], '%.2f' % g['h_max_km'],
                     _sol_v(g['ok_to_360']), _sol_v(g['ok_mission']), _sol_v(g['ok_all_360'])])
    A(_t(rows, ['kS', 'JP-7 +kg', '로켓 +kg', 'M0 kg', '이륙 km/h', '중단 km', 'T/W', 'M_max', 'h_max km', '360 이륙', '임무', '360 전체']))
    A('')
    A('**400급 대차 타이어 문헌**: ' + ' / '.join(R['tire_search']['dolly_400']['literature']))
    A('')
    A('**플랩 근거**: Raymer, Aircraft Design 6th ed. Table 12.2 / Eq. 12.21 — ΔCLmax = 0.9·Δc_l,max·(S_flapped/S_ref)·cosΛ_H.L. (단일 슬롯 플랩 Δc_l,max 1.3). 본 기체는 트레일링에지 플랩 면적 20 %·힌지선 후퇴 0° 가정 → ΔCLmax ≈ 0.9×1.3×0.20 = 0.234 → CLmax 0.70 → 0.934 (채택 0.94). 프로파일 항력 증가 +0.015 가정, 이륙·초기 상승에서만 전개하고 M 0.35 에서 철회.')
    A('')
    A('## 7. 단계별 타임라인 (명목)')
    A('')
    for k, nm in (('B0', 'B0 엄격 기준선 (③ · D0 · 예비 · 연속)'), ('F', 'F 표준 360 km/h 최종 해'), ('G', 'G 400급 대차 타이어 해')):
        A('### %s' % nm)
        A('')
        rows = []
        for tl in sol[k]['timeline']:
            rows.append([tl['name'], '%.2f–%.2f' % (tl['t0'], tl['t1']), '%.2f' % tl['dur'], '%.3f→%.3f' % (tl['M0'], tl['M1']),
                         '%.2f→%.2f' % (tl['h0_km'], tl['h1_km']), '%.2f' % tl['jp7_used'], '%.2f' % tl['rp_used'],
                         '%.2f' % tl['q_max_kPa'], tl['isp_mean_s'], '%.1f→%.1f' % (tl['m0'], tl['m1'])])
        A(_t(rows, ['단계', 't 구간 s', '지속 s', '마하', '고도 km', 'JP-7 kg', 'RP kg', 'q_max kPa', '평균 Isp s', '질량 kg']))
        A('')
    A('### 최종 해 F · G 상세 판정 값')
    A('')
    rows = []
    for k in ('B0', 'F', 'G'):
        r = sol[k]
        rows.append([k, '%.3f' % r['M_max'], '%.2f' % r['h_max_km'], '%.2f' % r['h_at_Mmax_km'], '%.1f' % r['t_Mmax'],
                     '%.2f' % (r['h_at_M10_km'] if r['h_at_M10_km'] is not None else 0), '%.1f' % (r['t_M10'] if r['t_M10'] else 0),
                     r['M_at_h60'], '%.2f' % r['q_max_kPa'], '%.1f' % r['T_rad_max_K'], '%.1f' % r['q_reentry_max_kPa'] if r['q_reentry_max_kPa'] else '–',
                     '%.1f' % r['x_land_km'] if r['x_land_km'] else '–', '%.1f' % r['V_land'] if r['V_land'] else '–'])
    A(_t(rows, ['해', 'M_max', 'h_max km', 'h@Mmax km', 't@Mmax s', 'h@M10 km', 't@M10 s', 'M@60km', 'q_max kPa', 'T_rad max K', 'q_reentry kPa', '착지 거리 km', '착지 V m/s']))
    A('')
    A('## 8. 1 kg 통합 질량 장부 · 예비 복원')
    A('')
    ml = R['mass_ledger']
    A('- 기준 건조 %.3f kg = 소계 %.3f kg + 성장 여유 %.3f kg (배분 %.3f kg · 잔여 %.3f kg)' % (
        ml['dry_base'], ml['subtotal'], ml['growth_margin'], ml['allocated_total'], ml['residual_after_alloc']))
    A('- 예비 %.1f kg + 미기재 %.3f kg = **%.3f kg** 을 이 장부터 기본 포함. %s' % (
        ml['reserve_reserve_kg'], ml['unexplainable_kg'], ml['reserve_total_kg'], ml['reserve_note']))
    A('- %s' % ml['growth_alloc_note'])
    A('')
    A('## 9. 가정 · 상수 · 전환 규칙 (뮤우 재검증용)')
    A('')
    A('- 대기 USSA1976, g(h) = 9.80665 (R_E/(R_E+h))², RK4 dt: 출력 0.25 s · 로켓 킥 0.05 s · 활공 0.15 s · 낙하산 0.05 s')
    A('- 엔진: AB 터보젯 M<2.5 (터보 통로 h*(M) 0.30→2.5), TRJ M 2.5→3.2 (Isp 1,980→1,900 s), 로켓 킥 M 3.2→3.5 (F 9.0 kN, Isp 345 s), DMRJ M 3.5→M_hand (실측 곡선 1,000→800 s), 로켓 상단 M_hand→10.15 컷오프 (F 9.0 kN, Isp 345 s)')
    A('- 추력·유량: 포착 유량 ηcap ρ V A_cap (A_cap ×eng_scale), AB 터보젯 목표 가속도 a_t 5.0 m/s², DMRJ a_d 6.0 m/s², 추력 상한 포화 시 최대 추력')
    A('- 활주: 해수면 ρ 1.225 · a 340.3 · g 9.78, μ_roll 0.025, C_L,roll 0.15, C_L,max 이륙 %.2f(기본 0.70 · F 플랩 0.94), K_ind 0.2473, 로테이션 1.5 s, 정지 AB 추력 3.4 kN × eng_scale, 유량 1.68e−4·F[N]' % F['params']['clmax_takeoff'])
    A('- 활주 시작 질량 M_br = M0 (JP-7 만재). 활주 연료 = 유량 × t_lof 만큼 이륙 시 감소. 활주 평균 질량으로 RK4 활주.')
    A('- 이륙 판정: 타이어 360 km/h(표준) / 400 km/h(대차 고속) / 427 km/h(ch23 자체) · 보수 중단거리(μ 0.30, 반응 1 s) ≤ 3.5 km · T/W ≥ 0.55 (T/W = F_AB/(M_br g))')
    A('- 목표 판정: M_max ≥ 10.0 AND h_max ≥ 60.0 km (정점 기준). 소진 시점 M·h 도 함께 표기.')
    A('- 열유속: Sutton–Graves q_w = 1.83e−4 √(ρ/R_n) V³ (R_n 2 mm), 복사 평형 T_rad = (q_w/(εσ))^¼ (ε 0.85)')
    A('')
    A('## 10. 재현 방법')
    A('')
    A('- 이 폴더 안에서 `python3 run_verify.py` (표준 라이브러리만, 약 2~3분) → `results.json` · `report.md` 재생성')
    A('- 그림: `python3 make_chart.py` (matplotlib + NanumGothic/NotoSansCJK 폰트) → `ch2-final-closed-20270102.png`')
    A('- 다이제스트: `%s`' % R['digest'])
    A('')
    with open(OUT_MD, 'w', encoding='utf-8') as f:
        f.write('\n'.join(L))


if __name__ == '__main__':
    main()
