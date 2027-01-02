# -*- coding: utf-8 -*-
"""챌린지 2 (목표 M >= 10.0 · h >= 60.0 km · JP-7/LOX 단독)
순수 아음속 연소 액체 램제트(LFRJ) 전환 검토 — 정식 4모드 3-DOF 비교 · 민감도 감사 (2027-01-02)

정식 4모드 3-DOF 적분기(ch2_verify_4mode_20270102.py)를 그대로 확장해, 3단계(이중램 DMRJ) 자리에
순수 아음속 연소 액체 램제트(LFRJ: Liquid-Fuel Ramjet)를 넣은 4모드 시퀀스를 시간 적분한다.

  AB 터보젯 M 0.30 -> 2.50 -> 터보램제트(TRJ) M 2.50 -> 3.20 -> 로켓 킥 M 3.20 -> 3.50
  -> 액체 램제트 LFRJ M 3.50 -> 전환 M_hand(또는 JP-7 소진) -> 로켓 상단 -> 무추력 정점 -> 재진입 -> 낙하산 -> 착지

왜 LFRJ 인가 — 이 설계는 DMRJ 구간을 M 3.5~5.0(JP-7 소진 시 4.7~4.9)에서만 쓴다.
이 구간에서 아음속 연소 램제트(LFRJ)는 초음속 연소(DMRJ)보다 비추력이 높고(실측·문헌 곡선
LFRJ_CURVE), 초음속 연소기·가변 형상 같은 복잡한 기계 없이 성립한다. 추력 모델은 DMRJ 때와
같은 램제트 모델(연소실 온도 상한 TT7 2,500 K, π_d,ram, 노즐 η_N)을 그대로 쓰고, 비추력 곡선만
LFRJ_CURVE 로 바꿔(lit_fuel 방식: 추력 유지 · 연료유량 ff = T/(Isp_t g0)) 두 기관을 같은 조건에서 비교한다.

후보 (명목)
  A  ① 동일 기체 비교     : kS 1.65 · 유로 ×1.30 · 로켓 9.0 kN/345 s · D -20 kg · P +120 kg · JP-7 +30 kg · M_hand 5.0  (기체·적재·질량은 DMRJ ①과 동일, 엔진만 LFRJ)
  B  ② 경량화 안          : 위와 같되 P +100 kg(로켓 추진제 -20 kg) · M_hand 5.0
  C  ③ 추가 경량화 (보너스 0 kg)  : P +90 kg · JP-7 +30 kg · D -20 kg · M_hand 5.0
  D  ③b 추가 경량화 (LFRJ 건조 절감 -10 kg 포함, 참고) : C 와 같되 D -30 kg

전환 규칙: stage 3 은 M >= M_hand 또는 JP-7 소진 중 먼저 오는 쪽에서 끝난다(4모드와 같은 규칙).
  A·B·C·D 는 모두 M_hand 5.0 이라, JP-7 이 M 5.0 에 닿기 전에 떨어지면 그 시점(M 4.94~5.07)에서 전환된다.
  전환 뒤 로켓 상단은 남은 로켓 추진제를 M cut 10.15 또는 소진까지 태운다(잔량이 있으면 그대로 질량으로 남는다).

민감도 8종(각 안): 명목 · 항력 C_D +10% · AB 비질량 18 kg/kN · 로켓 비질량 4 kg/kN · 날개 구조/TPS 35 kg/m² ·
                   LFRJ Isp -10% · 킥 종료 M 3.55 · 복합 보수(C_D +5%, TPS 30 kg/m², 로켓 +5 kg)
참고 가혹 5중 복합(파괴 한계점 확인)도 함께 돌린다.

지상 활주: takeoff_calc.simulate (RK4) · 질량 고정점(활주 연료 = 유량 x t_lof)
이륙 검사: 타이어 <= 427 km/h · 보수 중단거리(mu 0.30, 반응 1.0 s) <= 3.5 km · T/W >= 0.55
"""
import sys
import os
import json
import math

sys.path.insert(0, '/workspace/tmp-ch2-fix/traj3')
sys.path.insert(0, '/workspace/tmp-ch2-fix')
import traj3_mod as T
from takeoff_calc import simulate, G, CLMAX, K_IND
import wing_scale_tradeoff as W

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, 'ch2_verify_lfrj_20270102.json')

# ---------------------------------------------------------------- 비추력 곡선 (lit_fuel: 추력은 램제트 모델 유지, 연료 유량만 Isp 곡선으로)
# LFRJ(순수 아음속 연소 액체 램제트 · JP-7) — M 3.5~6.0
#   근거 문헌: Tan & Wu (2013, EUCASS) · Gany (2006, Defence Science Journal) · Kang (2013)
#   (DMRJ_CURVE 는 M 3.5~5.0 구간에서 이 값보다 낮다: 1,000 -> 800 s. M 5.2 이상에서는 반대로 DMRJ 가 높다.)
LFRJ_CURVE = [(3.5, 1250.0), (4.0, 1150.0), (4.5, 1080.0), (5.0, 1000.0),
              (5.2, 920.0), (5.5, 820.0), (6.0, 700.0)]
# 비교 기준 — 정식 4모드 DMRJ 검증(ch2_verify_4mode_20270102.json)의 명목값
DMRJ_CURVE = [(3.5, 1000.0), (4.0, 967.0), (4.5, 880.0), (5.0, 800.0),
              (5.2, 800.0), (5.5, 800.0), (6.0, 790.0), (6.5, 750.0)]   # DMRJ 참고 곡선(대조용, 여기선 미사용)
TRJ_CURVE = [(2.5, 1980.0), (3.2, 1900.0)]

LFRJ_NAME = '액체 램제트(LFRJ)'
STAGE_NAMES4 = {0: 'AB 터보젯', 1: '터보램제트', 2: '로켓 킥', 3: LFRJ_NAME, 4: '로켓 상단',
                5: '무추력 정점', 6: '재진입 활공', 7: '드로그 낙하산', 8: '메인 낙하산'}
POWERED = (0, 1, 2, 3, 4)

# 비교 기준 — 정식 4모드 DMRJ 검증(ch2-4mode-verified-20270102.md · ch2_verify_4mode_20270102.json)의 명목값
DMRJ_REF = {
    'A': dict(label='DMRJ ① 더 가벼운 안', m0=687.7, M_max=10.696, h_max=74.45, dmrj_end_M=4.714,
              dm_kick=23.94, jp7=117.47, rp=268.97, dry=288.17, stop_hi=2.94, v_kmh=379.0, tw=0.657),
    'B': dict(label='DMRJ ② 중간 여유 안', m0=700.0, M_max=10.797, h_max=74.75, dmrj_end_M=4.661,
              dm_kick=24.34, jp7=117.47, rp=278.97, dry=290.16, stop_hi=3.01, v_kmh=382.4, tw=0.646),
    'C': dict(label='DMRJ ③ 이중램 최대 안', m0=705.5, M_max=10.772, h_max=74.19, dmrj_end_M=4.926,
              dm_kick=24.74, jp7=127.47, rp=268.97, dry=295.43, stop_hi=3.04, v_kmh=383.9, tw=0.641),
}

# ---------------------------------------------------------------- 후보 4안 (명목) — LFRJ 장착
CANDIDATES = [
    dict(key='A', label='① 동일 기체 비교 (DMRJ ①과 같은 기체·같은 적재)', kS=1.65, eng_scale=1.30, F_rock_kn=9.0, Isp=345.0,
         dR=5.0, D=-20.0, P=120.0, jp7_add=30.0, mh=5.0),
    dict(key='B', label='② 경량화 안 (로켓 추진제 +100 kg · 전환 M 5.0)', kS=1.65, eng_scale=1.30, F_rock_kn=9.0, Isp=345.0,
         dR=5.0, D=-20.0, P=100.0, jp7_add=30.0, mh=5.0),
    dict(key='C', label='③ 추가 경량화 · 보너스 0 kg (로켓 추진제 +90 kg)', kS=1.65, eng_scale=1.30, F_rock_kn=9.0, Isp=345.0,
         dR=5.0, D=-20.0, P=90.0, jp7_add=30.0, mh=5.0),
    dict(key='D', label='③b 추가 경량화 · LFRJ 건조 −10 kg 포함 (참고)', kS=1.65, eng_scale=1.30, F_rock_kn=9.0, Isp=345.0,
         dR=5.0, D=-30.0, P=90.0, jp7_add=30.0, mh=5.0),
]

# 민감도 8케이스 (각 안 공통)
SENS_CASES = [
    dict(key='nominal', label='1. 명목(Nominal)', over={}),
    dict(key='cd_p10', label='2. 항력 C_D +10%', over=dict(cd_scale=1.10)),
    dict(key='ab_18', label='3. AB 터보젯 비질량 보수 18 kg/kN', over=dict(eng_kg_per_kn=18.0)),
    dict(key='rk_4', label='4. 로켓 비질량 보수 4 kg/kN', over=dict(rock_kg_per_kn=4.0)),
    dict(key='tps_35', label='5. 날개 구조/TPS 보수 35 kg/m²', over=dict(kw=35.0)),
    dict(key='lfrj_m10', label='6. LFRJ Isp −10%', over=dict(lfrj_isp_scale=0.90)),
    dict(key='kick_355', label='7. 킥 종료 마하수 보수 M 3.55', over=dict(M_kick_end=3.55)),
    dict(key='combined', label='8. 복합 보수 (C_D +5%, TPS 30, 로켓 +5 kg)',
         over=dict(cd_scale=1.05, kw=30.0, dR_extra=5.0)),
]

# 참고용 가혹 케이스(요구 8종 외): 단일 보수 5가지를 동시에 — 파괴 한계점 확인
STRESS_CASE = dict(key='stress', label='참고·가혹 복합 (CD+10%, AB18, Rk4, TPS35, LFRJ Isp-10%)',
                   over=dict(cd_scale=1.10, eng_kg_per_kn=18.0, rock_kg_per_kn=4.0, kw=35.0, lfrj_isp_scale=0.90))

BASE = T.load_cfg()
ENG = T.Engine(BASE['engine'])
T.ENG = ENG
VEH = BASE['vehicle']
AERO_CSV = os.path.join(T.HERE, 'aero_db_v0.1.csv')

TAKEOFF_LIMIT_KMH = 427.0
STOP_LIMIT_KM = 3.5
TW_MIN = 0.55
CUTOFF_M = 10.15      # 로켓 상단 안전 컷오프(명목 3안은 모두 추진제 소진이 먼저 일어남)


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


# ============================================================================ 정식 4모드 3-DOF 적분기
class Sim4(T.Sim):
    """traj3_mod.Sim 을 상속해 4모드(AB터보젯 · TRJ · 로켓킥 · LFRJ · 로켓상단)를 시간 적분."""

    def __init__(self, sc, base, aero):
        super().__init__(sc, base, aero)
        self.trj_lit = sc.get('trj_lit', TRJ_CURVE)
        self.lfrj_curve = sc.get('lfrj_lit', LFRJ_CURVE)
        self.M_turbo = sc.get('M_turbo', 2.5)
        self.M_kick_start = sc.get('M_kick_start', 3.2)
        self.M_kick_end = sc.get('M_kick_end', 3.5)
        self.cutoff_M = sc.get('cutoff_M', CUTOFF_M)
        self.mode3 = 'lit_fuel'   # 3단계(LFRJ)는 lit_fuel: 추력은 램제트 모델, 연료유량만 Isp 곡선

    # ---- 유도 (traj3_mod.guidance 를 4모드 단계 번호로 확장) ----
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
            else:  # stage 4 로켓 상단
                hstar = c.rocket_h(V)
                dhdV = c.slope
                tt = T.T_TRACK_R
            d_est = q * self.sc['S_ref'] * self.aero.CD(min(M, 12.0), 2.0)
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
            return 0.0, gam_cmd, fl   # 무추력 정점(RCS 자세) · 낙하산(alpha=0)

        # gamma_dot 명령 추종 -> 필요 수직력 -> C_L -> alpha (역보간)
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
            a_deg = self.aero.alpha_for_CL(M, min(cl_req, cl_nmax))
            alpha = math.radians(max(T.ALPHA_MIN, min(T.ALPHA_MAX, a_deg)))
            L_avail = q * self.sc['S_ref'] * self.aero.CL(M, math.degrees(alpha))
            if L_avail + Ttot * math.sin(alpha) >= need_n - 1e-3:
                break
        n_avail = (q * self.sc['S_ref'] * self.aero.CL(M, T.ALPHA_MAX) +
                   Ttot * math.sin(math.radians(T.ALPHA_MAX))) / max(m * g, 1e-6)
        if abs(cl_req) > self.aero.CL(M, T.ALPHA_MAX if cl_req > 0 else T.ALPHA_MIN) + 1e-6 and need_n > 0:
            if need_n / max(m * g, 1e-6) > n_avail + 1e-3:
                sat = True
        if sat:
            fl['sat'] = True
        fl['delta'] = 0.0
        return alpha, gam_cmd, fl

    # ---- 운동방정식 (traj3_mod.Sim.deriv 를 4모드 단계로 확장) ----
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
            # stage 1(TRJ)·stage 3(LFRJ) 모두 같은 램제트 추력 모델(공기 전량, T_t7,max 2,500 K)을 쓴다.
            thr, T_air, ff_air = ENG.solve_throttle(st, True, T.LHV_JP7, T_req)
            if ff_air > 1e-9:
                pts = self.trj_lit if stage == 1 else self.lfrj_curve
                isp_t = interp_curve(pts, M)
                # 추력은 그대로, 연료 유량만 Isp_t 에 맞춘다: ff = T/(Isp_t g0)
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
        cl = self.aero.CL(M, a_deg)
        cd = self.aero.CD(M, a_deg)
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
                    q_Pa=q, m=m, m_jp7=m_jp7, m_rp=m_rp,
                    T_N=fl.get('T_air', 0.0) + fl.get('T_rock', 0.0), T_air_N=fl.get('T_air', 0.0),
                    T_rock_N=fl.get('T_rock', 0.0), D_N=fl.get('D', 0.0), L_N=L, n_g=n,
                    CL=fl.get('cl', 0.0), CD=fl.get('cd', 0.0), mdot_air=fl.get('mdot_air', 0.0),
                    q_w_MWm2=qw / 1e6, T0_K=T0, T_rad_K=Trad, stage=STAGE_NAMES4[stage], stage_idx=stage,
                    throttle=fl.get('thr', 0.0))

    # ---- 시간 적분 루프 ----
    def run(self):
        sc = self.sc
        T_atm, p_atm, rho0, a0 = T.isa(T.H0)
        y = [T.X0, T.H0, T.M0_START * a0, math.radians(T.GAMMA0), self.jp7_load, self.rp_load]
        stage = 0
        t = 0.0
        fl = {}
        rows = []
        self.deriv(y, stage, fl)
        rows.append(self.row(0.0, y, stage, fl))
        next_out = 1.0
        self.t_drogue = None
        self.t_main = None

        rec = dict(M_max=0.0, t_Mmax=0.0, h_Mmax=0.0, h_max=T.H0, t_hmax=0.0, x_hmax=0.0,
                   q_max=0.0, t_qmax=0.0, h_qmax=0.0, M_qmax=0.0,
                   qw_max=0.0, t_qwmax=0.0, h_qwmax=0.0, M_qwmax=0.0,
                   T0_max=0.0, t_T0max=0.0, aero_sat_t=0.0, sat_hmin=1e9, sat_hmax=0.0,
                   rcs_t=0.0, t_drogue=None, t_main=None, t_land=None, x_land=None, V_land=None,
                   q_reentry_max=0.0, h_qreentry=0.0, t_qreentry=0.0,
                   t_h60=None, M_h60=None, h_at_M10=None, t_M10=None, x_M10=None,
                   boundaries={}, stages={})

        def init_stage(s, tt, yy):
            x, h, V, gam, mj, mr = yy
            Ta, pa, rho, a = T.isa(h)
            Mx = V / a
            qx = 0.5 * rho * V * V
            rec['stages'][s] = dict(idx=s, name=STAGE_NAMES4[s], t0=tt, t1=tt, M0=Mx, M1=Mx,
                                    V0=V, V1=V, h0=h, h1=h, h_min=h, h_max=h,
                                    q_max=qx, x0=x, x1=x, target_M=(sc.get('M_turbo', 2.5) if s == 0 else None),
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

            if fl.get('sat'):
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


# ============================================================================ 질량 모델 · 활주
def mass_breakdown(p):
    """1차 검산(C3~C10 스크립트)과 같은 질량식. p 는 후보 + 민감도 over 를 합친 dict."""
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
    dry = VEH['dry_kg'] + D + dm_w + dEng + dR + dFr + extra + St + dR_extra
    rp_total = VEH['rp_load_kg'] + P
    jp7 = VEH['jp7_load_kg'] + jp7_add
    M0 = dry + jp7 + rp_total
    S_ref = VEH['S_ref_m2'] * kS
    S_wet = VEH['S_wet_m2'] * (1.0 + 0.30 * (kS - 1.0))
    L = VEH['L_m'] + vol / 1000.0 / 0.1521
    return dict(dry_base=VEH['dry_kg'], D=D, dm_w=dm_w, dEng=dEng, dR=dR, dFr=dFr, dR_extra=dR_extra,
                St=St, extra=extra, vol_L=vol, dry=dry,
                jp7=jp7, jp7_add=jp7_add, jp7_base=VEH['jp7_load_kg'],
                rp_total=rp_total, rp_base=VEH['rp_load_kg'], P=P,
                M0=M0, S_ref=S_ref, S_wet=S_wet, L=L, kS=kS, eng_scale=eng_scale,
                F_ab_kn=F_ab_kn, F_rock_kn=F_rock_kn, Isp=p['Isp'], mh=p['mh'])


def takeoff_calc(mb, p, cd_scale=1.0):
    F_ab = mb['F_ab_kn'] * 1000.0
    flow = 1.68e-4 * F_ab
    cd0 = W.cd0_scaled(p['kS']) * cd_scale
    M0 = mb['M0']
    m0_to = M0 + 5.0
    tk = None
    for _ in range(80):
        tk = simulate(m=m0_to, F0=F_ab, mu=W.MU_ROLL, cd0=cd0, cl_roll=W.CL_ROLL,
                      t_rot=W.T_ROT, dt=0.005, clmax=CLMAX, k_ind=K_IND, s=mb['S_ref'])
        m0_n = M0 + flow * tk['t_lof']
        if abs(m0_n - m0_to) < 1e-4:
            m0_to = m0_n
            tk = simulate(m=m0_to, F0=F_ab, mu=W.MU_ROLL, cd0=cd0, cl_roll=W.CL_ROLL,
                          t_rot=W.T_ROT, dt=0.005, clmax=CLMAX, k_ind=K_IND, s=mb['S_ref'])
            break
        m0_to = m0_n
    v_lof = tk['v_lof']
    ground_fuel = m0_to - M0
    stop_lo = (tk['x_lof'] + v_lof * W.T_REACTION + v_lof ** 2 / (2 * 0.40 * G)) / 1000.0
    stop_hi = (tk['x_lof'] + v_lof * W.T_REACTION + v_lof ** 2 / (2 * 0.30 * G)) / 1000.0
    tw = F_ab / (m0_to * G)
    v_kmh = v_lof * 3.6
    return dict(m0_to=m0_to, ground_fuel=ground_fuel, flow_kg_s=flow, cd0=cd0,
                v_lof_mps=v_lof, v_lof_kmh=v_kmh, x_lof_m=tk['x_lof'], t_lof_s=tk['t_lof'],
                x_roll_m=tk['x_roll'], t_roll_s=tk['t_roll'], rot_time_s=tk['rot_time'],
                v_stall_mps=tk['v_stall'],
                stop_lo_km=stop_lo, stop_hi_km=stop_hi, tw=tw,
                ok_tire=bool(v_kmh <= TAKEOFF_LIMIT_KMH + 1e-9),
                ok_stop=bool(stop_hi <= STOP_LIMIT_KM + 1e-9),
                ok_tw=bool(tw >= TW_MIN - 1e-12))


# ============================================================================ 한 케이스 실행
def run_case(p, sens, aero_cache):
    """p: 후보 dict, sens: 민감도 dict(over 포함). 3-DOF 재적분 후 요약 반환."""
    over = sens.get('over', {})
    cd_scale = over.get('cd_scale', 1.0)
    lfrj_isp_scale = over.get('lfrj_isp_scale', 1.0)
    M_kick_end = over.get('M_kick_end', 3.5)

    pf = dict(p)
    for k in ('eng_kg_per_kn', 'rock_kg_per_kn', 'kw', 'dR_extra'):
        if k in over:
            pf[k] = over[k]
    mb = mass_breakdown(pf)
    tk = takeoff_calc(mb, pf, cd_scale=cd_scale)

    sc = dict(key=p['key'] + '_' + sens['key'], name=sens['label'],
              M0=mb['M0'], dry=mb['dry'], jp7=mb['jp7'], rp=mb['rp_total'],
              F_rock=p['F_rock_kn'] * 1000.0, Isp=p['Isp'],
              A_cap=VEH['A_cap_m2'] * p['eng_scale'], A_core=VEH['A_core_m2'] * p['eng_scale'],
              L=mb['L'], S_ref=mb['S_ref'], S_wet=mb['S_wet'], extended=True,
              a_t=BASE['corridors']['throttle_targets_mps2']['turbo'],
              a_d=BASE['corridors']['throttle_targets_mps2']['dmrj'],
              cd_scale=cd_scale, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0,
              cutoff_M=CUTOFF_M, tvc=False, dmrj_mode='lit_fuel',
              lfrj_lit=[(m, isp * lfrj_isp_scale) for m, isp in LFRJ_CURVE],
              trj_lit=list(TRJ_CURVE), M_hand=p['mh'], M_turbo=2.5, M_kick_start=3.2,
              M_kick_end=M_kick_end)

    key = (round(mb['L'], 4), round(cd_scale, 4))
    if key not in aero_cache:
        a = T.AeroV02(AERO_CSV, mb['L'])
        a.cd_scale = cd_scale
        aero_cache[key] = a
    aero = aero_cache[key]

    sim = Sim4(sc, BASE, aero)
    rec, rows = sim.run()

    # ---- 단계별 요약 ----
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
            a_avg_mps2=round((st['V1'] - st['V0']) / dur, 2),
            isp_mean_s=(round(isp_mean, 0) if isp_mean else None),
            thr_max=round(st['thr_max'], 3), sat_s=round(st.get('sat_t', 0.0), 1),
            x0_km=round(st['x0'] / 1000.0, 1), x1_km=round(st['x1'] / 1000.0, 1),
            m0=round(sim.base_mass + st['jp7_0'] + st['rp_0'], 1),
            m1=round(sim.base_mass + st['jp7_1'] + st['rp_1'], 1),
        ))

    b = rec['boundaries']
    st_kick = rec['stages'].get(2, {})
    st_lfrj = rec['stages'].get(3, {})
    st_rocket = rec['stages'].get(4, {})

    # 로켓 킥 상세 (치올콥스키 대비)
    dm_kick = (st_kick.get('rp_0', 0.0) - st_kick.get('rp_1', 0.0))
    m_k0 = sim.base_mass + st_kick.get('jp7_0', 0.0) + st_kick.get('rp_0', 0.0) if st_kick else 0.0
    m_k1 = sim.base_mass + st_kick.get('jp7_1', 0.0) + st_kick.get('rp_1', 0.0) if st_kick else 0.0
    dV_kick = (st_kick.get('V1', 0.0) - st_kick.get('V0', 0.0)) if st_kick else 0.0
    ve = p['Isp'] * T.G0
    dV_ideal = ve * math.log(m_k0 / m_k1) if (st_kick and m_k1 > 0) else 0.0
    dm_tsiol_dv = m_k0 * (1.0 - math.exp(-dV_kick / ve)) if st_kick else 0.0
    # 1차 검산 치올콥스키 근사값 (m_at_32 = M0-90, dv_kick=140)
    dm_kick_first = (mb['M0'] - 90.0) * (1.0 - math.exp(-140.0 / ve))

    lfrj_end_M = st_lfrj.get('M1', 0.0) if st_lfrj else 0.0
    kick_M_end = st_kick.get('M1', 0.0) if st_kick else 0.0
    jp7_left_lfrj = st_lfrj.get('jp7_1', 0.0) if st_lfrj else 0.0
    lfrj_end_by = ('JP-7 소진' if (st_lfrj and st_lfrj.get('jp7_1', 0) <= 1e-6) else 'M_hand 도달')
    rp_burnout = rec['states']['rp_left']
    rocket_end_by = ('로켓 추진제 소진' if rp_burnout <= 1e-6 else 'cutoff M 도달')

    ok_mission = (rec['M_max'] >= 10.0) and (rec['h_max'] >= 60000.0)
    ok_to = tk['ok_tire'] and tk['ok_stop'] and tk['ok_tw']
    ok_all = ok_mission and ok_to

    return dict(
        case=sens['key'], label=sens['label'], over=over,
        mass=mb, takeoff=tk,
        dm_kick=round(dm_kick, 2), dm_kick_first=round(dm_kick_first, 2),
        kick_m0=round(m_k0, 2), kick_m1=round(m_k1, 2),
        kick_dV=round(dV_kick, 2), kick_dV_ideal=round(dV_ideal, 2),
        kick_dV_loss=round(dV_ideal - dV_kick, 2),
        kick_dm_tsiol_actual_dv=round(dm_tsiol_dv, 2),
        kick_M_end=round(kick_M_end, 3),
        lfrj_end_M=round(lfrj_end_M, 3), lfrj_end_by=lfrj_end_by,
        lfrj_dur=round((st_lfrj.get('t1', 0) - st_lfrj.get('t0', 0)), 2) if st_lfrj else None,
        jp7_left_at_lfrj_end=round(jp7_left_lfrj, 2),
        rocket_end_by=rocket_end_by, rp_left_at_burnout=round(rp_burnout, 2),
        t_kick_start=round(b.get('로켓 킥', {}).get('t', 0.0), 2),
        t_kick_end=round(b.get(LFRJ_NAME, {}).get('t', 0.0), 2),
        t_lfrj_end=round(b.get('로켓 상단', {}).get('t', 0.0), 2),
        t_burnout=round(b.get('무추력 정점', {}).get('t', 0.0), 2),
        t_h60=round(rec['t_h60'], 1) if rec['t_h60'] is not None else None,
        t_apex=round(rec['t_hmax'], 1), x_apex_km=round(rec['x_hmax'] / 1000.0, 1),
        t_land=round(rec['t_land'], 1) if rec['t_land'] is not None else None,
        x_land_km=round(rec['x_land'] / 1000.0, 1) if rec['x_land'] is not None else None,
        V_land=round(rec['V_land'], 1) if rec['V_land'] is not None else None,
        M_max=round(rec['M_max'], 3), t_Mmax=round(rec['t_Mmax'], 1), h_at_Mmax_km=round(rec['h_Mmax'] / 1000.0, 2),
        h_max_km=round(rec['h_max'] / 1000.0, 2),
        h_at_M10_km=(round(rec['h_at_M10'] / 1000.0, 2) if rec['h_at_M10'] is not None else None),
        t_M10=(round(rec['t_M10'], 1) if rec['t_M10'] is not None else None),
        M_at_h60=(round(rec['M_h60'], 3) if rec['M_h60'] is not None else None),
        q_max_kPa=round(rec['q_max'] / 1000.0, 2), t_qmax=round(rec['t_qmax'], 1),
        h_qmax_km=round(rec['h_qmax'] / 1000.0, 2), M_qmax=round(rec['M_qmax'], 2),
        qw_max_MWm2=round(rec['qw_max'] / 1e6, 3), h_qwmax_km=round(rec['h_qwmax'] / 1000.0, 2),
        M_qwmax=round(rec['M_qwmax'], 2),
        T_rad_max_K=round((rec['qw_max'] / (T.EPS_RAD * T.SIGMA)) ** 0.25, 0) if rec['qw_max'] > 0 else None,
        T0_max_K=round(rec['T0_max'], 0), t_T0max=round(rec['t_T0max'], 1),
        q_reentry_max_kPa=round(rec['q_reentry_max'] / 1000.0, 2) if rec['q_reentry_max'] > 0 else None,
        h_qreentry_km=round(rec['h_qreentry'] / 1000.0, 2) if rec['q_reentry_max'] > 0 else None,
        aero_sat_s=round(rec['aero_sat_t'], 1),
        rcs_s=round(rec['rcs_t'], 1),
        jp7_used_total=round(rec['jp7_used'], 2), rp_used_total=round(rec['rp_used'], 2),
        ok_mission=bool(ok_mission), ok_takeoff=bool(ok_to), ok_all=bool(ok_all),
        timeline=timeline,
        _rows=rows,
    )


def compact_traj(rows):
    """플롯용 압축 궤적: [t, h(m), M, stage_idx]"""
    out = []
    for r in rows:
        out.append([round(r['t'], 1), round(r['h'], 0), round(r['M'], 3), int(r['stage_idx'])])
    return out


def main():
    aero_cache = {}
    result = dict(
        meta=dict(
            title='챌린지 2 LFRJ(순수 아음속 연소 액체 램제트) 전환 검토 — 정식 4모드 3-DOF 비교·민감도 감사',
            date='2027-01-02',
            script='downloads/ch2_verify_lfrj_20270102.py',
            base_script='downloads/ch2_verify_4mode_20270102.py',
            targets=dict(M_max=10.0, h_min_km=60.0),
            fuel='JP-7 / LOX (JP-7 단독 탄화수소)',
            curves=dict(LFRJ=LFRJ_CURVE, TRJ=TRJ_CURVE),
            lfrj_curve_sources=['Tan & Wu (2013, EUCASS)', 'Gany (2006, Defence Science Journal)', 'Kang (2013)'],
            stage3_model='램제트 모델(공기 전량, TT7 2,500 K, pi_d_ram, eta_N 0.95) + lit_fuel(Isp 곡선) — DMRJ 4모드와 동일 추력 모델, 곡선만 LFRJ_CURVE',
            cutoff_M=CUTOFF_M,
            takeoff_limits=dict(tire_kmh=TAKEOFF_LIMIT_KMH, stop_km_mu030=STOP_LIMIT_KM, tw_min=TW_MIN),
            dt=dict(powered=0.25, kick=0.05, coast_glide=0.15, chute=0.05),
        ),
        candidates=[],
        dmrj_ref=DMRJ_REF,
    )

    for p in CANDIDATES:
        cand_out = dict(key=p['key'], label=p['label'], params=p, cases=[], traj={})
        print('=' * 110)
        print('%s  (kS %.2f, 유로×%.2f, 로켓 %.1f kN·%.0f s, D %.0f, P +%.0f, JP-7 +%.0f, M_hand %.1f)'
              % (p['label'], p['kS'], p['eng_scale'], p['F_rock_kn'], p['Isp'], p['D'], p['P'], p['jp7_add'], p['mh']))
        for sens in SENS_CASES:
            r = run_case(p, sens, aero_cache)
            rows = r.pop('_rows')
            cand_out['cases'].append(r)
            if sens['key'] == 'nominal':
                cand_out['nominal'] = r
                cand_out['traj'] = compact_traj(rows)
                ms = r['mass']; tk = r['takeoff']
                print('  질량: 건조 %.1f (기준 %.1f, D %.1f, 날개 +%.2f, AB +%.2f, dR +%.1f, dFr +%.1f, 탱크 +%.1f, 연장 +%.2f)'
                      % (ms['dry'], ms['dry_base'], ms['D'], ms['dm_w'], ms['dEng'], ms['dR'], ms['dFr'], ms['St'], ms['extra']))
                print('        JP-7 %.1f kg, 로켓 %.1f kg, 3DOF 시작 %.1f kg, 활주연료 %.2f kg, 이륙 %.1f kg'
                      % (ms['jp7'], ms['rp_total'], ms['M0'], tk['ground_fuel'], tk['m0_to']))
                print('  활주: 이륙속도 %.1f km/h (x %.0f m, t %.1f s), 중단 %.2f~%.2f km, T/W %.3f | 타이어 %s 중단 %s T/W %s'
                      % (tk['v_lof_kmh'], tk['x_lof_m'], tk['t_lof_s'], tk['stop_lo_km'], tk['stop_hi_km'], tk['tw'],
                         'OK' if tk['ok_tire'] else 'NG', 'OK' if tk['ok_stop'] else 'NG', 'OK' if tk['ok_tw'] else 'NG'))
                print('  4모드(LFRJ): M_max %.3f @ %.1f s (h %.2f km), h_max %.2f km @ %.1f s, M@h60 %s, h@M10 %s km'
                      % (r['M_max'], r['t_Mmax'], r['h_at_Mmax_km'], r['h_max_km'], r['t_apex'], r['M_at_h60'], r['h_at_M10_km']))
                print('        킥: dm %.2f kg (1차 근사 %.2f), dV %.1f m/s (이상 %.1f, 손실 %.1f), t %.2f~%.2f s, 종료 M %.3f'
                      % (r['dm_kick'], r['dm_kick_first'], r['kick_dV'], r['kick_dV_ideal'], r['kick_dV_loss'],
                         r['t_kick_start'], r['t_kick_end'], r['kick_M_end']))
                print('        LFRJ: 종료 M %.3f (%s, JP-7 잔량 %.2f kg), 상단: %s (잔량 %.2f kg), t_burnout %.1f s'
                      % (r['lfrj_end_M'], r['lfrj_end_by'], r['jp7_left_at_lfrj_end'], r['rocket_end_by'],
                         r['rp_left_at_burnout'], r['t_burnout']))
                print('  타임라인:')
                for tl in r['timeline']:
                    print('    %-10s t %7.2f~%8.2f (%6.2f s) M %.3f->%.3f h %.1f->%.1f km  qmax %.1f kPa  JP7 %.1f RP %.1f  a %.2f m/s2  Isp %s'
                          % (tl['name'], tl['t0'], tl['t1'], tl['dur'], tl['M0'], tl['M1'], tl['h0_km'], tl['h1_km'],
                             tl['q_max_kPa'], tl['jp7_used'], tl['rp_used'], tl['a_avg_mps2'], tl['isp_mean_s']))
            print('  [%s] %-46s M %.3f h %.2f km | 타이어 %.1f km/h 중단 %.2f km T/W %.3f | %s'
                  % (sens['key'], sens['label'], r['M_max'], r['h_max_km'], r['takeoff']['v_lof_kmh'],
                     r['takeoff']['stop_hi_km'], r['takeoff']['tw'],
                     'PASS' if r['ok_all'] else ('FAIL(임무)' if r['ok_takeoff'] else 'FAIL(이륙)')))
        # 참고: 가혹 복합(요구 8종 외) — 어디서 깨지는지 확인
        r = run_case(p, STRESS_CASE, aero_cache)
        r.pop('_rows')
        cand_out['stress'] = r
        print('  [참고·가혹] %-40s M %.3f h %.2f km | %s'
              % (STRESS_CASE['label'], r['M_max'], r['h_max_km'], 'PASS' if r['ok_all'] else 'FAIL(임무)'))
        result['candidates'].append(cand_out)

    # ---- 참고 대조: 1차 검산에서 'C3 그대로' 탈락 / 기존 기준선 ----
    print('=' * 110)
    print('[참고 대조] 전환 M 고정/소진점 · C3 그대로 · 기존 기준선 (모두 LFRJ 곡선)')
    refs = [
        dict(key='A48', label='참고 · ①을 DMRJ ①과 같은 전환 M 4.8 로 고정', kS=1.65, eng_scale=1.30,
             F_rock_kn=9.0, Isp=345.0, dR=5.0, D=-20.0, P=120.0, jp7_add=30.0, mh=4.8),
        dict(key='B51', label='참고 · ② 전환 M 5.1 (JP-7 소진점)', kS=1.65, eng_scale=1.30,
             F_rock_kn=9.0, Isp=345.0, dR=5.0, D=-20.0, P=100.0, jp7_add=30.0, mh=5.1),
        dict(key='C52', label='참고 · ③ 전환 M 5.2 (JP-7 소진점)', kS=1.65, eng_scale=1.30,
             F_rock_kn=9.0, Isp=345.0, dR=5.0, D=-20.0, P=90.0, jp7_add=30.0, mh=5.2),
        dict(key='D52', label='참고 · ③b 전환 M 5.2 (JP-7 소진점)', kS=1.65, eng_scale=1.30,
             F_rock_kn=9.0, Isp=345.0, dR=5.0, D=-30.0, P=90.0, jp7_add=30.0, mh=5.2),
        dict(key='C3', label='C3 그대로 (P +150, JP-7 +15, D -20)', kS=1.65, eng_scale=1.30,
             F_rock_kn=9.0, Isp=345.0, dR=5.0, D=-20.0, P=150.0, jp7_add=15.0, mh=4.8),
        dict(key='BASE', label='기존 기준선 (480 kg 급 · kS 1.0 · 4.8 kN/330 s)', kS=1.0, eng_scale=1.0,
             F_rock_kn=4.8, Isp=330.0, dR=0.0, D=0.0, P=0.0, jp7_add=0.0, mh=4.8),
    ]
    result['reference'] = []
    for p in refs:
        r = run_case(p, SENS_CASES[0], aero_cache)
        r.pop('_rows')
        r['key'] = p['key']; r['label'] = p['label']
        result['reference'].append(r)
        print('  %-44s m0 %.1f | M_max %.3f h_max %.2f km | dm_kick %.2f | LFRJ end M %.3f (%s) | %s'
              % (p['label'], r['takeoff']['m0_to'], r['M_max'], r['h_max_km'], r['dm_kick'],
                 r['lfrj_end_M'], r['lfrj_end_by'], 'PASS' if r['ok_all'] else 'FAIL'))

    # ---- 수치 수렴 점검 (대표 ① 명목, 파워드 dt 0.25 -> 0.125 s) ----
    dt0 = T.DT
    T.DT = 0.125
    rc = run_case(CANDIDATES[0], SENS_CASES[0], {})
    rc.pop('_rows')
    T.DT = dt0
    rn = result['candidates'][0]['nominal']
    result['convergence'] = dict(
        case='LFRJ ① 동일 기체 안 명목', dt_coarse=dt0, dt_fine=0.125,
        M_max_coarse=rn['M_max'], M_max_fine=rc['M_max'], dM=round(rc['M_max'] - rn['M_max'], 4),
        h_max_coarse=rn['h_max_km'], h_max_fine=rc['h_max_km'], dh_km=round(rc['h_max_km'] - rn['h_max_km'], 3),
        dm_kick_coarse=rn['dm_kick'], dm_kick_fine=rc['dm_kick'])
    print('[수렴 점검] dt %.3f vs 0.125: M_max %.4f vs %.4f (dM %.4f), h_max %.2f vs %.2f km, dm_kick %.2f vs %.2f'
          % (dt0, rn['M_max'], rc['M_max'], result['convergence']['dM'], rn['h_max_km'], rc['h_max_km'],
             rn['dm_kick'], rc['dm_kick']))

    json.dump(result, open(OUT_JSON, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('\nsaved', OUT_JSON)


if __name__ == '__main__':
    main()
