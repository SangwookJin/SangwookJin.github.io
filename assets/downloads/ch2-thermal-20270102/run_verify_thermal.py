# -*- coding: utf-8 -*-
"""챌린지 2 열 관리 통합 검증 — 별도 장 ⑥ (2027-01-02) : 공력 가열 · 둔두 통일 · JP-7 재생냉각 · TPS

이 폴더 안의 파일만으로 실행된다 (표준 라이브러리만 사용 · numpy/matplotlib 불필요).
  python3 run_verify_thermal.py     → results.json · report.md 생성 (약 3~5분)
  (그림은 별도: python3 make_chart.py — matplotlib 필요)

무엇을 계산하는가 (별도 장 ⑤ p21-ch24 의 최종 해 F · G 를 출발점으로)
 1) 둔두 반경 통일 — p21-ch24 3-DOF 의 R_n 2 mm (16.08 MW/m² · 4,274 K) vs p21-ch12 설계 25 mm 의
    10배 불일치를 없앤다. R_n 2/10/20/25/35 mm 스윕: q_w 피크 · T_rad · 누적 열부하 Q · 둔두 항력 ΔC_D.
 2) 재진입 열유속 상한 추종 (qcap) — 둔두 25 mm + 고받음각(α ≤ 40°, 수정 뉴턴)으로 q_w ≤ 1.3 MW/m² · T_rad ≈ 2,250 K 유지.
 3) 부위별 TPS — 1-D 일시 열전도 + 복사 경계로 두께를 정하고 질량을 쌓아 기존 배정과 정산 (Δm_TPS).
 4) JP-7 재생냉각 — TRJ(M 2.5~3.2) · DMRJ(M 3.5~5.0) 벽면 Bartz 열유속 × 내벽 면적 → 필요 냉각 유량.
    ṁ_fuel = max(ṁ_thrust, Q̇_cool/Δh_sink) 를 3-DOF 적분기에 물려 냉각 과잉(φ>1)·추가 JP-7 을 계산.
 5) 열 관리 통합 해 F-TH (표준 360 km/h) · G-TH (대차 400 급) + 8종 보수 민감도 + 열 민감도.
 6) results.json · profiles.json · report.md 저장, SHA-256 다이제스트 기록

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
import thermal as TH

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

# ============================================================================ 열 관리 상수 (별도 장 ⑥)
RN_DESIGN = 0.025          # 설계 둔두 반경 25 mm (p21-ch12 · p21-ch13 기수 둔두 R_n 25 mm)
RN_SWEEP = [0.002, 0.010, 0.020, 0.025, 0.035]   # 둔두 반경 스윕 [m]
EPS_SWEEP = [0.85, 0.80]
THETA_NOSE_DEG = 8.0       # 등가 전방 원뿔 반각 (p21-ch13 스테이션 0.025→0.60 m 반폭 기울기 8.1°)
CP_MAX_NEWTON = 1.9        # 수정 뉴턴 정체 압력계수 (γ 1.4 극초음속 ≈ 1.9)
DH_SINK_JP7 = 3.0e6        # JP-7 흡열 열흡수능 3.0 MJ/kg (p21-ch02 · X-51A급 2.6~3.4)
T_WG_K = 800.0             # 연소기 벽면(가스 쪽) 설계 온도 [K] (JP-7 코킹 여유 · 700~1,000)
Q_CAP = 1.30e6             # 재진입 열유속 상한 [W/m²] (R_n 25 mm 실제 눈금) → T_rad(ε.85) 2,249 K
ALPHA_HI_MAX = 40.0        # 고받음각 상한 [deg] (p21-ch12 식 12-2 와 같은 40°)
T_ZONE_BACK = 450.0        # TPS 배면(구조 접합면) 온도 상한 [K]


def duct_geom(eng_scale=1.0):
    """재생냉각 유로 치수 [m] — p21-ch13(립 0.33×0.21 · SERN 출구 0.29×0.272 · x 1.79→4.463)
    · p21-ch18(목 폭 330 mm). eng_scale 은 유로 단면적 배율 → 둘레·내벽면적 ×√eng_scale.
    격리부 x 1.79→2.40 (0.61 m) · 연소기 x 2.40→3.55 (1.15 m) · SERN 노즐 x 3.55→4.463 (0.913 m).
    """
    s = math.sqrt(eng_scale)
    P1 = 2.0 * (0.330 + 0.210) * s                     # 격리부·연소기 사각 덕트 젖은 둘레
    Pn = 0.5 * (P1 + 2.0 * (0.290 + 0.272) * s)        # 노즐(선형 팽창) 평균 둘레
    A_lip = 0.330 * 0.210 * eng_scale
    d = dict(scale=s, P1=P1, Pn=Pn, A_lip=A_lip,
             Dh=4.0 * A_lip / P1,
             A_iso=P1 * 0.61, A_comb=P1 * 1.15, A_noz=Pn * 0.913)
    d['A_dmrj'] = d['A_iso'] + d['A_comb'] + d['A_noz']
    d['A_trj'] = d['A_comb'] + d['A_noz']
    return d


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
class Sim6(T.Sim):
    """traj3_mod.Sim 상속 (별도 장 ⑥ Sim6). stage 0~8. 활주 종료(h=0, V=v_lof, γ=0)부터 연속 적분.

    이륙 고양력(플랩) 모델 — stage 0 이고 M < flap_M 일 때만 (별도 장 ⑤ 그대로):
      CL_flap = r_f · CL_clean(M, α),  r_f = CLmax_takeoff / 0.70
      CD_flap = CD_clean(M, α) + K_IND (r_f² − 1) CL_clean² + ΔCD0_flap
    별도 장 ⑥ 추가 (모두 sc 로 켜고 끈다):
      · R_nose      — 정체점 열유속 Sutton–Graves 의 둔두 반경 (기본 25 mm · ⑤는 2 mm)
      · dcd_blunt   — 둔두 조파 항력 증분 ΔC_D (수정 뉴턴 · M 1.5→3 완만 적용)
      · qcap        — 재진입(stage 6) 열유속 상한 추종 + 고받음각(α ≤ 30°, 수정 뉴턴 확장)
      · cooling     — stage 1·3 벽면 Bartz 대류 → ṁ_cool = Q̇_cool/Δh_sink, ṁ_fuel = max(ṁ_thrust, ṁ_cool)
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
        # ---- 열 관리 (별도 장 ⑥) ----
        self.R_nose = sc.get('R_nose', RN_DESIGN)
        self.dcd_blunt = sc.get('dcd_blunt', 0.0)
        self.blunt_ramp = sc.get('blunt_ramp', True)
        self.qcap = sc.get('qcap', None)
        self.qcap_gain = sc.get('qcap_gain', 12.0)
        self.qcap_margin = sc.get('qcap_margin', 1.0)
        self.hi_alpha = sc.get('hi_alpha', ALPHA_HI_MAX)
        self.alpha_ext = sc.get('alpha_ext', True)
        self.cooling = sc.get('cooling', True)
        self.cool_scale = sc.get('cool_scale', 1.0)
        self.cool_qw_over = sc.get('cool_qw_over', None)
        self.dh_sink = sc.get('dh_sink', DH_SINK_JP7)
        self.T_wg = sc.get('T_wg', T_WG_K)
        self.eng_scale = sc.get('eng_scale', 1.0)
        self.duct = duct_geom(self.eng_scale)

    def flap_on(self, stage, M):
        return (stage == 0 and self.r_flap > 1.0 and M < self.flap_M)

    # ---- 고받음각 확장 (수정 뉴턴 · p21-ch12 식 12-2 와 같은 규칙) ----
    def _hi_ok(self, stage):
        return (stage == 6 and self.qcap is not None and self.alpha_ext)

    def CL_at(self, M, a_deg, stage):
        if self._hi_ok(stage) and a_deg > T.ALPHA_MAX:
            cl12 = self.aero.CL(M, T.ALPHA_MAX)
            al = math.radians(min(a_deg, self.hi_alpha))
            return cl12 * math.sin(2.0 * al) / math.sin(math.radians(2.0 * T.ALPHA_MAX))
        return self.aero.CL(M, a_deg)

    def CD_at(self, M, a_deg, stage):
        cd = self.aero.CD(M, a_deg if a_deg <= T.ALPHA_MAX else T.ALPHA_MAX)
        if self._hi_ok(stage) and a_deg > T.ALPHA_MAX:
            al = math.radians(min(a_deg, self.hi_alpha))
            a12 = math.radians(T.ALPHA_MAX)
            cd = cd + 1.8 * (math.sin(al) ** 3 - math.sin(a12) ** 3)
        return cd

    def alpha_of(self, M, cl_need, stage):
        """C_L = cl_need 인 α [deg]. α > 12° 는 수정 뉴턴 확장 (stage 6 · qcap 시)."""
        if not self._hi_ok(stage):
            return self.aero.alpha_for_CL(M, cl_need)
        cl12 = self.aero.CL(M, T.ALPHA_MAX)
        if cl_need <= cl12:
            return self.aero.alpha_for_CL(M, cl_need)
        s = cl_need * math.sin(math.radians(2.0 * T.ALPHA_MAX)) / max(cl12, 1e-9)
        if s >= 1.0:
            return self.hi_alpha
        a = 0.5 * math.degrees(math.asin(min(1.0, s)))
        return max(T.ALPHA_MAX, min(self.hi_alpha, a))

    def alpha_max_stage(self, stage):
        return self.hi_alpha if self._hi_ok(stage) else T.ALPHA_MAX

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
            if self.qcap is not None:
                rho6 = T.isa(h)[2]
                qw6 = TH.sutton_graves(rho6, V, self.R_nose)
                ratio = qw6 / (self.qcap * self.qcap_margin)
                gam_cmd = T.GLIDE_GAMMA + math.radians(self.qcap_gain) * (ratio - 1.0)
                gam_cmd = max(T.GLIDE_GAMMA, min(math.radians(6.0), gam_cmd))
                fl['qcap_ratio'] = ratio
            else:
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
            a_deg = self.alpha_of(M, min(cl_req / rf, cl_nmax / rf), stage)
            alpha = math.radians(max(T.ALPHA_MIN, min(self.alpha_max_stage(stage), a_deg)))
            L_avail = q * self.sc['S_ref'] * rf * self.CL_at(M, math.degrees(alpha), stage)
            if L_avail + Ttot * math.sin(alpha) >= need_n - 1e-3:
                break
        rf = self.r_flap if self.flap_on(stage, M) else 1.0
        amax = self.alpha_max_stage(stage)
        n_avail = (q * self.sc['S_ref'] * rf * self.CL_at(M, amax, stage) +
                   Ttot * math.sin(math.radians(amax))) / max(m * g, 1e-6)
        if abs(cl_req) > rf * self.CL_at(M, amax if cl_req > 0 else T.ALPHA_MIN, stage) + 1e-6 and need_n > 0:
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

        # ---- ⑥ 재생냉각: stage 1(TRJ) · 3(DMRJ) 벽면 Bartz 대류 → 필요 냉각 연료 유량 ----
        qwall = 0.0; qdot_cool = 0.0; mdot_cool = 0.0; ff_use = ff_air; cool_excess = 0.0
        if self.cooling and stage in (1, 3) and m_jp7 > 1e-9 and T_air > 1.0 and thr > 0.0:
            Tt7 = st['Tt2'] + thr * (ENG.TT7_DMRJ - st['Tt2'])
            pt7 = ENG.PI_DMRJ * st['pt2']
            f_st = TH.cp_gas(Tt7) * (Tt7 - st['Tt2']) / (T.LHV_JP7 * ENG.ETA_B)
            mdot_tot = st['mdot'] * (1.0 + max(0.0, min(f_st, 0.067)))
            cstar = max(pt7 * self.duct['A_lip'] / max(mdot_tot, 1e-6), 1.0)
            h_g = TH.bartz_h(self.duct['Dh'], pt7, cstar, self.T_wg, Tt7, M_flow=0.3)
            qwall = h_g * (Tt7 - self.T_wg)
            if self.cool_qw_over is not None:
                qwall = self.cool_qw_over
            qwall = qwall * self.cool_scale
            A_cool = self.duct['A_dmrj'] if stage == 3 else self.duct['A_trj']
            qdot_cool = qwall * A_cool
            mdot_cool = qdot_cool / self.dh_sink
            if mdot_cool > ff_air:
                cool_excess = mdot_cool - ff_air
                ff_use = mdot_cool
        fl['qwall'] = qwall; fl['qdot_cool'] = qdot_cool; fl['mdot_cool'] = mdot_cool
        fl['ff_use'] = ff_use; fl['cool_excess'] = cool_excess

        a_deg = math.degrees(alpha)
        flap = self.flap_on(stage, M)
        cl_c = self.CL_at(M, a_deg, stage)
        cl = cl_c * (self.r_flap if flap else 1.0)
        cd = self.CD_at(M, a_deg, stage)
        if flap:
            cd = cd + K_IND * (self.r_flap ** 2 - 1.0) * cl_c * cl_c + self.flap_dcd0
        # ---- ⑥ 둔두 조파 항력 증분 (수정 뉴턴 · M 1.5→3 완만 적용) ----
        if self.dcd_blunt != 0.0:
            fb = min(1.0, max(0.0, (M - 1.5) / 1.5)) if self.blunt_ramp else 1.0
            if fb > 0.0:
                cd = cd + self.dcd_blunt * fb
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
        dm_jp7 = -ff_use if (stage in (0, 1, 3) and m_jp7 > 0) else 0.0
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
        qw = TH.sutton_graves(rho, V, self.R_nose)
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
                    stage=STAGE_NAMES4[stage], stage_idx=stage, throttle=fl.get('thr', 0.0),
                    ff_air=fl.get('ff_air', 0.0), ff_use=fl.get('ff_use', 0.0),
                    qwall_MWm2=fl.get('qwall', 0.0) / 1e6, qdot_cool_MW=fl.get('qdot_cool', 0.0) / 1e6,
                    mdot_cool=fl.get('mdot_cool', 0.0), cool_excess=fl.get('cool_excess', 0.0),
                    T_rad85=(qw / (0.85 * T.SIGMA)) ** 0.25 if qw > 0 else 0.0,
                    T_rad80=(qw / (0.80 * T.SIGMA)) ** 0.25 if qw > 0 else 0.0,
                    rn_mm=self.R_nose * 1000.0)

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
                   Q_tot=0.0, qwall_max=0.0, qdot_cool_max=0.0, cool_excess_kg=0.0,
                   cool_excess_s=0.0, mdot_cool_int=0.0, ff_thrust_int=0.0, ff_use_int=0.0,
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
                                    air_int=0.0, rock_int=0.0, thr_max=0.0, sat_t=0.0,
                                    Q_int=0.0, qw_max=0.0, qwall_max=0.0, qdot_max=0.0,
                                    cool_excess_int=0.0, cool_excess_s=0.0, mdot_cool_int=0.0,
                                    ff_thrust_int=0.0, ff_use_int=0.0)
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
            qw = TH.sutton_graves(rho, V, self.R_nose)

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
            st['Q_int'] += qw * dt
            st['qw_max'] = max(st['qw_max'], qw)
            st['qwall_max'] = max(st['qwall_max'], fl.get('qwall', 0.0))
            st['qdot_max'] = max(st['qdot_max'], fl.get('qdot_cool', 0.0))
            st['cool_excess_int'] += fl.get('cool_excess', 0.0) * dt
            st['mdot_cool_int'] += fl.get('mdot_cool', 0.0) * dt
            if fl.get('cool_excess', 0.0) > 1e-9:
                st['cool_excess_s'] += dt
            st['ff_thrust_int'] += fl.get('ff_air', 0.0) * dt
            st['ff_use_int'] += fl.get('ff_use', 0.0) * dt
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
            rec['Q_tot'] += qw * dt
            rec['qwall_max'] = max(rec['qwall_max'], fl.get('qwall', 0.0))
            rec['qdot_cool_max'] = max(rec['qdot_cool_max'], fl.get('qdot_cool', 0.0))
            rec['cool_excess_kg'] += fl.get('cool_excess', 0.0) * dt
            rec['mdot_cool_int'] += fl.get('mdot_cool', 0.0) * dt
            rec['ff_thrust_int'] += fl.get('ff_air', 0.0) * dt
            rec['ff_use_int'] += fl.get('ff_use', 0.0) * dt
            if fl.get('cool_excess', 0.0) > 1e-9:
                rec['cool_excess_s'] += dt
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
    dry = VEH['dry_kg'] + D + dm_w + dEng + dR + dFr + extra + St + dR_extra + reserve + extra_dry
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
              cutoff_M=pf.get('cutoff_M', CUTOFF_M), tvc=False, dmrj_mode='lit_fuel',
              dmrj_lit=[(m, isp * dmrj_isp_scale) for m, isp in DMRJ_CURVE],
              trj_lit=list(TRJ_CURVE), M_hand=pf['mh'], M_turbo=2.5, M_kick_start=3.2,
              M_kick_end=M_kick_end, V0_lof=tk['v_lof_mps'],
              clmax_takeoff=clmax, flap_dcd0=pf.get('flap_dcd0', 0.0), flap_M=pf.get('flap_M', 0.0))

    # ---- ⑥ 열 관리: 둔두 반경 · 둔두 항력 · 열유속 상한 · 재생냉각 ----
    R_nose = pf.get('R_nose', RN_DESIGN)
    blunt = pf.get('blunt', 'newton')
    dcd = 0.0
    if blunt == 'newton':
        dcd = TH.dcd_blunt_nose(R_nose, mb['S_ref'], THETA_NOSE_DEG, CP_MAX_NEWTON, 0.002, upper=False)
    elif blunt == 'upper':
        dcd = TH.dcd_blunt_nose(R_nose, mb['S_ref'], upper=True)
    sc['R_nose'] = R_nose
    sc['dcd_blunt'] = dcd
    sc['qcap'] = pf.get('qcap', Q_CAP)
    sc['qcap_gain'] = pf.get('qcap_gain', 40.0)
    sc['qcap_margin'] = pf.get('qcap_margin', 0.80)
    sc['hi_alpha'] = pf.get('hi_alpha', 40.0)
    sc['cooling'] = pf.get('cooling', True)
    sc['cool_scale'] = pf.get('cool_scale', 1.0)
    sc['cool_qw_over'] = pf.get('cool_qw_over', None)
    sc['dh_sink'] = pf.get('dh_sink', DH_SINK_JP7)
    sc['T_wg'] = pf.get('T_wg', T_WG_K)
    sc['eng_scale'] = pf['eng_scale']

    aero = T.AeroV02(AERO_CSV, mb['L'])
    aero.cd_scale = cd_scale
    sim = Sim6(sc, BASE, aero)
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
            qwall_max_MWm2=round(st.get('qwall_max', 0.0) / 1e6, 3),
            qdot_max_MW=round(st.get('qdot_max', 0.0) / 1e6, 3),
            cool_excess_kg=round(st.get('cool_excess_int', 0.0), 2),
            cool_excess_s=round(st.get('cool_excess_s', 0.0), 1),
            mdot_cool_int_kg=round(st.get('mdot_cool_int', 0.0), 2),
            ff_thrust_int_kg=round(st.get('ff_thrust_int', 0.0), 2),
            ff_use_int_kg=round(st.get('ff_use_int', 0.0), 2),
            Q_MJm2=round(st.get('Q_int', 0.0) / 1e6, 1),
            qw_max_MWm2=round(st.get('qw_max', 0.0) / 1e6, 3),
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
        R_nose_mm=round(R_nose * 1000.0, 1), dcd_blunt=dcd, blunt=blunt,
        qcap_MWm2=(round(pf.get('qcap', Q_CAP) / 1e6, 3) if pf.get('qcap', Q_CAP) else None),
        Q_tot_MJm2=round(rec['Q_tot'] / 1e6, 1),
        Q_ascent_MJm2=round(sum(rec['stages'][s2].get('Q_int', 0.0) for s2 in rec['stages'] if s2 <= 5) / 1e6, 1),
        Q_reentry_MJm2=round(sum(rec['stages'][s2].get('Q_int', 0.0) for s2 in rec['stages'] if s2 >= 6) / 1e6, 1),
        t_qwmax=round(rec['t_qwmax'], 1),
        T_rad_max80_K=round(TH.T_rad(rec['qw_max'], 0.80), 0) if rec['qw_max'] > 0 else None,
        qwall_max_MWm2=round(rec['qwall_max'] / 1e6, 3), qdot_cool_max_MW=round(rec['qdot_cool_max'] / 1e6, 3),
        cool_excess_kg=round(rec['cool_excess_kg'], 2), cool_excess_s=round(rec['cool_excess_s'], 1),
        mdot_cool_int_kg=round(rec['mdot_cool_int'], 2), ff_thrust_int_kg=round(rec['ff_thrust_int'], 2),
        ff_use_int_kg=round(rec['ff_use_int'], 2),
        eng_geom=dict(duct=duct_geom(pf['eng_scale'])),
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


# ============================================================================ 열 관리 정의 (TPS · 재생냉각 요약)
MATS = {
    'cc': dict(k=8.0, rho=1700.0, cp=1400.0, eps=0.85, name='C/C + UHTC 코팅'),
    'csic': dict(k=5.0, rho=2000.0, cp=1200.0, eps=0.85, name='C-SiC CMC'),
    'tile': dict(k=0.060, rho=144.0, cp=630.0, eps=0.85, name='LI-900 실리카 타일'),
    'blanket': dict(k=0.050, rho=100.0, cp=800.0, eps=0.80, name='세라믹 섬유 블랭킷'),
    'aerogel': dict(k=0.022, rho=150.0, cp=1000.0, eps=0.85, name='실리카 에어로겔 블랭킷'),
}
# 부위별 면적 [m²]·국부 열유속 계수 k (p21-ch12 표 5-1 부위 배분) · 층 구성
ZONES = [('nose', 0.12, 1.00, [('cc', 0.010), ('INS', None)]),
         ('le', 0.60, 0.40, [('csic', 0.004), ('INS', None)]),
         ('wind_hot', 0.55, 0.35, [('csic', 0.004), ('INS', None)]),
         ('wind_aft', 1.30, 0.18, [('tile', None)]),
         ('lee', 2.60, 0.08, [('INS', None)]),
         ('base', 0.45, 0.15, [('INS', None)])]
ZONE_NAMES = dict(nose='기수 둔두 캡', le='날개 앞전·흡입구 립·카울', wind_hot='바람맞이 앞',
                  wind_aft='바람맞이 뒤', lee='윗면(leeside)', base='바닥·노즐 스커트', inner='내부 덕트·탱크 절연')


def tps_size(r, kS, ins='aerogel', t_back=450.0):
    """궤적의 q_w(t) 로 부위별 1-D TPS 두께·질량. r 은 _rows 포함."""
    rows = r['_rows']
    ts = [x['t'] for x in rows]
    rn = r.get('R_nose_mm', 25.0) / 1000.0
    qs = [TH.sutton_graves(T.isa(x['h'])[2], x['V'], rn) for x in rows]
    dts = [ts[i + 1] - ts[i] for i in range(len(ts) - 1)]
    qm = [0.5 * (qs[i] + qs[i + 1]) for i in range(len(ts) - 1)]
    fA = 1.0 + 0.30 * (kS - 1.0)
    out = []; tot = 0.0
    for key, area, k, lay in ZONES:
        a = area * fA
        qhist = [q * k for q in qm]
        layers = [(MATS[(ins if mn == 'INS' else mn)], (th if th is not None else 0.01)) for mn, th in lay]
        tps = TH.TPS1D(layers, t_back, 300.0)
        L, tb = tps.size(qhist, dts, t_lo=0.0008, t_hi=0.15, dt_max=0.5)
        m_skin = sum(a * MATS[mn]['rho'] * th for mn, th in lay if mn != 'INS' and th is not None)
        if L is None:
            out.append(dict(key=key, name=ZONE_NAMES[key], area_m2=round(a, 3), k=k, L_mm=None, mass_kg=None))
            continue
        last = lay[-1][0]
        imm = MATS[ins if last == 'INS' else last]
        m_ins = a * imm['rho'] * L
        out.append(dict(key=key, name=ZONE_NAMES[key], area_m2=round(a, 3), k=k,
                        q_peak_MWm2=round(k * max(qs) / 1e6, 3), T_rad_K=round(TH.T_rad(k * max(qs), 0.85), 0),
                        skin=' + '.join('%s %.0f mm' % (MATS[mn]['name'], th * 1000) for mn, th in lay if mn != 'INS' and th is not None) or '—',
                        ins=imm['name'], ins_k=imm['k'],
                        L_mm=round(L * 1000.0, 1), areal_kgm2=round(imm['rho'] * L, 2),
                        m_skin_kg=round(m_skin, 2), m_ins_kg=round(m_ins, 2), mass_kg=round(m_skin + m_ins, 2),
                        T_back_K=round(tb, 0)))
        tot += m_skin + m_ins
    inner = 1.12 * fA * 0.8
    seals = (tot + inner) * 0.08
    return dict(zones=out, areas_factor=round(fA, 4), m_zones=round(tot, 2), m_inner=round(inner, 2),
                m_seals=round(seals, 2), total=round(tot + inner + seals, 2), t_back=t_back, ins=ins,
                q_peak_MWm2=round(max(qs) / 1e6, 3), Q_total_MJm2=r['Q_tot_MJm2'])


def tps_alloc(kS):
    """기존 TPS 배정 질량 = ch10 기준차량 TPS 몫 24.95 + ch12 TPS_delta 0.87 + 날개 확대 dm_w (25 kg/m²)."""
    base = 24.95
    delta = 0.87
    dmw = 25.0 * VEH['S_ref_m2'] * (kS - 1.0)
    return dict(base=base, tps_delta=delta, dm_w=round(dmw, 2), total=round(base + delta + dmw, 2))


def converge_thermal(p, kS, ins='aerogel', t_back=450.0, n_iter=5, qcap=Q_CAP):
    """3-DOF → TPS 1-D → Δm_TPS → 3-DOF 반복 (extra_dry 수렴). 반환 (r, tps, extra, hist)."""
    q = dict(p); q.update(R_nose=q.get('R_nose', RN_DESIGN), qcap=qcap, qcap_gain=40.0, qcap_margin=0.80,
                          hi_alpha=ALPHA_HI_MAX, cooling=q.get('cooling', True))
    extra = 10.0
    hist = []
    for _ in range(n_iter):
        r = run_case(q, air_start=True, extra_dry=extra)
        tps = tps_size(r, kS, ins, t_back)
        al = tps_alloc(kS)
        new = round(tps['total'] - al['total'], 2)
        hist.append([round(extra, 2), tps['total'], new])
        if abs(new - extra) < 0.15:
            extra = new
            break
        extra = new
    # 최종 extra 로 한 번 더 적분해 '해'와 장부를 같은 질량에 맞춘다
    r = run_case(q, air_start=True, extra_dry=extra)
    tps = tps_size(r, kS, ins, t_back)
    hist.append([round(extra, 2), tps['total'], round(tps['total'] - tps_alloc(kS)['total'], 2)])
    return r, tps, extra, hist


# ============================================================================ 본 계산 (별도 장 ⑥)
def _digest(R):
    src = dict(
        sweep=[(x['R_n_mm'], round(x['q_w_peak_MWm2'], 3), round(x['Q_tot_MJm2'], 1)) for x in R['rn_sweep']],
        sol={k: (v['M_max'], v['h_max_km'], round(v['takeoff']['v_lof_kmh'], 1)) for k, v in R['solutions'].items()},
        sens={k: [(s['sens_key'], s['M_max'], s['h_max_km']) for s in v] for k, v in R['sensitivity'].items()},
        tps=R['tps_ledger']['total_kg'], extra=R['solutions']['F-TH'].get('extra_dry'),
    )
    return hashlib.sha256(json.dumps(src, sort_keys=True, ensure_ascii=False).encode('utf-8')).hexdigest()


def main():
    t0 = time.time()
    R = dict(
        meta=dict(
            title='챌린지 2 열 관리 통합 검증 — 별도 장 ⑥ (2027-01-02) : 공력 가열 · 둔두 통일 · JP-7 재생냉각 · TPS',
            date='2027-01-02',
            script='ch2-thermal-20270102/run_verify_thermal.py',
            python=platform.python_version(),
            targets=dict(M_max=10.0, h_max_km=60.0, v_lof_360=360.0, v_lof_400=400.0, stop_km=3.5, tw_min=0.55),
            engine_config='AB 터보젯(TRJ) → 로켓 킥(M 3.5) → 이중램(DMRJ) → 로켓 상단 — 3엔진 4모드 (LFRJ 없음)',
            dmrj_curve=DMRJ_CURVE, trj_curve=TRJ_CURVE, cutoff_M=CUTOFF_M,
            note='별도 장 ⑤ p21-ch24 F·G 를 출발점으로 공력 가열(둔두 25 mm 통일 · qcap) · TPS 1-D · JP-7 재생냉각을 3-DOF 에 넣었다.',
        ),
        constants=dict(
            R_n_design_mm=RN_DESIGN * 1000.0, R_n_sweep_mm=[x * 1000.0 for x in RN_SWEEP],
            eps_sweep=EPS_SWEEP, theta_nose_deg=THETA_NOSE_DEG, cp_max_newton=CP_MAX_NEWTON,
            dh_sink_JP7_MJkg=DH_SINK_JP7 / 1e6, T_wg_K=T_WG_K, q_cap_MWm2=Q_CAP / 1e6,
            qcap_gain_deg=40.0, qcap_margin=0.80, alpha_hi_deg=ALPHA_HI_MAX, T_zone_back_K=T_ZONE_BACK,
            sigma=T.SIGMA, k_sutton=TH.K_SUTTON,
            source=[
                'Sutton–Graves 정체점 열유속 q = K √(ρ/R_n) V³ · K 1.83×10⁻⁴ (kg^½/m) — Sutton & Graves (1971) NASA TR R-376',
                '복사 평형 εσT⁴ (ε 0.85 · 0.80 민감도) · σ 5.670374419×10⁻⁸ W/(m²K⁴)',
                '수정 뉴턴 구형 캡 둔두 항력 (spherically blunted cone, Cp = Cp_max cos²φ · Cp_max 1.9)',
                'Bartz (1957) 대류 열전달 — Sutton, Rocket Propulsion Elements 제8판 8-22식 형태 (h ∝ D^-0.2 (μ^0.2 cp/Pr^0.6)(pc/c*)^0.8 σ)',
                'JP-7 흡열 열흡수능 3.0 MJ/kg (촉매 흡열 2.6~3.4, p21-ch02 표 4-1 X-51A급) · 벽면(코킹) 한계 700~1,000 K',
                'UHTC ZrB₂–SiC 2,200~2,500 K · C/C 1,900~2,100 K · C-SiC CMC 2,000 K (0.77 MW/m²) · LI-900 타일 1,533 K (0.27 MW/m²) — p21-ch12 §5~7',
                'TPS 1-D : 후진 오일러 음함수 + 복사 경계, 외피(C/C 10 mm · C-SiC 4 mm)+단열재(에어로겔 k 0.022 · 타일 k 0.060) 배면 450 K 기준',
                '유로 치수 : p21-ch13 립 0.33×0.21 · SERN 출구 0.29×0.272 · x 1.79→4.463 · p21-ch18 목 폭 330 mm (eng_scale 은 면적 배율 → 둘레 ×√eng_scale)',
            ],
        ),
        solutions={}, sensitivity={}, rn_sweep=[], qcap=[], tps_ledger={}, tps_variants={}, cooling={},
        thermal_sens=[], search=[], convergence={}, trajectories={}, cool_profile={}, ch24_ref={},
    )

    # ---------------------------------------------------------------- 0) 별도 장 ⑤ F · G 재현 (열 관리 끔)
    print('[0] 별도 장 ⑤ 재현 (열 관리 끔: R_n 2 mm · qcap 없음 · 냉각 없음)')
    for nm, p0 in (('F', F_SOL), ('G', G_SOL)):
        p = dict(p0); p.update(R_nose=0.002, qcap=None, cooling=False, blunt=None)
        r = run_case(p, air_start=True)
        R['ch24_ref'][nm] = strip_rows(r)
        R['trajectories'][nm] = compact_traj(r['_rows'])
        print('  %s  M %.3f  h %.2f  v %.1f  stop %.2f  TW %.3f' % (
            nm, r['M_max'], r['h_max_km'], r['takeoff']['v_lof_kmh'], r['takeoff']['stop_hi_km'], r['takeoff']['tw']))

    # ---------------------------------------------------------------- 1) R_n 스윕 — 별도 장 ⑤ F 궤적 기준 · 둔두 항력 포함 3-DOF
    print('[1] 둔두 반경 스윕 — q_w 피크 · T_rad · Q_total · 둔두 항력 ΔC_D')
    for rn_mm in (2.0, 10.0, 20.0, 25.0, 35.0):
        p = dict(F_SOL); p.update(R_nose=rn_mm / 1000.0, qcap=None, cooling=False, blunt='newton')
        r = run_case(p, air_start=True)
        dcd_n = TH.dcd_blunt_nose(rn_mm / 1000.0, r['mass']['S_ref'], THETA_NOSE_DEG, CP_MAX_NEWTON, 0.002, upper=False)
        dcd_u = TH.dcd_blunt_nose(rn_mm / 1000.0, r['mass']['S_ref'], upper=True)
        row = dict(R_n_mm=rn_mm, q_w_peak_MWm2=round(r['qw_max_MWm2'], 3), h_qwmax_km=r['h_qwmax_km'], M_qwmax=r['M_qwmax'],
                   T_rad85_K=r['T_rad_max_K'], T_rad80_K=r['T_rad_max80_K'], Q_tot_MJm2=r['Q_tot_MJm2'],
                   Q_ascent_MJm2=r['Q_ascent_MJm2'], Q_reentry_MJm2=r['Q_reentry_MJm2'],
                   dcd_blunt_newton=dcd_n, dcd_blunt_upper=round(dcd_u, 6), M_max=r['M_max'], h_max_km=r['h_max_km'],
                   v_lof_kmh=round(r['takeoff']['v_lof_kmh'], 1), stop_hi_km=round(r['takeoff']['stop_hi_km'], 2),
                   tw=round(r['takeoff']['tw'], 3))
        R['rn_sweep'].append(row)
        print('  R_n %4.0f mm : q_w %.3f MW/m²  T_rad(0.85) %.0f K (0.80 %.0f K)  Q %.1f MJ/m²  ΔC_D(N) %.2e (UB %.4f)  M %.3f' % (
            rn_mm, row['q_w_peak_MWm2'], row['T_rad85_K'], row['T_rad80_K'], row['Q_tot_MJm2'], dcd_n, dcd_u, r['M_max']))
    # 재료 한계별 필요 R_n (무제어 γ −8° 활공 기준)
    q2 = R['rn_sweep'][0]['q_w_peak_MWm2']
    R['rn_required'] = []
    for nm, Tlim in (('C/C', 1900.0), ('C/C 상한', 2100.0), ('UHTC 하한', 2200.0), ('UHTC 상한', 2500.0)):
        qlim = TH.q_from_T(Tlim, 0.85) / 1e6
        R['rn_required'].append(dict(material=nm, T_K=Tlim, q_limit_MWm2=round(qlim, 3),
                                     R_n_req_mm=round(2.0 * (q2 / qlim) ** 2, 1)))

    FTH_SOL = dict(key='F-TH', label='F-TH · 열 관리 통합 표준 타이어 360 km/h 닫힌 해',
                   kS=2.16, eng_scale=1.76, F_rock_kn=9.0, Isp=345.0, dR=5.0, D=0.0,
                   P=265.0, jp7_add=165.0, mh=5.0, clmax_takeoff=0.94, flap_dcd0=0.015, flap_M=0.35)
    GTH_SOL = dict(key='G-TH', label='G-TH · 열 관리 통합 대차 400 km/h급 닫힌 해',
                   kS=2.10, eng_scale=1.76, F_rock_kn=9.0, Isp=345.0, dR=5.0, D=0.0,
                   P=262.0, jp7_add=160.0, mh=5.0, clmax_takeoff=0.94, flap_dcd0=0.015, flap_M=0.35)

    # ---------------------------------------------------------------- 2) 둔두 25 mm + 재진입 열유속 상한(qcap) 비교
    print('[2] 둔두 25 mm — 무제어 · qcap 비교 (F-TH 설계 궤적 · extra_dry 11.10)')
    base25 = dict(FTH_SOL); base25.update(R_nose=RN_DESIGN, cooling=True, qcap=None)
    r_unc = run_case(dict(base25), air_start=True, extra_dry=11.10)
    r_cap = run_case(dict(base25, qcap=Q_CAP), air_start=True, extra_dry=11.10)
    for nm, r in (('무제어 γ −8°', r_unc), ('qcap 1.30 MW/m²', r_cap)):
        R['qcap'].append(dict(mode=nm, q_w_peak_MWm2=round(r['qw_max_MWm2'], 3), T_rad_K=r['T_rad_max_K'],
                              Q_reentry_MJm2=r['Q_reentry_MJm2'], Q_tot_MJm2=r['Q_tot_MJm2'],
                              t_land=r['t_land'], x_land_km=r['x_land_km'], V_land=r['V_land'],
                              aero_sat_s=r['aero_sat_s'], alpha_max_deg=round(max(x['alpha_deg'] for x in r['_rows'] if x['stage_idx'] == 6), 1)))
    print('  무제어: q_w %.3f · T_rad %.0f K · Qre %.1f · 착지 %.0f km' % (r_unc['qw_max_MWm2'], r_unc['T_rad_max_K'], r_unc['Q_reentry_MJm2'], r_unc['x_land_km']))
    print('  qcap  : q_w %.3f · T_rad %.0f K · Qre %.1f · 착지 %.0f km' % (r_cap['qw_max_MWm2'], r_cap['T_rad_max_K'], r_cap['Q_reentry_MJm2'], r_cap['x_land_km']))

    # ---------------------------------------------------------------- 3) 열 관리 통합 해: F-TH · G-TH · F+열(무조정)
    print('[3] 열 관리 통합 — F+열(무조정) · F-TH · G-TH (에어로겔 단열 · Δm_TPS 수렴)')
    F0_THERM = dict(F_SOL); F0_THERM['key'] = 'F-열'

    sols = {}
    r_ft0, tps_ft0, ex_ft0, hist_ft0 = converge_thermal(dict(F_SOL), F_SOL['kS'], 'aerogel', T_ZONE_BACK)
    sols['F-열'] = (r_ft0, tps_ft0, ex_ft0)
    r_fth, tps_fth, ex_fth, hist_fth = converge_thermal(dict(FTH_SOL), FTH_SOL['kS'], 'aerogel', T_ZONE_BACK)
    sols['F-TH'] = (r_fth, tps_fth, ex_fth)
    r_gth, tps_gth, ex_gth, hist_gth = converge_thermal(dict(GTH_SOL), GTH_SOL['kS'], 'aerogel', T_ZONE_BACK)
    sols['G-TH'] = (r_gth, tps_gth, ex_gth)

    for k, (r, tps, ex) in sols.items():
        r2 = strip_rows(r) if False else r
        R['solutions'][k] = strip_rows(r)
        R['solutions'][k]['extra_dry'] = ex
        R['solutions'][k]['tps_total_kg'] = tps['total']
        R['trajectories'][k] = compact_traj(r['_rows'])
        print('  %-5s M %.3f h %.2f v %.1f stop %.2f TW %.3f | M0 %.1f extra %.2f TPS %.2f | q_w %.3f T_rad %.0f Qtot %.1f | coolEx %.1f kg' % (
            k, r['M_max'], r['h_max_km'], r['takeoff']['v_lof_kmh'], r['takeoff']['stop_hi_km'], r['takeoff']['tw'],
            r['mass']['M0'], ex, tps['total'], r['qw_max_MWm2'], r['T_rad_max_K'], r['Q_tot_MJm2'], r['cool_excess_kg']))

    # TPS 장부 (F-TH 채택 · F+열 세라믹 기준 · F+열 에어로겔)
    def ledger(r, tps, kS, ex):
        al = tps_alloc(kS)
        return dict(kS=kS, alloc=al, total_kg=tps['total'], delta_kg=round(tps['total'] - al['total'], 2), extra_dry=ex)
    R['tps_ledger'] = ledger(r_fth, tps_fth, FTH_SOL['kS'], ex_fth)
    R['tps_ledger_F'] = ledger(r_ft0, tps_ft0, F_SOL['kS'], ex_ft0)
    R['tps_FTH'] = tps_fth
    R['tps_F_therm'] = tps_ft0
    R['tps_GTH'] = tps_gth
    R['tps_conv_hist'] = dict(['F-열', hist_ft0], **{}) if False else dict({'F-열': hist_ft0, 'F-TH': hist_fth, 'G-TH': hist_gth})

    # ---------------------------------------------------------------- 4) F-TH · G-TH 명목 상세 (냉각 타임라인 · 프로파일)
    print('[4] F-TH 냉각 타임라인 · 열 프로파일')
    tl = r_fth['timeline']
    R['cooling'] = dict(
        duct=r_fth['eng_geom']['duct'], eng_scale=FTH_SOL['eng_scale'], T_wg_K=T_WG_K, dh_sink_MJkg=DH_SINK_JP7 / 1e6,
        stages=[t for t in tl if t['idx'] in (1, 3)],
        total_excess_kg=round(sum(t['cool_excess_kg'] for t in tl if t['idx'] in (1, 3)), 2),
        total_excess_s=round(sum(t['cool_excess_s'] for t in tl if t['idx'] in (1, 3)), 1),
        mdot_cool_int_kg=round(sum(t['mdot_cool_int_kg'] for t in tl if t['idx'] in (1, 3)), 2),
        ff_thrust_int_kg=round(sum(t['ff_thrust_int_kg'] for t in tl if t['idx'] in (1, 3)), 2),
        ff_use_int_kg=round(sum(t['ff_use_int_kg'] for t in tl if t['idx'] in (1, 3)), 2),
        qwall_max_MWm2=r_fth['qwall_max_MWm2'], qdot_cool_max_MW=r_fth['qdot_cool_max_MW'],
    )
    # 프로파일 (그림용): 시간별 q_w · T_rad · 누적 Q
    rows = r_fth['_rows']
    prof = []
    Q = 0.0
    for i, x in enumerate(rows):
        if i > 0:
            dt = x['t'] - rows[i - 1]['t']
            Q += 0.5 * (rows[i - 1]['q_w_MWm2'] + x['q_w_MWm2']) * 1e6 * dt
        prof.append([round(x['t'], 2), round(x['h'] / 1000.0, 2), round(x['M'], 3), round(x['q_w_MWm2'], 4),
                     round(x['T_rad85'], 0), round(Q / 1e6, 1), int(x['stage_idx'])])
    R['heat_profile_FTH'] = prof
    cp = []
    for x in rows:
        if x['stage_idx'] in (1, 3):
            cp.append([round(x['t'], 2), int(x['stage_idx']), round(x['M'], 3), round(x['h'] / 1000.0, 2),
                       round(x['ff_air'], 4), round(x['ff_use'], 4), round(x['mdot_cool'], 4),
                       round(x['qwall_MWm2'], 4), round(x['qdot_cool_MW'], 4), round(x['alpha_deg'], 1), round(x['q_Pa'] / 1000.0, 1)])
    R['cool_profile']['F-TH'] = cp

    # ---------------------------------------------------------------- 5) TPS 변형 (열 민감도 재료)
    print('[5] TPS 변형 — 세라믹 블랭킷 · 배면온도 · qcap')
    var = {}
    for nm, kw in (('에어로겔 450 K (채택)', dict(ins='aerogel', tb=450.0)),
                   ('세라믹 블랭킷 450 K', dict(ins='blanket', tb=450.0)),
                   ('에어로겔 500 K', dict(ins='aerogel', tb=500.0)),
                   ('에어로겔 600 K', dict(ins='aerogel', tb=600.0))):
        t = tps_size(r_fth, FTH_SOL['kS'], kw['ins'], kw['tb'])
        var[nm] = dict(total=t['total'], delta=round(t['total'] - tps_alloc(FTH_SOL['kS'])['total'], 2))
    R['tps_variants'] = var
    for k, v in var.items():
        print('  %-18s %.2f kg (Δ %+.2f)' % (k, v['total'], v['delta']))

    # ---------------------------------------------------------------- 6) 8종 보수 민감도 (F-TH) + 열 민감도
    print('[6] F-TH 8종 보수 민감도 + 열 관리 민감도')
    arr = []
    for sens in SENS_CASES:
        r = run_case(dict(FTH_SOL), air_start=True, sens=sens, extra_dry=ex_fth)
        r.pop('_rows', None)
        arr.append(r)
    R['sensitivity']['F-TH'] = arr
    for s in arr:
        print('   %-10s M %6.3f h %5.2f v %5.1f stop %.2f TW %.3f %s' % (
            s['sens_key'], s['M_max'], s['h_max_km'], s['takeoff']['v_lof_kmh'], s['takeoff']['stop_hi_km'], s['takeoff']['tw'], 'PASS' if s['ok_all_360'] else 'FAIL'))
    tsens = []
    for nm, ov in (('명목', {}), ('q_wall 0.5 MW/m²', dict(cool_qw_over=0.5e6)), ('q_wall 2.0 MW/m²', dict(cool_qw_over=2.0e6)),
                   ('Δh 2.6 MJ/kg', dict(dh_sink=2.6e6)), ('Δh 3.4 MJ/kg', dict(dh_sink=3.4e6)),
                   ('R_n 20 mm', dict(R_nose=0.020)), ('R_n 35 mm', dict(R_nose=0.035)),
                   ('qcap 1.60 MW/m²', dict(qcap=1.6e6)), ('둔두 항력 상한', dict(blunt='upper')),
                   ('T_wg 700 K', dict(T_wg=700.0)), ('T_wg 1,000 K', dict(T_wg=1000.0))):
        q = dict(FTH_SOL); q.update(ov)
        r = run_case(q, air_start=True, extra_dry=ex_fth)
        r.pop('_rows', None)
        tsens.append(dict(key=nm, M_max=r['M_max'], h_max_km=r['h_max_km'], v_lof_kmh=round(r['takeoff']['v_lof_kmh'], 1),
                          stop_hi_km=round(r['takeoff']['stop_hi_km'], 2), tw=round(r['takeoff']['tw'], 3),
                          qw_max=r['qw_max_MWm2'], T_rad=r['T_rad_max_K'], cool_excess_kg=r['cool_excess_kg'],
                          qwall_max=r['qwall_max_MWm2'], ok=bool(r['ok_all_360'])))
        print('   열 %-18s M %6.3f h %5.2f v %5.1f TW %.3f coolEx %.1f qwall %.2f %s' % (
            nm, r['M_max'], r['h_max_km'], r['takeoff']['v_lof_kmh'], r['takeoff']['tw'], r['cool_excess_kg'], r['qwall_max_MWm2'], 'PASS' if r['ok_all_360'] else 'FAIL'))
    R['thermal_sens'] = tsens

    # ---------------------------------------------------------------- 7) 수치 수렴 (F-TH dt 0.125)
    print('[7] 수치 수렴 dt 0.25 → 0.125 (F-TH)')
    dt0 = T.DT
    T.DT = 0.125
    rf = run_case(dict(FTH_SOL), air_start=True, extra_dry=ex_fth)
    T.DT = dt0
    rf.pop('_rows', None)
    R['convergence']['F-TH'] = dict(dt_coarse=dt0, dt_fine=0.125, M_max_coarse=r_fth['M_max'], M_max_fine=rf['M_max'],
                                    dM=round(rf['M_max'] - r_fth['M_max'], 4), h_max_coarse=r_fth['h_max_km'],
                                    h_max_fine=rf['h_max_km'], dh_km=round(rf['h_max_km'] - r_fth['h_max_km'], 3),
                                    Q_tot_coarse=r_fth['Q_tot_MJm2'], Q_tot_fine=rf['Q_tot_MJm2'])
    print('   dt 0.125: M %.4f (Δ%+.4f)  h %.3f km (Δ%+.3f)' % (rf['M_max'], R['convergence']['F-TH']['dM'], rf['h_max_km'], R['convergence']['F-TH']['dh_km']))

    # ---------------------------------------------------------------- 8) 탐색 요약 (세라믹 블랭킷 한계 · 에어로겔)
    R['search'] = [
        dict(name='열 관리 없는 별도 장 ⑤ F (R_n 2 mm · 냉각 없음)', n=1, n_pass=1, best='M 10.452 · h 65.56 · 357.4 km/h — PASS'),
        dict(name='F + 열 관리(무조정 · 에어로겔 Δm +12.9 kg)', n=1, n_pass=0, best='M 9.581 · h 63.57 · 360.0 km/h — FAIL (M·타이어)'),
        dict(name='세라믹 블랭킷 고정 Δm +20 kg 무작위 탐색', n=120, n_pass=0,
             best='kS 2.18 · ×1.81 · CLmax 0.96 · JP-7 +162 · 로켓 +281 → M 10.034 · h 59.28 — FAIL (h 0.72 km)'),
        dict(name='에어로겔 전환 후 국소 격자(수렴 재계산)', n=16, n_pass=16,
             best='kS 2.16 · ×1.76 · JP-7 +165 · 로켓 +265 → M 10.183 · h 60.48 (채택 F-TH)'),
        dict(name='대차 400 km/h급 수렴 격자 24점', n=24, n_pass=4,
             best='kS 2.10 · ×1.76 · JP-7 +160 · 로켓 +262 → M 10.195 · h 60.37 · 361.5 km/h (채택 G-TH)'),
        dict(name='F-TH 에 세라믹 블랭킷(Δm +21.0 kg · TPS 76.92) 그대로', n=1, n_pass=0, best='M 9.967 · h 59.53 · 360.1 km/h — FAIL'),
    ]

    R['digest'] = _digest(R)
    R_save = {k: v for k, v in R.items() if k not in ('heat_profile_FTH', 'cool_profile')}
    with open(OUT_JSON, 'w', encoding='utf-8') as f:
        json.dump(R_save, f, ensure_ascii=False, indent=1)
    NaiveWrite = True
    with open(os.path.join(HERE, 'profiles.json'), 'w', encoding='utf-8') as f:
        json.dump(dict(heat_profile_FTH=R['heat_profile_FTH'], cool_profile=R['cool_profile']), f, ensure_ascii=False)
    write_report(R)
    print('\nsaved', OUT_JSON)
    print('saved', OUT_MD)
    print('digest', R['digest'])
    print('runtime %.1f s' % (time.time() - t0))
    return R


# ============================================================================ Markdown 보고서
def _t(rows, header):
    out = ['| ' + ' | '.join(header) + ' |', '|' + '|'.join(['---'] * len(header)) + '|']
    for r in rows:
        out.append('| ' + ' | '.join('' if v is None else str(v) for v in r) + ' |')
    return '\n'.join(out)


def write_report(R):
    L = []
    A = L.append
    A('# 챌린지 2 열 관리 통합 검증 — 별도 장 ⑥ (2027-01-02)')
    A('')
    A('공력 가열(둔두 반경 통일) · 1-D TPS · JP-7 재생냉각 열수지를 별도 장 ⑤(p21-ch24) 3-DOF에 넣은 보고서.')
    A('자동 생성: `run_verify_thermal.py` · digest `%s`' % R['digest'])
    A('')
    A('## 1. 둔두 반경 스윕 (별도 장 ⑤ F 궤적 · 3-DOF 는 ΔC_D 포함 재적분)')
    A('')
    A(_t([[x['R_n_mm'], x['q_w_peak_MWm2'], x['T_rad85_K'], x['T_rad80_K'], x['Q_tot_MJm2'], x['Q_ascent_MJm2'], x['Q_reentry_MJm2'],
           '%.2e' % x['dcd_blunt_newton'], '%.5f' % x['dcd_blunt_upper'], x['M_max'], x['h_max_km'], x['v_lof_kmh']] for x in R['rn_sweep']],
          ['R_n mm', 'q_w 피크 MW/m²', 'T_rad(ε.85) K', 'T_rad(ε.80) K', 'Q_tot MJ/m²', '상승 Q', '재진입 Q', 'ΔC_D 수정뉴턴', 'ΔC_D 상한', 'M_max', 'h_max km', 'v_lof km/h']))
    A('')
    A('### 재료 한계별 필요 둔두 반경 (무제어 γ −8° 활공 · ε 0.85)')
    A('')
    A(_t([[x['material'], x['T_K'], x['q_limit_MWm2'], x['R_n_req_mm']] for x in R['rn_required']], ['재료', 'T 한계 K', 'q 한계 MW/m²', '필요 R_n mm (무제어)']))
    A('')
    A('## 2. 재진입 열유속 상한 추종 (qcap) — F-TH 설계 궤적 · R_n 25 mm · 냉각 켬 · extra_dry 11.10')
    A('')
    A(_t([[x['mode'], x['q_w_peak_MWm2'], x['T_rad_K'], x['Q_reentry_MJm2'], x['Q_tot_MJm2'], x['t_land'], x['x_land_km'], x['aero_sat_s'], x['alpha_max_deg']] for x in R['qcap']],
          ['모드', 'q_w 피크', 'T_rad K', 'Q 재진입', 'Q 총', '착지 t s', '착지 km', '포화 s', 'α 최대 deg']))
    A('')
    A('## 3. 열 관리 통합 해 — 한눈')
    A('')
    hdr = ['해', 'kS', '×유로', 'JP-7 증분', '로켓 증분', 'M0 kg', 'extra_dry', 'TPS kg', 'M_max', 'h_max km', 'v_lof km/h', '중단 km', 'T/W', 'q_w', 'T_rad', 'Q_tot', '냉각 과잉 kg', '판정']
    rows = []
    for k in ('F-열', 'F-TH', 'G-TH'):
        s = R['solutions'][k]
        p = s['params']
        tired = '400' if k == 'G-TH' else '360'
        ok = s['ok_all_360'] if tired == '360' else s['ok_all_400']
        rows.append([k, p['kS'], p['eng_scale'], p['jp7_add'], p['P'], round(s['mass']['M0'], 1), s.get('extra_dry'), s.get('tps_total_kg'),
                     s['M_max'], s['h_max_km'], round(s['takeoff']['v_lof_kmh'], 1), round(s['takeoff']['stop_hi_km'], 2), round(s['takeoff']['tw'], 3),
                     s['qw_max_MWm2'], s['T_rad_max_K'], s['Q_tot_MJm2'], s['cool_excess_kg'], 'PASS' if ok else 'FAIL'])
    A(_t(rows, hdr))
    A('')
    for k in ('F', 'G'):
        s = R['ch24_ref'][k]
        A('- 별도 장 ⑤ %s 재현(열 관리 끔): M %s · h %s km · v %.1f km/h · 중단 %.2f km · T/W %.3f' % (
            k, s['M_max'], s['h_max_km'], s['takeoff']['v_lof_kmh'], s['takeoff']['stop_hi_km'], s['takeoff']['tw']))
    A('')
    A('## 4. TPS 1-D 재산정 — 부위별 두께 · 질량 (F-TH 채택 · 에어로겔)')
    A('')
    tps = R['tps_FTH']
    A(_t([[z['key'], z['name'], z['area_m2'], z['k'], z['q_peak_MWm2'], z['T_rad_K'], z.get('skin'), z.get('ins_k'), z.get('L_mm'), z.get('areal_kgm2'), z.get('m_skin_kg'), z.get('m_ins_kg'), z.get('mass_kg')] for z in tps['zones']],
          ['부위', '이름', '면적 m²', 'k', 'q 피크', 'T_rad K', '외피', '단열 k', '단열 두께 mm', '면밀도 kg/m²', '외피 kg', '단열 kg', '합 kg']))
    A('')
    A('- 소계(부위) %.2f + 내부 절연 %.2f + 실·체결재 8%% %.2f = **TPS %.2f kg** (면적 배율 ×%.3f · 배면 %.0f K)' % (
        tps['m_zones'], tps['m_inner'], tps['m_seals'], tps['total'], tps['areas_factor'], tps['t_back']))
    A('')
    for nm, key in (('F-TH (kS %.2f)' % R['solutions']['F-TH']['params']['kS'], 'tps_ledger'), ('F + 열 관리 (kS %.2f)' % R['solutions']['F-열']['params']['kS'], 'tps_ledger_F')):
        lg = R[key]; al = lg['alloc']
        A('- **%s 장부**: 기준차량 TPS %.2f + TPS_delta %.2f + dm_w %.2f = 배정 %.2f kg · 1-D %.2f kg → **Δm_TPS %+.2f kg** (extra_dry %.2f)' % (
            nm, al['base'], al['tps_delta'], al['dm_w'], al['total'], lg['total_kg'], lg['delta_kg'], lg['extra_dry']))
    A('')
    A('### TPS 변형 (열 민감도)')
    A('')
    A(_t([[k, v['total'], v['delta']] for k, v in R['tps_variants'].items()], ['변형', 'TPS kg', 'Δ vs 배정 kg']))
    A('')
    A('## 5. JP-7 재생냉각 열수지 — F-TH')
    A('')
    c = R['cooling']
    A('- 유로: 격리부 %.2f · 연소기 %.2f · 노즐 %.2f m² → DMRJ %.2f m² / TRJ %.2f m² · D_h %.3f m (eng ×%.2f)' % (
        c['duct']['A_iso'], c['duct']['A_comb'], c['duct']['A_noz'], c['duct']['A_dmrj'], c['duct']['A_trj'], c['duct']['Dh'], c['eng_scale']))
    A('- Δh_sink %.1f MJ/kg · T_wg %.0f K · q_wall 최대 %.3f MW/m² · Q̇ 최대 %.2f MW' % (c['dh_sink_MJkg'], c['T_wg_K'], c['qwall_max_MWm2'], c['qdot_cool_max_MW']))
    A('- 냉각 과잉 합계 %.2f kg (%.1f s) · 냉각 유량 적분 %.2f kg · 추력 유량 적분 %.2f kg · 실제 연료 %.2f kg' % (
        c['total_excess_kg'], c['total_excess_s'], c['mdot_cool_int_kg'], c['ff_thrust_int_kg'], c['ff_use_int_kg']))
    A('')
    A(_t([[t['idx'], t['name'], t['dur'], t['M0'], t['M1'], t['jp7_used'], t['ff_thrust_int_kg'], t['mdot_cool_int_kg'], t['ff_use_int_kg'], t['cool_excess_kg'], t['cool_excess_s'], t['qwall_max_MWm2'], t['qdot_max_MW']] for t in c['stages']],
          ['단계', '모드', '지속 s', 'M0', 'M1', 'JP-7 kg', '추력 유량 kg', '냉각 유량 kg', '실제 kg', '과잉 kg', '과잉 s', 'q_wall 최대', 'Q̇ 최대 MW']))
    A('')
    A('## 6. F-TH 8종 보수 민감도')
    A('')
    A(_t([[s['sens_key'], s['sens_label'], s['M_max'], s['h_max_km'], round(s['takeoff']['v_lof_kmh'], 1), round(s['takeoff']['stop_hi_km'], 2), round(s['takeoff']['tw'], 3), 'PASS' if s['ok_all_360'] else 'FAIL'] for s in R['sensitivity']['F-TH']],
          ['key', '라벨', 'M_max', 'h_max km', 'v_lof', '중단 km', 'T/W', '판정']))
    A('')
    A('## 7. 열 관리 민감도 (F-TH)')
    A('')
    A(_t([[x['key'], x['M_max'], x['h_max_km'], x['v_lof_kmh'], x['tw'], x['qw_max'], x['T_rad'], x['cool_excess_kg'], x['qwall_max'], 'PASS' if x['ok'] else 'FAIL'] for x in R['thermal_sens']],
          ['변형', 'M_max', 'h_max km', 'v_lof', 'T/W', 'q_w 피크', 'T_rad K', '냉각 과잉 kg', 'q_wall 최대', '판정']))
    A('')
    A('## 8. 수치 수렴 (F-TH · dt 0.25 → 0.125 s)')
    A('')
    cv = R['convergence']['F-TH']
    A('- ΔM %+.4f · Δh %+.3f km · Q %.1f → %.1f MJ/m²' % (cv['dM'], cv['dh_km'], cv['Q_tot_coarse'], cv['Q_tot_fine']))
    A('')
    A('## 9. 탐색 요약')
    A('')
    A(_t([[x['name'], x['n'], x['n_pass'], x['best']] for x in R['search']], ['탐색', '시도', '기준 만족', '최선']))
    A('')
    with open(OUT_MD, 'w', encoding='utf-8') as f:
        f.write('\n'.join(L) + '\n')


if __name__ == '__main__':
    main()
