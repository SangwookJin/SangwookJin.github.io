# -*- coding: utf-8 -*-
"""챌린지 2 통합 검증 — 별도 장 ①(p21-ch20) + ③(p21-ch22) 정합 (2027-01-02)
정식 4모드 3-DOF 3안 × {A 보수 질량식, B 이중 계산 제거} × {실측 DMRJ 1,000→800 s, ch22 보정 DMRJ 1,400→1,100 s}
× {8종 보수 민감도 + 참고 가혹 5중} · M_hand 스윕 · 1 kg 질량 장부 · 감사 변형.

이 스크립트는 downloads/ch2_verify_4mode_20270102.py 를 확장한 것이다. Sim4(stage 0~8)와
질량·활주·유도 코드는 그대로 계승하고, 다음을 더한다.

  1) 질량식 두 가지
     A (보수, p21-ch20 그대로): dry = 233.013 + D + dm_w + dEng + dR + dFr + extra + St (+ dR_extra)
     B (이중 계산 제거, p21-ch22 검증): A 에서 '중복으로 검증된 kg' 만 차감.
        → 1 kg 단위 대조 결과 ch20 질량식이 성장 여유 배분 20.39 kg
          (TVC 3.65 + TPS 0.87 + 가변 흡입구 8.12 + TRJ 파생 5.75 + 대차 하드포인트 2.00)을
          다시 더한 항목은 0.000 kg → B ≡ A (Δ 0.000 kg). 없는 중복은 빼지 않는다.
     ※ 감사용 별도 변형(메인 표 아님, measured · A 질량식 기준):
        - V_DC1587: ch12 가 실제로 이중 계상했던 15.87 kg(13.87 하드웨어 + 2.0 대차 하드포인트)을
          더하면 어떻게 되는가 (가상 재현)
        - V_DC2039: 성장 여유 배분 전액 20.39 kg 을 다시 더하면 (가상 상한)
        - V_RESERVE: ch20 M0 에서 빠진 예비 9.6 kg + 미기재 0.915 kg = 10.515 kg 을 복원하면
  2) DMRJ 곡선 네 가지
     - measured  : p21-ch20 실측 반영 DMRJ_CURVE (3.5 1,000 → 4.0 967 → 4.5 880 → 5.0~5.5 800 → 6.5 750 s) [메인]
     - corrected : p21-ch22 보정 곡선 (3.5 1,400 → 4.5 1,350 → 5.5 1,200 → 6.0 1,100 s) [대조 열]
     - ch22_measured : p21-ch22 full_reintegration 의 'measured' (3.5 1,200 → 4.0 1,074 → 5.0 826 → 5.2 800 → 6.0 650 s) [참고]
     - ch22_model    : p21-ch22 'nominal'(1D 이상 모델 상한: 3.5 1,987 → 6.0 1,539 s) [참고·채택 안 함]
  3) 전체 요인 배치: 3안 × 2질량식 × 2곡선(measured·corrected) × (8종 민감도 + 가혹 5중) = 108회 3-DOF 재적분
  4) M_hand 스윕: 두 곡선에서 전환 목표 M_hand 를 4.6~6.0 으로 움직여 최적 전환점 확인
  5) p21-ch22 자체 결과(앵커 −12.1255 m/s, 통로 점질량) 를 대조용으로 JSON 에 병기

지상 활주: takeoff_calc.simulate (RK4) · 질량 고정점(활주 연료 = 유량 x t_lof)
이륙 검사: 타이어 <= 427 km/h · 보수 중단거리(mu 0.30, 반응 1.0 s) <= 3.5 km · T/W >= 0.55
실행: python3 ch2_verify_integrated_20270102.py           (전체 한 번에, 약 4분)
      python3 ch2_verify_integrated_20270102.py main      (108회 요인 배치만 → 단계 JSON)
      python3 ch2_verify_integrated_20270102.py extras    (단계 JSON 읽어 감사 변형·스윕·보고서 → 최종 JSON)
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
OUT_JSON = os.path.join(HERE, 'ch2_verify_integrated_20270102.json')
OUT_MD = os.path.join(HERE, 'ch2_verify_integrated_20270102.md')
STAGE_JSON = os.path.join(HERE, 'ch2_verify_integrated_20270102.stage_main.json')

# ---------------------------------------------------------------- 실측 기반 곡선
DMRJ_CURVE = [(3.5, 1000.0), (4.0, 967.0), (4.5, 880.0), (5.0, 800.0),
              (5.2, 800.0), (5.5, 800.0), (6.0, 790.0), (6.5, 750.0)]          # p21-ch20 실측 반영 (메인)
DMRJ_CURVE_CORRECTED = [(3.5, 1400.0), (4.5, 1350.0), (5.5, 1200.0), (6.0, 1100.0)]   # p21-ch22 보정 (대조)
DMRJ_CURVE_CH22_MEASURED = [(3.5, 1200.0), (4.0, 1074.0), (5.0, 826.0), (5.2, 800.0), (6.0, 650.0)]  # ch22 measured (참고)
DMRJ_CURVE_CH22_MODEL = [(2.5, 1881.0), (3.5, 1987.0), (4.5, 1926.0), (5.5, 1736.0), (6.0, 1539.0)]  # ch22 1D 모델 (참고·미채택)
CURVES = {'measured': DMRJ_CURVE, 'corrected': DMRJ_CURVE_CORRECTED,
          'ch22_measured': DMRJ_CURVE_CH22_MEASURED, 'ch22_model': DMRJ_CURVE_CH22_MODEL}
CURVE_LABEL = {
    'measured': '실측 반영 DMRJ (메인 · p21-ch20): M 3.5 1,000 → 4.0 967 → 4.5 880 → 5.0~5.5 800 → 6.0 790 → 6.5 750 s',
    'corrected': '보정 DMRJ (대조 · p21-ch22): M 3.5 1,400 → 4.5 1,350 → 5.5 1,200 → 6.0 1,100 s',
    'ch22_measured': 'ch22 실측 환산 (참고): M 3.5 1,200 → 4.0 1,074 → 5.0 826 → 5.2 800 → 6.0 650 s',
    'ch22_model': 'ch22 명목 1D 모델 (참고·미채택): M 3.5 1,987 → 4.5 1,926 → 5.5 1,736 → 6.0 1,539 s',
}
TRJ_CURVE = [(2.5, 1980.0), (3.2, 1900.0)]

STAGE_NAMES4 = {0: 'AB 터보젯', 1: '터보램제트', 2: '로켓 킥', 3: '이중램', 4: '로켓 상단',
                5: '무추력 정점', 6: '재진입 활공', 7: '드로그 낙하산', 8: '메인 낙하산'}
POWERED = (0, 1, 2, 3, 4)

# 1차 검산(직전, CURVE_4 임시값 사용) 참고값 — plan.md 기재값 그대로
FIRST_PASS = {
    'A': dict(m0=687.7, v_kmh=379.0, stop_hi=2.94, tw=0.657, dmrj_end_M=4.68, M_max=10.04, h_max=69.7,
              dm_kick=23.8, rp_upper=245.2, rp_total=269.0, jp7=117.5, dry=288.2),
    'B': dict(m0=700.0, v_kmh=382.4, stop_hi=3.01, tw=0.646, dmrj_end_M=4.62, M_max=10.11, h_max=69.8,
              dm_kick=24.2, rp_upper=254.7, rp_total=279.0, jp7=117.5, dry=290.2),
    'C': dict(m0=705.5, v_kmh=383.9, stop_hi=3.04, tw=0.641, dmrj_end_M=4.88, M_max=10.12, h_max=69.5,
              dm_kick=24.5, rp_upper=244.5, rp_total=269.0, jp7=127.5, dry=295.4),
}

# ---------------------------------------------------------------- 후보 3안 (명목)
CANDIDATES = [
    dict(key='A', label='① 더 가벼운 안', kS=1.65, eng_scale=1.30, F_rock_kn=9.0, Isp=345.0,
         dR=5.0, D=-20.0, P=120.0, jp7_add=30.0, mh=4.8),
    dict(key='B', label='② 중간 여유 안', kS=1.65, eng_scale=1.30, F_rock_kn=9.0, Isp=345.0,
         dR=5.0, D=-20.0, P=130.0, jp7_add=30.0, mh=4.9),
    dict(key='C', label='③ 이중램 최대 안', kS=1.65, eng_scale=1.30, F_rock_kn=9.0, Isp=345.0,
         dR=5.0, D=-15.0, P=120.0, jp7_add=40.0, mh=5.0),
]

# 민감도 8케이스 (각 안 공통)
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

# 참고용 가혹 케이스(요구 8종 외): 단일 보수 5가지를 동시에 — 파괴 한계점 확인
STRESS_CASE = dict(key='stress', label='참고·가혹 복합 (CD+10%, AB18, Rk4, TPS35, DMRJ-10%)',
                   over=dict(cd_scale=1.10, eng_kg_per_kn=18.0, rock_kg_per_kn=4.0, kw=35.0, dmrj_isp_scale=0.90))

BASE = T.load_cfg()
ENG = T.Engine(BASE['engine'])
T.ENG = ENG
VEH = BASE['vehicle']
AERO_CSV = os.path.join(T.HERE, 'aero_db_v0.1.csv')

# ---------------------------------------------------------------- 통합 질량 장부 (1 kg 단위 · p21-ch22 검증분)
VEH_DRY_BASE = VEH['dry_kg']                                  # 233.01318 kg (성장 여유 포함)
PARTS_KG = VEH['parts_kg']
SUBTOTAL_KG = sum(v for k, v in PARTS_KG.items() if k != 'margin')     # 211.83017 kg
GROWTH_MARGIN = PARTS_KG['margin']                            # 21.18302 kg (소계의 10 %)
# 성장 여유 21.183 kg 안에 이미 배분된 5항목 (p21-ch12 §9 · p21-ch18 표 18-9 · p16-ch08 표 8-18 · p21-ch22 §1)
GROWTH_ALLOC = {
    'TVC': 3.65,                   # p21-ch12 표 8-1  — TVC ±8° 구동계
    'TPS_delta': 0.87,             # p21-ch12 표 7-1  — TPS 24.95 → 25.82 kg (+0.87)
    'variable_inlet': 8.12,        # p21-ch18 표 18-9 — 3단 가변 램프 + 회전 카울 립
    'TRJ_derivative_parts': 5.75,  # p16-ch08 표 8-18 — 블리드·VSV·제어기·가변 SERN 목
    'dolly_hardpoint': 2.00,       # 분리형 이륙 대차 하드포인트
}
GROWTH_ALLOC_TOTAL = round(sum(GROWTH_ALLOC.values()), 3)     # 20.39 kg
GROWTH_RESIDUAL = round(GROWTH_MARGIN - GROWTH_ALLOC_TOTAL, 3)  # 0.793 kg
# 기준 차량(닫힌 해 A, 503.8 kg)의 비추진제 잔여분 — ch20 3-DOF 시작 질량에는 빠져 있다
ANCHOR_M0 = 503.8
ANCHOR_RP = 172.8
UNEXPLAINED_KG = round(ANCHOR_M0 - VEH_DRY_BASE - VEH['jp7_load_kg'] - ANCHOR_RP - VEH['reserve_kg'], 3)  # 0.915
RESERVE_MISSING = round(VEH['reserve_kg'] + UNEXPLAINED_KG, 3)   # 10.515 kg
DC_CH12_KG = round(8.12 + 5.75 + 2.00, 3)                     # 15.87 kg — p21-ch12 이 실제로 이중 계상한 덩어리
DC_ALL_KG = GROWTH_ALLOC_TOTAL                                # 20.39 kg — 성장 여유 배분 전액(가상 상한)

# 성장 여유 배분 5항목 ↔ p21-ch20 질량식 가산 항목 1 kg 단위 대조
OVERLAP_AUDIT = [
    ('TVC', 3.65, False,
     'ch20 질량식에 TVC 항목이 없다(tvc=False). dry_base 의 성장 여유 안에만 존재 → 중복 0 kg.'),
    ('TPS_delta', 0.87, False,
     'ch20 의 dm_w 16.86 kg 은 늘어난 날개 면적(ΔS 0.6744 m²)의 구조/TPS 신규분이고, '
     'p21-ch12 의 TPS +0.87 kg 은 기존 6.744 m² 의 둔두 25 mm 재설계분 — 면적 기반이 달라 겹치지 않는다.'),
    ('variable_inlet', 8.12, False,
     'ch20 질량식에 가변 흡입구 항목이 없다. A_cap·A_core ×1.30 으로 유로만 1.30배 키우고 질량은 8.12 kg 그대로 — '
     '중복이 아니라 반대로 과소 계상 위험(감사 항목).'),
    ('TRJ_derivative_parts', 5.75, False,
     'ch20 질량식에 TRJ 파생 부품 항목이 없다(TRJ_CURVE·Isp 모델만 사용). dry_base 의 성장 여유 안에만 존재 → 중복 0 kg.'),
    ('dolly_hardpoint', 2.00, False,
     'ch20 질량식에 대차 하드포인트 항목이 없다. dry_base 의 성장 여유 안에만 존재 → 중복 0 kg.'),
]
DOUBLE_COUNT_KG = round(sum(k for _, k, again, _ in OVERLAP_AUDIT if again), 3)   # 0.000 kg


def dry_delta_items(p):
    """p21-ch20 질량식의 건조 질량 가산·감산 항목(1 kg 단위 대조표용)."""
    eng_kg_per_kn = p.get('eng_kg_per_kn', 14.0)
    rock_kg_per_kn = p.get('rock_kg_per_kn', 2.0)
    kw = p.get('kw', 25.0)
    F_ab_kn = 3.4 * p['eng_scale']
    dEng = (F_ab_kn - 3.4) * eng_kg_per_kn
    dm_w = kw * VEH['S_ref_m2'] * (p['kS'] - 1.0)
    dFr = max(p['F_rock_kn'] - 4.8, 0.0) * rock_kg_per_kn
    St = 0.10 * (p['P'] + p['jp7_add'])
    vol = (p['P'] / 3.5) / 0.793 + (p['P'] * 2.5 / 3.5) / 1.141 + p['jp7_add'] / 0.793
    extra = 0.10 * vol
    return {
        'D (건조 절감 가정)': p['D'],
        'dm_w (날개 면적 신규 구조/TPS)': dm_w,
        'dEng (AB 유로 확대)': dEng,
        'dR (고압 로켓 계통)': p['dR'],
        'dFr (로켓 추력 상향)': dFr,
        'St (추가 추진제 탱크 구조 10 %)': St,
        'extra (동체 연장 구조 0.10 kg/L)': extra,
        'dR_extra (민감도 전용)': p.get('dR_extra', 0.0),
    }


# p21-ch22 자체 결과 (gh-blog/assets/code/challenge2-20270102/*.json 에서 옮긴 대조값 — 별도 틀: 통로 점질량 · Δv 마진)
CH22_REF_DATA = dict(
    source='p21-ch22 사용 코드/결과: exact_recalc_20270102.json · full_reintegration_20270102.json · achievable_trajectory_corrected_20270102.json',
    note='p21-ch22 는 통로 기반 점질량 적분기(앵커 −12.1255 m/s 교정, 로켓 335 s·4,800 N)라 M_max 를 내지 않고 Δv 마진 [m/s]로 판정한다. M_max 와 직접 비교 금지.',
    anchor_mps=-12.1255,
    exact=dict(A_anchor=2.5, curvature=15.066, extension_gain=-29.692, anchor_final=-12.1255,
               hardware_rocket_loss_if_added=73.185, hardware_total_if_added=88.185, dolly_if_added=-12.0,
               isp1500cap_loss=240.739, A_ext_hardware_double_counted=-100.311,
               ledger=dict(subtotal_blog=211.83, growth=21.18, dry=233.01, allocated=20.39, residual_after_all=0.79),
               A_mass=dict(dry=233.01, JP7=87.47, RP=172.8, reserve=9.6, stated_M0=503.8, sum=502.88, unexplained=0.92)),
    integration=dict(M0=514.25, offset=-22.6875,
                     takeoff=dict(m0=514.25, Vs=106.476, Vlof=117.124, roll_m=1055.1, t_s=18.1, fuel_kg=10.738, TW=0.6742),
                     cases={'nominal': 13.892, 'corrected': -102.557, 'measured': -250.865},
                     cases_M_at_burnout={'nominal': 10.120, 'corrected': 9.792, 'measured': 9.376},
                     cases_h_at_burnout={'nominal': 58.93, 'corrected': 56.16, 'measured': 52.69},
                     recovery_rp_to_0={'nominal': 0.0, 'corrected': 18.998, 'measured': 48.615}),
    recovery=dict(corrected_JP7_15_RP_10=dict(margin=60.921, m0=540.25, roll_m=1157.26, takeoff_kmh=432.17, takeoff_t_s=19.45, takeoff_fuel_kg=11.563,
                                              Vlof_mps=120.048, TW=0.642, M_rocket=5.921, t_M10=715.67, h_M10_km=58.41,
                                              burnout_M=10.259, burnout_h_km=59.40, t_burnout=720.30),
                  corrected_JP7_10_RP_10=dict(margin=32.160, M_rocket=5.838),
                  measured_JP7_20_RP_20=dict(margin=12.423, M_rocket=5.576),
                  measured_JP7_25_RP_25=dict(margin=68.018, M_rocket=5.635)),
    article_limits=['타이어 정격(약 360 km/h) 초과와 이륙 중단 거리 문제는 그대로 남는다',
                    '잔여 질량 여유 0.79 kg뿐이라 미계상 질량이 들어갈 자리가 없다',
                    '통로 기반 점질량 적분 어림이며 절대 마진은 앵커 교정에 의존한다',
                    '추력표를 유지한 채 낮은 Isp에서 연료만 빨리 소모하는 가정'],
)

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
    """traj3_mod.Sim 을 상속해 4모드(AB터보젯 · TRJ · 로켓킥 · DMRJ · 로켓상단)를 시간 적분."""

    def __init__(self, sc, base, aero):
        super().__init__(sc, base, aero)
        self.trj_lit = sc.get('trj_lit', TRJ_CURVE)
        self.dmrj_curve = sc.get('dmrj_lit', DMRJ_CURVE)
        self.M_turbo = sc.get('M_turbo', 2.5)
        self.M_kick_start = sc.get('M_kick_start', 3.2)
        self.M_kick_end = sc.get('M_kick_end', 3.5)
        self.cutoff_M = sc.get('cutoff_M', CUTOFF_M)
        self.dmrj_mode = 'lit_fuel'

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
            thr, T_air, ff_air = ENG.solve_throttle(st, True, T.LHV_JP7, T_req)
            if ff_air > 1e-9:
                pts = self.trj_lit if stage == 1 else self.dmrj_curve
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
def mass_breakdown(p, variant='A', extra_dry=0.0):
    """p21-ch20 질량식(A) 과 이중 계산 제거식(B). p 는 후보 + 민감도 over 를 합친 dict.
    B: p21-ch22 가 검증한 성장 여유 배분 20.39 kg 중 ch20 질량식에 다시 들어간 kg 만 차감한다.
       1 kg 단위 대조 결과 DOUBLE_COUNT_KG = 0.000 kg → B ≡ A.
    extra_dry: 감사용 가상 가산(+15.87 / +20.39 / +10.515 kg 등). 메인 표에는 0.
    """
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
    dup_kg = DOUBLE_COUNT_KG if variant == 'B' else 0.0
    dry = VEH['dry_kg'] + D + dm_w + dEng + dR + dFr + extra + St + dR_extra - dup_kg + extra_dry
    rp_total = VEH['rp_load_kg'] + P
    jp7 = VEH['jp7_load_kg'] + jp7_add
    M0 = dry + jp7 + rp_total
    S_ref = VEH['S_ref_m2'] * kS
    S_wet = VEH['S_wet_m2'] * (1.0 + 0.30 * (kS - 1.0))
    L = VEH['L_m'] + vol / 1000.0 / 0.1521
    return dict(dry_base=VEH['dry_kg'], D=D, dm_w=dm_w, dEng=dEng, dR=dR, dFr=dFr, dR_extra=dR_extra,
                St=St, extra=extra, vol_L=vol, dry=dry, variant=variant, dup_kg=dup_kg, extra_dry=extra_dry,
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
def run_case(p, sens, aero_cache, variant='A', curve='measured', extra_dry=0.0):
    """p: 후보 dict, sens: 민감도 dict(over 포함). 3-DOF 재적분 후 요약 반환.
    variant: 'A'(p21-ch20 질량식) | 'B'(이중 계산 제거 — 중복 0.000 kg → A 와 동일)
    curve: 'measured'(실측 DMRJ, 메인) | 'corrected'(ch22 보정) | 'ch22_measured' | 'ch22_model'
    extra_dry: 감사용 가상 가산 [kg]"""
    over = sens.get('over', {})
    cd_scale = over.get('cd_scale', 1.0)
    dmrj_isp_scale = over.get('dmrj_isp_scale', 1.0)
    M_kick_end = over.get('M_kick_end', 3.5)

    pf = dict(p)
    for k in ('eng_kg_per_kn', 'rock_kg_per_kn', 'kw', 'dR_extra'):
        if k in over:
            pf[k] = over[k]
    mb = mass_breakdown(pf, variant=variant, extra_dry=extra_dry)
    tk = takeoff_calc(mb, pf, cd_scale=cd_scale)

    sc = dict(key='%s_%s_%s_%s' % (p['key'], sens['key'], variant, curve), name=sens['label'],
              M0=mb['M0'], dry=mb['dry'], jp7=mb['jp7'], rp=mb['rp_total'],
              F_rock=p['F_rock_kn'] * 1000.0, Isp=p['Isp'],
              A_cap=VEH['A_cap_m2'] * p['eng_scale'], A_core=VEH['A_core_m2'] * p['eng_scale'],
              L=mb['L'], S_ref=mb['S_ref'], S_wet=mb['S_wet'], extended=True,
              a_t=BASE['corridors']['throttle_targets_mps2']['turbo'],
              a_d=BASE['corridors']['throttle_targets_mps2']['dmrj'],
              cd_scale=cd_scale, jp7_scale=1.0, rp_scale=1.0, isp_scale=1.0,
              cutoff_M=CUTOFF_M, tvc=False, dmrj_mode='lit_fuel',
              dmrj_lit=[(m, isp * dmrj_isp_scale) for m, isp in CURVES[curve]],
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
    st_dmrj = rec['stages'].get(3, {})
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

    dmrj_end_M = st_dmrj.get('M1', 0.0) if st_dmrj else 0.0
    kick_M_end = st_kick.get('M1', 0.0) if st_kick else 0.0
    jp7_left_dmrj = st_dmrj.get('jp7_1', 0.0) if st_dmrj else 0.0
    dmrj_end_by = ('JP-7 소진' if (st_dmrj and st_dmrj.get('jp7_1', 0) <= 1e-6) else 'M_hand 도달')
    rp_burnout = rec['states']['rp_left']
    rocket_end_by = ('로켓 추진제 소진' if rp_burnout <= 1e-6 else 'cutoff M 도달')

    ok_mission = (rec['M_max'] >= 10.0) and (rec['h_max'] >= 60000.0)
    ok_to = tk['ok_tire'] and tk['ok_stop'] and tk['ok_tw']
    ok_all = ok_mission and ok_to

    return dict(
        case=sens['key'], label=sens['label'], over=over,
        variant=variant, curve=curve, extra_dry=extra_dry,
        mass=mb, takeoff=tk,
        dm_kick=round(dm_kick, 2), dm_kick_first=round(dm_kick_first, 2),
        kick_m0=round(m_k0, 2), kick_m1=round(m_k1, 2),
        kick_dV=round(dV_kick, 2), kick_dV_ideal=round(dV_ideal, 2),
        kick_dV_loss=round(dV_ideal - dV_kick, 2),
        kick_dm_tsiol_actual_dv=round(dm_tsiol_dv, 2),
        kick_M_end=round(kick_M_end, 3),
        dmrj_end_M=round(dmrj_end_M, 3), dmrj_end_by=dmrj_end_by,
        dmrj_dur=round((st_dmrj.get('t1', 0) - st_dmrj.get('t0', 0)), 2) if st_dmrj else None,
        jp7_left_at_dmrj_end=round(jp7_left_dmrj, 2),
        rocket_end_by=rocket_end_by, rp_left_at_burnout=round(rp_burnout, 2),
        t_kick_start=round(b.get('로켓 킥', {}).get('t', 0.0), 2),
        t_kick_end=round(b.get('이중램', {}).get('t', 0.0), 2),
        t_dmrj_end=round(b.get('로켓 상단', {}).get('t', 0.0), 2),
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




# ============================================================================ 통합 검증 단계별 실행
def _find(result, ckey, variant, curve, case='nominal'):
    for c in result['candidates']:
        if c['key'] == ckey:
            for r in c['runs']:
                if r['variant'] == variant and r['curve'] == curve and r['case'] == case:
                    return r
    return None


def _init_result():
    return dict(
        meta=dict(
            title='챌린지 2 통합 4모드 3-DOF 검증 — 별도 장 ①(p21-ch20) + ③(p21-ch22) 정합',
            date='2027-01-02',
            script='downloads/ch2_verify_integrated_20270102.py',
            base_script='downloads/ch2_verify_4mode_20270102.py (Sim4 stage 0~8 · 질량 · 활주 RK4 · 유도 계승)',
            targets=dict(M_max=10.0, h_min_km=60.0),
            fuel='JP-7 / LOX (JP-7 단독 탄화수소)',
            engine_config='터보램제트(TRJ) + 이중램(DMRJ) + 로켓 — 3엔진 4모드 (LFRJ 미혼입)',
            curves={k: [list(p) for p in v] for k, v in CURVES.items()},
            curve_labels=CURVE_LABEL,
            trj_curve=TRJ_CURVE,
            cutoff_M=CUTOFF_M,
            takeoff_limits=dict(tire_kmh=TAKEOFF_LIMIT_KMH, stop_km_mu030=STOP_LIMIT_KM, tw_min=TW_MIN),
            dt=dict(powered=T.DT, kick=0.05, coast_glide=0.15, chute=0.05),
            main_line='실측 DMRJ(measured) × 질량식 A(=B, 중복 0.000 kg) × 3안 ①②③',
            factorial=dict(candidates=3, mass_variants=2, curves=2, sensitivity_cases=9,
                           total_runs=108,
                           note='3안 × {A,B} × {measured,corrected} × {8종 민감도 + 참고 가혹 5중} = 108회 3-DOF 재적분'),
            mass_variants={'A': 'p21-ch20 질량식 그대로 (보수)',
                           'B': '이중 계산 제거식: A 에서 중복 검증분 DOUBLE_COUNT_KG=0.000 kg 차감 → B≡A'},
        ),
        mass_ledger=dict(
            dry_base=VEH_DRY_BASE,
            subtotal=round(SUBTOTAL_KG, 3),
            parts_kg=PARTS_KG,
            growth_margin=round(GROWTH_MARGIN, 3),
            allocations=GROWTH_ALLOC,
            allocated_total=GROWTH_ALLOC_TOTAL,
            residual_after_alloc=GROWTH_RESIDUAL,
            overlap_audit=[dict(item=a, kg=b, charged_again=c, reason=d) for a, b, c, d in OVERLAP_AUDIT],
            duplicate_kg_verified=DOUBLE_COUNT_KG,
            duplicate_items=[],
            conclusion=('p21-ch20 질량식 dry = 233.013 + D + dm_w + dEng + dR + dFr + extra + St (+dR_extra) 은 '
                        '성장 여유 21.183 kg 안에 이미 배분된 20.39 kg(TVC 3.65 · TPS +0.87 · 가변 흡입구 8.12 · '
                        'TRJ 파생 5.75 · 대차 하드포인트 2.00)을 다시 더한 항목이 0.000 kg 이다 → 이중 계산 없음, B ≡ A. '
                        'p21-ch22 가 제거한 이중 계산은 p21-ch12 델타 앵커(−112 m/s = −88.19 하드웨어 −12 대차) 쪽에만 있었고, '
                        'p21-ch20 은 처음부터 절대 3-DOF 적분이라 그 앵커를 쓰지 않았다.'),
            ch12_double_count_kg=DC_CH12_KG,
            growth_alloc_total_kg=DC_ALL_KG,
            anchor=dict(anchor_M0=ANCHOR_M0, dry=VEH_DRY_BASE, jp7=VEH['jp7_load_kg'], rp=ANCHOR_RP,
                        reserve=VEH['reserve_kg'], unexplained=UNEXPLAINED_KG,
                        reserve_missing_total=RESERVE_MISSING,
                        note=('기준 차량(닫힌 해 A, 503.8 kg)의 비추진제 잔여분은 예비 9.6 + 미기재 0.915 = 10.515 kg. '
                              'p21-ch20 3-DOF 시작 질량 M0 = dry + jp7 + rp_total 에는 이 10.515 kg 이 없다(과소 계상 방향). '
                              '그래서 감사 변형 V_RESERVE 로 복원 결과를 함께 계산한다.')),
            ch20_delta_items={p['key']: dry_delta_items(p) for p in CANDIDATES},
        ),
        candidates=[],
        audit_variants={},
        curve_variants={},
        mhand_sweep={},
        convergence={},
        ch22_reference=CH22_REF_DATA,
    )


def run_main_stage(result, aero_cache):
    cases = SENS_CASES + [STRESS_CASE]
    for p in CANDIDATES:
        cand_out = dict(key=p['key'], label=p['label'], params=dict(p), runs=[], traj={})
        print('=' * 112)
        print('%s  (kS %.2f · 유로×%.2f · 로켓 %.1f kN·%.0f s · D %.0f · P +%.0f · JP-7 +%.0f · M_hand %.1f)'
              % (p['label'], p['kS'], p['eng_scale'], p['F_rock_kn'], p['Isp'], p['D'], p['P'], p['jp7_add'], p['mh']))
        for variant in ('A', 'B'):
            for curve in ('measured', 'corrected'):
                for sens in cases:
                    r = run_case(p, sens, aero_cache, variant=variant, curve=curve)
                    rows = r.pop('_rows')
                    tl = r.pop('timeline')
                    if sens['key'] == 'nominal':
                        r['timeline'] = tl
                        cand_out['traj']['%s_%s' % (variant, curve)] = compact_traj(rows)
                    cand_out['runs'].append(r)
                    print('  [%s|%-9s|%-9s] M %.3f h %5.2f km | 이륙 %5.1f km/h 중단 %.2f km T/W %.3f | %s'
                          % (variant, curve, sens['key'], r['M_max'], r['h_max_km'],
                             r['takeoff']['v_lof_kmh'], r['takeoff']['stop_hi_km'], r['takeoff']['tw'],
                             'PASS' if r['ok_all'] else ('FAIL(임무)' if r['ok_takeoff'] else 'FAIL(이륙)')))
        result['candidates'].append(cand_out)
    return result


def run_extras_stage(result, aero_cache):
    cases = SENS_CASES + [STRESS_CASE]

    # ---- 1) 감사 변형: (a) ch12식 이중 계상 재현 (b) 성장 여유 전액 재가산 (c) 예비+미기재 복원
    av = {}
    for p in CANDIDATES:
        for tag, extra in (('V_DC1587_ch12_double_count', DC_CH12_KG), ('V_DC2039_growth_alloc_all', DC_ALL_KG)):
            r = run_case(p, SENS_CASES[0], aero_cache, variant='A', curve='measured', extra_dry=extra)
            r.pop('_rows'); r.pop('timeline')
            av.setdefault(tag, []).append(r)
            print('  [감사 %-28s] %s +%5.2f kg → M %.3f h %.2f km | %s'
                  % (tag, p['key'], extra, r['M_max'], r['h_max_km'], 'PASS' if r['ok_all'] else 'FAIL(임무)'))
        for sens in cases:
            r = run_case(p, sens, aero_cache, variant='A', curve='measured', extra_dry=RESERVE_MISSING)
            r.pop('_rows'); r.pop('timeline')
            av.setdefault('V_RESERVE_restore', []).append(r)
            print('  [감사 V_RESERVE +%.3f kg] %s %-9s → M %.3f h %.2f km | %s'
                  % (RESERVE_MISSING, p['key'], sens['key'], r['M_max'], r['h_max_km'],
                     'PASS' if r['ok_all'] else 'FAIL(임무)'))
        # 로켓 Isp 335 s (p21-ch22 값) 대조
        p335 = dict(p); p335['Isp'] = 335.0
        r = run_case(p335, SENS_CASES[0], aero_cache, variant='A', curve='measured')
        r.pop('_rows'); r.pop('timeline')
        av.setdefault('V_ISP335_ch22_rocket', []).append(r)
        print('  [감사 V_ISP335 로켓 335 s] %s → M %.3f h %.2f km | %s'
              % (p['key'], r['M_max'], r['h_max_km'], 'PASS' if r['ok_all'] else 'FAIL(임무)'))
    result['audit_variants'] = av

    # ---- 2) 곡선 변형 (ch22 measured / ch22 1D model) 명목
    cv = {}
    for p in CANDIDATES:
        for curve in ('ch22_measured', 'ch22_model'):
            r = run_case(p, SENS_CASES[0], aero_cache, variant='A', curve=curve)
            r.pop('_rows'); r.pop('timeline')
            cv.setdefault(curve, []).append(r)
            print('  [곡선변형 %-12s] %s → M %.3f h %.2f km DMRJ끝 M %.3f (%s, JP-7 잔 %.2f) | %s'
                  % (curve, p['key'], r['M_max'], r['h_max_km'], r['dmrj_end_M'], r['dmrj_end_by'],
                     r['jp7_left_at_dmrj_end'], 'PASS' if r['ok_all'] else 'FAIL(임무)'))
    result['curve_variants'] = cv

    # ---- 3) M_hand 스윕
    sw = {}
    for p in CANDIDATES:
        for curve in ('measured', 'corrected'):
            lst = []
            mhs = sorted(set([p['mh'], 4.8, 5.0, 5.2, 5.5, 6.0]))
            for mh in mhs:
                p2 = dict(p); p2['mh'] = mh
                r = run_case(p2, SENS_CASES[0], aero_cache, variant='A', curve=curve)
                r.pop('_rows'); r.pop('timeline')
                lst.append(dict(mh=mh, M_max=r['M_max'], h_max_km=r['h_max_km'], dmrj_end_M=r['dmrj_end_M'],
                                dmrj_end_by=r['dmrj_end_by'], jp7_left=r['jp7_left_at_dmrj_end'],
                                rp_left=r['rp_left_at_burnout'], M_at_h60=r['M_at_h60'], h_at_M10_km=r['h_at_M10_km'],
                                t_burnout=r['t_burnout'], t_Mmax=r['t_Mmax'], h_at_Mmax_km=r['h_at_Mmax_km'],
                                ok_all=r['ok_all'], m0=r['takeoff']['m0_to'], dry=r['mass']['dry']))
                print('  [M_hand %-9s] %s mh %.2f → M %.3f h %.2f km DMRJ끝 %.3f (%s, JP-7 잔 %.2f) 정점 t %.0f s'
                      % (curve, p['key'], mh, r['M_max'], r['h_max_km'], r['dmrj_end_M'], r['dmrj_end_by'],
                         r['jp7_left_at_dmrj_end'], r['t_Mmax']))
            sw['%s|%s' % (p['key'], curve)] = lst
    result['mhand_sweep'] = sw

    # ---- 4) 수치 수렴 (① A, measured·corrected, dt 0.25 → 0.125 s)
    conv = {}
    dt0 = T.DT
    T.DT = 0.125
    for curve in ('measured', 'corrected'):
        r = run_case(CANDIDATES[0], SENS_CASES[0], aero_cache, variant='A', curve=curve)
        r.pop('_rows'); r.pop('timeline')
        rn = _find(result, 'A', 'A', curve, 'nominal')
        conv[curve] = dict(dt_coarse=dt0, dt_fine=0.125,
                           M_max_coarse=rn['M_max'], M_max_fine=r['M_max'], dM=round(r['M_max'] - rn['M_max'], 4),
                           h_max_coarse=rn['h_max_km'], h_max_fine=r['h_max_km'], dh_km=round(r['h_max_km'] - rn['h_max_km'], 3),
                           dm_kick_coarse=rn['dm_kick'], dm_kick_fine=r['dm_kick'])
        print('  [수렴 %s] dt %.3f→0.125: M %.4f→%.4f (Δ%.4f), h %.2f→%.2f km'
              % (curve, dt0, rn['M_max'], r['M_max'], conv[curve]['dM'], rn['h_max_km'], r['h_max_km']))
    T.DT = dt0
    result['convergence'] = conv

    # ---- 5) p21-ch22 참조 (고정 상수)
    result['ch22_reference'] = CH22_REF_DATA

    # ---- 6) 저장 · Markdown 보고서
    json.dump(result, open(OUT_JSON, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    write_md(result)
    print('\nsaved', OUT_JSON)
    print('saved', OUT_MD)
    return result


# ============================================================================ Markdown 보고서
def _t(rows, header):
    out = ['| ' + ' | '.join(header) + ' |', '|' + '|'.join(['---'] * len(header)) + '|']
    for r in rows:
        out.append('| ' + ' | '.join('' if v is None else str(v) for v in r) + ' |')
    return '\n'.join(out)


def write_md(res):
    L = []
    A_ = L.append
    ml = res['mass_ledger']
    cands = res['candidates']
    A_('# 챌린지 2 통합 4모드 3-DOF 검증 보고서 — 별도 장 ①(p21-ch20) + ③(p21-ch22) 정합')
    A_('')
    A_('- 작성일: 2027-01-02 · 스크립트 `ch2_verify_integrated_20270102.py` (기반 `ch2_verify_4mode_20270102.py`, Sim4 stage 0~8 계승)')
    A_('- 목표 M_max ≥ 10.0 · h_max ≥ 60.0 km · JP-7/LOX 단독 · 엔진 구성 TRJ + DMRJ + 로켓(3엔진 4모드)')
    A_('- 요인 배치: 3안 × {A 보수 질량식, B 이중 계산 제거} × {실측 DMRJ, ch22 보정 DMRJ} × {8종 보수 민감도 + 참고 가혹 5중} = 108회 3-DOF 재적분')
    A_('')
    A_('## 0. 한눈 결론')
    A_('')
    rA = _find(res, 'A', 'A', 'measured', 'nominal')
    rB = _find(res, 'A', 'B', 'measured', 'nominal')
    rcA = _find(res, 'A', 'A', 'corrected', 'nominal')
    resv = res['audit_variants'].get('V_RESERVE_restore', [])
    dcv = res['audit_variants'].get('V_DC1587_ch12_double_count', [])
    A_('1. **이중 계산 정밀 해부**: p21-ch22 가 검증한 성장 여유 배분 20.39 kg(TVC 3.65 + TPS +0.87 + 가변 흡입구 8.12 + TRJ 파생 5.75 + 대차 하드포인트 2.00) 은 기준 건조 233.013 kg 의 성장 여유 21.183 kg 안에 이미 들어 있고 잔여는 %.3f kg 이다. p21-ch20 질량식의 가산 항목(D, dm_w, dEng, dR, dFr, St, extra) 중 이 5항목과 겹치는 것은 **%.3f kg (없음)** 이다. 따라서 B(이중 계산 제거) ≡ A 이며 m0·M_max·h_max 차이는 0 이다.' % (ml['residual_after_alloc'], ml['duplicate_kg_verified']))
    A_('2. **메인 3안 (실측 DMRJ 1,000→800 s · A=B)**: ① M_max %.3f · h_max %.2f km (m0 %.1f kg) · ② %.3f · %.2f km (%.1f kg) · ③ %.3f · %.2f km (%.1f kg) — 모두 목표·이륙 3제약 통과.' % (
        _find(res, 'A', 'A', 'measured', 'nominal')['M_max'], _find(res, 'A', 'A', 'measured', 'nominal')['h_max_km'], _find(res, 'A', 'A', 'measured', 'nominal')['takeoff']['m0_to'],
        _find(res, 'B', 'A', 'measured', 'nominal')['M_max'], _find(res, 'B', 'A', 'measured', 'nominal')['h_max_km'], _find(res, 'B', 'A', 'measured', 'nominal')['takeoff']['m0_to'],
        _find(res, 'C', 'A', 'measured', 'nominal')['M_max'], _find(res, 'C', 'A', 'measured', 'nominal')['h_max_km'], _find(res, 'C', 'A', 'measured', 'nominal')['takeoff']['m0_to']))
    def _sw(ckey, mh):
        for x in res['mhand_sweep'][ckey + '|corrected']:
            if abs(x['mh'] - mh) < 1e-9:
                return x
        return None
    _sa, _sb, _sc = _sw('A', 5.2), _sw('B', 5.2), _sw('C', 5.5)
    _s6a, _s6b, _s6c = _sw('A', 6.0), _sw('B', 6.0), _sw('C', 6.0)
    _ma, _mb, _mc = _sw('A', 4.8), _sw('B', 4.9), _sw('C', 5.0)
    A_('3. **ch22 보정 DMRJ 대조 (M_hand 고정 4.8/4.9/5.0)**: ① %.3f · ② %.3f · ③ %.3f — JP-7 이 M_hand 에서 덜 타 잔량이 죽은 질량이 된다(잔량 %.2f / %.2f / %.2f kg). 같은 곡선에서 M_hand 를 JP-7 소진점까지 올리면 ① M_hand %.1f → %.3f · ② %.1f → %.3f · ③ %.1f → %.3f 로 개선되고, M_hand 6.0(로켓 통로를 더 높게 잡음)에서는 %.3f · %.3f · %.3f 이다. 실측 곡선은 반대로 M_hand 4.8/4.9/5.0 이 최적이다(더 높이면 M_max 소폭 하락).' % (
        _find(res, 'A', 'A', 'corrected', 'nominal')['M_max'], _find(res, 'B', 'A', 'corrected', 'nominal')['M_max'], _find(res, 'C', 'A', 'corrected', 'nominal')['M_max'],
        _find(res, 'A', 'A', 'corrected', 'nominal')['jp7_left_at_dmrj_end'], _find(res, 'B', 'A', 'corrected', 'nominal')['jp7_left_at_dmrj_end'], _find(res, 'C', 'A', 'corrected', 'nominal')['jp7_left_at_dmrj_end'],
        _sa['mh'], _sa['M_max'], _sb['mh'], _sb['M_max'], _sc['mh'], _sc['M_max'], _s6a['M_max'], _s6b['M_max'], _s6c['M_max']))
    if resv:
        A_('4. **빠진 질량 복원 감사(V_RESERVE, +%.3f kg = 예비 9.6 + 미기재 %.3f)**: 명목은 ① %.3f · ② %.3f · ③ %.3f 로 통과하나, 요구 8번 복합 보수에서 ① %.3f · ② %.3f · ③ %.3f → ①·② 탈락.' % (
            ml['anchor']['reserve_missing_total'], ml['anchor']['unexplained'],
            resv[0]['M_max'], resv[1]['M_max'], resv[2]['M_max'],
            [x for x in resv if x['case'] == 'combined'][0]['M_max'], [x for x in resv if x['case'] == 'combined'][1]['M_max'], [x for x in resv if x['case'] == 'combined'][2]['M_max']))
    if dcv:
        A_('5. **ch12식 이중 계상 재현(V_DC1587, +15.87 kg = 13.87 하드웨어 + 2.00 대차 하드포인트)**: ① %.3f · ② %.3f · ③ %.3f. (A 질량식에 이 15.87 kg 을 다시 얹은 가상값 — ch20 은 실제로 얹지 않았다.)' % (dcv[0]['M_max'], dcv[1]['M_max'], dcv[2]['M_max']))
    ispv = res['audit_variants'].get('V_ISP335_ch22_rocket', [])
    if ispv:
        A_('6. **로켓 Isp 345→335 s (ch22 값) 대조**: ① %.3f · ② %.3f · ③ %.3f — 명목은 통과하나 ΔM −0.24~−0.27 로 8종 민감도 최상위권과 같은 크기다.' % (ispv[0]['M_max'], ispv[1]['M_max'], ispv[2]['M_max']))
    A_('')
    A_('## 1. 핵심 비교표 — 질량식 A/B × DMRJ 곡선 실측/보정 (명목)')
    A_('')
    rows = []
    for c in cands:
        for variant in ('A', 'B'):
            for curve in ('measured', 'corrected'):
                r = _find(res, c['key'], variant, curve, 'nominal')
                burn = [tl for tl in r['timeline'] if tl['idx'] == 4][0]
                rows.append([c['label'], variant, '실측' if curve == 'measured' else 'ch22 보정',
                             '%.1f' % r['takeoff']['m0_to'], '%.2f' % r['mass']['dry'], '%.3f' % r['M_max'], '%.2f' % r['h_max_km'],
                             '%.3f @ %.2f' % (burn['M1'], burn['h1_km']), r['M_at_h60'], r['h_at_M10_km'],
                             '%.1f' % r['takeoff']['v_lof_kmh'], '%.2f' % r['takeoff']['stop_hi_km'], '%.3f' % r['takeoff']['tw'],
                             'PASS' if r['ok_all'] else 'FAIL'])
    A_(_t(rows, ['안', '질량식', 'DMRJ 곡선', 'm0 kg', '건조 kg', 'M_max', 'h_max km', '소진 M @ h km', 'M@60km', 'h@M10 km', '이륙 km/h', '보수 중단 km', 'T/W', '판정']))
    A_('')
    for label, what in (('A', 'p21-ch20 질량식 그대로 (보수) — dry = 233.013 + D + dm_w + dEng + dR + dFr + extra + St (+dR_extra)'),
                        ('B', '이중 계산 제거식 — A 에서 p21-ch22 검증 중복분 DOUBLE_COUNT_KG = %.3f kg 차감 → A 와 동일' % ml['duplicate_kg_verified'])):
        A_('- 질량식 %s: %s' % (label, what))
    A_('- 단계별 타임라인은 7절, 8종 민감도는 4절(실측 메인)·5절(보정 대조), M_hand 스윕은 3절.')
    A_('')
    A_('## 2. 1 kg 단위 통합 질량 장부 — 이중 계산 여부 정밀 해부')
    A_('')
    A_('### 2-1. 기준 건조 233.013 kg = 소계 211.830 kg + 성장 여유 21.183 kg (challenge2_baseline.json `parts_kg`)')
    A_('')
    rows = [[k, '%.3f' % v] for k, v in ml['parts_kg'].items()]
    rows.append(['소계(여유 제외)', '%.3f' % ml['subtotal']])
    rows.append(['건조 합계', '%.3f' % ml['dry_base']])
    A_(_t(rows, ['구성', 'kg']))
    A_('')
    A_('### 2-2. 성장 여유 21.183 kg 안의 배분 5항목 — 합계 20.39 kg, 잔여 0.793 kg')
    A_('')
    rows = [[a['item'], '%.2f' % a['kg'], '아니오' if not a['charged_again'] else '예(중복)', a['reason']] for a in ml['overlap_audit']]
    rows.append(['배분 합계', '%.2f' % ml['allocated_total'], '', '성장 여유 잔여 %.3f kg' % ml['residual_after_alloc']])
    A_(_t(rows, ['성장 여유 배분 항목', 'kg', 'ch20 질량식에 다시 더함?', '1 kg 단위 대조 근거']))
    A_('')
    A_('### 2-3. p21-ch20 질량식 가산 항목 대조 (A·B 동일)')
    A_('')
    A_('- ch20 질량식 가산 항목(후보별, kg): ' + ' · '.join('%s: %s' % (c['label'], ', '.join('%s %.2f' % (k.split(' ')[0], v) for k, v in ml['ch20_delta_items'][c['key']].items())) for c in cands))
    A_('')
    items_tbl = []
    for c in cands:
        r = _find(res, c['key'], 'A', 'measured', 'nominal')
        m = r['mass']
        items_tbl.append([c['label'], '%.3f' % m['dry_base'], '%.2f' % m['D'], '%.2f' % m['dm_w'], '%.2f' % m['dEng'], '%.2f' % m['dR'],
                          '%.2f' % m['dFr'], '%.2f' % m['St'], '%.2f' % m['extra'], '%.2f' % m['dR_extra'], '%.0f' % m['dup_kg'], '%.2f' % m['dry']])
    A_(_t(items_tbl, ['안', '기준 건조', 'D', 'dm_w', 'dEng', 'dR', 'dFr', 'St', 'extra', 'dR_extra', 'B 중복 차감', '건조 합계']))
    A_('')
    A_('**결론**: 중복 검증분 = **%.3f kg** (5항목 모두 ch20 질량식에 다시 들어가지 않음). 따라서 B 는 A 와 소수점까지 같다: ① m0 %.2f / M_max %.3f / h_max %.2f → B: m0 %.2f / M_max %.3f / h_max %.2f (Δm0 %.3f kg, ΔM %.3f, Δh %.3f km).' % (
        ml['duplicate_kg_verified'], rA['takeoff']['m0_to'], rA['M_max'], rA['h_max_km'], rB['takeoff']['m0_to'], rB['M_max'], rB['h_max_km'],
        rB['takeoff']['m0_to'] - rA['takeoff']['m0_to'], rB['M_max'] - rA['M_max'], rB['h_max_km'] - rA['h_max_km']))
    A_('')
    A_('- p21-ch22 의 exact_recalc: 기준 앵커 +2.5 → 곡률 +15.066 → 터보 연장 −29.692 → **%.4f m/s**. 하드웨어 13.87 kg 을 새로 더하면 −73.185 m/s(로켓 구간) + −15 m/s = −88.185, 대차 −12 m/s 를 더하면 −100.311 → −112.3 m/s 가 되어 이중 계산이었다. ch20 3-DOF 는 이 앵커를 쓰지 않으므로 무관하다.' % res['ch22_reference']['anchor_mps'])
    A_('- 기준 차량(닫힌 해 A 503.8 kg)의 질량 내역: dry 233.013 + JP-7 87.472 + RP 172.8 + 예비 9.6 = 502.885 kg, 미기재 **%.3f kg**. ch20 3-DOF 시작 질량 M0 = dry + jp7 + rp_total 에는 예비 9.6 + 미기재 %.3f = **%.3f kg 이 없다** (과소 계상 방향 — 감사 변형 V_RESERVE 로 정량화).' % (ml['anchor']['unexplained'], ml['anchor']['unexplained'], ml['anchor']['reserve_missing_total']))
    A_('- 성장 여유 안의 가변 흡입구 8.12 kg · TRJ 파생 5.75 kg 은 ch20 에서 A_cap·A_core ×1.30, TRJ_CURVE 로 쓰이지만 질량은 그대로다 — 중복이 아니라 유로 1.30배 확대에 따른 과소 계상 가능성(감사 항목). D −20 kg 도 소계 211.830 kg 에서 차감해야 하며 성장 여유 21.183 kg 을 건드리면 20.39 kg 배분이 성립하지 않는다.')
    A_('')
    A_('### 2-4. 감사 변형 — 가상 이중 계상과 빠진 질량 복원 (실측 DMRJ · A 질량식 · 명목)')
    A_('')
    rows = []
    for tag, nm in (('V_DC1587_ch12_double_count', 'ch12식 이중 계상 +15.87 kg (가상 재현)'),
                    ('V_DC2039_growth_alloc_all', '성장 여유 배분 전액 +20.39 kg (가상 상한)'),
                    ('V_ISP335_ch22_rocket', '로켓 Isp 345→335 s (ch22 값 대조)')):
        arr = res['audit_variants'][tag]
        for i, c in enumerate(cands):
            r = arr[i]
            rows.append([nm, c['label'], '%.2f' % r['takeoff']['m0_to'], '%.3f' % r['M_max'], '%.2f' % r['h_max_km'], 'PASS' if r['ok_all'] else 'FAIL(임무)'])
    arr = res['audit_variants']['V_RESERVE_restore']
    # V_RESERVE runs are appended per candidate in blocks of 9 (cases order)
    ncase = len(SENS_CASES) + 1
    for i, c in enumerate(cands):
        for j, case in enumerate(SENS_CASES + [STRESS_CASE]):
            r = arr[i * ncase + j]
            if case['key'] in ('nominal', 'combined', 'stress'):
                rows.append(['예비+미기재 복원 +%.3f kg' % ml['anchor']['reserve_missing_total'], c['label'] + ' · ' + case['label'][:14],
                             '%.2f' % r['takeoff']['m0_to'], '%.3f' % r['M_max'], '%.2f' % r['h_max_km'], 'PASS' if r['ok_all'] else 'FAIL(임무)'])
    A_(_t(rows, ['감사 변형', '안 · 케이스', 'm0 kg', 'M_max', 'h_max km', '판정']))
    A_('')
    A_('## 3. M_hand 스윕 — 실측 vs 보정 DMRJ 의 최적 전환점 (명목 · A)')
    A_('')
    for key in ('A', 'B', 'C'):
        for curve in ('measured', 'corrected'):
            A_('**%s · %s**' % (key, '실측' if curve == 'measured' else 'ch22 보정'))
            A_('')
            rows = []
            for x in res['mhand_sweep']['%s|%s' % (key, curve)]:
                rows.append(['%.2f' % x['mh'], '%.3f' % x['M_max'], '%.2f' % x['h_max_km'], '%.3f' % x['dmrj_end_M'], x['dmrj_end_by'],
                             '%.2f' % x['jp7_left'], '%.2f' % x['rp_left'], x['M_at_h60'], x['h_at_M10_km'], '%.0f' % x['t_Mmax'],
                             'PASS' if x['ok_all'] else 'FAIL'])
            A_(_t(rows, ['M_hand', 'M_max', 'h_max km', 'DMRJ 끝 M', '전환 사유', 'JP-7 잔 kg', '로켓 잔 kg', 'M@60km', 'h@M10 km', '정점 t s', '판정']))
            A_('')
    A_('## 4. 8종 보수 민감도 감사 + 가혹 5중 — 실측 DMRJ (메인 · A=B)')
    A_('')
    case_labels = [c['label'] for c in SENS_CASES] + [STRESS_CASE['label']]
    case_keys = [c['key'] for c in SENS_CASES] + [STRESS_CASE['key']]
    rows = []
    for i, lab in enumerate(case_labels):
        row = [lab]
        for c in cands:
            r = _find(res, c['key'], 'A', 'measured', case_keys[i])
            row += ['%.3f' % r['M_max'], '%.2f' % r['h_max_km'], ('PASS' if r['ok_all'] else 'FAIL')]
        rows.append(row)
    A_(_t(rows, ['케이스', '① M_max', '① h_max', '① 판정', '② M_max', '② h_max', '② 판정', '③ M_max', '③ h_max', '③ 판정']))
    A_('')
    A_('- 질량식 B(이중 계산 제거)는 A 와 전 케이스 동일(중복 0.000 kg).')
    A_('- 이륙 3제약(타이어 ≤ 427 km/h · 보수 중단 ≤ 3.5 km · T/W ≥ 0.55):')
    A_('')
    rows = []
    for i, lab in enumerate(case_labels):
        row = [lab]
        for c in cands:
            r = _find(res, c['key'], 'A', 'measured', case_keys[i])
            row.append('%.1f / %.2f / %.3f' % (r['takeoff']['v_lof_kmh'], r['takeoff']['stop_hi_km'], r['takeoff']['tw']))
        rows.append(row)
    A_(_t(rows, ['케이스', '① 이륙/중단/TW', '② 이륙/중단/TW', '③ 이륙/중단/TW']))
    A_('')
    A_('## 5. 8종 보수 민감도 — ch22 보정 DMRJ 대조 (M_hand 고정 4.8/4.9/5.0)')
    A_('')
    rows = []
    for i, lab in enumerate(case_labels):
        row = [lab]
        for c in cands:
            r = _find(res, c['key'], 'A', 'corrected', case_keys[i])
            row.append('%.3f / %.2f / %s' % (r['M_max'], r['h_max_km'], 'PASS' if r['ok_all'] else 'FAIL'))
        rows.append(row)
    A_(_t(rows, ['케이스', '① M_max / h_max / 판정', '② M_max / h_max / 판정', '③ M_max / h_max / 판정']))
    A_('')
    A_('## 6. 곡선 변형 참고 — ch22 실측 환산 · ch22 1D 모델 (명목 · A)')
    A_('')
    rows = []
    for curve in ('ch22_measured', 'ch22_model'):
        for i, c in enumerate(cands):
            r = res['curve_variants'][curve][i]
            rows.append([CURVE_LABEL[curve].split(':')[0], c['label'], '%.3f' % r['M_max'], '%.2f' % r['h_max_km'], '%.3f' % r['dmrj_end_M'],
                         r['dmrj_end_by'], '%.2f' % r['jp7_left_at_dmrj_end'], 'PASS' if r['ok_all'] else 'FAIL(임무)'])
    A_(_t(rows, ['곡선', '안', 'M_max', 'h_max km', 'DMRJ 끝 M', '전환 사유', 'JP-7 잔 kg', '판정']))
    A_('')
    A_('## 7. 단계별 타임라인 (명목 · 실측 DMRJ · A=B)')
    A_('')
    for c in cands:
        r = _find(res, c['key'], 'A', 'measured', 'nominal')
        A_('### %s' % c['label'])
        A_('')
        rows = []
        for tl in r['timeline']:
            rows.append([tl['name'], '%.2f–%.2f' % (tl['t0'], tl['t1']), '%.2f' % tl['dur'], '%.3f→%.3f' % (tl['M0'], tl['M1']),
                         '%.2f→%.2f' % (tl['h0_km'], tl['h1_km']), '%.2f' % tl['jp7_used'], '%.2f' % tl['rp_used'],
                         '%.2f' % tl['a_avg_mps2'], '%.2f' % tl['q_max_kPa'], tl['isp_mean_s'], '%.1f→%.1f' % (tl['m0'], tl['m1'])])
        A_(_t(rows, ['단계', 't 구간 s', '지속 s', '마하', '고도 km', 'JP-7 kg', 'RP kg', '평균가속 m/s²', 'q_max kPa', '평균 Isp s', '질량 kg']))
        A_('')
    A_('## 8. p21-ch22 자체 결과 대조 (별도 틀: 통로 점질량 · Δv 마진 [m/s])')
    A_('')
    c22 = res['ch22_reference']
    A_('- 앵커 %.4f m/s · M0 %.2f kg · 이륙 %.1f km/h · 활주 %.0f m · T/W %.3f' % (c22['anchor_mps'], c22['integration']['M0'], c22['integration']['takeoff']['Vlof'] * 3.6, c22['integration']['takeoff']['roll_m'], c22['integration']['takeoff']['TW']))
    A_('')
    rows = []
    for k in ('nominal', 'corrected', 'measured'):
        rows.append([k, '%.1f' % c22['integration']['cases'][k], '%.3f' % c22['integration']['cases_M_at_burnout'][k], '%.2f' % c22['integration']['cases_h_at_burnout'][k]])
    A_(_t(rows, ['케이스', '마진 m/s', '로켓 소진 시 M', '소진 고도 km']))
    A_('')
    rc = c22['recovery']['corrected_JP7_15_RP_10']
    A_('- 회복 조합(보정 DMRJ + JP-7 +15 kg + 로켓 +10 kg): 마진 %.1f m/s · m0 %.2f kg · 이륙 %.1f km/h · 활주 %.0f m · T/W %.3f · M 10 도달 t %.1f s @ h %.2f km · 로켓 소진 M %.3f @ %.2f km' % (
        rc['margin'], rc['m0'], rc['takeoff_kmh'], rc['roll_m'], rc['TW'], rc['t_M10'], rc['h_M10_km'], rc['burnout_M'], rc['burnout_h_km']))
    A_('- p21-ch22 한계: ' + ' / '.join(c22['article_limits']))
    A_('')
    A_('## 9. 수치 수렴 점검 (① A, dt 0.25 → 0.125 s)')
    A_('')
    rows = []
    for curve, x in res['convergence'].items():
        rows.append([curve, '%.3f→%.3f' % (x['M_max_coarse'], x['M_max_fine']), '%.4f' % x['dM'], '%.2f→%.2f' % (x['h_max_coarse'], x['h_max_fine']), '%.3f' % x['dh_km'], '%.2f→%.2f' % (x['dm_kick_coarse'], x['dm_kick_fine'])])
    A_(_t(rows, ['곡선', 'M_max', 'ΔM', 'h_max km', 'Δh km', '킥 추진제 kg']))
    A_('')
    A_('## 10. 재현 방법 · 파일')
    A_('')
    A_('- `ch2_verify_integrated_20270102.py` — 이 보고서·JSON·그림의 원본 스크립트 (Python 3 표준 라이브러리만, 전체 약 4분; `main`/`extras` 단계 실행 지원)')
    A_('- `ch2_verify_integrated_20270102.json` — 전체 결과 (108회 요인 배치 + 감사 변형 + 곡선 변형 + M_hand 스윕 + 수렴 + ch22 참조)')
    A_('- `ch2_make_integrated_chart_20270102.py` → `ch2-integrated-4mode-20270102.png` — 그림')
    A_('- 기반: `ch2_verify_4mode_20270102.py` · `tmp-ch2-fix/traj3/traj3_mod.py` · `tmp-ch2-fix/takeoff_calc.py` · `tmp-ch2-fix/wing_scale_tradeoff.py` · `tmp-ch2-fix/traj3/challenge2_baseline.json` · `aero_db_v0.1.csv`')
    A_('')
    open(OUT_MD, 'w', encoding='utf-8').write('\n'.join(L))


def main(stage='all'):
    aero_cache = {}
    if stage == 'extras':
        result = json.load(open(STAGE_JSON, encoding='utf-8'))
        return run_extras_stage(result, aero_cache)
    result = _init_result()
    run_main_stage(result, aero_cache)
    if stage == 'main':
        json.dump(result, open(STAGE_JSON, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
        print('\nstage main saved', STAGE_JSON)
        return result
    return run_extras_stage(result, aero_cache)


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'all')
