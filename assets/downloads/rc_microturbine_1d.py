# -*- coding: utf-8 -*-
"""
RC 가스터빈(마이크로 터보제트) 1D 브레이튼 사이클 · 비행 조건 스윕
— 「바람과 불의 공학」 ★ 축소형 챌린지 별도 장(TDLAS급 심화) 부속 스크립트

스테이션
  0 자유류(비행) · 1 흡입구 출구(=압축기 입구) · 2 압축기 출구
  3 연소기 출구 · 3m 혼합기 출구(=터빈 입구) · 4 터빈 출구 · 5 노즐 출구

가정(기본값 = 실측 2기로 맞춘 '손실 모델')
  공기 cp_a 1.005 kJ/(kg·K) · R 287, 연소가스 cp_g 1.147 kJ/(kg·K) · R_g 287.6
  JP-7/케로신 LHV 43.0 MJ/kg · 연소효율 0.98 · 기계효율 0.99
  ηc 0.78 · ηt 0.78 · 연소기 압력손실계수 k 0.07 · 냉각 블리드 b 0.05 · 노즐 ηj 0.96
  흡입구 압력회복 0.98 · 노즐은 고정 수렴(목에서 막히면 M=1)

출력
  assets/fig1_ts_cycle.png     설계점 T–s 선도
  assets/fig2_validate.png     실측 대비 검증 · 손실 분해
  assets/fig3_mach_sweep.png   비행 마하 스윕
  assets/fig4_param_map.png    압축비 × 터빈입구온도 지도
  rc_microturbine_1d.csv       전체 수치
"""
import math, os, csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm

HERE = os.path.dirname(os.path.abspath(__file__))
ASSETS = os.path.abspath(os.path.join(HERE, '..', 'assets'))
os.makedirs(ASSETS, exist_ok=True)

for p in ('/workspace/.fontcache/NotoSansKR-Regular.ttf',
          '/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf'):
    if os.path.exists(p):
        fm.fontManager.addfont(p)
        plt.rcParams['font.family'] = fm.FontProperties(fname=p).get_name()
        break
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.size'] = 9.5
plt.rcParams['axes.linewidth'] = 0.8
plt.rcParams['axes.edgecolor'] = '#333333'

CP_A, CP_G = 1005.0, 1147.0
R_A, R_G = 287.0, 287.6
GAM_A = CP_A / (CP_A - R_A)          # 1.400
GAM_G = CP_G / (CP_G - R_G)          # 1.334
LHV = 43.0e6
PR_CRIT = ((GAM_G + 1.0) / 2.0) ** (GAM_G / (GAM_G - 1.0))   # 1.853

# 실측 2기(JetCat 80 SE · 250 N급 카탈로그)로 맞춘 손실 모델
CAL = dict(eta_c=0.78, eta_t=0.78, eta_b=0.98, k_dp=0.07, bleed=0.05,
           eta_j=0.96, eta_m=0.99, rec=0.98)
# 비교용 '이상 사이클'
IDEAL = dict(eta_c=1.0, eta_t=1.0, eta_b=1.0, k_dp=0.0, bleed=0.0,
             eta_j=1.0, eta_m=1.0, rec=1.0)


def atmosphere(h_m):
    """ISA — 11 km까지(대류권), 그 위 등온층 근사. 반환 (P Pa, T K)"""
    if h_m <= 11000.0:
        T = 288.15 - 0.0065 * h_m
        P = 101325.0 * (T / 288.15) ** (9.80665 / (0.0065 * 287.0))
    else:
        T11 = 288.15 - 0.0065 * 11000.0
        P11 = 101325.0 * (T11 / 288.15) ** (9.80665 / (0.0065 * 287.0))
        T = T11
        P = P11 * math.exp(-9.80665 * (h_m - 11000.0) / (287.0 * T11))
    return P, T


def cycle(PR=3.8, T4=1250.0, m_dot=0.47, M0=0.0, alt_m=0.0, **kw):
    """1D 브레이튼 사이클 1점."""
    p = dict(CAL); p.update(kw)
    eta_c, eta_t, eta_b = p['eta_c'], p['eta_t'], p['eta_b']
    k_dp, bleed, eta_j, eta_m, rec = p['k_dp'], p['bleed'], p['eta_j'], p['eta_m'], p['rec']

    Pa, Ta = atmosphere(alt_m)
    V0 = M0 * math.sqrt(GAM_A * R_A * Ta)
    t_ram = 1.0 + 0.5 * (GAM_A - 1.0) * M0 * M0
    T02 = Ta * t_ram
    P02 = Pa * t_ram ** (GAM_A / (GAM_A - 1.0))
    T1, P1 = T02, P02 * rec

    # 압축기
    T3 = T1 * (1.0 + (PR ** ((GAM_A - 1.0) / GAM_A) - 1.0) / eta_c)
    P3 = P1 * PR
    w_c = CP_A * (T3 - T1)

    # 연소기 (블리드는 연소기를 우회) — 에너지 평형으로 연료-공기비 역산
    m_core = 1.0 - bleed
    f = m_core * (CP_G * T4 - CP_A * T3) / (eta_b * LHV - CP_G * T4)
    P4 = P3 * (1.0 - k_dp)

    # 혼합기 (터빈 입구)
    m_tot = m_core + f
    T4m = (m_tot * CP_G * T4 + bleed * CP_A * T3) / (m_tot * CP_G + bleed * CP_A)
    P4m = P4 * (1.0 - 0.005 * bleed)

    # 터빈 — 압축기 일 + 기계손실
    w_t = w_c / eta_m
    T5 = T4m - w_t / CP_G
    pr_t = (1.0 - (1.0 - T5 / T4m) / eta_t) ** (-GAM_G / (GAM_G - 1.0))
    P5 = P4m / pr_t

    # 노즐 — 고정 수렴, 임계압력비 넘으면 목에서 막힌다
    m_exit = m_tot + bleed
    pr_n = P5 / Pa
    choked = pr_n > PR_CRIT
    if choked:
        T_e = T5 * 2.0 / (GAM_G + 1.0)
        Ve = math.sqrt(eta_j * 2.0 * CP_G * (T5 - T_e))
        P_e = P5 / PR_CRIT
        A_e = m_exit * m_dot / (P_e / (R_G * T_e) * Ve)
        p_thrust = (P_e - Pa) * A_e
    elif pr_n > 1.0:
        T_is = T5 / pr_n ** ((GAM_G - 1.0) / GAM_G)
        Ve = math.sqrt(max(0.0, 2.0 * eta_j * CP_G * (T5 - T_is)))
        T_e = T5 - eta_j * (T5 - T_is)
        A_e = m_exit * m_dot / (Pa / (R_G * T_e) * Ve) if Ve > 0 else float('nan')
        p_thrust = 0.0
    else:
        T_e, Ve, A_e, p_thrust = T5, 0.0, float('nan'), 0.0

    F_spec = m_exit * Ve - V0 + p_thrust / m_dot
    F = m_dot * F_spec
    m_f = f * m_core * m_dot
    TSFC = m_f * 3600.0 / F if F > 1e-6 else float('nan')
    Isp = F / (m_f * 9.80665) if m_f > 0 else float('nan')
    return dict(Pa=Pa, Ta=Ta, V0=V0, T02=T02, T1=T1, T3=T3, P3=P3,
                T4=T4, T4m=T4m, T5=T5, P5=P5, pr_t=pr_t, Te=T_e, Ve=Ve, Ae=A_e,
                f=f, fuel=m_f, F=F, F_spec=F_spec, TSFC=TSFC, Isp=Isp,
                PR=PR, m_dot=m_dot, M0=M0, alt=alt_m, choked=choked,
                w_c=w_c / 1000.0, choked_ratio=pr_n)


def solve_T4(target_F, **kw):
    """추력 목표에 맞는 터빈 입구 온도 역산(이분법)."""
    lo, hi = 600.0, 1800.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if cycle(T4=mid, **kw)['F'] < target_F:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------- 1. 설계점 (챌린지 1 기준 엔진, 250 N급) -------------------------
DESIGN = cycle(PR=3.8, T4=1250.0, m_dot=0.47)
DESIGN_IDEAL = cycle(PR=3.8, T4=1250.0, m_dot=0.47, **IDEAL)

# ---------- 2. 실측 검증 ---------------------------------------------------
# Vouros et al. 2025 (Energies 18(18) 4824) JetCat 80 SE — 실측 최대: 추력 80 N, 공기 0.32 kg/s,
# 압축비 2.165, 연료 20 L/h(790 kg/m3 → 4.39 g/s). 카탈로그: 0.24 kg/s · TSFC 0.150 kg/(N·h)
JT = dict(eta_c=0.78, eta_t=0.78, eta_b=0.98, k_dp=0.07, bleed=0.05, eta_j=0.96)
T4_meas = solve_T4(80.0, PR=2.165, m_dot=0.32, **JT)
R_meas = cycle(PR=2.165, T4=T4_meas, m_dot=0.32, **JT)
fuel_meas = 20.0 / 3.6e6 * 790.0 * 1000.0          # g/s
T4_cat = solve_T4(80.0, PR=2.165, m_dot=0.24, **JT)
R_cat = cycle(PR=2.165, T4=T4_cat, m_dot=0.24, **JT)

# 회전수별 점(문헌 그림 4 곡선에서 읽은 어림값 — 검증용)
RPM = [35000, 50000, 65000, 80000, 95000, 105000, 120000]
THRUST_MEAS = [3, 12, 25, 40, 55, 68, 80]
TSFC_MEAS = [0.42, 0.33, 0.26, 0.22, 0.19, 0.17, 0.16]
PR_AT = [1.30, 1.45, 1.65, 1.85, 2.00, 2.10, 2.165]
MD_AT = [0.055, 0.10, 0.155, 0.21, 0.26, 0.29, 0.32]
THRUST_CALC, TSFC_CALC, T4_OP, FUEL_MEAS_PTS, FUEL_CALC_PTS = [], [], [], [], []
for pr, md, Fm, Tm in zip(PR_AT, MD_AT, THRUST_MEAS, TSFC_MEAS):
    t4 = solve_T4(float(Fm), PR=pr, m_dot=md, **JT)
    rr = cycle(PR=pr, T4=t4, m_dot=md, **JT)
    T4_OP.append(t4)
    FUEL_MEAS_PTS.append(Tm * Fm / 3600.0 * 1000.0)    # g/s
    FUEL_CALC_PTS.append(rr['fuel'] * 1000.0)
    THRUST_CALC.append(rr['F'])
    TSFC_CALC.append(rr['TSFC'])

# ---------- 3. 비행 마하 스윕 ----------------------------------------------
def flight_point(M, alt, PR=3.8, T4=1250.0, md_sl=0.47, **kw):
    """고정 크기 엔진: 압축기가 질식한다고 보고 질량유량을 P1/√T1 에 비례시킨다."""
    md = md_sl
    for _ in range(12):
        r = cycle(PR=PR, T4=T4, m_dot=md, M0=M, alt_m=alt, **kw)
        p1, t1 = r['Pa'] * (1 + 0.2 * M * M) * 0.98, r['T02']
        md_new = md_sl * (p1 / 101325.0) * math.sqrt(288.15 / t1)
        if abs(md_new - md) < 1e-5:
            md = md_new
            break
        md = md_new
    return cycle(PR=PR, T4=T4, m_dot=md, M0=M, alt_m=alt, **kw)


SWEEP = []
for alt in (0.0, 6000.0, 11000.0):
    for i in range(0, 45):
        M = i * 0.05
        r = flight_point(M, alt)
        r['case'] = f'flight_{int(alt)}m'
        SWEEP.append(r)

# 운전선(정지 상태, 회전수 대신 압축비·유량으로 표현)
OPS = [('idle', 1.35, 0.10, 900.0), ('40%', 1.70, 0.17, 980.0), ('60%', 2.20, 0.26, 1060.0),
       ('80%', 3.00, 0.38, 1150.0), ('100%', 3.80, 0.47, 1250.0)]
OP_ROWS = []
for name, pr, md, t4 in OPS:
    r = cycle(PR=pr, T4=t4, m_dot=md)
    OP_ROWS.append(dict(name=name, PR=pr, m_dot=md, T4=t4, **{k: r[k] for k in
                     ('T3', 'T5', 'Te', 'Ve', 'F', 'TSFC', 'fuel', 'choked')}))

# ---------- 4. 압축비 × 터빈입구온도 지도 ----------------------------------
PMAP = []
for pr in (2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5):
    for t4 in (900, 1000, 1100, 1200, 1300):
        r = cycle(PR=pr, T4=float(t4), m_dot=0.47)
        PMAP.append((pr, t4, r['TSFC'], r['F_spec'], r['T3'], r['T5']))

# ---------- 5. 그림 -------------------------------------------------------
# (1) T–s
d = DESIGN
s1 = 0.0
pts = [(d['T1'], s1)]
pts.append((d['T3'], CP_A * math.log(d['T3'] / d['T1'])))
pts.append((d['T4'], pts[-1][1] + CP_G * math.log(d['T4'] / d['T3'])))
pts.append((d['T5'], pts[-1][1] + CP_G * math.log(d['T5'] / d['T4'])))
fig, ax = plt.subplots(figsize=(7.6, 4.4), dpi=200)
ax.plot([p[1] for p in pts[:2]], [p[0] for p in pts[:2]], '-', color='#1e40af', lw=2.6, label='① 압축기')
ax.plot([p[1] for p in pts[1:3]], [p[0] for p in pts[1:3]], '-', color='#b91c1c', lw=2.6, label='② 연소기')
ax.plot([p[1] for p in pts[2:4]], [p[0] for p in pts[2:4]], '-', color='#0f766e', lw=2.6, label='③ 터빈')
ax.plot([pts[3][1], pts[3][1] + 40], [pts[3][0], d['Te']], '--', color='#0f766e', lw=1.6, label='④ 노즐(대기압까지 팽창)')
for (T, s_pt) in pts:
    ax.plot(s_pt, T, 'o', color='#111827', ms=5.5)
notes = [(pts[0], '1  흡입구  288 K', 120, -40),
         (pts[1], '2  압축기 출구  466 K', -430, 92),
         (pts[2], '3  연소기 출구  1,250 K', -560, 62),
         (pts[3], '4  터빈 출구  1,064 K', 120, -48)]
for (T, s_pt), lab, dx, dy in notes:
    ax.annotate(lab, xy=(s_pt, T), xytext=(s_pt + dx, T + dy),
                fontsize=8.6, ha='left', va='center', color='#111827',
                arrowprops=dict(arrowstyle='-', lw=0.7, color='#6b7280', shrinkA=2, shrinkB=4))
ax.set_xlabel('엔트로피 s [J/(kg·K)] — 흡입구를 0으로 둔 상대값')
ax.set_ylabel('온도 T [K]')
ax.set_title('RC 터보제트 250 N급 설계점의 T–s 선도 — PR 3.8 · T4 1,250 K · 0 m 정지 · 공기 0.47 kg/s',
             fontsize=10.2)
ax.grid(alpha=0.22, lw=0.6)
ax.set_xlim(-120, 2000)
ax.set_ylim(200, 1400)
ax.legend(frameon=False, fontsize=8.4, loc='lower right')
fig.savefig(os.path.join(ASSETS, 'fig1_ts_cycle.png'))
plt.close(fig)

# (2) 실측 검증 — 압축비·공기유량·추력을 받아 T4를 역산하고 연료유량을 맞춰 본다
fig, axs = plt.subplots(1, 3, figsize=(7.6, 3.0), dpi=200)
axs[0].plot(RPM, T4_OP, 'o-', color='#b91c1c', ms=4, lw=1.6)
axs[0].axhline(1250.0, color='#1e40af', ls='--', lw=1.2)
axs[0].annotate('설계점 1,250 K', (76000, 1258), color='#1e40af', fontsize=7.4, va='top')
axs[0].set_xlabel('회전수 [rpm]'); axs[0].set_ylabel('역산 T4 [K]')
axs[0].set_title('운전선 — 회전수에 따른 T4', fontsize=9.5)
axs[1].plot(RPM, FUEL_MEAS_PTS, 'o-', color='#b91c1c', ms=4, lw=1.6, label='실측(추력×TSFC)')
axs[1].plot(RPM, FUEL_CALC_PTS, 's--', color='#1e40af', ms=3.6, lw=1.4, label='1D 손실 모델')
axs[1].set_xlabel('회전수 [rpm]'); axs[1].set_ylabel('연료유량 [g/s]')
axs[1].set_title('연료유량 — 두 방법이 만나는가', fontsize=9.5)
labels = ['이상(손실 0)', 'ηc·ηt 0.78', '+연소기 압손 7 %', '전부(블리드·노즐)']
vals = []
vals.append(cycle(PR=3.8, T4=1250.0, m_dot=0.47, **IDEAL)['TSFC'])
vals.append(cycle(PR=3.8, T4=1250.0, m_dot=0.47, eta_c=0.78, eta_t=0.78, eta_b=1.0,
                  k_dp=0.0, bleed=0.0, eta_j=1.0, eta_m=1.0, rec=1.0)['TSFC'])
vals.append(cycle(PR=3.8, T4=1250.0, m_dot=0.47, eta_c=0.78, eta_t=0.78, eta_b=1.0,
                  k_dp=0.07, bleed=0.0, eta_j=1.0, eta_m=1.0, rec=1.0)['TSFC'])
vals.append(DESIGN['TSFC'])
axs[2].barh(range(4), vals, color=['#94a3b8', '#60a5fa', '#3b82f6', '#1e40af'], height=0.6)
axs[2].set_yticks(range(4)); axs[2].set_yticklabels(labels, fontsize=6.8)
axs[2].invert_yaxis()
axs[2].set_xlabel('TSFC [kg/(N·h)]')
axs[2].set_title('손실을 하나씩 켜면 연료가 는다', fontsize=9.5)
axs[2].set_xlim(0, max(vals) * 1.32)
for i, val in enumerate(vals):
    axs[2].annotate(f'{val:.3f}', (val, i), textcoords='offset points', xytext=(4, -2), fontsize=7.4)
for a in axs[:2]:
    a.grid(alpha=0.22, lw=0.6); a.legend(frameon=False, fontsize=7.2)
fig.tight_layout()
fig.savefig(os.path.join(ASSETS, 'fig2_validate.png'))
plt.close(fig)

# (3) 비행 마하 스윕
fig, axs = plt.subplots(1, 3, figsize=(7.6, 3.0), dpi=200)
for alt, col, lab in [(0.0, '#111827', '0 m'), (6000.0, '#1e40af', '6 km'), (11000.0, '#0f766e', '11 km')]:
    sub = [r for r in SWEEP if r['alt'] == alt]
    axs[0].plot([r['M0'] for r in sub], [r['F'] for r in sub], '-', color=col, lw=1.7, label=lab)
    axs[1].plot([r['M0'] for r in sub], [r['TSFC'] for r in sub], '-', color=col, lw=1.7, label=lab)
axs[0].set_xlabel('비행 마하수 M0'); axs[0].set_ylabel('추력 F [N]')
axs[0].set_title('추력 — 램이 와도 줄어든다', fontsize=9.5)
axs[1].set_xlabel('비행 마하수 M0'); axs[1].set_ylabel('TSFC [kg/(N·h)]')
axs[1].set_title('TSFC — 빨라지면 좋아진다', fontsize=9.5)
sub0 = [r for r in SWEEP if r['alt'] == 0.0]
axs[2].plot([r['M0'] for r in sub0], [r['T02'] for r in sub0], '-', color='#b91c1c', lw=1.9, label='흡입 공기 정온도 T1')
axs[2].plot([r['M0'] for r in sub0], [r['T3'] for r in sub0], '--', color='#1e40af', lw=1.6, label='압축기 출구 T3')
axs[2].axhline(435.0, color='#6b7280', ls=':', lw=1.3)
axs[2].annotate('435 K (2장의 격리선)', (-0.02, 452), fontsize=7.2, color='#374151')
axs[2].annotate('M 1.5', (1.5, 392), fontsize=7.2, color='#b91c1c', ha='center')
axs[2].plot([1.5], [cycle(PR=3.8, T4=1250.0, m_dot=0.47, M0=1.5)['T02']], 'o', color='#b91c1c', ms=4)
axs[2].set_xlabel('비행 마하수 M0'); axs[2].set_ylabel('온도 [K]')
axs[2].set_title('0 m — 흡입 공기와 압축기 출구', fontsize=9.5)
axs[2].set_ylim(250, 1250)
for a in axs:
    a.grid(alpha=0.22, lw=0.6); a.legend(frameon=False, fontsize=7.2)
fig.tight_layout()
fig.savefig(os.path.join(ASSETS, 'fig3_mach_sweep.png'))
plt.close(fig)

# (4) 압축비 × 터빈입구온도 지도
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.2), dpi=200)
for t4, mk in [(900, 'o'), (1000, 's'), (1100, '^'), (1200, 'D'), (1300, 'v')]:
    sub = [p for p in PMAP if p[1] == t4]
    axs[0].plot([p[0] for p in sub], [p[2] for p in sub], mk + '-', ms=3.4, lw=1.3, label=f'T4 {t4} K')
    axs[1].plot([p[0] for p in sub], [p[3] for p in sub], mk + '-', ms=3.4, lw=1.3, label=f'T4 {t4} K')
axs[0].set_xlabel('압축비 PR'); axs[0].set_ylabel('TSFC [kg/(N·h)]')
axs[0].set_title('압축비를 올리면 연료가 준다', fontsize=9.5)
axs[1].set_xlabel('압축비 PR'); axs[1].set_ylabel('단위 공기유량당 추력 [N/(kg/s)]')
axs[1].set_title('비추력 — 온도가 더 큰 손잡이', fontsize=9.5)
for a in axs:
    a.grid(alpha=0.22, lw=0.6); a.legend(frameon=False, fontsize=7.0)
fig.tight_layout()
fig.savefig(os.path.join(ASSETS, 'fig4_param_map.png'))
plt.close(fig)

# ---------- 6. CSV --------------------------------------------------------
out_csv = os.path.join(os.path.dirname(HERE), 'rc_microturbine_1d.csv')
with open(out_csv, 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh)
    w.writerow(['case', 'alt_m', 'M0', 'PR', 'T4_K', 'mdot_air_kg_s', 'T1_K', 'T3_K',
                'T4m_K', 'T5_K', 'Te_K', 'Ve_m_s', 'f_fuel_air', 'mdot_fuel_kg_s',
                'F_N', 'F_spec_N_per_kgs', 'TSFC_kg_per_Nh', 'Isp_s', 'Ae_m2', 'choked'])
    rows = [dict(d, case='design_250N')] + SWEEP
    for r in rows:
        w.writerow([r['case'], round(r['alt'], 0), round(r['M0'], 2), round(r['PR'], 2),
                    round(r['T4'], 1), round(r['m_dot'], 3), round(r['T1'], 2),
                    round(r['T3'], 2), round(r['T4m'], 2), round(r['T5'], 2),
                    round(r['Te'], 2), round(r['Ve'], 2), round(r['f'], 5),
                    round(r['fuel'], 6), round(r['F'], 2), round(r['F_spec'], 2),
                    round(r['TSFC'], 4), round(r['Isp'], 1),
                    '' if not (r['Ae'] == r['Ae']) else round(r['Ae'], 6), int(r['choked'])])
print('CSV', out_csv, os.path.getsize(out_csv), 'B')

# ---------- 7. 콘솔 요약 --------------------------------------------------
def show(tag, r):
    print(f"[{tag}] T1 {r['T1']:.1f} T3 {r['T3']:.1f} T4 {r['T4']:.0f} T4m {r['T4m']:.1f} "
          f"T5 {r['T5']:.1f} Te {r['Te']:.1f} Ve {r['Ve']:.1f} m/s f {r['f']:.5f} "
          f"fuel {r['fuel']*1000:.2f} g/s F {r['F']:.1f} N TSFC {r['TSFC']:.3f} "
          f"Isp {r['Isp']:.0f} s Ae {r['Ae']*1e4:.1f} cm2 choked {r['choked']} "
          f"(P5/Pa {r['choked_ratio']:.2f}) w_c {r['w_c']:.1f} kJ/kg pr_t {r['pr_t']:.2f}")

show('design 250N', DESIGN)
show('ideal 250N', DESIGN_IDEAL)
show('JT80 측정점', R_meas)
show('JT80 카탈로그', R_cat)
print(f"  JetCat 80: 역산 T4 {T4_meas:.0f} K(측정 0.32 kg/s) / {T4_cat:.0f} K(카탈로그 0.24 kg/s)")
print(f"  연료 계산 {R_meas['fuel']*1000:.2f} g/s vs 실측 {fuel_meas:.2f} g/s "
      f"({(R_meas['fuel']*1000-fuel_meas)/fuel_meas*100:+.1f} %)")
for o in OP_ROWS:
    print(f"[op {o['name']}] PR {o['PR']:.2f} ma {o['m_dot']:.2f} T4 {o['T4']:.0f} "
          f"T3 {o['T3']:.0f} T5 {o['T5']:.0f} Ve {o['Ve']:.0f} F {o['F']:.1f} TSFC {o['TSFC']:.3f} "
          f"fuel {o['fuel']*1000:.2f} g/s choked {o['choked']}")
for M in (0.8, 1.0, 1.5, 2.0, 2.5):
    r = cycle(PR=3.8, T4=1250.0, m_dot=0.47, M0=M)
    print(f"[M {M}] T02 {r['T02']:.1f} T3 {r['T3']:.1f} F {r['F']:.1f} TSFC {r['TSFC']:.3f} "
          f"F_spec {r['F_spec']:.1f}")
print('[손계산] 압축일', round(DESIGN['w_c'], 1), 'kJ/kg · 터빈 낙하',
      round(DESIGN['T4m'] - DESIGN['T5'], 1), 'K · 노즐 낙하', round(DESIGN['T5'] - DESIGN['Te'], 1), 'K')
print('[손계산] Ve', round(DESIGN['Ve'], 1), 'm/s · F_spec', round(DESIGN['F_spec'], 1))
