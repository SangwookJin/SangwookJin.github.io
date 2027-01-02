# -*- coding: utf-8 -*-
"""그림 ch2-thermal-20270102.png — results.json · profiles.json 을 읽어 그린다.
필요: matplotlib + 한글 폰트 (/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf)
실행: python3 make_chart.py
"""
import os
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
PF = json.load(open(os.path.join(HERE, 'profiles.json'), encoding='utf-8'))
OUT = os.path.join(HERE, 'ch2-thermal-20270102.png')

FP = '/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf'
if os.path.exists(FP):
    fm.fontManager.addfont(FP)
    plt.rcParams['font.family'] = fm.FontProperties(fname=FP).get_name()
plt.rcParams['axes.unicode_minus'] = False

C_Q = '#1f5fbf'
C_T = '#c62828'
C_Qtot = '#15803d'
C_TH = '#0e7490'
C_F = '#7a7f87'
C_ORG = '#b45309'
C_G = '#1f8f5f'

fig = plt.figure(figsize=(16.5, 21.5), dpi=130)
gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1.0, 1.05], hspace=0.30, wspace=0.24,
                      left=0.062, right=0.955, top=0.935, bottom=0.04)
fig.suptitle('챌린지 2 열 관리 통합 — 별도 장 ⑥ (2027-01-02): 둔두 25 mm 통일 · qcap · 1-D TPS · JP-7 재생냉각 → F-TH',
             fontsize=18.5, fontweight='bold', y=0.978)

# ------------------------------------------------------------------ (a) 시간 이력 q_w · T_rad · Q_total (F-TH)
ax = fig.add_subplot(gs[0, 0])
hp = PF['heat_profile_FTH']
ts = [p[0] for p in hp]
qw = [p[3] for p in hp]
trk = [p[4] / 1000.0 for p in hp]
qq = [p[5] for p in hp]
st = [p[6] for p in hp]
# 구간 음영
segs = []
cur = st[0]; t0 = ts[0]
for i in range(1, len(ts)):
    if st[i] != cur:
        segs.append((t0, ts[i], cur)); cur = st[i]; t0 = ts[i]
segs.append((t0, ts[-1], cur))
for a, b, s in segs:
    if s == 6:
        ax.axvspan(a, b, color='#f59e0b', alpha=0.12, lw=0)
    elif s in (1, 3):
        ax.axvspan(a, b, color='#0e7490', alpha=0.10, lw=0)
    elif s in (0, 2, 4):
        ax.axvspan(a, b, color='#94a3b8', alpha=0.08, lw=0)
l1, = ax.plot(ts, qw, color=C_Q, lw=2.2, label='정체점 열유속 q_w [MW/m²] (R_n 25 mm)')
l2, = ax.plot(ts, trk, color=C_T, lw=1.9, label='복사 평형 온도 T_rad [10³ K] (ε 0.85)')
ax.axhline(2.5, color=C_T, ls=':', lw=1.1, alpha=0.8)
ax.text(ts[-1] * 0.985, 2.52, 'UHTC 상한 2,500 K', ha='right', fontsize=9.5, color=C_T)
ax.axhline(1.883, color=C_T, ls=':', lw=1.0, alpha=0.55)
ax.set_xlim(0, ts[-1]); ax.set_ylim(0, 2.7)
ax.set_xlabel('시간 t [s]', fontsize=11.5); ax.set_ylabel('q_w [MW/m²] · T_rad [10³ K]', fontsize=11.5)
ax2 = ax.twinx()
l3, = ax2.plot(ts, qq, color=C_Qtot, lw=2.0, ls='-.', label='누적 열부하 Q_total [MJ/m²]')
ax2.set_ylabel('누적 열부하 Q_total [MJ/m²]', color=C_Qtot, fontsize=11.5)
ax2.tick_params(axis='y', colors=C_Qtot); ax2.set_ylim(0, max(qq) * 1.15)
ax.set_title('(a) F-TH 전 비행 q_w(t) · T_rad(t) · Q_total(t) — 상승(회색) · TRJ·DMRJ(청록) · 재진입 qcap(주황)',
             fontsize=12.5, fontweight='bold')
ax.grid(alpha=0.25)
ax.legend(handles=[l1, l2, l3], loc='upper left', fontsize=9.5, framealpha=0.95)
ax.annotate('q_w 피크 1.230 MW/m² · T_rad 2,248 K\n(재진입 qcap, R_n 25 mm)', xy=(0, 0.0), xytext=(0, 0), textcoords='offset points', fontsize=0)

# ------------------------------------------------------------------ (b) R_n 스윕
ax = fig.add_subplot(gs[0, 1])
sw = R['rn_sweep']
rn = [x['R_n_mm'] for x in sw]
qp = [x['q_w_peak_MWm2'] for x in sw]
tr = [x['T_rad85_K'] for x in sw]
ax.plot(rn, qp, '-o', color=C_Q, lw=2.4, ms=6.5, label='q_w 피크 (무제어 γ −8°) [MW/m²]')
ax.set_yscale('log'); ax.set_ylim(0.4, 30); ax.set_xlim(0, 40)
ax.set_xlabel('둔두 반경 R_n [mm]', fontsize=11.5); ax.set_ylabel('q_w 피크 [MW/m²] (로그)', color=C_Q, fontsize=11.5)
ax.tick_params(axis='y', colors=C_Q)
axb = ax.twinx()
axb.plot(rn, tr, '-s', color=C_T, lw=2.0, ms=5.5, label='T_rad (ε 0.85) [K]')
axb.set_ylim(1800, 4600); axb.set_ylabel('복사 평형 T_rad [K]', color=C_T, fontsize=11.5)
axb.tick_params(axis='y', colors=C_T)
for Tlim, nm, col in ((2500.0, 'UHTC 상한 2,500 K', '#b91c1c'), (2200.0, 'UHTC 하한 2,200 K', '#ea580c'),
                      (2100.0, 'C/C 상한 2,100 K', '#2563eb'), (1900.0, 'C/C 하한 1,900 K', '#1d4ed8')):
    q = 0.85 * 5.670374419e-8 * Tlim ** 4 / 1e6
    ax.axhline(q, color=col, ls='--', lw=1.1, alpha=0.75)
    ax.text(39.6, q * 1.06, '%s (%.2f)' % (nm, q), ha='right', va='bottom', fontsize=8.8, color=col)
ax.plot([25.0], [sw[3]['q_w_peak_MWm2']], marker='o', ms=11, mfc='none', mew=2.3, color=C_TH, zorder=6)
ax.annotate('R_n 25 mm · 무제어\n4.54 MW/m² · 3,116 K', xy=(25, 4.544), xytext=(9.5, 12.5), fontsize=9.6, color=C_TH,
            arrowprops=dict(arrowstyle='->', color=C_TH, lw=1.3))
ax.plot([25.0], [1.230], marker='*', ms=17, color=C_TH, zorder=7)
ax.annotate('채택: R_n 25 mm + qcap\n1.230 MW/m² · 2,248 K', xy=(25, 1.230), xytext=(3.0, 0.46), fontsize=9.6,
            fontweight='bold', color=C_TH, arrowprops=dict(arrowstyle='->', color=C_TH, lw=1.4))
ax.set_title('(b) 둔두 반경 스윕 — q_w(R_n ∝ 1/√R_n) · T_rad · 재료 한계선', fontsize=12.5, fontweight='bold')
ax.grid(alpha=0.25, which='both')

# ------------------------------------------------------------------ (c) 재생냉각 열수지 (TRJ + DMRJ)
ax = fig.add_subplot(gs[1, :])
cp = PF['cool_profile']['F-TH']
tc = [p[0] for p in cp]
ff = [p[4] for p in cp]
ffu = [p[5] for p in cp]
mc = [p[6] for p in cp]
qwa = [p[7] for p in cp]
stc = [p[1] for p in cp]
# 구간
t1 = [p[0] for p in cp if p[1] == 1]
t3 = [p[0] for p in cp if p[1] == 3]
ax.axvspan(min(t1), max(t1), color='#0e7490', alpha=0.10, lw=0)
ax.axvspan(min(t3), max(t3), color='#15803d', alpha=0.10, lw=0)
ax.text((min(t1) + max(t1)) / 2, 1.36, 'TRJ (M 2.50→3.20)', ha='center', fontsize=10.5, color='#0e7490', fontweight='bold')
ax.text((min(t3) + max(t3)) / 2, 1.50, 'DMRJ (M 3.50→4.87)', ha='center', fontsize=10.5, color='#15803d', fontweight='bold')
l1, = ax.plot(tc, ff, color=C_Q, lw=2.3, label='추력용 연료 유량 ṁ_thrust [kg/s]  (3-DOF Isp 곡선)')
l2, = ax.plot(tc, mc, color=C_T, lw=2.4, label='냉각 최소 유량 ṁ_cool,min = Q̇_cool / Δh_sink [kg/s]  (Δh 3.0 MJ/kg)')
ax.fill_between(tc, ff, mc, where=[m > f for f, m in zip(ff, mc)], color=C_T, alpha=0.18,
                label='냉각 과잉 φ>1 — 초과분은 추력에 기여하지 못하고 JP-7 만 소모')
ax.set_xlim(min(t1) - 1, max(t3) + 1); ax.set_ylim(0, 1.6)
ax.set_xlabel('시간 t [s]', fontsize=11.5); ax.set_ylabel('연료 유량 [kg/s]', fontsize=11.5)
ax2 = ax.twinx()
l4, = ax2.plot(tc, qwa, color='#6b7280', lw=1.5, ls='--', label='벽면 열유속 q_wall [MW/m²] (Bartz, T_wg 800 K)')
ax2.set_ylabel('q_wall [MW/m²]', color='#4b5563', fontsize=11.5); ax2.set_ylim(0, 1.35); ax2.tick_params(axis='y', colors='#4b5563')
ax.set_title('(c) JP-7 재생냉각 열수지 — TRJ·DMRJ 시간대별 ṁ_thrust vs ṁ_cool,min (F-TH · 유로 ×1.76 → 내벽 3.86 m²)',
             fontsize=12.5, fontweight='bold')
ax.grid(alpha=0.25)
h1, lab1 = ax.get_legend_handles_labels(); h2, lab2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, lab1 + lab2, loc='upper right', fontsize=9.4, framealpha=0.95)
c = R['cooling']
ax.text(0.012, 0.955, '냉각 과잉 합계 %.2f kg (%.1f s) · 냉각 유량 적분 %.1f kg vs 추력 유량 적분 %.1f kg · q̇_cool 최대 %.2f MW' % (
    c['total_excess_kg'], c['total_excess_s'], c['mdot_cool_int_kg'], c['ff_thrust_int_kg'], c['qdot_cool_max_MW']),
    transform=ax.transAxes, fontsize=9.8, va='top', ha='left',
    bbox=dict(boxstyle='round,pad=0.35', fc='white', ec='#c62828', alpha=0.92))

# ------------------------------------------------------------------ (d) h–M 궤적
ax = fig.add_subplot(gs[2, 0])
for key, col, ls, lw, lab in (('F', C_F, (0, (5, 3)), 2.0, '⑤ F (열 관리 없음): M 10.452 · 65.56 km · 357.4 km/h'),
                              ('F-열', C_ORG, '-', 2.0, 'F + 열 관리(무조정): M 9.580 · 63.56 km — FAIL'),
                              ('F-TH', C_Q, '-', 2.6, 'F-TH (채택 · 360 km/h): M 10.181 · 60.47 km · 358 km/h'),
                              ('G-TH', C_G, '-', 2.2, 'G-TH (대차 400급): M 10.195 · 60.36 km · 361.5 km/h')):
    trj = R['trajectories'][key]
    Mm = [p[2] for p in trj]; hh = [p[1] / 1000.0 for p in trj]
    ax.plot(Mm, hh, color=col, ls=ls, lw=lw, label=lab)
    pt = next((p for p in trj if p[3] == 4), None)
    if pt:
        ax.plot(pt[2], pt[1] / 1000.0, marker='o', ms=4.5, color=col, mfc='white', mew=1.3, zorder=5)
ax.axhline(60.0, color=C_T, lw=1.2, ls='--', alpha=0.85)
ax.axvline(10.0, color=C_T, lw=1.2, ls='--', alpha=0.85)
ax.plot(10.0, 60.0, marker='*', ms=19, color=C_T, zorder=6)
ax.annotate('목표 (M 10 · 60 km)', xy=(10.0, 60.0), xytext=(6.7, 69.6), color=C_T, fontsize=10.5, fontweight='bold')
ax.set_xlim(0, 11.4); ax.set_ylim(0, 72)
ax.set_xlabel('마하수 M', fontsize=11.5); ax.set_ylabel('고도 h [km]', fontsize=11.5)
ax.set_title('(d) h–M 궤적 — ⑤ F(열 관리 없음) vs F-열 vs F-TH · G-TH (○ 로켓 상단 전환)', fontsize=12.5, fontweight='bold')
ax.grid(alpha=0.28); ax.legend(loc='upper left', fontsize=9.3, framealpha=0.95)

# ------------------------------------------------------------------ (e) 질량 차액 막대 (F → F-TH)
ax = fig.add_subplot(gs[2, 1])
mf = R['ch24_ref']['F']['mass']; mt = R['solutions']['F-TH']['mass']
items = [('TPS Δm (1-D 재산정)', mt['dry'] - mf['dry'] - (mt['dm_w'] - mf['dm_w']) - (mt['dEng'] - mf['dEng']) - (mt['St'] - mf['St']) - (mt['extra'] - mf['extra']) - (mt['dFr'] - mf['dFr']) - (mt['dR_extra'] - mf['dR_extra'])),
         ('날개 dm_w (kS 1.75→2.16)', mt['dm_w'] - mf['dm_w']),
         ('엔진 dEng (×1.45→1.76)', mt['dEng'] - mf['dEng']),
         ('탱크 St', mt['St'] - mf['St']),
         ('탱크 부피 extra', mt['extra'] - mf['extra']),
         ('JP-7 (+95→+165 kg)', mt['jp7'] - mf['jp7']),
         ('로켓 추진제 (+190→+265 kg)', mt['rp_total'] - mf['rp_total'])]
names = [x[0] for x in items]; vals = [x[1] for x in items]
cols = ['#c62828', '#0e7490', '#0e7490', '#6b7280', '#6b7280', '#b45309', '#7c3aed']
y = range(len(names))[::-1]
ax.barh(list(y), vals, color=cols, height=0.62)
for yy, v in zip(y, vals):
    ax.text(v + 1.2, yy, '+%.1f kg' % v, va='center', fontsize=9.8)
ax.set_yticks(list(y)); ax.set_yticklabels(names, fontsize=9.8)
ax.set_xlim(0, max(vals) * 1.28)
ax.set_xlabel('질량 증가 [kg]  —  F 878.5 → F-TH 1,089.6 kg (+211.1 kg, +24.0 %)  ·  TPS Δ 9.85 kg · 냉각 과잉 JP-7 28.8 kg', fontsize=10.5)
ax.set_title('(e) F → F-TH 질량 차액 — 열 관리가 밀어 올린 무게 (TPS + 엔진·날개·연료 연쇄)', fontsize=12.5, fontweight='bold')
ax.grid(alpha=0.25, axis='x')

fig.text(0.5, 0.9605, '데이터: run_verify_thermal.py · results.json · 자체 계산 · 자체 그래프 (make_chart.py)',
         ha='center', fontsize=10.5, color='#4b5563')
fig.savefig(OUT, dpi=130)
print('saved', OUT)
