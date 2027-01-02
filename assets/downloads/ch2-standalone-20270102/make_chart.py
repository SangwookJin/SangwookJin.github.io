# -*- coding: utf-8 -*-
"""그림 ch2-final-closed-20270102.png — results.json 을 읽어 그린다.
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
OUT = os.path.join(HERE, 'ch2-final-closed-20270102.png')

FP = '/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf'
if os.path.exists(FP):
    fm.fontManager.addfont(FP)
    name = fm.FontProperties(fname=FP).get_name()
    plt.rcParams['font.family'] = name
plt.rcParams['axes.unicode_minus'] = False

C_B0 = '#7a7f87'
C_F = '#1f5fbf'
C_G = '#1f8f5f'
C_T = '#c62828'
STAGE_COL = ['#b45309', '#0e7490', '#7c3aed', '#15803d', '#be123c', '#6b7280', '#2563eb', '#9a3412', '#4b5563']

fig = plt.figure(figsize=(16.5, 20.5), dpi=130)
gs = fig.add_gridspec(3, 2, height_ratios=[1.25, 1.0, 1.0], hspace=0.34, wspace=0.22,
                      left=0.06, right=0.975, top=0.94, bottom=0.045)
fig.suptitle('챌린지 2 최종 검증 — 별도 장 ⑤ (2027-01-02): D=0 · 예비 10.515 kg · 0 km 연속 상승 · 타이어 360 km/h',
             fontsize=19, fontweight='bold', y=0.978)

# ------------------------------------------------------------------ (a) h–M 궤적
ax = fig.add_subplot(gs[0, 0])
sol = R['solutions']
for key, col, ls, lw, lab in (('B0', C_B0, (0, (5, 3)), 2.2, 'B0 엄격 기준선: ③ 그대로 → M 9.123 (불가)'),
                              ('F', C_F, '-', 2.6, 'F 표준 360 km/h 최해: M 10.452 · h 65.56 km'),
                              ('G', C_G, '-', 2.2, 'G 400급 대차 타이어 해: M 10.446 · h 65.81 km')):
    tr = R['trajectories'][key]
    M = [p[2] for p in tr]
    h = [p[1] / 1000.0 for p in tr]
    ax.plot(M, h, color=col, ls=ls, lw=lw, label=lab, zorder=3)
    # 단계 경계 표시
    tl = sol[key]['timeline']
    for t in tl:
        if t['name'] in ('터보램제트', '로켓 킥', '이중램', '로켓 상단'):
            b = None
            # stage boundary row approx: find first point with stage_idx
            idx = {'터보램제트': 1, '로켓 킥': 2, '이중램': 3, '로켓 상단': 4, '무추력 정점': 5}[t['name']]
            pt = next((p for p in tr if p[3] == idx), None)
            if pt:
                ax.plot(pt[2], pt[1] / 1000.0, marker='o', ms=4.5, color=col, mfc='white', mew=1.3, zorder=5)
ax.axhline(60.0, color=C_T, lw=1.2, ls='--', alpha=0.8)
ax.axvline(10.0, color=C_T, lw=1.2, ls='--', alpha=0.8)
ax.plot(10.0, 60.0, marker='*', ms=20, color=C_T, zorder=6)
ax.annotate('목표 (M 10, 60 km)', xy=(10.0, 60.0), xytext=(7.2, 62.5), color=C_T, fontsize=11, fontweight='bold')
ax.annotate('0 km 출발 (활주 종료 h=0, V=v_lof)', xy=(0.32, 0.15), xytext=(2.0, 3.6), fontsize=10.2,
            arrowprops=dict(arrowstyle='->', color='#333333', lw=1.2))
ax.set_xlim(0, 11.4)
ax.set_ylim(0, 72)
ax.set_xlabel('마하수 M', fontsize=12)
ax.set_ylabel('고도 h [km]', fontsize=12)
ax.set_title('(a) 4모드 3-DOF 고도–마하 궤적 — 활주 이륙(h=0)부터 연속 적분 (○ 단계 전환)', fontsize=13, fontweight='bold')
ax.grid(alpha=0.28)
ax.legend(loc='upper left', fontsize=10.2, framealpha=0.95)


# ------------------------------------------------------------------ (b) 0→2 km 확대
ax = fig.add_subplot(gs[0, 1])
for key, col, ls, lw in (('B0', C_B0, (0, (5, 3)), 2.4), ('F', C_F, '-', 2.6), ('G', C_G, '-', 2.2)):
    tr = [p for p in R['trajectories'][key] if p[0] <= 45.0]
    ax.plot([p[0] for p in tr], [p[1] / 1000.0 for p in tr], color=col, ls=ls, lw=lw, label=key)
ax.axhline(2.0, color='#555555', lw=1.0, ls=':')
ax.axhline(1.0, color='#999999', lw=0.8, ls=':')
for key, col in (('B0', C_B0), ('F', C_F), ('G', C_G)):
    h2 = R['initial_ascent'][key]['h2000']
    ax.plot([h2['t']], [2.0], marker='o', color=col, ms=7, zorder=5)
ax.text(29.2, 2.12, 'B0·G 31.0 s', ha='right', fontsize=9.6, color='#333333')
ax.text(34.2, 1.84, 'F 33.5 s', ha='left', fontsize=9.6, color=C_F, fontweight='bold')
box = '0→2 km  시간 · 거리(이륙후) · JP-7\n'
for key in ('B0', 'F', 'G'):
    ia = R['initial_ascent'][key]
    h2 = ia['h2000']
    box += '%s : %.2f s · %.2f km · %.2f kg\n' % (key, h2['t'], h2['x_from_lof_km'], h2['fuel_kg'])
box += '(활주 포함 총 JP-7: B0 %.1f · F %.1f · G %.1f kg)' % (
    R['initial_ascent']['B0']['total_to_2km']['fuel_kg'], R['initial_ascent']['F']['total_to_2km']['fuel_kg'],
    R['initial_ascent']['G']['total_to_2km']['fuel_kg'])
ax.text(0.985, 0.035, box, transform=ax.transAxes, ha='right', va='bottom', fontsize=9.6,
        bbox=dict(boxstyle='round,pad=0.45', fc='#fbfbfb', ec='#bbbbbb'))
ax.set_xlim(0, 45)
ax.set_ylim(0, 3.25)
ax.set_xlabel('활주 종료(h=0, V=v_lof) 이후 시간 [s]', fontsize=12)
ax.set_ylabel('고도 h [km]', fontsize=12)
ax.set_title('(b) 초기 상승 0→2 km 확대 — 공짜 점프 제거 (연속 적분)', fontsize=13, fontweight='bold')
ax.grid(alpha=0.28)
ax.legend(loc='upper left', fontsize=10.5)

# ------------------------------------------------------------------ (c) 사다리 L0~L3
ax = fig.add_subplot(gs[1, 0])
lab = []
vals = []
for x in R['ladder']:
    r = x['result']
    lab.append(x['key'])
    vals.append(r['M_max'])
bars = ax.bar(lab, vals, color=[C_F if v >= 10 else C_B0 for v in vals], width=0.58)
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.04, '%.3f' % v, ha='center', fontsize=12, fontweight='bold')
ax.axhline(10.0, color=C_T, lw=1.4, ls='--')
ax.text(3.45, 10.06, '목표 M 10.0', color=C_T, fontsize=10.5, ha='right')
ax.set_ylim(8.6, 11.25)
ax.set_title('(c) 뮤우 지적 반영 사다리 — ③ 기준선의 M_max (L0→L3)', fontsize=13, fontweight='bold')
ax.set_ylabel('M_max', fontsize=12)
ax.grid(axis='y', alpha=0.28)
notes = ['L0 ch23 게재\nD −15 · 예비 0 · 2 km', 'L1 +예비 10.515 kg\nD −15 · 2 km', 'L2 +D = 0\n예비 · 2 km', 'L3 +0 km 연속\nD 0 · 예비 = B0']
ax.set_xticks(range(4))
ax.set_xticklabels(notes, fontsize=9.4)

# ------------------------------------------------------------------ (d) D 대조 + 최종 해
ax = fig.add_subplot(gs[1, 1])
import numpy as np
xs = np.arange(3)
w = 0.36
dc = R['d_contrast']
v_c3 = [dc['C3_params'][k]['M_max'] for k in ('D-15', 'D-10', 'D+0')]
v_ff = [dc['F_params'][k]['M_max'] for k in ('D-15', 'D-10', 'D+0')]
b1 = ax.bar(xs - w / 2, v_c3, w, color=C_B0, label='③ 파라미터 (기준선) — 모두 FAIL')
b2 = ax.bar(xs + w / 2, v_ff, w, color=C_F, label='F 파라미터 (최종 해) — 모두 PASS')
for bars_ in (b1, b2):
    for b in bars_:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.035, '%.3f' % b.get_height(), ha='center', fontsize=9.6)
ax.axhline(10.0, color=C_T, lw=1.4, ls='--')
ax.set_xticks(xs)
ax.set_xticklabels(['D −15 kg', 'D −10 kg', 'D 0 kg (엄격 기본)'], fontsize=11)
ax.set_ylim(8.6, 11.0)
ax.set_ylabel('M_max', fontsize=12)
ax.set_title('(d) 건조 절감 D 대조 (예비 복원 · 연속 상승) — D=0 에서의 닫힌 해', fontsize=13, fontweight='bold')
ax.grid(axis='y', alpha=0.28)
ax.legend(loc='lower left', fontsize=9.8)

# ------------------------------------------------------------------ (e) F 민감도
ax = fig.add_subplot(gs[2, 0])
names = ['명목', 'C_D +10%', 'AB 18 kg/kN', '로켓 4 kg/kN', 'TPS 35', 'DMRJ −10%', '킥 M3.55', '복합 보수']
for key, col, xoff, alpha in (('G', C_G, 0.2, 0.45), ('F', C_F, -0.2, 0.95)):
    arr = R['sensitivity'][key]
    y = np.arange(len(arr)) + xoff
    ax.barh(y, [a['M_max'] for a in arr], height=0.38, color=col, alpha=alpha, label=key, zorder=3)
    if key == 'F':
        for a, yy in zip(arr, y):
            ax.text(a['M_max'] + 0.02, yy, '%.3f' % a['M_max'], va='center', fontsize=9.3)
ax.axvline(10.0, color=C_T, lw=1.5, ls='--')
ax.set_yticks(np.arange(len(names)))
ax.set_yticklabels(names, fontsize=10.5)
ax.invert_yaxis()
ax.set_xlim(9.8, 10.85)
ax.set_xlabel('M_max', fontsize=12)
ax.set_title('(e) 8종 보수 민감도 — F(진한 파랑)·G(연한 초록), 최악도 ≥ 10.0', fontsize=13, fontweight='bold')
ax.grid(axis='x', alpha=0.28)
ax.legend(loc='lower right', fontsize=10)

# ------------------------------------------------------------------ (f) 이륙 속도 · 최종 해 막대
ax = fig.add_subplot(gs[2, 1])
keys = ['B0', 'F', 'G']
vs = [sol[k]['takeoff']['v_lof_kmh'] for k in keys]
cols = [C_B0, C_F, C_G]
bars = ax.bar(keys, vs, color=cols, width=0.52)
for b, k in zip(bars, keys):
    ax.text(b.get_x() + b.get_width() / 2, b.get_height() - 26, '%.1f km/h' % b.get_height(), ha='center', fontsize=11, fontweight='bold', color='white')
    ax.text(b.get_x() + b.get_width() / 2, b.get_height() - 78,
            '중단 %.2f km\nT/W %.3f' % (sol[k]['takeoff']['stop_hi_km'], sol[k]['takeoff']['tw']),
            ha='center', fontsize=9.4, color='white', fontweight='bold')
for lim, c, nm in ((360.0, C_T, '통상 정격\n360 km/h'), (400.0, '#b45309', '대차 400급\n400 km/h'), (427.0, '#555555', 'ch23 자체\n427 km/h')):
    ax.axhline(lim, color=c, lw=1.4, ls='--')
    ax.text(2.44, lim + 2, nm, color=c, fontsize=9.0, ha='left', va='bottom')
ax.set_xlim(-0.55, 3.05)
ax.set_ylim(0, 490)
ax.set_ylabel('이륙 속도 v_lof [km/h]', fontsize=12)
ax.set_title('(f) 이륙 속도 이중 기준 — B0 360 탈락 · F 360 통과 · G 400급', fontsize=13, fontweight='bold')
ax.grid(axis='y', alpha=0.28)

fig.savefig(OUT, dpi=130, facecolor='white')
print('saved', OUT)
