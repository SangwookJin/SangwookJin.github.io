# -*- coding: utf-8 -*-
"""챌린지 2 정식 4모드 3-DOF 검증 그림 (downloads/ch2-4mode-verified-20270102.png)
상단: 3개 안 h–M 궤적 (엔진 모드별 색) · 하단: 민감도 M_max 막대 비교 + 목표선 M 10.0
"""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, 'ch2_verify_4mode_20270102.json'), encoding='utf-8'))
OUT = os.path.join(HERE, 'ch2-4mode-verified-20270102.png')

FONT_PATH = '/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf'
fm.fontManager.addfont(FONT_PATH)
FP = fm.FontProperties(fname=FONT_PATH)
plt.rcParams['font.family'] = FP.get_name()
plt.rcParams['axes.unicode_minus'] = False

# 엔진 모드 스타일 (stage_idx)
MODE = {
    0: ('AB 터보젯 (M 0.30→2.50)', '#2563eb', '-', 2.6),
    1: ('터보램제트 TRJ (M 2.50→3.20, J58급)', '#0891b2', '-', 2.8),
    2: ('로켓 킥 (M 3.20→3.50, 9.0 kN·345 s)', '#f59e0b', '-', 3.4),
    3: ('이중램 DMRJ (M 3.50→JP-7 소진)', '#16a34a', '-', 3.0),
    4: ('로켓 상단 (→ M 10 · 60 km)', '#dc2626', '-', 2.8),
    5: ('무추력 정점 상승', '#7c3aed', '--', 1.9),
    6: ('재진입 활공', '#64748b', ':', 1.5),
}
CAND_COL = {'A': '#1d4ed8', 'B': '#0d9488', 'C': '#c2410c'}

fig = plt.figure(figsize=(16.4, 11.6), dpi=170, facecolor='white')
gs = fig.add_gridspec(2, 3, height_ratios=[1.08, 1.0], hspace=0.60, wspace=0.10,
                      left=0.055, right=0.985, top=0.880, bottom=0.125)

# ============================================================ 상단: h–M 3패널
axs = []
for i, cand in enumerate(J['candidates']):
    ax = fig.add_subplot(gs[0, i])
    axs.append(ax)
    n = cand['nominal']
    traj = cand['traj']
    # 스테이지별 연속 구간으로 나눠 그린다
    seg_start = 0
    for k in range(1, len(traj) + 1):
        if k == len(traj) or traj[k][3] != traj[seg_start][3]:
            s = traj[seg_start][3]
            xs = [p[2] for p in traj[seg_start:k]]
            ys = [p[1] / 1000.0 for p in traj[seg_start:k]]
            if s in MODE and len(xs) >= 2:
                lab, col, ls, lw = MODE[s]
                ax.plot(xs, ys, linestyle=ls, color=col, lw=lw, solid_capstyle='round', zorder=3)
            seg_start = k
    # 목표선
    ax.axhline(60.0, color='#9ca3af', lw=1.1, ls=(0, (4, 3)), zorder=1)
    ax.axvline(10.0, color='#9ca3af', lw=1.1, ls=(0, (4, 3)), zorder=1)
    ax.plot([10.0], [60.0], marker='*', ms=15, mfc='#fde047', mec='black', mew=1.0, zorder=6)
    # 소진점 · 정점
    ax.plot([n['M_at_h60'] if n['M_at_h60'] else 10.0], [60.0], marker='o', ms=6, mfc='white', mec='#dc2626', mew=1.8, zorder=7)
    ax.plot([n['M_max']], [n['h_max_km']], marker='D', ms=5.5, color='#7c3aed', zorder=7)
    burn = [tl for tl in n['timeline'] if tl['idx'] == 4][0]
    ax.annotate('소진 M %.2f · h %.1f km' % (burn['M1'], burn['h1_km']),
                xy=(burn['M1'], burn['h1_km']), xytext=(0.5, 69.0), fontsize=9, color='#b91c1c',
                arrowprops=dict(arrowstyle='->', color='#b91c1c', lw=1.2), zorder=8)
    ax.annotate('정점 M %.2f · h %.2f km' % (n['M_max'], n['h_max_km']),
                xy=(n['M_max'], n['h_max_km']), xytext=(5.9, 78.0), fontsize=9, color='#5b21b6',
                arrowprops=dict(arrowstyle='->', color='#5b21b6', lw=1.2), zorder=8)
    ax.text(0.12, 0.03, 'DMRJ 끝 M %.2f' % n['dmrj_end_M'], transform=ax.transAxes, fontsize=9.5, color='#166534')
    ax.text(0.12, 0.88, '목표점 (M 10, 60 km)', transform=ax.transAxes, fontsize=8.8, color='#4b5563')
    ax.set_title('%s — m0 %.1f kg · M_max %.2f · h_max %.2f km'
                 % (cand['label'], n['takeoff']['m0_to'], n['M_max'], n['h_max_km']), fontsize=12.2, pad=10)
    ax.set_xlim(0, 11.6)
    ax.set_ylim(0, 86)
    ax.grid(True, color='#e5e7eb', lw=0.7)
    ax.set_xlabel('마하수 M', fontsize=10.5)
    if i == 0:
        ax.set_ylabel('고도 h (km)', fontsize=10.5)
    else:
        ax.tick_params(labelleft=False)
    ax.tick_params(labelsize=9.5)
    ax.set_facecolor('#fbfcfd')

# 상단 행 범례
handles = [Line2D([0], [0], color=MODE[s][1], lw=MODE[s][3], ls=MODE[s][2], label=MODE[s][0])
           for s in (0, 1, 2, 3, 4, 5, 6)]
handles.append(Line2D([0], [0], marker='*', color='none', mfc='#fde047', mec='black', ms=13, label='목표점 (M 10 · 60 km)'))
fig.legend(handles=handles, loc='center', bbox_to_anchor=(0.5, 0.458), ncol=4, fontsize=9.8,
           frameon=True, facecolor='white', edgecolor='#d1d5db', columnspacing=1.4, handlelength=2.6)

# ============================================================ 하단: 민감도 M_max 막대
axb = fig.add_subplot(gs[1, :])
cases = J['candidates'][0]['cases']
labels = [c['label'] for c in cases]
short = ['1. 명목', '2. 항력\nCD +10%', '3. AB 비질량\n18 kg/kN', '4. 로켓 비질량\n4 kg/kN',
         '5. 날개/TPS\n35 kg/m²', '6. DMRJ\nIsp −10%', '7. 킥 종료\nM 3.55', '8. 복합 보수\nCD+5%·TPS30·로켓+5kg']
cands = J['candidates']
ncase = len(cases)
xs = [i * 1.0 for i in range(ncase + 1)]   # 마지막은 참고 가혹
bw = 0.26
for j, cand in enumerate(cands):
    vals = [c['M_max'] for c in cand['cases']]
    xs_j = [xs[i] + (j - 1) * bw for i in range(ncase)]
    bars = axb.bar(xs_j, vals, width=bw, color=CAND_COL[cand['key']], edgecolor='white', lw=0.6,
                   label='%s (명목 %.2f)' % (cand['label'], cand['nominal']['M_max']), zorder=3)
    for x, v in zip(xs_j, vals):
        axb.text(x, v + 0.02, '%.2f' % v, ha='center', va='bottom', fontsize=8.0,
                 color='#1f2937')
    # 참고 가혹
    sv = cand['stress']['M_max']
    axb.bar([xs[ncase] + (j - 1) * bw], [sv], width=bw, color=CAND_COL[cand['key']], edgecolor='#374151',
            lw=0.8, hatch='///', alpha=0.85, zorder=3)
    axb.text(xs[ncase] + (j - 1) * bw, sv + 0.02, '%.2f' % sv, ha='center', va='bottom', fontsize=8.0,
             color='#1f2937')

axb.axhline(10.0, color='#dc2626', lw=1.8, zorder=5)
axb.text(ncase + 0.42, 10.02, '목표 M 10.0', color='#dc2626', fontsize=10.5, ha='right', va='bottom', fontweight='bold')
axb.axvline(xs[ncase] - 0.5, color='#9ca3af', lw=1.0, ls=':')
axb.set_xticks(xs)
axb.set_xticklabels(short + ['참고: 가혹 5중 복합\n(C_D+10·AB18·Rk4\n·TPS35·DMRJ−10%)'], fontsize=8.8)
axb.set_ylim(9.3, 11.12)
axb.set_ylabel('최고 마하수 M_max', fontsize=10.5)
axb.set_title('민감도 감사 — 3개 안 × 8종 보수 조건(+참고 가혹)의 M_max (전부 3-DOF 재적분)',
              fontsize=12.6, pad=10)
axb.grid(True, axis='y', color='#e5e7eb', lw=0.7, zorder=0)
axb.tick_params(labelsize=9.5)
axb.legend(loc='upper left', fontsize=9.8, ncol=3, frameon=True, facecolor='white', edgecolor='#d1d5db')
axb.set_facecolor('#fbfcfd')
fig.text(0.985, 0.022,
         '요구 8종 24케이스 전부 PASS (M_max ≥ 10.0 · h_max ≥ 72.0 km · 이륙 제약 3종 통과)   |   참고 가혹 5중 복합만 FAIL (M 9.60~9.71 · h 68.6~68.9 km)',
         ha='right', va='bottom', fontsize=9.8, color='#374151',
         bbox=dict(boxstyle='round,pad=0.35', facecolor='#f8fafc', edgecolor='#cbd5e1'))

fig.suptitle('챌린지 2 — 정식 4모드 3-DOF 검증: 엔진 모드별 h–M 궤적(상단) · 민감도 M_max 감사(하단)',
             fontsize=15.5, y=0.982)
fig.text(0.5, 0.946,
         '목표 M ≥ 10.0 · h ≥ 60 km · JP-7/LOX 단독 | 시퀀스: AB 터보젯 → 터보램제트(M 3.2) → 로켓 킥(M 3.5) → 이중램 → 로켓 상단 | 2027-01-02',
         ha='center', fontsize=10.6, color='#374151')

fig.savefig(OUT, dpi=170, facecolor='white')
print('saved', OUT)
