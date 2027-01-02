# -*- coding: utf-8 -*-
"""챌린지 2 LFRJ 보조 그림 (downloads/ch2-lfrj-isp-sweep-20270102.png)
왼쪽: DMRJ_CURVE vs LFRJ_CURVE 비추력 곡선 (M 3.5~6.5)과 이 설계가 쓰는 창 M 3.5~5.0
오른쪽: 전환 목표 마하수 M_hand 스윕 (4.8~5.4) — LFRJ 4개 안의 M_max
"""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, 'ch2_verify_lfrj_20270102.json'), encoding='utf-8'))
S = json.load(open(os.path.join(HERE, 'ch2_lfrj_mhand_sweep_20270102.json'), encoding='utf-8'))
OUT = os.path.join(HERE, 'ch2-lfrj-isp-sweep-20270102.png')

FONT_PATH = '/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf'
fm.fontManager.addfont(FONT_PATH)
FP = fm.FontProperties(fname=FONT_PATH)
plt.rcParams['font.family'] = FP.get_name()
plt.rcParams['axes.unicode_minus'] = False

DMRJ = [(3.5, 1000.0), (4.0, 967.0), (4.5, 880.0), (5.0, 800.0), (5.2, 800.0), (5.5, 800.0), (6.0, 790.0), (6.5, 750.0)]
LFRJ = [(3.5, 1250.0), (4.0, 1150.0), (4.5, 1080.0), (5.0, 1000.0), (5.2, 920.0), (5.5, 820.0), (6.0, 700.0)]
CAND_COL = {'A': '#1d4ed8', 'B': '#0d9488', 'C': '#c2410c', 'D': '#7c3aed'}
CAND_SHORT = {'A': '① 동일 기체 (로켓 +120 kg)', 'B': '② 경량화 (로켓 +100 kg)', 'C': '③ 추가 경량화 (로켓 +90 kg)',
              'D': '③b 추가 경량화 + 건조 −10 kg'}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.2, 6.6), dpi=170, facecolor='white',
                               gridspec_kw=dict(left=0.06, right=0.985, top=0.83, bottom=0.125, wspace=0.20))

# ---------------- 왼쪽: Isp 곡선
ax1.axvspan(3.5, 5.0, color='#dcfce7', alpha=0.75, zorder=0)
ax1.text(4.25, 1322, '이 설계가 실제로 쓰는 창\nM 3.5 ~ 5.0', ha='center', va='top', fontsize=10.2, color='#166534')
ax1.plot([p[0] for p in DMRJ], [p[1] for p in DMRJ], color='#6b7280', lw=2.4, ls=(0, (5, 2.5)), marker='o', ms=5.2,
         mfc='white', mec='#4b5563', label='DMRJ(이중램) 비추력 곡선 — 실측 기반 (Byun & Kim 2026 · Byun & Choi 2026 · Jin et al. 2024)', zorder=3)
ax1.plot([p[0] for p in LFRJ], [p[1] for p in LFRJ], color='#16a34a', lw=2.8, marker='s', ms=5.6,
         label='LFRJ(아음속 연소 액체 램제트) 비추력 곡선 — 문헌 (Tan & Wu 2013 · Gany 2006 · Kang 2013)', zorder=4)
for m, v in LFRJ[:4]:
    ax1.annotate('%d s' % v, xy=(m, v), xytext=(0, 10), textcoords='offset points', ha='center', fontsize=8.8, color='#166534')
for m, v in DMRJ[:4]:
    ax1.annotate('%d s' % v, xy=(m, v), xytext=(0, -16), textcoords='offset points', ha='center', fontsize=8.8, color='#4b5563')
ax1.annotate('교차 ≈ M 5.05\n(LFRJ 1,000 → 920 s,\nDMRJ 800 s)', xy=(5.05, 965), xytext=(5.42, 1130), fontsize=8.8, color='#374151',
             arrowprops=dict(arrowstyle='->', color='#374151', lw=1.1))
ax1.set_xlim(3.4, 6.55)
ax1.set_ylim(640, 1350)
ax1.set_xlabel('마하수 M', fontsize=11)
ax1.set_ylabel('비추력 I_sp (s)', fontsize=11)
ax1.set_title('비추력 곡선 — M 3.5~5.0 에서는 LFRJ 가 DMRJ 보다 12~25 % 높다', fontsize=11.6, pad=10)
ax1.grid(True, color='#e5e7eb', lw=0.7)
ax1.tick_params(labelsize=9.3)
ax1.set_facecolor('#fbfcfd')
ax1.legend(loc='lower left', fontsize=8.2, frameon=True, facecolor='white', edgecolor='#d1d5db')

# ---------------- 오른쪽: M_hand 스윕
for key in ['A', 'B', 'C', 'D']:
    rr = [r for r in S['rows'] if r['key'] == key]
    xs = [r['mh'] for r in rr]
    ys = [r['M_max'] for r in rr]
    ax2.plot(xs, ys, color=CAND_COL[key], lw=2.2, marker='o', ms=5.5, label=CAND_SHORT[key], zorder=3)
    ax2.annotate('%.2f' % ys[-1], xy=(xs[-1], ys[-1]), xytext=(5, -3), textcoords='offset points', fontsize=8.2, color=CAND_COL[key])
ax2.axhline(10.0, color='#dc2626', lw=1.6, zorder=2)
ax2.text(4.79, 10.01, '목표 M 10.0', color='#dc2626', fontsize=9.6, va='bottom', fontweight='bold')
ax2.axvline(5.0, color='#9ca3af', lw=1.2, ls=':', zorder=1)
ax2.text(5.005, 10.92, '본문 기준\n전환 M 5.0', fontsize=8.8, color='#4b5563', va='top')
ax2.axvline(5.15, color='#bbf7d0', lw=6.0, alpha=0.6, zorder=0)
ax2.text(5.155, 10.26, '전환 M 을 JP-7 소진점(5.1~5.2)\n까지 올리면 ②③③b 가\n+0.11~0.31 M 좋아진다', fontsize=8.4, color='#166534', va='bottom')
ax2.set_xlim(4.76, 5.47)
ax2.set_ylim(9.9, 11.15)
ax2.set_xlabel('전환 목표 마하수 M_hand', fontsize=11)
ax2.set_ylabel('최고 마하수 M_max', fontsize=11)
ax2.set_title('전환 목표 마하수를 바꾸면 — 남는 JP-7 이 죽은 질량이 되는 효과와 소진점 전환의 이득', fontsize=11.6, pad=10)
ax2.grid(True, color='#e5e7eb', lw=0.7)
ax2.tick_params(labelsize=9.3)
ax2.set_facecolor('#fbfcfd')
ax2.legend(loc='lower right', fontsize=8.4, frameon=True, facecolor='white', edgecolor='#d1d5db')

fig.suptitle('챌린지 2 LFRJ — 왜 M 3.5~5.0 에서는 순수 아음속 연소 액체 램제트인가 (비추력 곡선 · 전환 목표 마하수 스윕)', fontsize=13.6, y=0.962)
fig.text(0.5, 0.915, 'JP-7/LOX 단독 · 목표 M ≥ 10.0 · h ≥ 60 km · 2027-01-02 · 자체 계산(ch2_verify_lfrj_20270102.py · ch2_lfrj_mhand_sweep_20270102.py)',
         ha='center', fontsize=9.4, color='#374151')
fig.savefig(OUT, dpi=170, facecolor='white')
print('saved', OUT)
