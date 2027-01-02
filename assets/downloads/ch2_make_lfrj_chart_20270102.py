# -*- coding: utf-8 -*-
"""챌린지 2 LFRJ 전환 검토 그림 (downloads/ch2-lfrj-verified-20270102.png)
상단: DMRJ ①(회색 기준) vs LFRJ ①·②·③·③b h–M 궤적(엔진 모드별 색) · 하단: 민감도 M_max 막대 비교 + 목표선 M 10.0
"""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, 'ch2_verify_lfrj_20270102.json'), encoding='utf-8'))
J4 = json.load(open(os.path.join(HERE, 'ch2_verify_4mode_20270102.json'), encoding='utf-8'))
OUT = os.path.join(HERE, 'ch2-lfrj-verified-20270102.png')

FONT_PATH = '/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf'
fm.fontManager.addfont(FONT_PATH)
FP = fm.FontProperties(fname=FONT_PATH)
plt.rcParams['font.family'] = FP.get_name()
plt.rcParams['axes.unicode_minus'] = False

# 엔진 모드 스타일 (stage_idx) — LFRJ 궤적
MODE = {
    0: ('AB 터보젯 (M 0.30→2.50)', '#2563eb', '-', 2.3),
    1: ('터보램제트 TRJ (M 2.50→3.20)', '#0891b2', '-', 2.5),
    2: ('로켓 킥 (M 3.20→3.50)', '#f59e0b', '-', 2.9),
    3: ('액체 램제트 LFRJ (M 3.50→전환)', '#16a34a', '-', 2.8),
    4: ('로켓 상단 (→ M 10 · 60 km)', '#dc2626', '-', 2.5),
    5: ('무추력 정점 상승', '#7c3aed', '--', 1.7),
    6: ('재진입 활공', '#64748b', ':', 1.4),
}
CAND_COL = {'A': '#1d4ed8', 'B': '#0d9488', 'C': '#c2410c', 'D': '#7c3aed'}
CAND_SHORT = {'A': '① 동일 기체', 'B': '② 경량화', 'C': '③ 추가 경량화', 'D': '③b (+건조 −10 kg)'}


def segments(traj):
    """스테이지별 연속 구간 (xs, ys_km, stage)."""
    out = []
    seg_start = 0
    for k in range(1, len(traj) + 1):
        if k == len(traj) or traj[k][3] != traj[seg_start][3]:
            out.append(([p[2] for p in traj[seg_start:k]], [p[1] / 1000.0 for p in traj[seg_start:k]], traj[seg_start][3]))
            seg_start = k
    return out


def draw_lfrj(ax, traj, lw_scale=1.0):
    for xs, ys, s in segments(traj):
        if s in MODE and len(xs) >= 2:
            lab, col, ls, lw = MODE[s]
            ax.plot(xs, ys, linestyle=ls, color=col, lw=lw * lw_scale, solid_capstyle='round', zorder=4)


dmrj1 = J4['candidates'][0]
dmrj_traj = dmrj1['traj']

fig = plt.figure(figsize=(16.4, 12.2), dpi=170, facecolor='white')
gs = fig.add_gridspec(2, 3, height_ratios=[1.08, 1.0], hspace=0.80, wspace=0.09,
                      left=0.055, right=0.985, top=0.870, bottom=0.125)

cands = {c['key']: c for c in J['candidates']}

# ============================================================ 상단: h–M 3패널
panels = [
    ('A', ['A'], '① 동일 기체 — DMRJ ① vs LFRJ ① (m0 687.7 kg · 로켓 +120 kg · JP-7 +30 kg)'),
    ('B', ['B'], '② 경량화 — 로켓 추진제 +100 kg · m0 663.0 kg (−24.7 kg)'),
    ('C', ['C', 'D'], '③ · ③b — 로켓 추진제 +90 kg · m0 650.6 / 640.3 kg'),
]
axs = []
for i, (key, keys, title) in enumerate(panels):
    ax = fig.add_subplot(gs[0, i])
    axs.append(ax)
    # DMRJ ① 기준 궤적 (회색 파선)
    for xs, ys, s in segments(dmrj_traj):
        if len(xs) >= 2 and 0 <= s <= 6:
            ax.plot(xs, ys, color='#9ca3af', lw=2.6, ls=(0, (5, 2.5)), zorder=2,
                    label='DMRJ ① 기준 (m0 687.7 kg · M_max 10.70)' if (i == 0 and s == 0) else None)
    for kk in keys:
        draw_lfrj(ax, cands[kk]['traj'])
    ax.axhline(60.0, color='#9ca3af', lw=1.0, ls=(0, (4, 3)), zorder=1)
    ax.axvline(10.0, color='#9ca3af', lw=1.0, ls=(0, (4, 3)), zorder=1)
    ax.plot([10.0], [60.0], marker='*', ms=15, mfc='#fde047', mec='black', mew=1.0, zorder=7)
    # DMRJ ① 정점
    ax.plot([dmrj1['nominal']['M_max']], [dmrj1['nominal']['h_max_km']], marker='D', ms=5.0, color='#9ca3af',
            mec='#4b5563', mew=0.8, zorder=6)
    # LFRJ 각 안 정점과 소진점
    ann_y = {('A', 'A'): (11.4, 82.0), ('B', 'B'): (11.4, 82.0), ('C', 'C'): (9.7, 69.0), ('C', 'D'): (11.4, 82.5)}
    for kk in keys:
        n = cands[kk]['nominal']
        ax.plot([n['M_max']], [n['h_max_km']], marker='D', ms=5.5, color=CAND_COL[kk], zorder=7)
        tx, ty = ann_y[(key, kk)]
        nm = 'LFRJ ①' if kk == 'A' else ('LFRJ ②' if kk == 'B' else ('LFRJ ③' if kk == 'C' else 'LFRJ ③b'))
        ax.annotate('%s  M %.2f · h %.2f km' % (nm, n['M_max'], n['h_max_km']),
                    xy=(n['M_max'], n['h_max_km']), xytext=(tx, ty), fontsize=8.6, color=CAND_COL[kk], ha='right',
                    arrowprops=dict(arrowstyle='->', color=CAND_COL[kk], lw=1.1, shrinkA=0, shrinkB=3), zorder=8)
        burn = [tl for tl in n['timeline'] if tl['idx'] == 4][0]
        if kk == keys[0]:
            ax.annotate('전환 M %.2f · h %.1f km' % (n['lfrj_end_M'], burn['h0_km']),
                        xy=(n['lfrj_end_M'], burn['h0_km']), xytext=(5.9, 29.5), fontsize=8.4,
                        color='#166534' if kk != 'C' else '#9a3412',
                        arrowprops=dict(arrowstyle='->', color='#166534' if kk != 'C' else '#9a3412', lw=1.0, shrinkA=0, shrinkB=2),
                        zorder=8)
    # 하단 우측 요약 문구
    dmr = J['dmrj_ref']['A']
    n0 = cands[keys[0]]['nominal']
    txt = '회색 파선 DMRJ ① 기준: m0 %.1f kg · M %.2f · h %.2f km' % (dmr['m0'], dmr['M_max'], dmr['h_max'])
    txt += '\n%s · m0 %.1f kg · LFRJ 끝 M %.2f (%s)' % (
        CAND_SHORT[keys[0]], n0['takeoff']['m0_to'], n0['lfrj_end_M'], n0['lfrj_end_by'])
    txt += '\n로켓 추진제 잔량 %.2f kg · JP-7 잔량 %.2f kg' % (
        max(n0['rp_left_at_burnout'], 0.0), max(n0['jp7_left_at_lfrj_end'], 0.0))
    if len(keys) > 1:
        n1 = cands[keys[1]]['nominal']
        txt += '\n③b · m0 %.1f kg · LFRJ 끝 M %.2f · JP-7 잔량 %.2f kg' % (
            n1['takeoff']['m0_to'], n1['lfrj_end_M'], max(n1['jp7_left_at_lfrj_end'], 0.0))
    ax.text(0.985, 0.025, txt, transform=ax.transAxes, fontsize=7.6, color='#1f2937', ha='right', va='bottom',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', edgecolor='#cbd5e1', alpha=0.94), zorder=9)
    ax.text(0.02, 0.955, '목표점 (M 10, 60 km)', transform=ax.transAxes, fontsize=8.4, color='#4b5563', va='top')
    ax.set_title(title, fontsize=10.8, pad=10)
    ax.set_xlim(0, 11.6)
    ax.set_ylim(0, 86)
    ax.grid(True, color='#e5e7eb', lw=0.7)
    ax.set_xlabel('마하수 M', fontsize=10.5)
    if i == 0:
        ax.set_ylabel('고도 h (km)', fontsize=10.5)
    else:
        ax.tick_params(labelleft=False)
    ax.tick_params(labelsize=9.3)
    ax.set_facecolor('#fbfcfd')

handles = [Line2D([0], [0], color=MODE[s][1], lw=MODE[s][3], ls=MODE[s][2], label=MODE[s][0])
           for s in (0, 1, 2, 3, 4, 5, 6)]
handles.append(Line2D([0], [0], color='#9ca3af', lw=2.6, ls=(0, (5, 2.5)), label='DMRJ ① 기준 궤적 (비교용)'))
handles.append(Line2D([0], [0], marker='*', color='none', mfc='#fde047', mec='black', ms=13, label='목표점 (M 10 · 60 km)'))
fig.legend(handles=handles, loc='center', bbox_to_anchor=(0.5, 0.487), ncol=4, fontsize=9.4,
           frameon=True, facecolor='white', edgecolor='#d1d5db', columnspacing=1.2, handlelength=2.5)

# ============================================================ 하단: 민감도 M_max 막대
axb = fig.add_subplot(gs[1, :])
order = ['A', 'B', 'C', 'D']
cl = cands['A']['cases']
short = ['1. 명목', '2. 항력\nC_D +10%', '3. AB 비질량\n18 kg/kN', '4. 로켓 비질량\n4 kg/kN',
         '5. 날개/TPS\n35 kg/m²', '6. LFRJ\nIsp −10%', '7. 킥 종료\nM 3.55', '8. 복합 보수\nC_D+5%·TPS30·로켓+5kg']
ncase = len(cl)
xs = [i * 1.0 for i in range(ncase + 1)]
bw = 0.20
for j, kk in enumerate(order):
    cand = cands[kk]
    vals = [c['M_max'] for c in cand['cases']]
    xs_j = [xs[i] + (j - 1.5) * bw for i in range(ncase)]
    axb.bar(xs_j, vals, width=bw, color=CAND_COL[kk], edgecolor='white', lw=0.5,
            label='%s (명목 %.2f)' % (CAND_SHORT[kk], cand['nominal']['M_max']), zorder=3)
    for x, v in zip(xs_j, vals):
        axb.text(x, v + 0.02, '%.2f' % v, ha='center', va='bottom', fontsize=7.1, color='#1f2937', rotation=90)
    sv = cand['stress']['M_max']
    axb.bar([xs[ncase] + (j - 1.5) * bw], [sv], width=bw, color=CAND_COL[kk], edgecolor='#374151',
            lw=0.7, hatch='///', alpha=0.85, zorder=3)
    axb.text(xs[ncase] + (j - 1.5) * bw, sv + 0.02, '%.2f' % sv, ha='center', va='bottom', fontsize=7.1, color='#1f2937', rotation=90)

axb.axhline(10.0, color='#dc2626', lw=1.8, zorder=5)
axb.text(ncase + 0.62, 9.95, '목표 M 10.0', color='#dc2626', fontsize=9.8, ha='left', va='center', fontweight='bold', bbox=dict(facecolor='white', edgecolor='none', pad=1.0), zorder=6)
axb.axhline(10.696, color='#6b7280', lw=1.2, ls='--', zorder=4)
axb.text(ncase + 0.62, 10.64, 'DMRJ ① 명목\nM 10.70\n(m0 687.7 kg)', color='#4b5563', fontsize=8.6, ha='left', va='top', bbox=dict(facecolor='white', edgecolor='none', pad=1.0), zorder=6)
axb.axvline(xs[ncase] - 0.5, color='#9ca3af', lw=1.0, ls=':')
axb.set_xticks(xs)
axb.set_xticklabels(short + ['참고: 가혹 5중 복합\n(C_D+10·AB18·Rk4\n·TPS35·LFRJ Isp−10%)'], fontsize=8.5)
axb.set_xlim(-0.55, ncase + 1.45)
axb.set_ylim(9.3, 11.45)
axb.set_ylabel('최고 마하수 M_max', fontsize=10.5)
axb.set_title('민감도 감사 — LFRJ 4개 안 × 8종 보수 조건(+참고 가혹)의 M_max (전부 3-DOF 재적분 · 전환 M 5.0)',
              fontsize=12.2, pad=10)
axb.grid(True, axis='y', color='#e5e7eb', lw=0.7, zorder=0)
axb.tick_params(labelsize=9.3)
axb.legend(loc='upper left', fontsize=9.3, ncol=4, frameon=True, facecolor='white', edgecolor='#d1d5db',
           bbox_to_anchor=(0.0, 1.0))
axb.set_facecolor('#fbfcfd')
fig.text(0.985, 0.020,
         '요구 8종 32케이스 전부 PASS (M_max ≥ 10.22 · h_max ≥ 72.9 km · 이륙 제약 3종 통과)   |   참고 가혹 5중 복합만 FAIL (M 9.60~9.93 · h 69.5~71.8 km)',
         ha='right', va='bottom', fontsize=9.6, color='#374151',
         bbox=dict(boxstyle='round,pad=0.35', facecolor='#f8fafc', edgecolor='#cbd5e1'))

fig.suptitle('챌린지 2 — DMRJ 대신 순수 아음속 연소 액체 램제트(LFRJ): h–M 궤적 비교(상단) · 민감도 M_max 감사(하단)',
             fontsize=15.0, y=0.981)
fig.text(0.5, 0.945,
         '목표 M ≥ 10.0 · h ≥ 60 km · JP-7/LOX 단독 | 시퀀스: AB 터보젯 → 터보램제트(M 3.2) → 로켓 킥(M 3.5) → 액체 램제트 LFRJ → 로켓 상단 | 2027-01-02',
         ha='center', fontsize=10.2, color='#374151')

fig.savefig(OUT, dpi=170, facecolor='white')
print('saved', OUT)
