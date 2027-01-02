# -*- coding: utf-8 -*-
"""챌린지 2 통합 4모드 검증 그림 (downloads/ch2-integrated-4mode-20270102.png)
상단: 3개 안 h–M 궤적 (통합 확정 A=B 실측 DMRJ, 엔진 모드별 색 · B 표식 · ch22 보정 대조)
중단: 민감도 M_max 막대 비교 (통합 확정 A=B · p21-ch20 게재값 표식 · 목표선 M 10.0)
하단 좌: 실측 vs ch22 보정 vs 감사 변형 1:1 M_max 비교 · 하단 우: p21-ch22 자체 틀(Δv 마진) 대조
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
J = json.load(open(os.path.join(HERE, 'ch2_verify_integrated_20270102.json'), encoding='utf-8'))
OUT = os.path.join(HERE, 'ch2-integrated-4mode-20270102.png')

FONT_PATH = '/usr/share/fonts/pickle-hwp/NotoSansCJKkr-Regular.ttf'
fm.fontManager.addfont(FONT_PATH)
FP = fm.FontProperties(fname=FONT_PATH)
plt.rcParams['font.family'] = FP.get_name()
plt.rcParams['axes.unicode_minus'] = False

MODE = {
    0: ('AB 터보젯 (M 0.30→2.50)', '#2563eb', '-', 2.6),
    1: ('터보램제트 TRJ (M 2.50→3.20)', '#0891b2', '-', 2.8),
    2: ('로켓 킥 (M 3.20→3.50, 9.0 kN·345 s)', '#f59e0b', '-', 3.4),
    3: ('이중램 DMRJ (M 3.50→JP-7 소진)', '#16a34a', '-', 3.0),
    4: ('로켓 상단 (→ M 10 · 60 km)', '#dc2626', '-', 2.8),
    5: ('무추력 정점 상승', '#7c3aed', '--', 1.9),
    6: ('재진입 활공', '#64748b', ':', 1.5),
}
CAND_COL = {'A': '#1d4ed8', 'B': '#0d9488', 'C': '#c2410c'}


def find(cand, variant, curve, case='nominal'):
    for r in cand['runs']:
        if r['variant'] == variant and r['curve'] == curve and r['case'] == case:
            return r
    return None


def plot_traj(ax, traj, mode_colors=True, alpha=1.0, lw_scale=1.0, zorder=3):
    seg_start = 0
    for k in range(1, len(traj) + 1):
        if k == len(traj) or traj[k][3] != traj[seg_start][3]:
            s = traj[seg_start][3]
            xs = [p[2] for p in traj[seg_start:k]]
            ys = [p[1] / 1000.0 for p in traj[seg_start:k]]
            if s in MODE and len(xs) >= 2:
                lab, col, ls, lw = MODE[s]
                ax.plot(xs, ys, linestyle=ls, color=col, lw=lw * lw_scale, alpha=alpha,
                        solid_capstyle='round', zorder=zorder)
            seg_start = k


fig = plt.figure(figsize=(16.4, 13.9), dpi=170, facecolor='white')
gs = fig.add_gridspec(3, 3, height_ratios=[1.12, 0.92, 0.80], hspace=0.52, wspace=0.10,
                      left=0.055, right=0.985, top=0.900, bottom=0.085)

# ============================================================ 상단: h–M 3패널
cands = J['candidates']
for i, cand in enumerate(cands):
    ax = fig.add_subplot(gs[0, i])
    n = find(cand, 'A', 'measured')
    nb = find(cand, 'B', 'measured')
    ncor = find(cand, 'A', 'corrected')
    traj = cand['traj']['A_measured']
    trajB = cand['traj']['B_measured']
    trajC = cand['traj']['A_corrected']
    # 통합 확정 A (실측 DMRJ) — 모드별 색
    plot_traj(ax, traj, zorder=3)
    # B (이중 계산 제거) = A 와 완전 일치: 성긴 흰 원 표식으로 겹침을 보인다
    step = max(1, len(trajB) // 34)
    bx = [p[2] for p in trajB[::step]]
    by = [p[1] / 1000.0 for p in trajB[::step]]
    ax.plot(bx, by, 'o', ms=4.8, mfc='white', mec='#111827', mew=0.9, zorder=4,
            label='B 이중계산 제거 = A (Δ0.000 kg)')
    # ch22 보정 DMRJ 대조 (M_hand 고정) — 가는 점선
    cx = [p[2] for p in trajC]
    cy = [p[1] / 1000.0 for p in trajC]
    ax.plot(cx, cy, ls='-', color='#6b7280', lw=1.4, alpha=0.85, zorder=2,
            label='ch22 보정 DMRJ (M_hand 고정 %.1f)' % cand['params']['mh'])
    # 목표선·목표점
    ax.axhline(60.0, color='#9ca3af', lw=1.1, ls=(0, (4, 3)), zorder=1)
    ax.axvline(10.0, color='#9ca3af', lw=1.1, ls=(0, (4, 3)), zorder=1)
    ax.plot([10.0], [60.0], marker='*', ms=15, mfc='#fde047', mec='black', mew=1.0, zorder=6)
    burn = [tl for tl in n['timeline'] if tl['idx'] == 4][0]
    ax.plot([burn['M1']], [burn['h1_km']], marker='o', ms=6, mfc='white', mec='#dc2626', mew=1.8, zorder=7)
    ax.plot([n['M_max']], [n['h_max_km']], marker='D', ms=5.5, color='#7c3aed', zorder=7)
    ax.plot([ncor['M_max']], [ncor['h_max_km']], marker='d', ms=5.0, mfc='white', mec='#6b7280', mew=1.3, zorder=7)
    ax.annotate('소진 M %.2f · h %.1f km' % (burn['M1'], burn['h1_km']),
                xy=(burn['M1'], burn['h1_km']), xytext=(0.4, 67.5), fontsize=8.8, color='#b91c1c',
                arrowprops=dict(arrowstyle='->', color='#b91c1c', lw=1.1), zorder=8)
    ax.annotate('정점 M %.2f · h %.2f km' % (n['M_max'], n['h_max_km']),
                xy=(n['M_max'], n['h_max_km']), xytext=(6.25, 81.0), fontsize=8.6, color='#5b21b6',
                arrowprops=dict(arrowstyle='->', color='#5b21b6', lw=1.1), zorder=8)
    ax.text(0.03, 0.962, '보정 DMRJ(M_hand 고정): M%.2f · h%.1f km' % (ncor['M_max'], ncor['h_max_km']),
            transform=ax.transAxes, fontsize=8.0, color='#4b5563')
    ax.text(0.03, 0.922, '보정 DMRJ(JP-7 소진점 전환): M%s' % ({'A': '10.845', 'B': '10.834', 'C': '10.857'}[cand['key']]),
            transform=ax.transAxes, fontsize=8.0, color='#4b5563')
    ax.set_title('%s — m0 %.1f kg · M_max %.2f · h_max %.2f km'
                 % (cand['label'], n['takeoff']['m0_to'], n['M_max'], n['h_max_km']), fontsize=12.0, pad=8)
    ax.set_xlim(0, 11.8)
    ax.set_ylim(0, 88)
    ax.grid(True, color='#e5e7eb', lw=0.7)
    ax.set_xlabel('마하수 M', fontsize=10.5)
    if i == 0:
        ax.set_ylabel('고도 h (km)', fontsize=10.5)
    else:
        ax.tick_params(labelleft=False)
    ax.tick_params(labelsize=9.5)
    ax.set_facecolor('#fbfcfd')
    ax.legend(loc='lower right', fontsize=7.8, framealpha=0.95, handlelength=1.8)

handles = [Line2D([0], [0], color=MODE[s][1], lw=MODE[s][3], ls=MODE[s][2], label=MODE[s][0])
           for s in (0, 1, 2, 3, 4, 5, 6)]
handles += [Line2D([0], [0], marker='o', color='none', mfc='white', mec='#111827', ms=6, label='B 이중계산 제거 = A (Δ0.000 kg)'),
            Line2D([0], [0], color='#6b7280', lw=1.4, label='ch22 보정 DMRJ (M_hand 고정, 대조)'),
            Line2D([0], [0], marker='*', color='none', mfc='#fde047', mec='black', ms=13, label='목표점 (M 10 · 60 km)')]
fig.legend(handles=handles, loc='center', bbox_to_anchor=(0.5, 0.617), ncol=5, fontsize=9.2,
           frameon=True, facecolor='white', edgecolor='#d1d5db', columnspacing=1.2, handlelength=2.4)

# ============================================================ 중단: 민감도 M_max 막대 (통합 확정 A=B · ch20 대조)
axb = fig.add_subplot(gs[1, :])
short = ['1. 명목', '2. 항력\nCD +10%', '3. AB 비질량\n18 kg/kN', '4. 로켓 비질량\n4 kg/kN',
         '5. 날개/TPS\n35 kg/m²', '6. DMRJ\nIsp −10%', '7. 킥 종료\nM 3.55', '8. 복합 보수\nCD+5%·TPS30·로켓+5kg',
         '참고: 가혹 5중 복합\n(CD+10·AB18·Rk4\n·TPS35·DMRJ−10%)']
case_keys = ['nominal', 'cd_p10', 'ab_18', 'rk_4', 'tps_35', 'dmrj_m10', 'kick_355', 'combined', 'stress']
xs = [i * 1.0 for i in range(len(case_keys))]
bw = 0.26
for j, cand in enumerate(cands):
    vals, valsB = [], []
    for ck in case_keys:
        vals.append(find(cand, 'A', 'measured', ck)['M_max'])
        valsB.append(find(cand, 'B', 'measured', ck)['M_max'])
    xs_j = [xs[i] + (j - 1) * bw for i in range(len(case_keys))]
    bars = axb.bar(xs_j, vals, width=bw, color=CAND_COL[cand['key']], edgecolor='white', lw=0.6,
                   label='통합 확정 A(=B) · %s (명목 %.2f)' % (cand['label'], vals[0]), zorder=3)
    for x, v in zip(xs_j, vals):
        axb.text(x, v + 0.02, '%.2f' % v, ha='center', va='bottom', fontsize=7.2, color='#1f2937')
    # p21-ch20 게재값 표식 (B 변형 = 동일) — 흰 원
    axb.plot(xs_j, valsB, 'o', ms=5.0, mfc='white', mec='#111827', mew=1.0, zorder=6)
    axb.bar([xs_j[-1]], [vals[-1]], width=bw, color=CAND_COL[cand['key']], edgecolor='#374151',
            lw=0.8, hatch='///', alpha=0.85, zorder=3)
axb.axhline(10.0, color='#dc2626', lw=1.8, zorder=5)
axb.text(len(case_keys) - 0.42, 10.06, '목표 M 10.0', color='#dc2626', fontsize=10.5, ha='right', va='bottom', fontweight='bold')
axb.axvline(xs[-1] - 0.5, color='#9ca3af', lw=1.0, ls=':')
axb.set_xticks(xs)
axb.set_xticklabels(short, fontsize=8.4)
axb.set_ylim(9.3, 11.12)
axb.set_ylabel('최고 마하수 M_max', fontsize=10.5)
axb.set_title('민감도 M_max 비교 — p21-ch20 게재값(○) vs 통합 확정본 A/B(막대) — 전 케이스 완전 일치(Δ 0.000 kg · ΔM 0.000)', fontsize=12.0, pad=8)
axb.grid(True, axis='y', color='#e5e7eb', lw=0.7, zorder=0)
axb.tick_params(labelsize=9.2)
axb.legend(loc='upper left', fontsize=8.8, ncol=3, frameon=True, facecolor='white', edgecolor='#d1d5db')
axb.set_facecolor('#fbfcfd')
axb.text(0.995, 0.955, '○ = p21-ch20 게재값 · 통합 B(이중 계산 제거) = A 와 소수점까지 동일',
         transform=axb.transAxes, ha='right', va='top', fontsize=9.0, color='#374151',
         bbox=dict(boxstyle='round,pad=0.3', facecolor='#f8fafc', edgecolor='#cbd5e1'))

# ============================================================ 하단 좌: 실측 vs ch22 보정 vs 감사 (명목)
axl = fig.add_subplot(gs[2, 0:2])
series = []
for cand in cands:
    k = cand['key']
    mA = find(cand, 'A', 'measured')['M_max']
    mC = find(cand, 'A', 'corrected')['M_max']
    sw = {x['mh']: x['M_max'] for x in J['mhand_sweep'][k + '|corrected']}
    mOpt = sw[{'A': 5.2, 'B': 5.2, 'C': 5.5}[k]]
    resv = [x for x in J['audit_variants']['V_RESERVE_restore'] if x['case'] == 'nominal'][{'A': 0, 'B': 1, 'C': 2}[k]]['M_max']
    dc = J['audit_variants']['V_DC1587_ch12_double_count'][{'A': 0, 'B': 1, 'C': 2}[k]]['M_max']
    series.append((cand['label'], mA, mC, mOpt, resv, dc))
xbase = [0, 1, 2]
bw2 = 0.135
cols = ['#1d4ed8', '#9ca3af', '#0d9488', '#f59e0b', '#b91c1c']
labs = ['실측 DMRJ · 통합 A=B (= p21-ch20)', 'ch22 보정 DMRJ · M_hand 고정',
        'ch22 보정 DMRJ · JP-7 소진점 M_hand', '감사: 예비+미기재 복원 (+10.515 kg)', '감사: ch12식 이중 계상 (+15.87 kg)']
for j in range(5):
    vals = [s[1 + j] for s in series]
    xs_j = [x + (j - 2) * bw2 for x in xbase]
    axl.bar(xs_j, vals, width=bw2, color=cols[j], edgecolor='white', lw=0.5, label=labs[j], zorder=3,
            hatch='//' if j == 4 else None)
    for x, v in zip(xs_j, vals):
        axl.text(x, v + 0.015, '%.2f' % v, ha='center', va='bottom', fontsize=6.6, color='#1f2937', rotation=90)
axl.axhline(10.0, color='#dc2626', lw=1.8, zorder=5)
axl.text(2.46, 10.02, '목표 M 10.0', color='#dc2626', fontsize=9.8, ha='right', va='bottom', fontweight='bold')
axl.set_xticks(xbase)
axl.set_xticklabels(['① 더 가벼운 안', '② 중간 여유 안', '③ 이중램 최대 안'], fontsize=10)
axl.set_ylim(9.8, 11.15)
axl.set_ylabel('M_max', fontsize=10.5)
axl.set_title('p21-ch20(실측) vs p21-ch22 보정 DMRJ vs 통합 A/B vs 감사 변형 — M_max 1:1 (전부 3-DOF 재적분)', fontsize=11.6, pad=8)
axl.grid(True, axis='y', color='#e5e7eb', lw=0.7, zorder=0)
axl.tick_params(labelsize=9.0)
axl.legend(loc='upper left', fontsize=7.3, ncol=2, frameon=True, facecolor='white', edgecolor='#d1d5db')
axl.set_facecolor('#fbfcfd')

# ============================================================ 하단 우: p21-ch22 자체 틀 (Δv 마진)
axr = fig.add_subplot(gs[2, 2])
c22 = J['ch22_reference']
items = [('ch22 명목\n(1D 모델)', c22['integration']['cases']['nominal'], '#94a3b8'),
         ('ch22 보정\n(1,400→1,100 s)', c22['integration']['cases']['corrected'], '#64748b'),
         ('ch22 실측\n(1,074→800 s)', c22['integration']['cases']['measured'], '#64748b'),
         ('ch22 보정+회복\nJP-7 +15·로켓 +10', c22['recovery']['corrected_JP7_15_RP_10']['margin'], '#0d9488')]
xs3 = list(range(len(items)))
vals3 = [x[1] for x in items]
axr.bar(xs3, vals3, width=0.58, color=[x[2] for x in items], edgecolor='white', zorder=3)
for x, v in zip(xs3, vals3):
    axr.text(x, v + (9 if v >= 0 else -9), '%+.1f' % v, ha='center', va='bottom' if v >= 0 else 'top', fontsize=8.2, color='#1f2937')
axr.axhline(0.0, color='#111827', lw=1.2, zorder=4)
axr.set_xticks(xs3)
axr.set_xticklabels([x[0] for x in items], fontsize=7.8)
axr.set_ylim(-300, 150)
axr.set_ylabel('Δv 마진 (m/s)', fontsize=10.0)
axr.set_title('p21-ch22 자체 틀 — 통로 점질량 · Δv 마진 [m/s]\n(M_max 없음 · 앵커 −12.1 m/s · 로켓 335 s)', fontsize=10.2, pad=8)
axr.grid(True, axis='y', color='#e5e7eb', lw=0.7, zorder=0)
axr.tick_params(labelsize=8.4)
axr.set_facecolor('#fbfcfd')

# ============================================================ 제목·각주
fig.suptitle('챌린지 2 통합 4모드 3-DOF 검증 — 별도 장 ①(p21-ch20) + ③(p21-ch22) 정합', fontsize=15.5, y=0.982)
fig.text(0.5, 0.949,
         '목표 M ≥ 10.0 · h ≥ 60 km · JP-7/LOX 단독 | 3안 × 질량식 A/B × 실측/ch22 보정 DMRJ × 8종 민감도 + 가혹 5중 = 108회 재적분 | 2027-01-02',
         ha='center', fontsize=10.2, color='#374151')
fig.text(0.5, 0.030,
         '이중 계산 정밀 해부: p21-ch20 질량식의 성장 여유 배분 20.39 kg 재가산 = 0.000 kg (B ≡ A)  |  보정 DMRJ 는 M_hand 고정 시 JP-7 잔량이 죽은 질량(9.4/5.4/12.3 kg) → JP-7 소진점 전환에서 최적  |  '
         'ch22 자체 결과는 다른 적분기(Δv 마진)라 M_max 와 직접 비교하지 않고 분리 표기',
         ha='center', fontsize=8.9, color='#4b5563')
fig.text(0.985, 0.008,
         '자체 계산 ch2_verify_integrated_20270102.py · 자체 그래프 · 데이터 JSON 동봉',
         ha='right', fontsize=8.0, color='#6b7280')

fig.savefig(OUT, dpi=170, facecolor='white')
print('saved', OUT)
