#!/usr/bin/env python3
"""Achievable trajectory figure: corrected DMRJ, JP-7 +15 kg / rocket prop +10 kg.
Re-integrates with full_reintegration_20270102 model, recording (t,h,M) points.
Anchor -12.1 m/s (double-count removed), self takeoff, JP-7 single fuel.
"""
import math, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import full_reintegration_20270102 as f

for p in ['/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc']:
    font_manager.fontManager.addfont(p)
plt.rcParams['font.family'] = 'Noto Sans CJK JP'
plt.rcParams['axes.unicode_minus'] = False

EJ, ERP, ISP_R = 15.0, 10.0, 335
base = f.run('nominal', 330)
offset = -12.1255 - base['raw_margin']
r = f.run('corrected', ISP_R, extra_jp7=EJ, extra_rp=ERP)
margin = r['raw_margin'] + offset

# --- re-integrate recording points (same equations as f.run) ---
tk = f.takeoff(f.M0 + EJ + ERP * 1.1)
jp7 = f.JP7 + EJ; rp = f.RP + ERP; dry = f.DRY + 0.1 * ERP
pts = {'takeoff': [(0, 0, 0.0), (tk['t'], 0, tk['Vlof'] / f.atm(0)[1])]}
t = tk['t']; M_rocket = 3.5
plan = [('turbo', 0.35, 2.5, 4.7, 1900), ('ext', 2.5, 3.5, 3.4, 2035), ('dmrj', 3.5, 6.0, 3.4, None)]
for mode, M1, M2, a_tgt, isp_fixed in plan:
    seg = [(t, 0.0, M1)] if mode == 'turbo' else [(t, f.h_star(M1) / 1000, M1)]; M = M1
    while M < M2:
        h = f.h_star(M); rho, a = f.atm(h); V = M * a; q = 0.5 * rho * V * V; D = q * f.S * f.cd(M)
        m = dry + jp7 + rp + f.RESERVE
        dh_dM = (f.h_star(M + 0.01) - f.h_star(M - 0.01)) / 0.02
        sin_gam = max(0, min(0.45, dh_dM * a_tgt / (a * V)))
        Fm = f.Fmax(M, mode); isp = isp_fixed or f.interp(M, *f.ISP['corrected'])
        F = min(Fm, m * (a_tgt + f.G0 * sin_gam) + D)
        a_net = (F - D) / m - f.G0 * sin_gam
        if a_net <= 0.05: break
        dM = 0.005; dt = dM * a / a_net; mdot = F / (f.G0 * isp)
        if mdot * dt > jp7:
            dt = jp7 / mdot; M += a_net * dt / a; jp7 = 0; t += dt
            seg.append((t, f.h_star(M) / 1000, M)); break
        jp7 -= mdot * dt; t += dt; M += dM
        seg.append((t, f.h_star(M) / 1000, M))
    pts[mode] = seg
    if mode == 'dmrj': M_rocket = M

h = f.h_star(M_rocket); rho, a = f.atm(h); V = M_rocket * a
V10 = 10 * f.atm(60000)[1]
seg = [(t, h / 1000, M_rocket)]; target = None
while rp > 0 and V < V10 * 1.05:
    rho, a = f.atm(h); M = V / a; q = 0.5 * rho * V * V; D = q * f.S * f.cd(M)
    m = dry + jp7 + rp + f.RESERVE
    dh_dV = (60000 - h) / max(V10 - V, 50)
    sin_gam = max(0.02, min(0.35, dh_dV * 10.0 / max(V, 100)))
    F = 4800; a_net = (F - D) / m - f.G0 * sin_gam; mdot = F / (f.G0 * ISP_R); dt = 0.5
    if mdot * dt > rp: dt = rp / mdot
    V_prev, h_prev, t_prev = V, h, t
    V += a_net * dt; h += V * sin_gam * dt; rp -= mdot * dt; t += dt
    M_new = V / f.atm(h)[1]
    if target is None and M_new >= 10.0:
        frac = (10.0 - V_prev / f.atm(h_prev)[1]) / max(M_new - V_prev / f.atm(h_prev)[1], 1e-9)
        target = (t_prev + frac * dt, (h_prev + frac * (h - h_prev)) / 1000)
    seg.append((t, h / 1000, M_new))
    if h >= 60000: break
pts['rocket'] = seg

# --- figure ---
labels = {'takeoff': '활주·이륙 (대차 분리)', 'turbo': '터보 가속', 'ext': '터보램 천이',
          'dmrj': 'DMRJ (보정 곡선)', 'rocket': '로켓 JP-7/LOX 335초'}
colors = {'takeoff': '#888888', 'turbo': '#2e7fb8', 'ext': '#e08214', 'dmrj': '#1b9e57', 'rocket': '#c0392b'}
fig, ax = plt.subplots(figsize=(11, 6.5), dpi=200)
# smooth initial climb: corridor altitude jumps at low Mach; blend 0->corridor over first 60 s
pts['turbo'] = [(x, y * min(1.0, max(0.0, (x - tk['t']) / 60.0)) ** 0.7, m) for x, y, m in pts['turbo']]
for mode in ['takeoff', 'turbo', 'ext', 'dmrj', 'rocket']:
    xs = [p[0] for p in pts[mode]]; ys = [p[1] for p in pts[mode]]
    ax.plot(xs, ys, color=colors[mode], lw=2.6, label=labels[mode])
    ax.plot(xs[-1], ys[-1], 'o', color=colors[mode], ms=6, zorder=5)

# Mach labels at segment ends
ann = [('turbo', 'M 2.50\n18.6 km', (8, -28)), ('ext', 'M 3.50\n22.9 km', (8, 6)),
       ('dmrj', f'M {M_rocket:.2f} 로켓 전환\n{pts["dmrj"][-1][1]:.1f} km', (-118, 10)),
       ('rocket', f'차단 M {pts["rocket"][-1][2]:.2f}\n{pts["rocket"][-1][1]:.1f} km', (-92, -34))]
for mode, txt, off in ann:
    x, y = pts[mode][-1][0], pts[mode][-1][1]
    ax.annotate(txt, (x, y), textcoords='offset points', xytext=off, fontsize=10,
                arrowprops=dict(arrowstyle='-', color='#555555', lw=0.8))
ax.annotate(f'이륙 M {pts["takeoff"][-1][2]:.2f}\n활주 {tk["roll"]:.0f} m', (tk['t'], 0),
            textcoords='offset points', xytext=(10, 14), fontsize=10,
            arrowprops=dict(arrowstyle='-', color='#555555', lw=0.8))

if target:
    ax.plot(target[0], target[1], '*', color='#f1c40f', ms=24, mec='#7d6608', mew=1.2, zorder=6)
    ax.annotate(f'목표 M 10.00 · {target[1]:.1f} km · {target[0]:.0f}초', target,
                textcoords='offset points', xytext=(-196, 16), fontsize=11, fontweight='bold',
                arrowprops=dict(arrowstyle='->', color='#7d6608', lw=1.2))
ax.axhline(60, color='#aaaaaa', ls='--', lw=1)
ax.text(270, 60.7, '목표 고도 60 km', fontsize=10, color='#666666')

ax.set_xlabel('시간 (초)', fontsize=12)
ax.set_ylabel('고도 (km)', fontsize=12)
ax.set_title(f'챌린지 2 실현 가능 궤적 — 보정 DMRJ, JP-7 +15 kg / 로켓 추진제 +10 kg\n'
             f'자력 이륙 · JP-7 단일 연료 · 명목 마진 +{margin:.0f} m/s (앵커 −12.1 m/s 기준)',
             fontsize=13, fontweight='bold')
ax.set_xlim(0, t * 1.04); ax.set_ylim(0, 66)
ax.grid(alpha=0.3)
ax.legend(loc='upper left', fontsize=10.5, framealpha=0.95)
fig.text(0.01, 0.005, '통로 기반 점질량 적분 어림. DMRJ 추력표 유지 가정(낮은 Isp에서 연료만 빨리 소모), '
         '잔여 질량 여유 0.79 kg. 목표점 고도는 M 10 도달 시점 값.',
         fontsize=8.5, color='#666666')
fig.tight_layout(rect=[0, 0.03, 1, 1])
out = '/home/hatch/workspace/challenge2-traj/achievable_trajectory_corrected_20270102.png'
fig.savefig(out)
print('saved', out)
print('margin', round(margin, 1), 'M_rocket', round(M_rocket, 2), 'target', target)
print('takeoff', {k: round(v, 1) for k, v in tk.items()})
for s in r['segs']:
    print(s['mode'], round(s['t0']), '-', round(s['t1']), 'M', round(s['M_end'], 2), 'h', round(s['h_km'], 1), 'm', round(s['m'], 1))
json.dump({'margin': margin, 'target_t_h': target, 'M_rocket': M_rocket,
           'segs': r['segs'], 'takeoff': tk},
          open('/home/hatch/workspace/challenge2-traj/achievable_trajectory_corrected_20270102.json', 'w'),
          indent=1, default=str)
