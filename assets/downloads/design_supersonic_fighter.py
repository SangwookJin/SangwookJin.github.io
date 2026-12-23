#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_supersonic_fighter.py — 17편 6장 「초음속기·전투기」 계산 스크립트
======================================================================

F-16급 단발 초음속 전투기 한 대를 면적 법칙·초음속 항력·에너지 기동성으로 설계한다.
표준 라이브러리만 쓴다.  python3 design_supersonic_fighter.py

계산하는 것
-----------
1) 날개 기하: 전단 델타(cropped delta) 평면형 (b, c_r, c_t) → S, AR, MAC, 테이퍼비
   날개하중 W/S = m g / S,  해면 정지 추력/중량비 T/W = T_SL,AB / (m g)
2) 항력 극선:
       C_D = C_D0(M) + k(M) C_L²
   C_D0(M) = 0.016 + C_D,wave(M)   — 아음속 0.016(마찰·형상), 파동항력은
       M ≤ M_dd(0.93): 0
       M_dd < M ≤ 1 : 0.45 (M − M_dd)²            (천음속 항력 급증)
       M > 1 : 0.45 (1 − M_dd)² + 0.018 (M − 1)   (초음속 파동항력)
   면적 법칙을 하지 않은 형상은 M_dd 0.86, 초음속 기울기 0.030 (파동항력 약 1.6배).
   유도항력 계수 k(M) = 0.1325 (M ≤ 0.9) → +0.14 (M − 0.9) (M > 0.9, 델타 날개).
3) 엔진(저바이패스 터보팬, 우회비 0.87, 애프터버너):
       건조 추력 76.1 kN, 애프터버너 129.4 kN, TSFC 건조 0.70 / AB 1.94 lb/(lbf·h)
       추력 감소: T(M, σ) = T_SL · σ^0.70 · (1 + 0.12 M)   (AB),
                  T(M, σ) = T_SL · σ^0.80 · (1 + 0.05 M)   (건조)
4) 비잉여출력(Ps):  Ps = V (T − D) / W = V [ T/W − q C_D0/(W/S) − k n² (W/S)/q ]
   n = 1 수평 비행, n = √(1 + (ω V/g)²) 선회.
5) E-M 도그하우스 (고도 5 km, 전투중량 13.8 t):
       양력 한계 n_lift = q C_Lmax/(W/S) (C_Lmax 1.2, 모서리 속도), 구조 한계 9 g,
       지속선회(Ps = 0) n_sust, 순간선회(양력 한계), Ps 0·50·100·150·200 m/s 등고선.
6) 매칭 차트(제약 선도) — 가로 W/S, 세로 해면 AB 정지 T/W (W는 13.8 t 고정):
       · 지속선회 9°/s (M 0.9, 5 km)       · 순간선회 14°/s 양력 한계(W/S 상한)
       · 상승률 250 m/s (해면, M 0.9)      · 가속 Ps 100 m/s (M 0.9, 5 km)
       · 마하 1.8 대시 (11 km, AB)         · 이륙 600 m (50 ft, 이륙 플랩 C_Lmax 1.4)
       · 착륙 실속 V_S ≤ 80 m/s (W/S 상한)
7) 초음속 순항·슈퍼크루즈: 11 km에서 M 1.4~2.2의 아음속/초음속 항력, 필요 추력,
   건조 추력만으로 평형(슈퍼크루즈)이 되는지, AB/건조 브레게 항속거리.
8) 면적 법칙 비교: M 0.6~2.2의 C_D0(적용/미적용).

공기: ISA(국제표준대기).
한계: 청정 형상(외부 무장·흡입구 손실·트림 항력을 따로 넣지 않음)이라 실제보다 낙관적이다.
      실제 F-16은 건조 추력만으로 M 1.1~1.2를 넘지 못한다. 엔진 추력 감소도 간이 모델이다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_supersonic_fighter.csv        — 설계 한 묶음(item/value/unit/note)
  · design_supersonic_fighter_sweep.csv  — group: constraint / em / ps / drag / area / super
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G = 9.80665

# ---------------------------------------------------------------------------
# 설계값 — F-16급 단발 초음속 전투기
# ---------------------------------------------------------------------------
OEW = 8600.0          # kg, 기본운용빈질량
FUEL_CAP = 3200.0     # kg, 기내 연료
PAYLOAD = 2000.0      # kg, 공대공 미사일·파드 등 임무장비
W_COMBAT = OEW + FUEL_CAP + PAYLOAD   # 13,800 kg — 전투 중량
MTOW = 19200.0        # kg, 외부 연료탱크 포함 최대이륙중량

WING = dict(b=9.45, c_r=4.84, c_t=1.06)
S_WING = 0.5 * (WING["c_r"] + WING["c_t"]) * WING["b"]
AR = WING["b"] ** 2 / S_WING
LAM = WING["c_t"] / WING["c_r"]
MAC = (2.0 / 3.0) * WING["c_r"] * (1 + LAM + LAM * LAM) / (1 + LAM)
SWEEP_LE = 40.0
TC = 0.04             # 평균 두께비 4 %

T_DRY = 76000.0       # N, 해면 정지 건조 추력
T_AB = 129000.0       # N, 해면 정지 애프터버너 추력
BPR = 0.87
TSFC_DRY_LBH = 0.70
TSFC_AB_LBH = 1.94
LBH = 0.45359237 / 4.4482216 / 3600.0   # lb/(lbf·h) → kg/(N·s)
TSFC_DRY = TSFC_DRY_LBH * LBH
TSFC_AB = TSFC_AB_LBH * LBH

CD0_SUB = 0.016
M_DD = 0.93
M_DD_NORULE = 0.86
WAVE_K = 0.45
SUP_SLOPE = 0.018
SUP_SLOPE_NORULE = 0.030
K0 = 1.0 / (math.pi * 0.75 * AR)
CL_MAX = 1.20
CL_MAX_TO = 1.40
CL_MAX_LD = 1.50
N_STRUCT = 9.0

ALT_EM = 5000.0
ALT_CRUISE = 11000.0
M_CRUISE = 1.80


def isa(h):
    T = 288.15 - 0.0065 * h
    p = 101325.0 * (T / 288.15) ** 5.25588
    rho = p / (287.05 * T)
    a = math.sqrt(1.4 * 287.05 * T)
    return T, p, rho, a


def sigma(h):
    return isa(h)[2] / 1.225


def cd0_of(mach, ruled=True):
    mdd = M_DD if ruled else M_DD_NORULE
    slope = SUP_SLOPE if ruled else SUP_SLOPE_NORULE
    if mach <= mdd:
        wave = 0.0
    elif mach <= 1.0:
        wave = WAVE_K * (mach - mdd) ** 2
    else:
        wave = WAVE_K * (1.0 - mdd) ** 2 + slope * (mach - 1.0)
    return CD0_SUB + wave, wave


def k_of(mach):
    return K0 if mach <= 0.9 else K0 + 0.14 * (mach - 0.9)


def thrust_sl(throttle="ab"):
    return T_AB if throttle == "ab" else T_DRY


def thrust_factor(mach, alt, throttle="ab"):
    """추력 감소 — AB: σ^0.70 (1 + 0.12 M), 건조: σ^0.80 (1 + 0.05 M)."""
    sig = sigma(alt)
    if throttle == "ab":
        return (sig ** 0.70) * (1.0 + 0.12 * mach)
    return (sig ** 0.80) * (1.0 + 0.05 * mach)


def thrust_at(mach, alt, throttle="ab"):
    return thrust_sl(throttle) * thrust_factor(mach, alt, throttle)


def level_state(mach, alt, mass, n=1.0, ruled=True):
    """순간 상태 — q, C_L, C_D, 항력, T/W(해면 정지 AB 기준), V."""
    T0, p0, rho, a = isa(alt)
    v = mach * a
    q = 0.5 * rho * v * v
    w = mass * G
    ws = w / S_WING
    cl = n * ws / q
    cd0, wave = cd0_of(mach, ruled)
    k = k_of(mach)
    cd = cd0 + k * cl * cl
    drag = q * S_WING * cd
    return dict(v=v, q=q, rho=rho, a=a, ws=ws, cl=cl, cd0=cd0, wave=wave, k=k, cd=cd,
                drag=drag, w=w, ld=(cl / cd if cd > 0 else 0.0))


def ps_of(mach, alt, mass, tw_sl, n=1.0, throttle="ab", ruled=True):
    st = level_state(mach, alt, mass, n, ruled)
    t = tw_sl * mass * G * thrust_factor(mach, alt, throttle)
    return st["v"] * (t - st["drag"]) / st["w"], st, t


def turn_rate_degs(n, v):
    if n <= 1.0:
        return 0.0
    return math.degrees(G * math.sqrt(n * n - 1.0) / v)


def n_for_rate(rate_degs, v):
    omega = math.radians(rate_degs)
    return math.sqrt(1.0 + (omega * v / G) ** 2)


def sustained_n(mach, alt, mass, tw_sl, ruled=True):
    """Ps = 0 인 지속선회 하중배수 n (없으면 0)."""
    st = level_state(mach, alt, mass, 1.0, ruled)
    tw_cond = tw_sl * thrust_factor(mach, alt, "ab")
    ws = st["ws"]
    paras = st["q"] * st["cd0"] / ws
    rem = tw_cond - paras
    if rem <= 0:
        return 0.0
    n2 = rem * st["q"] / (st["k"] * ws)
    return math.sqrt(n2) if n2 > 0 else 0.0


def takeoff_distance(ws, tw, clmax_to=CL_MAX_TO, mu=0.03):
    """이륙 50 ft 거리 [m] — 지상활주 + 상승 구간 간이 모델 (W/S [N/m²], tw 해면 AB 정지 T/W)."""
    _, _, rho, _ = isa(0.0)
    vs = math.sqrt(2.0 * ws / (rho * clmax_to))
    v_lo = 1.15 * vs
    t_avg = 0.82 * tw        # 지상활주 평균 추력/중량 (정지 1.0 → V_LO 0.65)
    a = max(0.05, G * (t_avg - mu - 0.02))
    s_g = v_lo * v_lo / (2.0 * a)
    q = 0.5 * rho * v_lo * v_lo
    d_over_w = q * 0.045 / ws
    t_climb = 0.85 * tw
    roc = max(0.5, v_lo * (t_climb - d_over_w))
    s_air = v_lo * 15.24 / roc
    return s_g + s_air, s_g, s_air, v_lo, vs


def solve_tw_takeoff(ws, target=600.0):
    lo, hi = 0.20, 2.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if takeoff_distance(ws, mid)[0] > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    w = W_COMBAT * G
    ws = w / S_WING
    tw_sl = T_AB / w
    tw_dry = T_DRY / w
    print("=" * 100)
    print("초음속 전투기 설계 — F-16급 단발기")
    print("OEW %.0f kg, 연료 %.0f kg, 임무장비 %.0f kg → 전투중량 %.0f kg (MTOW %.0f kg)"
          % (OEW, FUEL_CAP, PAYLOAD, W_COMBAT, MTOW))
    print("날개: b %.2f m, c_r %.2f m, c_t %.2f m → S %.2f m², AR %.2f, MAC %.2f m, λ %.3f, LE 후퇴 %.0f°, t/c %.2f"
          % (WING["b"], WING["c_r"], WING["c_t"], S_WING, AR, MAC, LAM, SWEEP_LE, TC))
    print("날개하중 W/S %.0f N/m² (전투중량), T/W AB %.3f, 건조 %.3f (해면 정지)"
          % (ws, tw_sl, tw_dry))
    st = level_state(0.9, ALT_EM, W_COMBAT)
    print("M 0.9, 5 km: V %.1f m/s, q %.0f Pa, C_L %.3f, C_D %.4f (파동 %.4f), L/D %.2f, 항력 %.0f N"
          % (st["v"], st["q"], st["cl"], st["cd"], st["wave"], st["ld"], st["drag"]))
    print("  AB 추력 %.0f N (T/W %.3f), 건조 %.0f N (T/W %.3f)"
          % (thrust_at(0.9, ALT_EM, "ab"), thrust_at(0.9, ALT_EM, "ab") / w,
             thrust_at(0.9, ALT_EM, "dry"), thrust_at(0.9, ALT_EM, "dry") / w))

    # E-M (5 km)
    n_s = sustained_n(0.9, ALT_EM, W_COMBAT, tw_sl)
    print("M 0.9, 5 km: 지속선회 n %.2f → %.1f°/s; 양력한계 n %.2f → 순간 %.1f°/s"
          % (n_s, turn_rate_degs(n_s, st["v"]),
             min(N_STRUCT, st["q"] * CL_MAX / st["ws"]),
             turn_rate_degs(min(N_STRUCT, st["q"] * CL_MAX / st["ws"]), st["v"])))
    # corner speed (5 km)
    v_corner = math.sqrt(2.0 * N_STRUCT * ws / (isa(ALT_EM)[2] * CL_MAX))
    print("모서리 속도(5 km, 9 g·CLmax 1.2): V %.1f m/s → M %.2f"
          % (v_corner, v_corner / isa(ALT_EM)[3]))
    ps09, _, _ = ps_of(0.9, ALT_EM, W_COMBAT, tw_sl, 1.0, "ab")
    print("M 0.9, 5 km 수평 Ps %.0f m/s (%.0f ft/min)" % (ps09, ps09 * 196.85))

    # 최대 속도 (Ps=0) at 5 km and 11 km
    mmax = {}
    for alt in (ALT_EM, ALT_CRUISE):
        mm = 0.0
        for mi in range(400, 2601, 5):
            m = mi / 1000.0
            ps, _, _ = ps_of(m, alt, W_COMBAT, tw_sl, 1.0, "ab")
            if ps > 0:
                mm = m
        mmax[alt] = mm
        print("최대 수평 마하수 (전투중량, AB, %.0f km): M %.2f" % (alt / 1000, mm))
    # 슈퍼크루즈 검사
    for m in (1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0):
        stc = level_state(m, ALT_CRUISE, W_COMBAT, 1.0)
        t_dry = thrust_at(m, ALT_CRUISE, "dry")
        t_ab = thrust_at(m, ALT_CRUISE, "ab")
        print("  11 km M %.1f: 항력 %.1f kN, 건조 %.1f kN, AB %.1f kN → 건조 평형 %s"
              % (m, stc["drag"] / 1000, t_dry / 1000, t_ab / 1000, "가능" if t_dry >= stc["drag"] else "불가"))

    # 제약 선도
    cons = []
    for ws_i in range(2500, 7501, 250):
        # 1) 지속선회 9°/s (M 0.9, 5 km)
        v9 = 0.9 * isa(ALT_EM)[3]
        n_req = n_for_rate(9.0, v9)
        _, _, rho, _ = isa(ALT_EM)
        q9 = 0.5 * rho * v9 * v9
        cd0_9 = cd0_of(0.9)[0]
        k9 = k_of(0.9)
        f9 = thrust_factor(0.9, ALT_EM, "ab")
        tw_sust = (q9 * cd0_9 / ws_i + k9 * n_req * n_req * ws_i / q9) / f9
        # 2) 순간선회 14°/s 양력 한계 → W/S 상한
        n_i14 = n_for_rate(14.0, v9)
        ws_inst = q9 * CL_MAX / n_i14
        # 3) 상승률 250 m/s (해면 M 0.9)
        rho0, a0 = isa(0.0)[2], isa(0.0)[3]
        v9s = 0.9 * a0
        q9s = 0.5 * rho0 * v9s * v9s
        f9s = thrust_factor(0.9, 0.0, "ab")
        tw_climb = (q9s * cd0_9 / ws_i + k9 * ws_i / q9s + 250.0 / v9s) / f9s
        # 4) 가속 Ps 100 m/s (M 0.9, 5 km, n=1)
        tw_acc = (q9 * cd0_9 / ws_i + k9 * ws_i / q9 + 100.0 / v9) / f9
        # 5) M 1.8 대시 (11 km, AB)
        v2 = 1.8 * isa(ALT_CRUISE)[3]
        q2 = 0.5 * isa(ALT_CRUISE)[2] * v2 * v2
        cd0_2 = cd0_of(1.8)[0]
        k2 = k_of(1.8)
        f2 = thrust_factor(1.8, ALT_CRUISE, "ab")
        tw_dash = (q2 * cd0_2 / ws_i + k2 * ws_i / q2) / f2
        # 6) 이륙 600 m
        tw_to = solve_tw_takeoff(ws_i, 600.0)
        # 7) 착륙 실속 80 m/s
        ws_land = 0.5 * 1.225 * 80.0 ** 2 * CL_MAX_LD
        cons.append(dict(ws=ws_i, sust=tw_sust, climb=tw_climb, acc=tw_acc,
                         dash=tw_dash, to=tw_to, ws_inst=ws_inst, ws_land=ws_land))
    print("제약 선도: 순간선회 14°/s 상한 W/S %.0f N/m², 착륙 실속 상한 %.0f N/m²"
          % (cons[0]["ws_inst"], cons[0]["ws_land"]))
    c_des = min(cons, key=lambda c: abs(c["ws"] - ws))
    print("  설계 W/S %.0f에서 필요 T/W: 지속 %.3f, 상승 %.3f, 가속 %.3f, 대시 %.3f, 이륙 %.3f (설계 %.3f)"
          % (ws, c_des["sust"], c_des["climb"], c_des["acc"], c_des["dash"], c_des["to"], tw_sl))

    # 슈퍼크루즈·항속거리
    sup_rows = []
    for m in [1.4 + 0.05 * i for i in range(17)]:
        stc = level_state(m, ALT_CRUISE, W_COMBAT, 1.0)
        t_dry = thrust_at(m, ALT_CRUISE, "dry")
        t_ab = thrust_at(m, ALT_CRUISE, "ab")
        # Breguet: 연료 3.2 t(예비 없음) 소모, 평균 질량에서 L/D
        w0 = W_COMBAT
        w1 = W_COMBAT - FUEL_CAP
        lvl_mid = level_state(m, ALT_CRUISE, 0.5 * (w0 + w1), 1.0)
        ld = lvl_mid["ld"]
        r_ab = (stc["v"] / (G * TSFC_AB)) * ld * math.log(w0 / w1)
        r_dry = (stc["v"] / (G * TSFC_DRY)) * ld * math.log(w0 / w1) if t_dry >= stc["drag"] else 0.0
        ff_ab = TSFC_AB * stc["drag"] * 3600.0
        ff_dry = TSFC_DRY * stc["drag"] * 3600.0
        sup_rows.append(dict(mach=m, drag=stc["drag"], t_dry=t_dry, t_ab=t_ab,
                             ld=ld, r_ab=r_ab / 1000.0, r_dry=r_dry / 1000.0,
                             ff_ab=ff_ab, ff_dry=ff_dry))
        if abs(m - 1.8) < 1e-6:
            print("M 1.8, 11 km, 전투중량: 항력 %.1f kN, 건조 %.1f kN (부족 %.0f %%), AB %.1f kN, L/D %.2f"
                  % (stc["drag"] / 1000, t_dry / 1000, 100 * (1 - t_dry / stc["drag"]),
                     t_ab / 1000, ld))
            print("  AB 브레게 항속거리 %.0f km (연료 3.2 t, TSFC %.2f lb/(lbf·h))"
                  % (r_ab / 1000, TSFC_AB_LBH))
            print("  건조로 같은 조건 평형이 되려면 필요 건조추력 %.1f kN (T/W_dry %.2f)"
                  % (stc["drag"] / thrust_factor(m, ALT_CRUISE, "dry") / 1000,
                     stc["drag"] / thrust_factor(m, ALT_CRUISE, "dry") / w))
            print("  건조 TSFC %.2f lb/(lbf·h)로 평형이라고 보면 항속거리 %.0f km (가정)"
                  % (TSFC_DRY_LBH, r_dry / 1000))

    dry_max = 0.0
    for mi in range(800, 2201, 5):
        m = mi / 1000.0
        stc = level_state(m, ALT_CRUISE, W_COMBAT, 1.0)
        if thrust_at(m, ALT_CRUISE, "dry") >= stc["drag"]:
            dry_max = m
    print("청정 모델에서 건조 추력만으로 평형이 되는 최대 마하수 (11 km, 전투중량): M %.2f" % dry_max)

    # 면적 법칙 비교
    print("면적 법칙: M 1.6에서 C_D0 적용 %.4f vs 미적용 %.4f (+%.0f %%)"
          % (cd0_of(1.6, True)[0], cd0_of(1.6, False)[0],
             100 * (cd0_of(1.6, False)[0] / cd0_of(1.6, True)[0] - 1)))
    print("면적 법칙: M 2.0에서 C_D0 적용 %.4f vs 미적용 %.4f (+%.0f %%)"
          % (cd0_of(2.0, True)[0], cd0_of(2.0, False)[0],
             100 * (cd0_of(2.0, False)[0] / cd0_of(2.0, True)[0] - 1)))

    # ---------------- CSV 1 ----------------
    with open(os.path.join(HERE, "design_supersonic_fighter.csv"), "w", newline="", encoding="utf-8") as fp:
        wr = csv.writer(fp)
        wr.writerow(["item", "value", "unit", "note"])
        stc = level_state(1.8, ALT_CRUISE, W_COMBAT, 1.0)
        rows = [
            ("기본운용빈질량 OEW", "%.0f" % OEW, "kg", "기체·엔진·계통"),
            ("기내 연료", "%.0f" % FUEL_CAP, "kg", "약 4,000 L JP-8"),
            ("임무장비", "%.0f" % PAYLOAD, "kg", "공대공 미사일·파드"),
            ("전투중량", "%.0f" % W_COMBAT, "kg", "OEW + 연료 + 임무장비"),
            ("최대이륙중량 MTOW", "%.0f" % MTOW, "kg", "외부 연료탱크 포함"),
            ("날개 면적", "%.2f" % S_WING, "m²", "c_r 4.84, c_t 1.06"),
            ("날개폭", "%.2f" % WING["b"], "m", "전단 델타"),
            ("가로세로비 AR", "%.2f" % AR, "-", "b²/S"),
            ("평균 공력 시위 MAC", "%.2f" % MAC, "m", "λ %.3f" % LAM),
            ("앞전 후퇴각", "%.0f" % SWEEP_LE, "도", "cropped delta"),
            ("평균 두께비 t/c", "%.2f" % TC, "-", "얇은 날개 (4 %)"),
            ("날개하중 W/S", "%.0f" % ws, "N/m²", "전투중량 기준 (%.0f kg/m²)" % (W_COMBAT / S_WING)),
            ("최대 추력(AB)", "%.1f" % (T_AB / 1000), "kN", "해면 정지, 우회비 %.2f" % BPR),
            ("건조 추력", "%.1f" % (T_DRY / 1000), "kN", "해면 정지"),
            ("추력/중량비 T/W (AB)", "%.3f" % tw_sl, "-", "전투중량 기준"),
            ("추력/중량비 T/W (건조)", "%.3f" % tw_dry, "-", "전투중량 기준"),
            ("TSFC 건조", "%.2f" % TSFC_DRY_LBH, "lb/(lbf·h)", "%.3e kg/(N·s)" % TSFC_DRY),
            ("TSFC AB", "%.2f" % TSFC_AB_LBH, "lb/(lbf·h)", "%.3e kg/(N·s)" % TSFC_AB),
            ("항력 발산 마하수 M_dd", "%.2f" % M_DD, "-", "얇은 날개·면적 법칙 적용"),
            ("M 0.9·5 km 양력계수 C_L", "%.3f" % st["cl"], "-", "수평 비행"),
            ("M 0.9·5 km 항력계수 C_D", "%.4f" % st["cd"], "-", "C_D0 %.4f + 유도" % st["cd0"]),
            ("M 0.9·5 km 양항비 L/D", "%.2f" % st["ld"], "-", "C_L/C_D"),
            ("M 0.9·5 km 항력", "%.0f" % st["drag"], "N", "q S C_D"),
            ("M 0.9·5 km AB 추력", "%.0f" % thrust_at(0.9, ALT_EM, "ab"), "N", "T/W %.3f" % (thrust_at(0.9, ALT_EM, "ab") / w)),
            ("지속선회 (M 0.9, 5 km)", "%.1f" % turn_rate_degs(n_s, st["v"]), "도/s", "n %.2f, Ps 0" % n_s),
            ("순간선회 (M 0.9, 5 km)", "%.1f" % turn_rate_degs(min(N_STRUCT, st["q"] * CL_MAX / st["ws"]), st["v"]), "도/s",
             "n %.2f (양력 한계)" % min(N_STRUCT, st["q"] * CL_MAX / st["ws"])),
            ("모서리 속도 (5 km)", "%.1f" % v_corner, "m/s", "M %.2f, 9 g·CLmax 1.2" % (v_corner / isa(ALT_EM)[3])),
            ("비잉여출력 Ps (M 0.9, 5 km)", "%.0f" % ps09, "m/s", "수평 비행, %.0f ft/min" % (ps09 * 196.85)),
            ("최대 수평 마하수 (5 km)", "%.2f" % mmax[ALT_EM], "-", "Ps 0, AB, 전투중량"),
            ("최대 수평 마하수 (11 km)", "%.2f" % mmax[ALT_CRUISE], "-", "Ps 0, AB, 전투중량"),
            ("M 1.8·11 km 항력", "%.1f" % (stc["drag"] / 1000), "kN", "전투중량 수평 비행"),
            ("M 1.8·11 km 건조 추력", "%.1f" % (thrust_at(1.8, ALT_CRUISE, "dry") / 1000), "kN", "부족 → 슈퍼크루즈 불가"),
            ("건조 평형 최대 마하수 (11 km)", "%.2f" % dry_max, "-", "청정 모델, 전투중량 — 실제 F-16은 M 1.1~1.2"),
            ("M 1.8·11 km AB 추력", "%.1f" % (thrust_at(1.8, ALT_CRUISE, "ab") / 1000), "kN", "AB로만 M 1.8 유지"),
            ("M 1.8·11 km L/D", "%.2f" % stc["ld"], "-", "초음속 순항 양항비"),
            ("AB 초음속 항속거리", "%.0f" % sup_rows[8]["r_ab"], "km", "연료 3.2 t, 브레게 (M 1.8, AB)"),
            ("슈퍼크루즈 필요 건조 T/W", "%.2f" % (stc["drag"] / thrust_factor(1.8, ALT_CRUISE, "dry") / w), "-",
             "M 1.8, 11 km에서 필요 건조 추력 %.0f kN" % (stc["drag"] / thrust_factor(1.8, ALT_CRUISE, "dry") / 1000)),
            ("M 1.6 C_D0 (면적 법칙)", "%.4f" % cd0_of(1.6, True)[0], "-", "미적용 %.4f (+%.0f %%)" % (cd0_of(1.6, False)[0], 100 * (cd0_of(1.6, False)[0] / cd0_of(1.6, True)[0] - 1))),
            ("M 2.0 C_D0 (면적 법칙)", "%.4f" % cd0_of(2.0, True)[0], "-", "미적용 %.4f (+%.0f %%)" % (cd0_of(2.0, False)[0], 100 * (cd0_of(2.0, False)[0] / cd0_of(2.0, True)[0] - 1))),
            ("이륙 50 ft 거리", "%.0f" % takeoff_distance(ws, tw_sl)[0], "m", "전투중량, AB, CLmax 1.4"),
            ("이륙 지상활주", "%.0f" % takeoff_distance(ws, tw_sl)[1], "m", "50 ft 상승 %.0f m 포함" % takeoff_distance(ws, tw_sl)[2]),
            ("이륙 속도 V_LO", "%.1f" % takeoff_distance(ws, tw_sl)[3], "m/s", "실속 %.1f m/s의 1.15배" % takeoff_distance(ws, tw_sl)[4]),
            ("착륙 실속속도 상한", "80", "m/s", "CLmax 1.50 → W/S 상한 %.0f N/m²" % (0.5 * 1.225 * 6400 * CL_MAX_LD)),
            ("구조 한계 하중배수", "9", "g", "모서리 속도 %.0f m/s 이상" % v_corner),
        ]
        for r in rows:
            wr.writerow(r)

    # ---------------- CSV 2 ----------------
    with open(os.path.join(HERE, "design_supersonic_fighter_sweep.csv"), "w", newline="", encoding="utf-8") as fp:
        wr = csv.writer(fp)
        wr.writerow(["group", "key", "mach", "ws_Nm2", "tw_sl", "n", "cl", "cd0", "cd_wave", "k",
                     "ld", "drag_N", "thrust_N", "ps_ms", "turn_inst_degs", "turn_sust_degs",
                     "v_ms", "thrust_factor", "ws_limit", "tw_req", "drag0_N", "drag_wave_N",
                     "drag_induced_N", "ff_kgh", "range_km"])
        # 제약 선도
        for c in cons:
            wr.writerow(["constraint", "sustained_9", "", round(c["ws"], 1), "", "", "", "", "", "",
                         "", "", "", "", "", "", "", "", "", round(c["sust"], 4), "", "", "", "", ""])
            wr.writerow(["constraint", "climb_250", "", round(c["ws"], 1), "", "", "", "", "", "",
                         "", "", "", "", "", "", "", "", "", round(c["climb"], 4), "", "", "", "", ""])
            wr.writerow(["constraint", "accel_100", "", round(c["ws"], 1), "", "", "", "", "", "",
                         "", "", "", "", "", "", "", "", "", round(c["acc"], 4), "", "", "", "", ""])
            wr.writerow(["constraint", "dash_M18", "", round(c["ws"], 1), "", "", "", "", "", "",
                         "", "", "", "", "", "", "", "", "", round(c["dash"], 4), "", "", "", "", ""])
            wr.writerow(["constraint", "takeoff_600", "", round(c["ws"], 1), "", "", "", "", "", "",
                         "", "", "", "", "", "", "", "", "", round(c["to"], 4), "", "", "", "", ""])
        wr.writerow(["constraint", "ws_inst14", "", "", "", "", "", "", "", "", "", "", "", "", "", "",
                     "", "", round(cons[0]["ws_inst"], 1), "", "", "", "", "", ""])
        wr.writerow(["constraint", "ws_land", "", "", "", "", "", "", "", "", "", "", "", "", "", "",
                     "", "", round(cons[0]["ws_land"], 1), "", "", "", "", "", ""])

        # E-M 도그하우스 (5 km, 설계 T/W) — M 0.30~1.30
        for mi in range(300, 1301, 10):
            m = mi / 1000.0
            stm = level_state(m, ALT_EM, W_COMBAT, 1.0)
            v = stm["v"]
            n_lift = min(N_STRUCT, stm["q"] * CL_MAX / stm["ws"])
            ti = turn_rate_degs(n_lift, v)
            ns = sustained_n(m, ALT_EM, W_COMBAT, tw_sl)
            ns = min(ns, N_STRUCT, n_lift)   # 저속에서는 양력 한계가 먼저다
            ts = turn_rate_degs(ns, v)
            wr.writerow(["em", "lift", round(m, 3), "", round(tw_sl, 3), round(n_lift, 2), "", "", "", "",
                         "", "", "", "", round(ti, 2), round(ts, 2), round(v, 1), "", "", "", "", "", "", "", ""])
            # Ps 등고선
            for psc in (0, 50, 100, 150, 200):
                twcond = tw_sl * thrust_factor(m, ALT_EM, "ab")
                paras = stm["q"] * stm["cd0"] / stm["ws"]
                rem = twcond - paras - psc / v
                if rem <= 0:
                    continue
                n2 = rem * stm["q"] / (stm["k"] * stm["ws"])
                if n2 <= 1.0:
                    continue
                n = min(math.sqrt(n2), N_STRUCT, n_lift)
                wr.writerow(["em", "ps_%d" % psc, round(m, 3), "", round(tw_sl, 3), round(n, 2), "", "", "", "",
                             "", "", "", round(psc, 0), "", round(turn_rate_degs(n, v), 2), round(v, 1),
                             "", "", "", "", "", "", "", ""])
        # Ps vs Mach (세 T/W) — M 0.30~2.20
        for mi in range(300, 2201, 20):
            m = mi / 1000.0
            for twv in (0.70, 0.953, 1.20):
                ps, stq, tq = ps_of(m, ALT_EM, W_COMBAT, twv, 1.0, "ab")
                wr.writerow(["ps", "tw%.3f" % twv, round(m, 3), "", round(twv, 3), 1.0, round(stq["cl"], 4),
                             round(stq["cd0"], 4), round(stq["wave"], 5), round(stq["k"], 4), round(stq["ld"], 3),
                             round(stq["drag"], 0), round(tq, 0), round(ps, 1), "", "", round(stq["v"], 1),
                             round(thrust_factor(m, ALT_EM, "ab"), 3), "", "", "", "", "", "", ""])

        # 항력 성분 (M 0.6~2.2, 5 km, 전투중량, n=1 및 n=6)
        for mi in range(600, 2201, 50):
            m = mi / 1000.0
            for nn in (1.0, 6.0):
                stq = level_state(m, ALT_EM, W_COMBAT, nn)
                d0 = stq["q"] * S_WING * stq["cd0"]
                dw = stq["q"] * S_WING * stq["wave"]
                di = stq["q"] * S_WING * stq["k"] * stq["cl"] * stq["cl"]
                wr.writerow(["drag", "n%.0f" % nn, round(m, 3), "", "", nn, round(stq["cl"], 4),
                             round(stq["cd0"], 4), round(stq["wave"], 5), round(stq["k"], 4),
                             round(stq["ld"], 3), round(stq["drag"], 0),
                             round(thrust_at(m, ALT_EM, "ab"), 0), "", "", "", round(stq["v"], 1),
                             round(thrust_factor(m, ALT_EM, "ab"), 3), "", "", round(d0, 0),
                             round(dw, 0), round(di, 0), "", ""])

        # 면적 법칙 C_D0 비교
        for mi in range(600, 2201, 25):
            m = mi / 1000.0
            for key, ruled in (("ruled", True), ("norule", False)):
                c0, wv = cd0_of(m, ruled)
                wr.writerow(["area", key, round(m, 3), "", "", "", "", round(c0, 5), round(wv, 5), "",
                             "", "", "", "", "", "", "", "", "", "", "", "", "", "", ""])

        # 초음속 순항·슈퍼크루즈
        for r in sup_rows:
            wr.writerow(["super", "ab", round(r["mach"], 3), "", round(tw_sl, 3), 1.0, "", "", "", "",
                         round(r["ld"], 3), round(r["drag"], 0), round(r["t_ab"], 0), "", "", "",
                         round(level_state(r["mach"], ALT_CRUISE, W_COMBAT)["v"], 1),
                         round(thrust_factor(r["mach"], ALT_CRUISE, "ab"), 3), "", "", "", "", "",
                         round(r["ff_ab"], 0), round(r["r_ab"], 1)])
            wr.writerow(["super", "dry", round(r["mach"], 3), "", round(tw_sl, 3), 1.0, "", "", "", "",
                         round(r["ld"], 3), round(r["drag"], 0), round(r["t_dry"], 0), "", "", "",
                         round(level_state(r["mach"], ALT_CRUISE, W_COMBAT)["v"], 1),
                         round(thrust_factor(r["mach"], ALT_CRUISE, "dry"), 3), "", "", "", "", "",
                         round(r["ff_dry"], 0), round(r["r_dry"], 1)])
    print("CSV 작성: design_supersonic_fighter.csv, design_supersonic_fighter_sweep.csv")


if __name__ == "__main__":
    main()
