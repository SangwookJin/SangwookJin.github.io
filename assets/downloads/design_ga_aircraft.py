#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_ga_aircraft.py — 17편 4장 「개인용 경비행기(GA)」 계산 스크립트
====================================================================

세스나 172급 4인승 개인용 경비행기 한 대를 임무에서 출발해 설계한다.
표준 라이브러리만 쓴다.  python3 design_ga_aircraft.py

계산하는 것
-----------
1) 날개 기하: 사다리꼴 평면형 (b, c_r, c_t) → 면적 S, 가로세로비 AR, 평균 공력 시위 MAC
   날개하중 W/S = m g / S, 추력 일률 W/P = m g / P_max  (N/kW)
2) 항력 극선:  C_D = C_D0 + C_L² / (π e AR)
   평형 비행 양력계수 C_L = W / (q S), q = ½ ρ V²
3) 프로펠러 지도(2장과 같은 간이 모델, 고정피치 P/D = 0.72, D = 1.88 m):
       J0 = 1.10 (P/D) + 0.15,  C_T0 = 0.065 + 0.055 (P/D),  C_P0 = 0.030 + 0.040 (P/D)
       C_T(J) = C_T0 (1 − J/J0),  C_P(J) = C_P0 (1 − (J/J0)²),  η_p = J C_T / C_P
   주어진 축동력 P와 속도 V에서  C_P(J)/J³ = P / (ρ V³ D²) 를 이분법으로 풀어 J,
   추력 T = C_T ρ V² D² / J², 효율 η_p, 회전수 n = V/(J D) 를 얻는다.
   정지(J→0):  n0 = (P / (C_P0 ρ D⁵))^(1/3),  T0 = C_T0 ρ n0² D⁴
4) 순항 성능: 고도 2,400 m, 115 kt(59.2 m/s)에서 필요한 축동력 P_req(추력 = 항력이 되는 P),
   L/D, 연료소비율(BFSC 0.25 kg/kWh), 최소 동력 속도·최대 양항비 속도
5) 브레게 항속거리(프로펠러):
       R = (η_p / (g · BSFC)) · (L/D) · ln(W0 / W1)
6) 이륙: 지상활주는  dV/dt = g [T(V)/W − μ − D/W] 를 수치 적분(μ 0.03),
   V_LO = 1.15 V_S(이륙 플랩), 50 ft(15.24 m) 상승 구간은 양력면 상승률로 더한다.
   최대 상승률(ROC)은 해면 전 출력에서 속도 25~46 m/s를 쓸어 최댓값을 찾는다.
7) 매칭 차트(제약 선도) — 가로 W/S, 세로 W/P:
       · 실속(착륙 플랩 C_Lmax 1.9, V_S ≤ 24 m/s): W/S 상한
       · 이륙 거리 500 m 이하: W/P 상한 곡선
       · 상승률 3.0 m/s 이상: W/P 상한 곡선
       · 순항 115 kt @ 75 % 출력 이하: W/P 상한 곡선
8) 연료–탑재하중(payload–range): 탑재하중 0~290 kg에서 연료 = min(연료통 180 kg, MTOW − OEW − 탑재)
   로 두고 브레게 식으로 항속거리를 계산한다(예비 연료 18 kg은 빼지 않고 W1에 포함).
9) V-n 선도는 그림용 수치(실속 곡선 n = (V/V_S)², 기동 한계 +3.8/−1.52 g,
   돌풍 선도, 플랩 한계 +2.0 g)를 출력한다.

공기: ISA(국제표준대기) — 해면 15 °C, 101,325 Pa, 1.225 kg/m³; 2,400 m는 ISA로 계산.
한계: 프로펠러 지도는 2장과 같은 대표 모델이며, 이륙 거리는 회전 지연·바람·플랩
      항력 변화를 단순화해 공개 POH 값보다 다소 낙관적이다. 착륙 성능·옆바람·
      안정성(정적 여유)은 다루지 않는다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_ga_aircraft.csv        — 설계 한 묶음(대표점, item/value/unit/note)
  · design_ga_aircraft_sweep.csv  — group: constraint / speed / climb / payload / vn
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G = 9.80665

# ---------------------------------------------------------------------------
# 설계값 — 세스나 172급 4인승 경비행기
# ---------------------------------------------------------------------------
MTOW = 1100.0          # kg, 최대이륙중량 (MTOW)
OEW = 700.0            # kg, 기본운용빈질량 (OEW: structure 400 + engine 132 + prop 18 + systems 70 + interior 80)
PAYLOAD_MAX = 290.0    # kg, 4인(4×65) + 수하물 30
FUEL_CAP = 180.0       # kg, 연료통 용량 (250 L, avgas 0.72 kg/L)
RESERVE_FUEL = 18.0    # kg, 45분 예비
TAXI_CLIMB_FUEL = 12.0 # kg, 지상 활주·이륙·상승
P_MAX = 134.2          # kW, 180 hp 피스톤 엔진 (1 hp = 0.7457 kW)
BSFC = 0.25            # kg/(kW·h), 피스톤 엔진 대표 연료소비율
PROP_D = 1.88          # m, 74 in 고정피치 프로펠러
PROP_PD = 0.72         # 피치/직경

WING = dict(b=11.00, c_r=1.72, c_t=1.24)   # m, 사다리꼴 날개
S_WING = 0.5 * (WING["c_r"] + WING["c_t"]) * WING["b"]
AR = WING["b"] ** 2 / S_WING
LAM = WING["c_t"] / WING["c_r"]
MAC = (2.0 / 3.0) * WING["c_r"] * (1 + LAM + LAM * LAM) / (1 + LAM)

CD0 = 0.031            # 청정 항력계수(날개 마찰·형상 + 동체 + 꼬리 + 간섭)
E_OSWALD = 0.76        # 오즈월드 효율(동체 간섭 포함)
CL_MAX_CLEAN = 1.50
CL_MAX_TO = 1.70       # 이륙 플랩 20°
CL_MAX_LD = 1.90       # 착륙 플랩 40°
CD_TO = 0.047          # 이륙 플랩·기어 내림 상태의 영양력 항력계수

CRUISE_ALT = 2400.0    # m (약 8,000 ft)
CRUISE_V = 115.0 * 0.514444   # m/s (115 kt TAS = 59.2 m/s)
CLIMB_ALT = 0.0        # 해면 상승 성능
MU_ROLL = 0.03         # 지상 마찰계수
CL_GROUND = 0.6        # 지상활주 자세의 날개 양력계수


def isa(h):
    """ISA 0~11 km. (T [K], p [Pa], rho [kg/m³], a [m/s])"""
    T = 288.15 - 0.0065 * h
    p = 101325.0 * (T / 288.15) ** 5.25588
    rho = p / (287.05 * T)
    a = math.sqrt(1.4 * 287.05 * T)
    return T, p, rho, a


def cd_of(cl):
    return CD0 + cl * cl / (math.pi * E_OSWALD * AR)


def prop_coeff(j):
    """2장과 같은 간이 프로펠러 지도 (고정피치)."""
    j0 = 1.10 * PROP_PD + 0.15
    ct0 = 0.065 + 0.055 * PROP_PD
    cp0 = 0.030 + 0.040 * PROP_PD
    x = min(j / j0, 1.0)
    ct = ct0 * (1 - x)
    cp = cp0 * (1 - x * x)
    eta = (j * ct / cp) if cp > 1e-12 else 0.0
    return ct, cp, eta, j0, ct0, cp0


def static_thrust(p_kw, rho):
    """J=0 정지 상태 — 축동력에서 회전수·정지 추력을 푼다."""
    _, _, _, _, ct0, cp0 = prop_coeff(0.1)
    n = (p_kw * 1000.0 / (cp0 * rho * PROP_D ** 5)) ** (1.0 / 3.0)
    t0 = ct0 * rho * n * n * PROP_D ** 4
    return t0, n * 60.0


def prop_at(v, p_kw, rho):
    """속도 V, 축동력 P에서 운전점 J를 이분법으로 풀어 추력·효율·회전수."""
    _, _, _, j0, _, _ = prop_coeff(0.1)
    rhs = (p_kw * 1000.0) / (rho * v ** 3 * PROP_D ** 2)
    # J는 V→0에서 0으로 가므로 로그 공간에서 이분법을 돌린다
    lo, hi = 1e-5, j0 * 0.999
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        _, cp, _, _, _, _ = prop_coeff(mid)
        if cp / (mid ** 3) > rhs:
            lo = mid
        else:
            hi = mid
    j = math.sqrt(lo * hi)
    ct, cp, eta, _, _, _ = prop_coeff(j)
    t = ct * rho * v * v * PROP_D ** 2 / (j * j)
    n = v / (j * PROP_D)
    return dict(j=j, ct=ct, cp=cp, eta=eta, thrust=t, n=n, rpm=n * 60.0)


def level(mass, v, alt, cd0=CD0, e=E_OSWALD):
    """수평 비행 양력계수·항력·양항비."""
    _, _, rho, a = isa(alt)
    q = 0.5 * rho * v * v
    w = mass * G
    cl = w / (q * S_WING)
    cd = cd0 + cl * cl / (math.pi * e * AR)
    drag = q * S_WING * cd
    return dict(rho=rho, q=q, cl=cl, cd=cd, ld=cl / cd, drag=drag, w=w)


def cruise_power(mass=MTOW - TAXI_CLIMB_FUEL, v=CRUISE_V, alt=CRUISE_ALT):
    """속도 V에서 항력과 같은 추력을 내는 최소 축동력 (이분법)."""
    lv = level(mass, v, alt)
    lo, hi = 1.0, 600.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        pr = prop_at(v, mid, lv["rho"])
        if pr["thrust"] < lv["drag"]:
            lo = mid
        else:
            hi = mid
    p = 0.5 * (lo + hi)
    pr = prop_at(v, p, lv["rho"])
    return dict(p_req=p, eta=pr["eta"], j=pr["j"], rpm=pr["rpm"], thrust=pr["thrust"],
                throttle=p / P_MAX, ld=lv["ld"], cl=lv["cl"], cd=lv["cd"], drag=lv["drag"], q=lv["q"])


def breguet(ld, eta, w0, w1):
    """프로펠러 브레게 항속거리 [m] — BSFC kg/(kW·h) → kg/(W·s)."""
    bsfc_ws = BSFC / 3.6e6
    return (eta / (G * bsfc_ws)) * ld * math.log(w0 / w1)


def climb_rate(ws, p_kw, v, alt=CLIMB_ALT):
    """해면 전 출력에서 상승률 (T·V − D·V)/W [m/s]. ws는 W/S [N/m²], W는 MTOW 고정."""
    _, _, rho, _ = isa(alt)
    w = MTOW * G
    s = w / ws
    q = 0.5 * rho * v * v
    cl = w / (q * s)
    # 상승은 플랩 없이(청정) — 이륙 직후 50 ft 구간만 플랩을 편다
    cd = CD0 + cl * cl / (math.pi * E_OSWALD * AR)
    drag = q * s * cd
    t = prop_at(v, p_kw, rho)["thrust"]
    return v * (t - drag) / w, drag, t


def best_climb(ws=None, p_kw=P_MAX, alt=CLIMB_ALT):
    """속도 25~46 m/s를 쓸어 최대 상승률과 그 속도."""
    if ws is None:
        ws = MTOW * G / S_WING
    best = None
    for v10 in range(250, 461, 5):
        v = v10 / 10.0
        roc, _, _ = climb_rate(ws, p_kw, v, alt)
        if best is None or roc > best["roc"]:
            best = dict(v=v, roc=roc)
    return best


def takeoff(ws=None, p_kw=P_MAX, alt=0.0):
    """이륙: 지상활주(수치 적분) + 50 ft까지 상승 구간."""
    if ws is None:
        ws = MTOW * G / S_WING
    _, _, rho, _ = isa(alt)
    w = MTOW * G
    s = w / ws
    vs_to = math.sqrt(2.0 * ws / (rho * CL_MAX_TO))
    v_lo = 1.15 * vs_to
    # 지상활주: 속도 0.5 m/s부터 V_LO까지  dV/dt = g[T(V)/W − μ − D/W]
    # 속도 격자로 적분:  dx = V dV / a  (dt는 t = ∫ dV/a)
    nstep = 40
    s_ground, t_ground = 0.0, 0.0
    for i in range(nstep):
        v = 0.5 + (v_lo - 0.5) * (i + 0.5) / nstep
        dv = (v_lo - 0.5) / nstep
        q = 0.5 * rho * v * v
        # 지상 자세의 날개 양력계수는 0.6쯤(회전 전 낮은 받음각) — 유도항력만 더한다
        cd = CD_TO + (CL_GROUND ** 2) / (math.pi * E_OSWALD * AR)
        drag = q * s * cd
        thrust = prop_at(v, p_kw, rho)["thrust"]
        a = max(0.05, G * (thrust / w - MU_ROLL - drag / w))
        s_ground += v * dv / a
        t_ground += dv / a
    x = s_ground
    # 50 ft 상승 구간: 이륙 플랩 CLmax_TO 자세, V_LO에서 전 출력 상승률
    q = 0.5 * rho * v_lo * v_lo
    cl = w / (q * s)
    cd = CD_TO + cl * cl / (math.pi * E_OSWALD * AR)
    drag = q * s * cd
    thrust = prop_at(v_lo, p_kw, rho)["thrust"]
    roc = max(0.1, v_lo * (thrust - drag) / w)
    s_air = v_lo * (15.24 / roc)
    t_static, rpm_static = static_thrust(p_kw, rho)
    return dict(vs_to=vs_to, v_lo=v_lo, s_ground=s_ground, roc_climb=roc,
                s_air=s_air, s_to=s_ground + s_air, t_ground=t_ground,
                t_static=t_static, tw=t_static / w, rpm_static=rpm_static)


def solve_p_for_takeoff(ws, target_m=500.0):
    lo, hi = 40.0, 500.0
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        if takeoff(ws, mid)["s_to"] > target_m:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def solve_p_for_climb(ws, target_roc=3.0):
    lo, hi = 20.0, 600.0
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        if best_climb(ws, mid)["roc"] < target_roc:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def p_cruise_required(ws, v=CRUISE_V, alt=CRUISE_ALT, mass=MTOW - TAXI_CLIMB_FUEL):
    """W/S와 순항 조건에서 필요한 축동력 [kW] (S = MTOW·g / ws)."""
    w = MTOW * G
    s = w / ws
    _, _, rho, _ = isa(alt)
    q = 0.5 * rho * v * v
    cl = mass * G / (q * s)
    cd = CD0 + cl * cl / (math.pi * E_OSWALD * AR)
    drag = q * s * cd
    lo, hi = 1.0, 800.0
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if prop_at(v, mid, rho)["thrust"] < drag:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def speed_sweep():
    """순항 고도에서 속도 40~85 m/s — 필요 동력·L/D·항속거리."""
    rows = []
    mass = MTOW - TAXI_CLIMB_FUEL
    for v5 in range(70, 171, 5):
        v = v5 / 2.0
        lv = level(mass, v, CRUISE_ALT)
        cp = cruise_power(mass, v)
        rng = breguet(lv["ld"], cp["eta"], mass, mass - (110.0 - RESERVE_FUEL - TAXI_CLIMB_FUEL)) / 1000.0
        ff = BSFC * cp["p_req"]
        rows.append(dict(v=v, cl=lv["cl"], cd=lv["cd"], ld=lv["ld"], drag=lv["drag"],
                         p_req=cp["p_req"], eta=cp["eta"], throttle=cp["throttle"],
                         fuel_flow=ff, range_km=rng))
    return rows


def payload_range():
    """"탑재하중 스윕: 연료 = min(연료통, MTOW − OEW − 탑재) → 브레게 항속거리."""
    rows = []
    for pl in range(0, 291, 10):
        fuel = min(FUEL_CAP, MTOW - OEW - pl)
        w0 = OEW + pl + fuel
        # 예비 연료 18 kg은 남기고 활주·상승분 12 kg도 소모한 뒤의 질량
        w1 = w0 - (fuel - RESERVE_FUEL - TAXI_CLIMB_FUEL)
        mid = 0.5 * (w0 + w1)
        lv = level(mid, CRUISE_V, CRUISE_ALT)
        cp = cruise_power(mass=mid, v=CRUISE_V, alt=CRUISE_ALT)
        rng = breguet(lv["ld"], cp["eta"], w0, w1) / 1000.0
        rows.append(dict(payload=pl, fuel=fuel, w0=w0, w1=w1, ld=lv["ld"],
                         eta=cp["eta"], p_req=cp["p_req"], range_km=rng))
    return rows


def main():
    w = MTOW * G
    ws = w / S_WING
    wp = w / P_MAX
    _, _, rho0, a0 = isa(0.0)
    _, _, rho_c, a_c = isa(CRUISE_ALT)

    print("=" * 100)
    print("4인승 개인용 경비행기(GA) 설계 — 세스나 172급")
    print("MTOW %.0f kg, OEW %.0f kg, 탑재 최대 %.0f kg, 연료통 %.0f kg, P_max %.1f kW (180 hp)"
          % (MTOW, OEW, PAYLOAD_MAX, FUEL_CAP, P_MAX))
    print("날개: b %.2f m, c_r %.2f m, c_t %.2f m → S %.2f m², AR %.2f, MAC %.3f m"
          % (WING["b"], WING["c_r"], WING["c_t"], S_WING, AR, MAC))
    print("날개하중 W/S %.1f N/m² (%.1f kg/m²), 추력 일률 W/P %.1f N/kW" % (ws, MTOW / S_WING, wp))
    cr = cruise_power()
    lv_c = level(MTOW - TAXI_CLIMB_FUEL, CRUISE_V, CRUISE_ALT)
    print("순항 %.0f m, %.1f m/s (115 kt): C_L %.3f, C_D %.4f, L/D %.2f, 항력 %.0f N"
          % (CRUISE_ALT, CRUISE_V, lv_c["cl"], lv_c["cd"], lv_c["ld"], lv_c["drag"]))
    print("필요 축동력 %.1f kW (%.0f %%), 프로펠러 효율 %.2f, J %.2f, 회전수 %.0f rpm, 연료 %.1f kg/h"
          % (cr["p_req"], cr["throttle"] * 100, cr["eta"], cr["j"], cr["rpm"], BSFC * cr["p_req"]))
    t0, rpm0 = static_thrust(P_MAX, rho0)
    print("정지 추력 %.0f N (T/W %.2f), 정지 회전수 %.0f rpm" % (t0, t0 / w, rpm0))

    bc = best_climb()
    print("해면 최대 상승률 %.2f m/s @ %.1f m/s (%.0f kt)" % (bc["roc"], bc["v"], bc["v"] / 0.514444))
    to = takeoff()
    print("이륙: V_S %.1f m/s, V_LO %.1f m/s, 지상활주 %.0f m + 50 ft 상승 %.0f m = %.0f m, 활주 %.1f s"
          % (to["vs_to"], to["v_lo"], to["s_ground"], to["s_air"], to["s_to"], to["t_ground"]))
    vs_clean = math.sqrt(2.0 * ws / (rho0 * CL_MAX_CLEAN))
    vs_ld = math.sqrt(2.0 * ws / (rho0 * CL_MAX_LD))
    print("실속속도: 청정 %.1f m/s (%.0f kt), 착륙 플랩 %.1f m/s (%.0f kt)"
          % (vs_clean, vs_clean / 0.514444, vs_ld, vs_ld / 0.514444))
    print("V-n: VA %.1f m/s, V_C %.1f m/s, V_D %.1f m/s" % (vs_clean * math.sqrt(3.8), CRUISE_V, 84.0))

    # 설계 임무: 4인(290 kg) + 연료 110 kg
    fuel_4 = min(FUEL_CAP, MTOW - OEW - PAYLOAD_MAX)
    w0 = OEW + PAYLOAD_MAX + fuel_4
    w1 = w0 - (fuel_4 - RESERVE_FUEL - TAXI_CLIMB_FUEL)
    mid4 = 0.5 * (w0 + w1)
    lv_m = level(mid4, CRUISE_V, CRUISE_ALT)
    cr_m = cruise_power(mass=mid4, v=CRUISE_V, alt=CRUISE_ALT)
    r4 = breguet(lv_m["ld"], cr_m["eta"], w0, w1)
    print("설계 임무(4인 290 kg, 연료 %.0f kg): W0 %.0f → W1 %.0f kg (평균 %.0f kg), 항속거리 %.0f km"
          % (fuel_4, w0, w1, mid4, r4 / 1000.0))
    pr = payload_range()
    mx = max(pr, key=lambda r: r["range_km"])
    print("payload-range: 최대 항속거리 %.0f km (탑재 %.0f kg, 연료 %.0f kg); 탑재 290 kg → %.0f km"
          % (mx["range_km"], mx["payload"], mx["fuel"], pr[-1]["range_km"]))

    # 제약 선도
    cons = []
    wp_stall = None
    for ws_i in range(400, 901, 25):
        pt = solve_p_for_takeoff(ws_i, 500.0)
        pc = solve_p_for_climb(ws_i, 3.0)
        pcr = p_cruise_required(ws_i) / 0.75
        cons.append(dict(ws=ws_i, wp_to=w / pt, wp_cl=w / pc, wp_cr=w / pcr,
                         p_to=pt, p_cl=pc, p_cr=pcr))
    ws_stall_limit = 0.5 * rho0 * (24.0 ** 2) * CL_MAX_LD
    print("제약 선도: 실속 상한 W/S %.0f N/m²; 설계점 W/S %.0f, W/P %.1f" % (ws_stall_limit, ws, wp))
    for c in cons:
        if c["ws"] == 660:
            print("  W/S 660: W/P 상한 — 이륙 %.1f, 상승 %.1f, 순항 %.1f N/kW" % (c["wp_to"], c["wp_cl"], c["wp_cr"]))

    sw_speed = speed_sweep()
    best_rng = max(sw_speed, key=lambda r: r["range_km"])
    best_ld = max(sw_speed, key=lambda r: r["ld"])
    min_p = min(sw_speed, key=lambda r: r["p_req"])
    print("속도 스윕: 최소동력 %.1f m/s (%.0f W), 최대 L/D %.2f @ %.1f m/s, 최대 항속 %.0f km @ %.1f m/s (%.0f kt)"
          % (min_p["v"], min_p["p_req"] * 1000, best_ld["ld"], best_ld["v"], best_rng["range_km"],
             best_rng["v"], best_rng["v"] / 0.514444))

    # ---------------- CSV 1: 설계 한 묶음 ----------------
    with open(os.path.join(HERE, "design_ga_aircraft.csv"), "w", newline="", encoding="utf-8") as fp:
        wr = csv.writer(fp)
        wr.writerow(["item", "value", "unit", "note"])
        rows = [
            ("최대이륙중량 MTOW", "%.0f" % MTOW, "kg", "OEW 700 + 탑재 290 + 연료 110"),
            ("기본운용빈질량 OEW", "%.0f" % OEW, "kg", "구조 400 + 엔진 132 + 프로펠러 18 + 계통 70 + 내장 80"),
            ("최대 탑재하중", "%.0f" % PAYLOAD_MAX, "kg", "4인 4×65 + 수하물 30"),
            ("연료통 용량", "%.0f" % FUEL_CAP, "kg", "250 L avgas 0.72 kg/L"),
            ("최대 축동력", "%.1f" % P_MAX, "kW", "180 hp 피스톤 엔진"),
            ("날개폭", "%.2f" % WING["b"], "m", "사다리꼴 날개"),
            ("날개 면적", "%.2f" % S_WING, "m²", "c_r 1.72, c_t 1.24"),
            ("가로세로비 AR", "%.2f" % AR, "-", "b²/S"),
            ("평균 공력 시위 MAC", "%.3f" % MAC, "m", "(2/3)c_r(1+λ+λ²)/(1+λ)"),
            ("날개하중 W/S", "%.1f" % ws, "N/m²", "%.1f kg/m²" % (MTOW / S_WING)),
            ("추력 일률 W/P", "%.1f" % wp, "N/kW", "%.1f kg/kW" % (MTOW / P_MAX)),
            ("순항 고도", "%.0f" % CRUISE_ALT, "m", "ISA %.3f kg/m³" % rho_c),
            ("순항 속도", "%.1f" % CRUISE_V, "m/s", "115 kt TAS (59.2 m/s)"),
            ("순항 양력계수 C_L", "%.3f" % lv_c["cl"], "-", "질량 %.0f kg" % (MTOW - TAXI_CLIMB_FUEL)),
            ("순항 항력계수 C_D", "%.4f" % lv_c["cd"], "-", "C_D0 0.031 + 유도"),
            ("순항 양항비 L/D", "%.2f" % lv_c["ld"], "-", "C_L/C_D"),
            ("순항 항력", "%.0f" % lv_c["drag"], "N", "q S C_D"),
            ("순항 필요 축동력", "%.1f" % cr["p_req"], "kW", "최대의 %.0f %%" % (cr["throttle"] * 100)),
            ("순항 프로펠러 효율", "%.2f" % cr["eta"], "-", "J %.2f, %.0f rpm" % (cr["j"], cr["rpm"])),
            ("순항 연료소비율", "%.1f" % (BSFC * cr["p_req"]), "kg/h", "BSFC 0.25 kg/kWh → %.1f L/h" % (BSFC * cr["p_req"] / 0.72)),
            ("정지 추력", "%.0f" % t0, "N", "T/W %.2f, %.0f rpm" % (t0 / w, rpm0)),
            ("실속속도(청정)", "%.1f" % vs_clean, "m/s", "CLmax 1.50, %.0f kt" % (vs_clean / 0.514444)),
            ("실속속도(착륙 플랩)", "%.1f" % vs_ld, "m/s", "CLmax 1.90, %.0f kt" % (vs_ld / 0.514444)),
            ("최대 상승률", "%.2f" % bc["roc"], "m/s", "해면, %.1f m/s에서" % bc["v"]),
            ("V-n VA", "%.1f" % (vs_clean * math.sqrt(3.8)), "m/s", "n 3.8 g (%.0f kt)" % (vs_clean * math.sqrt(3.8) / 0.514444)),
            ("V-n V_D (V_NE)", "84.0", "m/s", "163 kt, 급강하 설계속도"),
            ("이륙 지상활주", "%.0f" % to["s_ground"], "m", "μ 0.03, 전 출력"),
            ("이륙 50 ft 거리", "%.0f" % to["s_to"], "m", "지상 %.0f + 상승 %.0f m" % (to["s_ground"], to["s_air"])),
            ("이륙 속도 V_LO", "%.1f" % to["v_lo"], "m/s", "1.15 V_S(이륙 플랩)"),
            ("설계 임무 연료(4인)", "%.0f" % fuel_4, "kg", "MTOW − OEW − 탑재 290"),
            ("설계 임무 항속거리", "%.0f" % (r4 / 1000.0), "km", "4인 290 kg, 예비 18 kg 포함"),
            ("최대 항속거리", "%.0f" % mx["range_km"], "km", "탑재 %.0f kg, 연료 %.0f kg" % (mx["payload"], mx["fuel"])),
            ("최대 양항비", "%.2f" % best_ld["ld"], "-", "%.1f m/s에서" % best_ld["v"]),
        ]
        for r in rows:
            wr.writerow(r)
        # V-n 정점
        wr.writerow(["V-n 양의 기동 한계", "3.8", "g", "FAR 23 정상류, VA %.1f m/s 이상" % (vs_clean * math.sqrt(3.8))])
        wr.writerow(["V-n 음의 기동 한계", "-1.52", "g", "FAR 23 정상류"])
        wr.writerow(["V-n 플랩 한계", "2.0", "g", "V_FE 44 m/s (85 kt)까지"])
        wr.writerow(["V-n 돌풍", "15.2", "m/s", "FAR 23 돌풍 50 ft/s (V_B~V_C)"])

    # ---------------- CSV 2: 스윕 ----------------
    with open(os.path.join(HERE, "design_ga_aircraft_sweep.csv"), "w", newline="", encoding="utf-8") as fp:
        wr = csv.writer(fp)
        wr.writerow(["group", "key", "ws_Nm2", "wp_NkW", "wp_to_NkW", "wp_cl_NkW", "wp_cr_NkW",
                     "v_ms", "cl", "cd", "ld", "drag_N", "p_req_kW", "eta", "throttle",
                     "fuel_flow_kgh", "range_km", "roc_ms", "payload_kg", "fuel_kg",
                     "w0_kg", "w1_kg", "mass_kg"])
        for c in cons:
            wr.writerow(["constraint", "limit", c["ws"], "", round(c["wp_to"], 2), round(c["wp_cl"], 2),
                         round(c["wp_cr"], 2), "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", ""])
        for r in sw_speed:
            wr.writerow(["speed", "cruise", "", "", "", "", "", round(r["v"], 1), round(r["cl"], 4),
                         round(r["cd"], 5), round(r["ld"], 3), round(r["drag"], 1), round(r["p_req"], 2),
                         round(r["eta"], 3), round(r["throttle"], 3), round(r["fuel_flow"], 2),
                         round(r["range_km"], 1), "", "", "", "", "", ""])
        for v10 in range(250, 461, 5):
            v = v10 / 10.0
            roc, _, _ = climb_rate(ws, P_MAX, v, 0.0)
            wr.writerow(["climb", "sea-level", "", "", "", "", "", round(v, 1), "", "", "", "", "", "",
                         "", "", "", round(roc, 3), "", "", "", "", ""])
        for r in pr:
            wr.writerow(["payload", "range", "", "", "", "", "", round(CRUISE_V, 1), "", "",
                         round(r["ld"], 3), "", round(r["p_req"], 2), round(r["eta"], 3), "", "",
                         round(r["range_km"], 1), "", round(r["payload"], 1), round(r["fuel"], 1),
                         round(r["w0"], 1), round(r["w1"], 1), ""])
        # V-n 곡선 (양의 실속 곡선 + 15.2 m/s 돌풍 선도) — n 값은 cl 열에 적는다
        k_g = 2.0 * CL_MAX_CLEAN * 0.88   # 돌풍 완화 계수 0.88 (질량 1,100 kg)
        for v10 in range(180, 861, 10):
            v = v10 / 10.0
            n_stall = (v / vs_clean) ** 2
            n_gust = 1.0 + (0.5 * rho0 * v * 15.2 * k_g) / ws
            wr.writerow(["vn", "stall", "", "", "", "", "", round(v, 1), round(n_stall, 3), "", "", "", "", "", "",
                         "", "", "", "", "", "", "", ""])
            wr.writerow(["vn", "gust", "", "", "", "", "", round(v, 1), round(n_gust, 3), "", "", "", "", "", "",
                         "", "", "", "", "", "", "", ""])
    print("CSV 작성: design_ga_aircraft.csv, design_ga_aircraft_sweep.csv (%d + %d + %d행)"
          % (len(cons), len(sw_speed), len(pr)))


if __name__ == "__main__":
    main()
