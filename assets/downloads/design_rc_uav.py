#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_rc_uav.py — 17편 2장 「RC 비행기와 소형 고정익 UAV」 계산 스크립트
========================================================================

손으로 던져 띄우는 소형 고정익 UAV 한 대를 임무(45분·30 km·카메라 200 g)에서
출발해 설계한다. 표준 라이브러리만 쓴다.  python3 design_rc_uav.py

계산하는 것
-----------
1) 저레이놀즈수(Re ≈ 2×10⁵) 익형 5종의 극선 (2차원 단면):
       C_D,2D = C_D0 + k (C_L − C_L,opt)²
   날개 3차원 유도항력을 더해  C_D = C_D,2D + C_L²/(π e AR) + C_D,extra
   (C_D,extra = 동체·꼬리·날개-동체 간섭·돌출물 등 영양력 항력의 나머지)
2) 평형 비행:  C_L = W/(q S) = 2W/(ρ V² S),  q = ρV²/2
       항력 D = q S C_D,  필요 동력 P_aero = D·V
3) 프로펠러 매칭 (간이 프로펠러 지도):
       J = V/(n D)                       진행률
       C_T(J) = C_T0 (1 − J/J0)          추력계수
       C_P(J) = C_P0 (1 − (J/J0)²)       동력계수
       η_p = J C_T / C_P                 프로펠러 효율
   주어진 추력 D 에서  T(J) = C_T ρ V² D²/J² = D 를 만족하는 J 를 이분법으로
   찾고, 회전수 n, 축 동력 P_shaft = C_P ρ n³ D⁵, 전기 동력
   P_elec = P_shaft/(η_motor η_esc) 를 구한다.
   정지 최대 추력은 n_max = KV·V_bat·0.72/60 에서 T = C_T0 ρ n_max² D⁴.
4) LiPo 배터리:  에너지 E = V_nom·C  [Wh], 질량 m_bat = E/E_spec,
   E_spec = 131 Wh/kg (3S 3300 mAh 팩 실측 수준), 사용 가능 80 %.
       항속시간 t = E_usable / (P_elec + P_avionics)
       항속거리 R = V · t
5) 스윕: 익형 5종 극선 / 속도 8~22 m/s / 배터리 용량 1000~8000 mAh /
        프로펠러 7종 × 모터 KV 4종

공기: 고도 300 m ISA — T = 286.2 K, ρ = 1.190 kg/m³, ν = 1.50e-5 m²/s.
한계: 프로펠러 지도는 문헌 경향을 단순화한 ‘대표 모델’이고, 동체 항력은
      C_D 추가로 뭉쳐 넣었다. 숫자의 절댓값보다 경향과 비교를 읽는 도구다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_rc_uav.csv        — 익형 5종 대표점 + 프로펠러·KV 조합 매칭 표
  · design_rc_uav_sweep.csv  — group 열: airfoil / speed / battery / prop
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G = 9.80665
ALT = 300.0
T_ISA = 288.15 - 0.0065 * ALT
P_ISA = 101325.0 * (1 - 2.25577e-5 * ALT) ** 5.25588
RHO = P_ISA / (287.05 * T_ISA)
NU = 1.50e-5

# ---------------------------------------------------------------------------
# 기체 설계값
# ---------------------------------------------------------------------------
WING = dict(b=1.60, c_r=0.24, c_t=0.17)
M_EMPTY = 0.742     # kg, 날개 180 + 동체·꼬리 220 + 모터·ESC 95 + 프롭 22 + 서보·RC 80 + 자동조종 45 + 배선 100
M_PAYLOAD = 0.200   # kg, 카메라·짐벌
BATTERY = dict(cap_mah=3300, v_nom=11.1, e_spec=131.0, mass=0.280, usable=0.80, cells=3)
V_CRUISE = 13.0     # m/s
P_AVIONICS = 4.0    # W, 자동조종·수신·영상 송신 합
ETA_MOTOR = 0.78
ETA_ESC = 0.95
E_WING = 0.80       # 날개 오즈월드 효율
CD_EXTRA = 0.0105   # 동체·꼬리·간섭·돌출물 (날개 면적 기준)

# 익형 5종 (Re ≈ 2×10⁵ 문헌 경향을 단순 극선으로 옮긴 대표값)
AIRFOILS = [
    dict(name="Clark Y",         origin="클라크 와이 (평평한 아랫면, 클래식 RC)", cl_opt=0.50, cd0=0.014, k=0.056, clmax=1.30),
    dict(name="NACA 2412",       origin="나카 2412 (2 % 캠버, 12 % 두께)",        cl_opt=0.55, cd0=0.011, k=0.036, clmax=1.40),
    dict(name="Eppler E387",     origin="에플러 E387 (층류익형)",                 cl_opt=0.62, cd0=0.008, k=0.022, clmax=1.10),
    dict(name="FX 63-137",       origin="보트만 FX 63-137 (고양력 캠버)",         cl_opt=0.60, cd0=0.012, k=0.033, clmax=1.38),
    dict(name="Selig S1223",     origin="셀리그 S1223 (초고양력, 큰 항력)",       cl_opt=0.90, cd0=0.024, k=0.030, clmax=1.75),
]

# 프로펠러 7종 (직경 inch, 피치 inch) × 모터 KV 4종
PROPS = [(8, 6), (9, 5), (9, 6), (10, 5), (10, 6), (10, 7), (11, 5.5)]
KVS = [750, 920, 1000, 1200]


def wing_geom():
    S = 0.5 * (WING["c_r"] + WING["c_t"]) * WING["b"]
    ar = WING["b"] ** 2 / S
    lam = WING["c_t"] / WING["c_r"]
    mac = (2.0 / 3.0) * WING["c_r"] * (1 + lam + lam * lam) / (1 + lam)
    return S, ar, mac


S_WING, AR, MAC = wing_geom()


def cd_total(cl, af):
    return af["cd0"] + af["k"] * (cl - af["cl_opt"]) ** 2 + cl * cl / (math.pi * E_WING * AR) + CD_EXTRA


def af_perf(af, v=V_CRUISE, mass=None):
    """정상 수평 비행에서 익형 성능."""
    m = mass if mass is not None else (M_EMPTY + M_PAYLOAD + BATTERY["mass"])
    W = m * G
    q = 0.5 * RHO * v * v
    cl = W / (q * S_WING)
    cd = cd_total(cl, af)
    D = q * S_WING * cd
    return dict(cl=cl, cd=cd, ld=cl / cd, drag=D, p_aero=D * v, mass=m, W=W)


def prop_coeff(d_in, p_in, j):
    """간이 프로펠러 지도 — (C_T, C_P, η_p, J0)."""
    p_over_d = p_in / d_in
    j0 = 1.10 * p_over_d + 0.15
    ct0 = 0.065 + 0.055 * p_over_d
    cp0 = 0.030 + 0.040 * p_over_d
    x = min(j / j0, 1.0)
    ct = ct0 * (1 - x)
    cp = cp0 * (1 - x * x)
    eta = (j * ct / cp) if cp > 1e-9 else 0.0
    return ct, cp, eta, j0


def match_prop(d_in, p_in, kv, v=V_CRUISE, drag=None, v_bat=None):
    """크루즈 추력 D 를 내는 J·회전수·동력·정지 최대 추력."""
    D_m = d_in * 0.0254
    vb = v_bat if v_bat else BATTERY["v_nom"]
    j0 = 1.10 * (p_in / d_in) + 0.15
    # T(J) = C_T(J) ρ V² D² / J²  — J 에 대해 단조 감소
    lo, hi = 0.02, j0 * 0.999
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        ct, cp, eta, _ = prop_coeff(d_in, p_in, mid)
        T = ct * RHO * v * v * D_m * D_m / (mid * mid)
        if T > drag:
            lo = mid
        else:
            hi = mid
    j = 0.5 * (lo + hi)
    ct, cp, eta, _ = prop_coeff(d_in, p_in, j)
    n = v / (j * D_m)                    # rev/s
    rpm = n * 60.0
    p_shaft = cp * RHO * n ** 3 * D_m ** 5
    p_elec = p_shaft / (ETA_MOTOR * ETA_ESC)
    n_max = kv * vb * 0.72 / 60.0       # rev/s, 풀스로틀 부하 회전수
    rpm_max = n_max * 60.0
    ct0 = 0.065 + 0.055 * (p_in / d_in)
    t_static = ct0 * RHO * n_max ** 2 * D_m ** 4
    return dict(j=j, ct=ct, cp=cp, eta_p=eta, n=n, rpm=rpm, rpm_max=rpm_max,
                throttle=rpm / rpm_max if rpm_max > 0 else 0.0,
                p_shaft=p_shaft, p_elec=p_elec, t_static=t_static,
                twr=t_static / (af_perf(AIRFOILS[1])["W"]))


def speed_sweep(af, mass=None, cap_mah=None):
    if mass is None:
        mass = M_EMPTY + M_PAYLOAD + BATTERY["mass"]
    if cap_mah is None:
        cap_mah = BATTERY["cap_mah"]
    e_wh = BATTERY["v_nom"] * cap_mah / 1000.0
    e_usable_j = e_wh * 3600.0 * BATTERY["usable"]
    rows = []
    for v10 in range(80, 221, 5):
        v = v10 / 10.0
        p = af_perf(af, v, mass)
        # 프로펠러: 10×6, KV 920 (기본 조합)으로 매칭
        mp = match_prop(10, 6, 920, v, p["drag"])
        p_elec = mp["p_elec"] + P_AVIONICS
        t = e_usable_j / p_elec if p_elec > 0 else 0.0
        rows.append(dict(v=v, cl=p["cl"], cd=p["cd"], ld=p["ld"], drag=p["drag"],
                         p_aero=p["p_aero"], p_elec=p_elec, eta_p=mp["eta_p"],
                         throttle=mp["throttle"], t_min=t / 60.0,
                         range_km=v * t / 1000.0))
    return rows


def battery_sweep(af):
    """배터리 용량 1000~8000 mAh — 질량이 함께 늘어나는 것을 반영."""
    rows = []
    for cap in range(1000, 8001, 500):
        e_wh = BATTERY["v_nom"] * cap / 1000.0
        m_bat = e_wh / BATTERY["e_spec"]
        mass = M_EMPTY + M_PAYLOAD + m_bat
        p = af_perf(af, V_CRUISE, mass)
        mp = match_prop(10, 6, 920, V_CRUISE, p["drag"])
        p_elec = mp["p_elec"] + P_AVIONICS
        t = e_wh * 3600.0 * BATTERY["usable"] / p_elec
        rows.append(dict(cap=cap, mass_bat=m_bat, mass=mass, cl=p["cl"], cd=p["cd"],
                         ld=p["ld"], drag=p["drag"], p_elec=p_elec,
                         eta_p=mp["eta_p"], throttle=mp["throttle"],
                         t_min=t / 60.0, range_km=V_CRUISE * t / 1000.0))
    return rows


def main():
    mass = M_EMPTY + M_PAYLOAD + BATTERY["mass"]
    W = mass * G
    ws = W / S_WING
    print("=" * 108)
    print("소형 고정익 UAV 설계 — 고도 %.0f m, ρ %.3f kg/m³, 날개폭 %.2f m, S %.3f m², AR %.2f, MAC %.3f m"
          % (ALT, RHO, WING["b"], S_WING, AR, MAC))
    print("이륙질량 %.3f kg (기체 %.3f + 임무장비 %.3f + 배터리 %.3f), 날개하중 %.1f N/m² (%.2f kg/m²), W %.2f N"
          % (mass, M_EMPTY, M_PAYLOAD, BATTERY["mass"], ws, ws / G, W))
    re_mac = RHO * V_CRUISE * MAC / NU
    print("순항 %.0f m/s, 시위 기준 레이놀즈 수 %.2e" % (V_CRUISE, re_mac))
    print("=" * 108)
    print("%-14s %7s %7s %6s %8s %8s %7s %6s" % ("익형", "C_L", "C_D", "L/D", "D[N]", "P_aero", "C_Lmax", "메모"))
    best = None
    for af in AIRFOILS:
        p = af_perf(af)
        print("%-14s %7.3f %7.4f %6.2f %8.3f %8.2f %7.2f" % (af["name"], p["cl"], p["cd"], p["ld"],
                                                             p["drag"], p["p_aero"], af["clmax"]))
        if best is None or p["ld"] > best[1]["ld"]:
            best = (af, p)
    print("  → 순항 L/D 최고: %s (L/D %.1f)" % (best[0]["name"], best[1]["ld"]))
    print()

    af = best[0]
    p = af_perf(af)
    e_wh = BATTERY["v_nom"] * BATTERY["cap_mah"] / 1000.0
    print("배터리: 3S %d mAh = %.1f Wh (%.1f Wh/kg), 사용 가능 %.0f %% = %.1f Wh (%.1f kJ)"
          % (BATTERY["cap_mah"], e_wh, e_wh / BATTERY["mass"], BATTERY["usable"] * 100,
             e_wh * BATTERY["usable"], e_wh * BATTERY["usable"] * 3.6))
    print()

    print("-" * 108)
    print("프로펠러 매칭 — 순항 %.0f m/s, D %.3f N, W %.2f N (칸 안: J · η_p · 스로틀 · 정지 T/W)"
          % (V_CRUISE, p["drag"], W))
    print("%-8s" % "프롭 inch", end="")
    for kv in KVS:
        print("| KV %4d %-20s" % (kv, ""), end="")
    print()
    for dpi, ppi in PROPS:
        print("%-8s" % ("%d×%g" % (dpi, ppi)), end="")
        for kv in KVS:
            mp = match_prop(dpi, ppi, kv, V_CRUISE, p["drag"])
            tag = "OK " if mp["throttle"] <= 0.90 else "초과"
            print("| %.2f %.2f %3.0f%% T/W %.2f %s " % (mp["j"], mp["eta_p"], mp["throttle"] * 100, mp["twr"], tag), end="")
        print()

    print()
    print("-" * 108)
    print("속도별 순항 (익형 %s, 프로펠러 10×6, KV 920)" % af["name"])
    print("%6s %7s %7s %6s %7s %8s %8s %7s %7s %8s %8s" % ("V", "C_L", "C_D", "L/D", "D[N]", "P_elec", "η_p", "스로틀", "시간[h]", "거리[km]", ""))
    for r in speed_sweep(af):
        if r["v"] in (9, 11, 13, 15, 17, 19, 21):
            print("%6.1f %7.3f %7.4f %6.2f %7.3f %8.2f %8.2f %6.0f%% %7.2f %8.1f"
                  % (r["v"], r["cl"], r["cd"], r["ld"], r["drag"], r["p_elec"], r["eta_p"],
                     r["throttle"] * 100, r["t_min"] / 60, r["range_km"]))
    sw = speed_sweep(af)
    rbest = max(sw, key=lambda r: r["range_km"])
    tbest = min(sw, key=lambda r: r["p_elec"])
    print("  → 최대 항속거리 속도 %.1f m/s: %.1f km / %.0f분 (L/D %.1f)"
          % (rbest["v"], rbest["range_km"], rbest["t_min"], rbest["ld"]))
    print("  → 최소 필요동력 속도 %.1f m/s: %.2f W" % (tbest["v"], tbest["p_elec"]))
    print()

    print("-" * 108)
    print("배터리 용량 스윕 (%.0f m/s, 익형 %s, 10×6, KV 920)" % (V_CRUISE, af["name"]))
    print("%9s %8s %8s %6s %6s %8s %8s %8s" % ("용량[mAh]", "배터리[g]", "질량[g]", "C_L", "L/D", "동력[W]", "시간[min]", "거리[km]"))
    bsw = battery_sweep(af)
    for r in bsw:
        if r["cap"] in (1000, 2000, 3300, 5000, 6500, 8000) or (r["cap"] - 3300) % 500 == 0 and r["cap"] in (3300,):
            pass
    for r in bsw:
        if r["cap"] in (1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 5500, 6000, 6500, 7000, 7500, 8000) and r["cap"] in (1000, 2000, 3300, 3500, 4000, 5000, 6000, 7000, 8000):
            print("%9d %8.0f %8.0f %6.3f %6.2f %8.2f %8.1f %8.1f"
                  % (r["cap"], r["mass_bat"] * 1000, r["mass"] * 1000, r["cl"], r["ld"],
                     r["p_elec"], r["t_min"], r["range_km"]))
    print("  (배터리 용량은 %.0f Wh/kg 가정으로 질량이 함께 늘어난다 — 고정익은 질량이 늘어도 양력만 커질 뿐이라 로그처럼 완만하게 준다)" % BATTERY["e_spec"])
    print()

    # -------- CSV 1: design_rc_uav.csv --------
    p1 = os.path.join(HERE, "design_rc_uav.csv")
    with open(p1, "w", newline="", encoding="utf-8") as fp:
        w_ = csv.writer(fp)
        w_.writerow(["group", "name", "param1", "param2", "cl", "cd", "ld", "drag_N",
                     "p_aero_W", "p_elec_W", "eta_p", "j", "rpm", "throttle", "t_static_N",
                     "twr", "endurance_min", "range_km"])
        for a in AIRFOILS:
            pp = af_perf(a)
            w_.writerow(["airfoil", a["name"], a["clmax"], a["cd0"], round(pp["cl"], 4),
                         round(pp["cd"], 5), round(pp["ld"], 3), round(pp["drag"], 4),
                         round(pp["p_aero"], 3), "", "", "", "", "", "", "", "", ""])
        for dpi, ppi in PROPS:
            for kv in KVS:
                mp = match_prop(dpi, ppi, kv, V_CRUISE, p["drag"])
                w_.writerow(["prop", "%d×%g" % (dpi, ppi), kv, "", "", "", "",
                             round(p["drag"], 4), "", round(mp["p_elec"], 3),
                             round(mp["eta_p"], 3), round(mp["j"], 3), round(mp["rpm"]),
                             round(mp["throttle"], 3), round(mp["t_static"], 3),
                             round(mp["twr"], 3), "", ""])
    print("saved", p1)

    # -------- CSV 2: design_rc_uav_sweep.csv --------
    p2 = os.path.join(HERE, "design_rc_uav_sweep.csv")
    with open(p2, "w", newline="", encoding="utf-8") as fp:
        w_ = csv.writer(fp)
        w_.writerow(["group", "key", "v_ms", "cl", "cd", "ld", "drag_N", "p_aero_W",
                     "p_elec_W", "eta_p", "throttle", "endurance_min", "range_km",
                     "mass_kg", "cap_mah"])
        # airfoil polars
        for a in AIRFOILS:
            for i in range(1, 27):
                cl = i * 0.05
                cd = cd_total(cl, a)
                w_.writerow(["airfoil", a["name"], "", round(cl, 3), round(cd, 5),
                             round(cl / cd, 2), "", "", "", "", "", "", "", "", ""])
        # speed
        for r in sw:
            w_.writerow(["speed", af["name"], r["v"], round(r["cl"], 4), round(r["cd"], 5),
                         round(r["ld"], 3), round(r["drag"], 4), round(r["p_aero"], 3),
                         round(r["p_elec"], 3), round(r["eta_p"], 3), round(r["throttle"], 3),
                         round(r["t_min"], 2), round(r["range_km"], 2), round(mass, 3), BATTERY["cap_mah"]])
        # battery
        for r in bsw:
            w_.writerow(["battery", "3S", "", round(r["cl"], 4), round(r["cd"], 5),
                         round(r["ld"], 3), round(r["drag"], 4), "",
                         round(r["p_elec"], 3), round(r["eta_p"], 3), round(r["throttle"], 3),
                         round(r["t_min"], 2), round(r["range_km"], 2), round(r["mass"], 3), r["cap"]])
        # prop
        for dpi, ppi in PROPS:
            for kv in KVS:
                mp = match_prop(dpi, ppi, kv, V_CRUISE, p["drag"])
                w_.writerow(["prop", "%d×%g@%d" % (dpi, ppi, kv), V_CRUISE, "", "", "",
                             round(p["drag"], 4), "", round(mp["p_elec"], 3),
                             round(mp["eta_p"], 3), round(mp["throttle"], 3), "", "",
                             round(mass, 3), ""])
    print("saved", p2)


if __name__ == "__main__":
    main()
