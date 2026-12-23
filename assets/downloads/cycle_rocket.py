#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cycle_rocket.py — 16편 4장: 로켓 엔진 사이클 — 특성 속도 c*, 추력계수 C_F, 비추력 Isp, 팽창비와 고도
======================================================================================================

16편 · 4장 「로켓 엔진 사이클 — 가스발생기·단계식 연소·팽창식·고체」의 계산 스크립트.
표준 라이브러리(math, csv, os)만으로 동작한다 (NumPy·SciPy 불필요).
실행:  python3 cycle_rocket.py
출력:  cycle_rocket_sweep.csv (같은 폴더) 와 대표점 요약 표

무엇을 푸나
-----------
  로켓 엔진은 공기를 마시지 않는다. 챔버 압력 Pc, 챔버 온도 Tc, 추진제의 비열비 γ·기체상수 R 만
  주면 목(throat)에서의 질량 플럭스가 정해지고, 그것이 특성 속도 c* 다.

  (1) 이상 특성 속도
        c*_ideal = sqrt(R Tc / γ) · [ (γ+1)/2 ]^((γ+1)/(2(γ−1)))
      실제 c* = η_c* · c*_ideal   (η_c*: 연소 효율 — 연료·산화제 혼합·분사·이론 조성 손실 포함)
  (2) 노즐 팽창비 ε = Ae/At 에서 초음속 출구 마하수 Me 를 이분법으로 찾는다.
        ε = (1/Me) · [ (2/(γ+1)) (1 + (γ−1)/2 Me²) ]^((γ+1)/(2(γ−1)))
      출구 압력비  Pe/Pc = (1 + (γ−1)/2 Me²)^(−γ/(γ−1))
  (3) 이상 추력계수
        C_F = sqrt[ 2γ²/(γ−1) · (2/(γ+1))^((γ+1)/(γ−1)) · (1 − (Pe/Pc)^((γ−1)/γ)) ]
              + (Pe − Pa)/Pc · ε
      첫 항 = 운동량 항(목에서 출구까지의 팽창), 둘째 항 = 압력 항(대기압과의 차이 × 면적비).
      · Pe < Pa 이면 과팽창(overexpanded) — 배기 압력이 주위보다 낮아 압력 항이 추력을 깎는다.
      · Pe = Pa 이면 적정팽창(optimum) — 압력 항 0.
      · Pe > Pa 이면 부족팽창(underexpanded) — 배기 압력이 남아 압력 항이 추력을 보탠다.
      Pe < 0.4 Pa 이면 벨 노즐에서 유동 분리(Summerfield 기준)가 일어날 수 있다고 'sep'으로 표시한다.
  (4) 비추력
        Isp = c* · C_F / g0   [s]          Isp_vac = c* · C_F(Pa=0) / g0
      '진공'은 Pa = 0 으로 계산한다(고도 표시는 alt_km = 999).
  (5) 팽창비 스윕: Pc 10 MPa 에서 ε 10~150, 고도(해면 0 · 10 · 20 · 30 km · 진공)별 C_F·Isp·Pe/Pa
      와 '적정팽창 고도'(Pe = Pa 가 되는 고도)를 계산한다.
  (6) 챔버 압력 스윕: Pc 5~30 MPa × ε 20·40·80, 해면과 진공 — 같은 노즐에서도 Pc 가 오르면
      Pe 가 같이 올라 과팽창이 덜해진다(해면 C_F 상승).
  (7) 대표 추진제 5종 비교(LOX/LH2, LOX/LCH4, LOX/RP-1, N2O4/UDMH, HTPB/Al/AP 고체).
      · γ·R·Tc·η_c* 는 공개 문헌의 대표값 — 실제 일정비열·해리·2상 유동은 넣지 않았다.
      · 진공 Isp 는 ε 40, Pc 10 MPa, 해면 Isp 도 같은 노즐·Pc 기준.
  (8) 사이클 5종 비교(GG, FRSC, ORSC, FFSC, 확장식): 사이클이 정하는 챔버 압력 한계·팽창비·Isp
      손실 인자를 LOX/LH2 공통 추진제로 견준다(대표 모델 — 실제 엔진 제원표는 본문 표 4-3).

상수
----
  g0 = 9.80665 m/s², 표준대기 ISA(0~32 km). 기체상수 R 은 추진제별 배기 가스 값(J/(kg·K)).

한계
----
  * 이상 1D(일정 γ, 완전팽창·수직충격 없음, 노즐 내각 손실·경계층·해리 없음) 모델이다.
    실제 엔진은 이보다 3~8 % 낮고, 엔진별 실제 제원은 본문 표 4-3 에 따로 적었다.
  * 유동 분리는 'Pe < 0.4 Pa' 라는 경험 기준으로 표시만 하고 C_F 계산에서는 빼지 않았다.
  * 추진제 물성은 대표값이다 — O/F 비·챔버 온도의 미세 조정에 따라 ±2 % 변한다.
"""

import csv
import math
import os

G0 = 9.80665


def isa(h_m):
    """표준대기 ISA: 고도 h(m)의 정온도 T(K)·정압 p(Pa). 0~32 km."""
    h = float(h_m)
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    elif h <= 20000.0:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000.0) / (287.05 * T))
    else:
        T = 216.65
        p = 5474.89 * math.exp(-G0 * (h - 20000.0) / (287.05 * T))
    return T, p


def altitude_of_pressure(p_target):
    """Pe = Pa 가 되는 적정팽창 고도(km)를 ISA 압력 역함수로 찾는다. 0~32 km 밖이면 그대로."""
    if p_target >= 101325.0:
        return 0.0
    if p_target <= 868.0:      # 32 km 위
        # 등온 216.65 K 대기로 연장
        p32 = 868.0
        h = 32000.0 - 287.05 * 216.65 / G0 * math.log(max(p_target, 1e-6) / p32)
        return max(h / 1000.0, 0.0)
    lo, hi = 0.0, 32.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if isa(mid * 1000.0)[1] > p_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def area_mach(eps, gamma):
    """팽창비 eps 에서 초음속 출구 마하수 Me (이분법). eps<=1 이면 1."""
    if eps <= 1.0:
        return 1.0

    def f(M):
        return (1.0 / M) * ((2.0 / (gamma + 1.0)) * (1.0 + 0.5 * (gamma - 1.0) * M * M)) ** \
            ((gamma + 1.0) / (2.0 * (gamma - 1.0)))

    lo, hi = 1.0000001, 30.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(mid) < eps:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def pressure_ratio_of_area(eps, gamma):
    Me = area_mach(eps, gamma)
    return (1.0 + 0.5 * (gamma - 1.0) * Me * Me) ** (-gamma / (gamma - 1.0)), Me


def expansion_label(pe_over_pa):
    if pe_over_pa > 1.02:
        return "under"
    if pe_over_pa < 0.98:
        return "over_sep" if pe_over_pa < 0.4 else "over"
    return "opt"


PROPELLANTS = [
    # key, 표기, 유연, 산화제, R [J/(kg·K)], γ, Tc [K](이론 챔버 온도), η_c*, 비고
    dict(key="lox_lh2", name="LOX/LH2", fuel="LH2", ox="LOX", R=659.0, gamma=1.20, Tc=3550.0,
         eta=0.970, h_pr=120.0e6, mr=6.0),
    dict(key="lox_lch4", name="LOX/LCH4", fuel="LCH4", ox="LOX", R=390.0, gamma=1.15, Tc=3520.0,
         eta=0.960, h_pr=50.0e6, mr=3.6),
    dict(key="lox_rp1", name="LOX/RP-1", fuel="RP-1", ox="LOX", R=365.0, gamma=1.13, Tc=3600.0,
         eta=0.955, h_pr=43.0e6, mr=2.56),
    dict(key="n2o4_udmh", name="N2O4/UDMH", fuel="UDMH", ox="N2O4", R=360.0, gamma=1.18, Tc=3400.0,
         eta=0.950, h_pr=34.0e6, mr=2.0),
    dict(key="htpb_al_ap", name="HTPB/Al/AP", fuel="HTPB/Al", ox="AP", R=340.0, gamma=1.18,
         Tc=3200.0, eta=0.940, h_pr=30.0e6, mr=0.0),
]

# 사이클 대표 모델 — 챔버 압력 한계, 대표 팽창비, Isp 손실 인자(터보펌프 구동 가스 처리 손실)
CYCLES = [
    dict(key="GG", name="가스발생기(GG)", pc_lim=10.0, pc_ref=10.0, eps=40.0, f_isp=0.985,
         note="가스발생기 배기를 노즐 뒤로 버린다 — 구조 단순, Isp 1~2 % 손실, Pc 10 MPa 내외"),
    dict(key="FRSC", name="연료 과농 단계식 연소(FRSC)", pc_lim=25.0, pc_ref=25.0, eps=80.0, f_isp=0.995,
         note="연료 과농 예연소 가스가 모든 터빈을 돌린 뒤 챔버로 — 터빈 온도·재료 부담"),
    dict(key="ORSC", name="산화제 과농 단계식 연소(ORSC)", pc_lim=26.0, pc_ref=26.0, eps=60.0, f_isp=0.995,
         note="산화제 과농 예연소 — 고압에 유리, 고온 산소 재료·코팅이 관건"),
    dict(key="FFSC", name="전유량 단계식 연소(FFSC)", pc_lim=30.0, pc_ref=30.0, eps=50.0, f_isp=0.998,
         note="연료·산화제 모두 따로 예연소 — 100 % 유량이 터빈을 지나 Pc 30 MPa 이상, 터빈 온도 낮음"),
    dict(key="EXP", name="확장식(Expander)", pc_lim=7.0, pc_ref=6.0, eps=120.0, f_isp=1.000,
         note="재생냉각 열로 연료를 기화시켜 터빈 구동 — 손실 없음, 노즐 면적이 Pc 상한(면적-체적 법칙)"),
]


def rocket_point(prop, Pc, eps, Pa, eta_cstar=None, eta_nozzle=1.0, isp_factor=1.0):
    """로켓 1점: c*, C_F(실제 대기압), Isp(진공·현재 고도)."""
    gamma = prop["gamma"]
    R = prop["R"]
    Tc = prop["Tc"]
    eta = prop["eta"] if eta_cstar is None else eta_cstar
    cstar_ideal = math.sqrt(R * Tc / gamma) * ((gamma + 1.0) / 2.0) ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    cstar = eta * cstar_ideal
    pr, Me = pressure_ratio_of_area(eps, gamma)
    # 이상 C_F(운동량 항)
    mom = math.sqrt(2.0 * gamma * gamma / (gamma - 1.0) *
                    (2.0 / (gamma + 1.0)) ** ((gamma + 1.0) / (gamma - 1.0)) *
                    (1.0 - pr ** ((gamma - 1.0) / gamma)))
    CF = eta_nozzle * mom + (pr * Pc - Pa) / Pc * eps
    CF_vac = eta_nozzle * mom + pr * eps
    Isp = cstar * CF / G0 * isp_factor
    Isp_vac = cstar * CF_vac / G0 * isp_factor
    Pe = pr * Pc
    ratio = (Pe / Pa) if Pa > 0 else float("inf")
    return dict(cstar_ideal=cstar_ideal, cstar=cstar, Me=Me, CF=CF, CF_vac=CF_vac,
                Isp=Isp, Isp_vac=Isp_vac, Pe=Pe, Pe_over_Pa=ratio,
                Pe_over_Pc=pr, expansion=(expansion_label(ratio) if Pa > 0 else "vac"))


FIELDS = ["group", "propellant", "cycle", "Pc_MPa", "eps", "alt_km", "Pa_kPa",
          "cstar_ideal_m_s", "cstar_m_s", "Me", "CF", "Isp_s", "Isp_vac_s",
          "Pe_kPa", "Pe_Pa_ratio", "expansion", "alt_opt_km", "valid"]


def row_of(group, prop_name, cycle, Pc_MPa, eps, alt_km, Pa, r, alt_opt=None):
    alt_opt_str = ("%.1f" % alt_opt) if alt_opt is not None else ""
    return [group, prop_name, cycle, "%.1f" % Pc_MPa, "%.0f" % eps,
            ("%d" % alt_km) if alt_km < 900 else "vac", "%.3f" % (Pa / 1000.0),
            "%.1f" % r["cstar_ideal"], "%.1f" % r["cstar"], "%.3f" % r["Me"],
            "%.4f" % r["CF"], "%.1f" % r["Isp"], "%.1f" % r["Isp_vac"],
            "%.4f" % (r["Pe"] / 1000.0),
            ("%.3f" % r["Pe_over_Pa"]) if r["Pe_over_Pa"] != float("inf") else "",
            r["expansion"], alt_opt_str, "1"]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "cycle_rocket_sweep.csv")
    rows = []

    # 1) 추진제 5종 — Pc 10 MPa, ε 40, 해면 / 진공
    for p in PROPELLANTS:
        for alt, Pa, suf in ((0, isa(0)[1], "sl"), (999, 0.0, "vac")):
            r = rocket_point(p, 10.0e6, 40.0, Pa)
            rows.append(row_of("propellant_" + suf, p["name"], "", 10.0, 40.0, alt, Pa, r,
                               altitude_of_pressure(r["Pe"]) if Pa > 0 else None))
    # 2) 챔버 압력 스윕 — Pc 5~30 MPa × ε 20·40·80, 해면·진공, LOX/LH2·LOX/RP-1
    for p in PROPELLANTS[:3]:
        for Pc in (5.0, 10.0, 15.0, 20.0, 25.0, 30.0):
            for eps in (20.0, 40.0, 80.0):
                for alt, Pa, suf in ((0, isa(0)[1], "sl"), (999, 0.0, "vac")):
                    r = rocket_point(p, Pc * 1e6, eps, Pa)
                    rows.append(row_of("pc_sweep", p["name"], "", Pc, eps, alt, Pa, r,
                                       altitude_of_pressure(r["Pe"]) if Pa > 0 else None))
    # 3) 팽창비 스윕 — Pc 10 MPa, ε 10~150, 고도 0·10·20·30 km·진공 (LOX/LH2·LOX/RP-1)
    for p in (PROPELLANTS[0], PROPELLANTS[2]):
        for eps in (10.0, 15.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 120.0, 150.0):
            for alt in (0, 10, 20, 30, 999):
                Pa = 0.0 if alt >= 900 else isa(alt * 1000.0)[1]
                r = rocket_point(p, 10.0e6, eps, Pa)
                rows.append(row_of("eps_sweep", p["name"], "", 10.0, eps, alt, Pa, r,
                                   altitude_of_pressure(r["Pe"]) if Pa > 0 else None))
    # 4) 고도 스윕 — ε 15·40·100·150, Pc 10 MPa, 0~40 km(2.5 km 간격), LOX/LH2
    for eps in (15.0, 40.0, 100.0, 150.0):
        for i in range(17):
            alt = i * 2.5
            Pa = isa(alt * 1000.0)[1]
            r = rocket_point(PROPELLANTS[0], 10.0e6, eps, Pa)
            rows.append(row_of("altitude", "LOX/LH2", "", 10.0, eps, alt, Pa, r,
                               altitude_of_pressure(r["Pe"])))
    # 5) 사이클 5종 — LOX/LH2 공통, 사이클 대표 Pc·ε·Isp 인자
    for cy in CYCLES:
        p = PROPELLANTS[0]
        r = rocket_point(p, cy["pc_ref"] * 1e6, cy["eps"], 0.0, isp_factor=cy["f_isp"])
        rr = dict(r)
        rr["Isp"] = r["Isp_vac"]
        rr["expansion"] = "vac"
        rr["Pe_over_Pa"] = float("inf")
        rows.append(row_of("cycle", p["name"], cy["key"], cy["pc_ref"], cy["eps"], 999, 0.0, rr))
        # 해면 (확장식은 상단 전용 — 해면 정격 없음)
        if cy["key"] != "EXP":
            rs = rocket_point(p, cy["pc_ref"] * 1e6, cy["eps"], isa(0)[1], isp_factor=cy["f_isp"])
            rows.append(row_of("cycle_sl", p["name"], cy["key"], cy["pc_ref"], cy["eps"], 0, isa(0)[1], rs,
                               altitude_of_pressure(rs["Pe"])))

    with open(out, "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(FIELDS)
        w.writerows(rows)
    print("저장: %s (%d행)" % (out, len(rows)))
    print()

    print("== 추진제 5종 비교 (Pc 10 MPa, ε 40, 진공 / 해면) ==")
    print("%-12s %8s %8s %7s %7s | %7s %7s %9s %9s %6s" % (
        "propellant", "c*id", "c*", "CF_vac", "CF_sl", "Isp_vac", "Isp_sl", "Pe_kPa", "Pe/Pa_sl", "class"))
    for p in PROPELLANTS:
        rv = rocket_point(p, 10.0e6, 40.0, 0.0)
        rs = rocket_point(p, 10.0e6, 40.0, isa(0)[1])
        print("%-12s %8.1f %8.1f %7.4f %7.4f | %7.1f %7.1f %9.2f %9.3f %6s" % (
            p["name"], rv["cstar_ideal"], rv["cstar"], rv["CF_vac"], rs["CF"],
            rv["Isp_vac"], rs["Isp"], rs["Pe"] / 1000.0, rs["Pe_over_Pa"], rs["expansion"]))
    print()

    print("== 챔버 압력 스윕 (LOX/LH2, ε 40) — 해면 CF·Isp 와 Pe/Pa ==")
    for Pc in (5.0, 10.0, 15.0, 20.0, 25.0, 30.0):
        rs = rocket_point(PROPELLANTS[0], Pc * 1e6, 40.0, isa(0)[1])
        rv = rocket_point(PROPELLANTS[0], Pc * 1e6, 40.0, 0.0)
        print("Pc %4.0f MPa | CF_sl %.4f Isp_sl %6.1f | Pe %6.2f kPa Pe/Pa %.3f %-8s | Isp_vac %.1f" % (
            Pc, rs["CF"], rs["Isp"], rs["Pe"] / 1000.0, rs["Pe_over_Pa"], rs["expansion"], rv["Isp_vac"]))
    print()

    print("== 팽창비 스윕 (LOX/LH2, Pc 10 MPa) — 적정팽창 고도 ==")
    for eps in (10.0, 15.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 120.0, 150.0):
        rv = rocket_point(PROPELLANTS[0], 10.0e6, eps, 0.0)
        rs = rocket_point(PROPELLANTS[0], 10.0e6, eps, isa(0)[1])
        r20 = rocket_point(PROPELLANTS[0], 10.0e6, eps, isa(20000.0)[1])
        ha = altitude_of_pressure(rv["Pe"])
        print("eps %3.0f | Isp_vac %5.1f | Isp_sl %5.1f (%s) | Isp_20km %5.1f (%s) | Pe %6.2f kPa | 적정고도 %5.1f km" % (
            eps, rv["Isp"], rs["Isp"], rs["expansion"], r20["Isp"], r20["expansion"],
            rv["Pe"] / 1000.0, ha))
    print()

    print("== 사이클 5종 (LOX/LH2, 대표 Pc·ε, 진공) ==")
    print("%-6s %8s %6s %8s %8s %10s" % ("cycle", "Pc MPa", "eps", "Isp_vac", "손실인자", "Isp_sl"))
    for cy in CYCLES:
        p = PROPELLANTS[0]
        rv = rocket_point(p, cy["pc_ref"] * 1e6, cy["eps"], 0.0, isp_factor=cy["f_isp"])
        rs = rocket_point(p, cy["pc_ref"] * 1e6, cy["eps"], isa(0)[1], isp_factor=cy["f_isp"])
        sl_txt = "—" if cy["key"] == "EXP" else ("%.1f" % rs["Isp"])
        print("%-6s %8.1f %6.0f %8.1f %8.3f %10s" % (
            cy["key"], cy["pc_ref"], cy["eps"], rv["Isp_vac"], cy["f_isp"], sl_txt))
    return rows


if __name__ == "__main__":
    main()
