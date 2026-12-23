#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_airliner.py — 17편 5장 「아음속 여객기」 계산 스크립트
================================================================

A320/737급 중거리 쌍발 아음속 여객기 한 대를 설계한다.
표준 라이브러리만 쓴다.  python3 design_airliner.py

계산하는 것
-----------
1) 날개 기하: 사다리꼴 평면형 (b, c_r, c_t) → 면적 S, 가로세로비 AR, 평균 공력 시위 MAC
   날개하중 W/S = m g / S (kg/m²도 함께), 추력 하중 W/T = m g / (2 T_max)
2) 항력 극선 (천음속):
       C_D = C_D0 + C_L² / (π e AR) + C_D,wave(M)
   항력 발산 마하수 M_dd 는 Korn 형식의 간이 관계로 얻는다:
       M_dd = κ / cos Λ − (t/c) / cos² Λ     (Λ: 1/4 시위 후퇴각, t/c: 평균 두께비)
   초음속? 아니고 천음속 익형 데이터의 경향을 옮긴 대표값으로 κ = 0.80(일반 익형),
   κ = 0.83(초임계 익형)을 쓴다.  M > M_dd 이면 C_D,wave = 0.6 (M − M_dd)².
3) 순항 성능: 고도 11 km(대류권계면), 마하 0.78.
       V = M a,  q = ½ ρ V²,  C_L = W/(q S),  D = q S C_D
       연료소비율 ṁ = TSFC · D,  TSFC 0.60 lb/(lbf·h) = 1.700e-5 kg/(N·s)
4) 브레게 항속거리(제트):
       R = (V / (g · TSFC)) · (L/D) · ln(W0 / W1)
   L/D는 순항 평균 질량에서 다시 계산해 3회 반복한다.
5) 설계 임무: 180석(승객 17.1 t + 화물) 항속거리 3,500 km의 항로 연료와
   좌석·km당 연료(g, L/100 seat-km)·CO2(g)를 구한다(예비 2.5 t, 활주·상승 1.2 t 포함).
6) Payload–Range: 탑재 0~20.5 t에서 연료 = min(연료통 21 t, MTOW − OEW − 탑재),
   W1 = W0 − (연료 − 예비 2.5 t − 활주·상승 1.2 t)로 두고 브레게 식을 푼다.
7) 마하 스윕: 세 날개(직선·일반 / 25°·일반 / 25°·초임계)의 M 0.70~0.86에서
   L/D, 항력, 연료소비, 항속거리(연료 15.5 t 기준) — 왜 M 0.78~0.80인지.
8) 후퇴각·두께비 스윕: M_dd의 변화 (그래프용).
9) 항로 거리별 좌석·km당 연료 (500~6,000 km).
10) 엔진 비교: TSFC 0.90(터보제트) / 0.60(BPR 6) / 0.55(BPR 11)에서 같은 연료의 항속거리.

공기: ISA(국제표준대기) 11 km 까지 — 해면 15 °C, 대류권계면 11 km.
한계: 실제 여객기 성능은 상승·강하 프로파일, 바람, 엔진 설치 손실, 무게 중심·트림
      항력이 얽힌다. 이 모델은 순항 구간의 브레게 식과 간이 극선으로 비교·직관용이다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_airliner.csv        — 설계 한 묶음(item/value/unit/note)
  · design_airliner_sweep.csv  — group: mach / payload / stage / tc / engine
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G = 9.80665

# ---------------------------------------------------------------------------
# 설계값 — A320/737급 중거리 쌍발기
# ---------------------------------------------------------------------------
MTOW = 78000.0        # kg
OEW = 42000.0         # kg, 운용빈질량
MZFW = 62500.0        # kg, 최대 무연료중량
FUEL_CAP = 21000.0    # kg, 최대 연료(약 26,000 L)
RESERVE = 2500.0      # kg, 최종 예비 + 교체공항
TAXI_CLIMB = 1200.0   # kg, 활주·이륙·상승
PAYLOAD_MAX = 20500.0 # kg, 180석(승객 17.1 t) + 화물 3.4 t
PAX = 180
PAX_PAYLOAD = 17100.0 # kg, 180명 × 95 kg
T_ENGINE = 120000.0   # N, 2기 × 120 kN (LEAP-1A/CFM56급)
N_ENGINE = 2

WING = dict(b=35.80, c_r=5.52, c_t=1.33)
S_WING = 0.5 * (WING["c_r"] + WING["c_t"]) * WING["b"]
AR = WING["b"] ** 2 / S_WING
LAM = WING["c_t"] / WING["c_r"]
MAC = (2.0 / 3.0) * WING["c_r"] * (1 + LAM + LAM * LAM) / (1 + LAM)

SWEEP = 25.0          # 도, 1/4 시위 후퇴각
TC = 0.11             # 평균 두께비 (초임계 익형)
KAPPA_SUPER = 0.83
KAPPA_CONV = 0.80

CD0 = 0.019           # 청정 항력계수 (날개·동체·꼬리·나셀·간섭)
E_OSWALD = 0.80
WAVE_K = 0.6          # C_D,wave = WAVE_K (M − M_dd)²

CRUISE_ALT = 11000.0  # m (대류권계면)
M_CRUISE = 0.78
TSFC = 0.60 * 0.45359237 / 4.4482216 / 3600.0   # kg/(N·s) — 0.60 lb/(lbf·h)
TSFC_LBH = 0.60


def isa(h):
    T = 288.15 - 0.0065 * h
    if h > 11000.0:
        T = 216.65
    p = 101325.0 * (T / 288.15) ** 5.25588 if h <= 11000.0 else 22632.0 * math.exp(-G * (h - 11000.0) / (287.05 * 216.65))
    rho = p / (287.05 * T)
    a = math.sqrt(1.4 * 287.05 * T)
    return T, p, rho, a


def md_dd(sweep_deg, tc, kappa):
    """간이 Korn 관계 — 1/4 시위 후퇴각과 두께비로 항력 발산 마하수."""
    c = math.cos(math.radians(sweep_deg))
    return kappa / c - tc / (c * c)


M_DD = md_dd(SWEEP, TC, KAPPA_SUPER)


def cd_wave(mach, mdd=None):
    m = M_DD if mdd is None else mdd
    if mach <= m:
        return 0.0
    return WAVE_K * (mach - m) ** 2


def polar(cl, mach, mdd=None, cd0=CD0, e=E_OSWALD):
    return cd0 + cl * cl / (math.pi * e * AR) + cd_wave(mach, mdd)


def cruise(mass, mach=M_CRUISE, alt=CRUISE_ALT, mdd=None, tsfc=TSFC):
    _, _, rho, a = isa(alt)
    v = mach * a
    q = 0.5 * rho * v * v
    w = mass * G
    cl = w / (q * S_WING)
    cd = polar(cl, mach, mdd)
    ld = cl / cd
    drag = q * S_WING * cd
    ff = tsfc * drag * 3600.0        # kg/h
    return dict(rho=rho, a=a, v=v, q=q, cl=cl, cd=cd, cd_wave=cd_wave(mach, mdd),
                ld=ld, drag=drag, ff=ff, ts=tsfc, mach=mach)


def breguet(ld, v, tsfc, w0, w1):
    return (v / (G * tsfc)) * ld * math.log(w0 / w1)


def mission_range(w0, w1, mach=M_CRUISE, alt=CRUISE_ALT, mdd=None, tsfc=TSFC):
    """양 끝 질량 사이의 순항 거리 — 평균 질량에서 L/D를 다시 잡아 3회 반복."""
    r = 0.0
    for _ in range(4):
        mid = 0.5 * (w0 + w1)
        c = cruise(mid, mach, alt, mdd, tsfc)
        r = breguet(c["ld"], c["v"], tsfc, w0, w1)
    return r, c


def trip_fuel_for_range(range_m, zfw, mach=M_CRUISE, alt=CRUISE_ALT, tsfc=TSFC, mdd=None):
    """주어진 거리를 날 만큼의 순항 연료를 이분법으로 — W0 = zfw + trip + 예비 + 활주·상승."""
    target = range_m

    def f(fuel):
        w0 = zfw + fuel + RESERVE + TAXI_CLIMB
        w1 = w0 - fuel
        r, _ = mission_range(w0, w1, mach, alt, mdd, tsfc)
        return r - target

    if f(1.0) > 0:
        return 0.0
    lo, hi = 1.0, 40000.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def payload_range():
    rows = []
    for pl_t in range(0, 206, 5):
        pl = pl_t * 100.0
        fuel = min(FUEL_CAP, MTOW - OEW - pl)
        w0 = OEW + pl + fuel
        w1 = w0 - (fuel - RESERVE - TAXI_CLIMB)
        rng, c = mission_range(w0, w1)
        rows.append(dict(payload=pl, fuel=fuel, w0=w0, w1=w1, ld=c["ld"],
                         range_km=rng / 1000.0, cl=c["cl"], cd=c["cd"]))
    return rows


WINGS = [
    ("직선 날개·일반 익형", 0.0, 0.15, KAPPA_CONV),
    ("25° 후퇴·일반 익형", 25.0, 0.13, KAPPA_CONV),
    ("25° 후퇴·초임계 익형 (설계)", 25.0, 0.11, KAPPA_SUPER),
]


def mach_sweep():
    rows = []
    mass = MTOW - TAXI_CLIMB
    fuel = MTOW - OEW - PAYLOAD_MAX - TAXI_CLIMB - RESERVE   # 15.5 t − 1.2 − 2.5 = 11.8 t
    for name, sw, tc, kap in WINGS:
        mdd = md_dd(sw, tc, kap)
        for mi in range(700, 861, 5):
            mach = mi / 1000.0
            c = cruise(mass, mach, CRUISE_ALT, mdd)
            rng, _ = mission_range(mass, mass - fuel, mach, CRUISE_ALT, mdd)
            rows.append(dict(wing=name, mdd=mdd, mach=mach, cl=c["cl"], cd=c["cd"],
                             cd_wave=c["cd_wave"], ld=c["ld"], drag=c["drag"], v=c["v"],
                             ff=c["ff"], range_km=rng / 1000.0))
    return rows


def tc_sweep():
    rows = []
    for tc in (0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16):
        for sw in (0, 10, 20, 25, 30, 35, 40):
            rows.append(dict(sweep=sw, tc=tc, mdd_super=md_dd(sw, tc, KAPPA_SUPER),
                             mdd_conv=md_dd(sw, tc, KAPPA_CONV)))
    return rows


def stage_sweep():
    rows = []
    zfw = OEW + PAX_PAYLOAD
    for km in range(500, 6001, 250):
        tf = trip_fuel_for_range(km * 1000.0, zfw)
        total = tf + RESERVE + TAXI_CLIMB
        w0 = zfw + total
        ok = w0 <= MTOW + 1e-6
        if not ok:
            continue
        g_per_sk = total * 1000.0 / (PAX * km)
        rows.append(dict(stage=km, trip_t=tf / 1000.0, total_t=total / 1000.0,
                         w0_t=w0 / 1000.0, g_per_seat_km=g_per_sk,
                         l_per_100_skm=g_per_sk / 0.8 / 10.0,
                         co2_g_per_seat_km=g_per_sk * 3.16))
    return rows


def main():
    w = MTOW * G
    ws = w / S_WING
    wt = w / (T_ENGINE * N_ENGINE)
    _, _, rho, a = isa(CRUISE_ALT)
    c = cruise(MTOW - TAXI_CLIMB)
    print("=" * 100)
    print("아음속 중거리 여객기 설계 — A320/737급 쌍발기")
    print("MTOW %.0f kg, OEW %.0f kg, MZFW %.0f kg, 최대 탑재 %.0f kg, 연료통 %.0f kg, 추력 2 × %.0f kN"
          % (MTOW, OEW, MZFW, PAYLOAD_MAX, FUEL_CAP, T_ENGINE / 1000))
    print("날개: b %.2f m, c_r %.2f m, c_t %.2f m → S %.1f m², AR %.2f, MAC %.2f m, λ %.3f"
          % (WING["b"], WING["c_r"], WING["c_t"], S_WING, AR, MAC, LAM))
    print("날개하중 W/S %.0f N/m² (%.0f kg/m²), T/W %.3f, W/T %.2f" % (ws, MTOW / S_WING, 1 / wt, wt))
    print("후퇴각 %.0f°, 두께비 %.2f, M_dd %.3f (Korn, κ %.2f)" % (SWEEP, TC, M_DD, KAPPA_SUPER))
    print("순항 %.0f m, M %.2f: V %.1f m/s (%.0f kt), ρ %.4f kg/m³, q %.0f Pa"
          % (CRUISE_ALT, M_CRUISE, c["v"], c["v"] / 0.514444, rho, c["q"]))
    print("C_L %.3f, C_D %.4f (wave %.5f), L/D %.2f, 항력 %.0f N, 연료 %.0f kg/h"
          % (c["cl"], c["cd"], c["cd_wave"], c["ld"], c["drag"], c["ff"]))
    print("TSFC %.2f lb/(lbf·h) = %.4f 1/h (kg/(N·h)) = %.3e kg/(N·s)" % (TSFC_LBH, TSFC_LBH * 0.45359237 / 4.4482216, TSFC))

    pr = payload_range()
    rmax = max(pr, key=lambda r: r["range_km"])
    rfull = pr[-1]
    print("Payload–Range: 최대 탑재 %.1f t·연료 %.1f t → %.0f km; 연료통 %.0f t·탑재 %.1f t → 최대 %.0f km"
          % (rfull["payload"] / 1000, rfull["fuel"] / 1000, rfull["range_km"],
             max(r["fuel"] for r in pr) / 1000, rmax["payload"] / 1000, rmax["range_km"]))
    r15 = [r for r in pr if abs(r["payload"] / 1000 - 15.0) < 1e-6][0]
    print("  탑재 15.0 t(약 158석): 연료 %.1f t → %.0f km" % (r15["fuel"] / 1000, r15["range_km"]))

    # 설계 임무 3,500 km (180석, 승객 17.1 t + 화물 2.0 t)
    zfw = OEW + PAX_PAYLOAD + 2000.0
    tf = trip_fuel_for_range(3500e3, zfw)
    total = tf + RESERVE + TAXI_CLIMB
    w0 = zfw + total
    gsk = total * 1000.0 / (PAX * 3500.0)
    print("설계 임무 3,500 km (180석 + 화물 2 t): ZFW %.1f t, 순항연료 %.2f t, 총연료 %.2f t, W0 %.1f t"
          % (zfw / 1000, tf / 1000, total / 1000, w0 / 1000))
    print("  좌석·km 연료 %.1f g = %.1f L/100 seat-km = CO2 %.0f g/seat-km"
          % (gsk, gsk / 0.8 / 10.0, gsk * 3.16))

    ms = mach_sweep()
    best = {}
    for name, _, _, _ in WINGS:
        rr = [r for r in ms if r["wing"] == name]
        b = max(rr, key=lambda r: r["range_km"])
        best[name] = b
        print("마하 스윕 [%s] M_dd %.3f: 최대 항속 %.0f km @ M %.2f (L/D %.1f, 연료 %.0f kg/h)"
              % (name, b["mdd"], b["range_km"], b["mach"], b["ld"], b["ff"]))

    ss = stage_sweep()
    sd = {r["stage"]: r for r in ss}
    print("항로 거리별 좌석·km 연료: 500 km %.1f g, 1,500 km %.1f g, 3,500 km %.1f g, %d km %.1f g"
          % (sd[500]["g_per_seat_km"], sd[1500]["g_per_seat_km"], sd[3500]["g_per_seat_km"],
             max(sd), sd[max(sd)]["g_per_seat_km"]))
    print("  180석 최대 항로거리 %d km (MTOW 한계, W0 %.1f t)" % (max(sd), sd[max(sd)]["w0_t"]))

    # 엔진 TSFC 비교 (연료 11.8 t, 탑재 20.5 t, M 0.78)
    engines = [("터보제트 (BPR 0)", 0.90), ("고바이패스 (BPR 6)", 0.60), ("고바이패스 (BPR 11)", 0.55)]
    eng_rows = []
    for name, lbh in engines:
        ts = lbh * 0.45359237 / 4.4482216 / 3600.0
        rng, cc = mission_range(MTOW - TAXI_CLIMB, MTOW - TAXI_CLIMB - 11800.0, M_CRUISE, CRUISE_ALT, None, ts)
        eng_rows.append(dict(name=name, tsfc=lbh, range_km=rng / 1000.0, ff=cc["ff"], ld=cc["ld"]))
        print("엔진 비교 [%s]: TSFC %.2f lb/(lbf·h), 항속거리 %.0f km" % (name, lbh, rng / 1000.0))

    # ---------------- CSV 1 ----------------
    with open(os.path.join(HERE, "design_airliner.csv"), "w", newline="", encoding="utf-8") as fp:
        wr = csv.writer(fp)
        wr.writerow(["item", "value", "unit", "note"])
        rows = [
            ("최대이륙중량 MTOW", "%.0f" % MTOW, "kg", "OEW 42 t + 탑재 + 연료"),
            ("운용빈질량 OEW", "%.0f" % OEW, "kg", "기체·계통·객실 포함"),
            ("최대 무연료중량 MZFW", "%.0f" % MZFW, "kg", "OEW + 최대 탑재 20.5 t"),
            ("최대 탑재하중", "%.0f" % PAYLOAD_MAX, "kg", "180석 17.1 t + 화물 3.4 t"),
            ("최대 연료", "%.0f" % FUEL_CAP, "kg", "약 26,000 L Jet A-1"),
            ("최대 추력(2기)", "%.0f" % (2 * T_ENGINE / 1000), "kN", "엔진 1기 120 kN"),
            ("날개폭", "%.2f" % WING["b"], "m", "샤크렛 포함"),
            ("날개 면적", "%.1f" % S_WING, "m²", "c_r 5.52, c_t 1.33"),
            ("가로세로비 AR", "%.2f" % AR, "-", "b²/S"),
            ("평균 공력 시위 MAC", "%.2f" % MAC, "m", "λ %.3f" % LAM),
            ("1/4 시위 후퇴각", "%.0f" % SWEEP, "도", "초임계 익형"),
            ("평균 두께비 t/c", "%.2f" % TC, "-", "초임계 익형"),
            ("항력 발산 마하수 M_dd", "%.3f" % M_DD, "-", "Korn: κ/cosΛ − (t/c)/cos²Λ"),
            ("날개하중 W/S", "%.0f" % ws, "N/m²", "%.0f kg/m²" % (MTOW / S_WING)),
            ("추력/중량비 T/W", "%.3f" % (1 / wt), "-", "W/T %.2f N/N" % wt),
            ("순항 고도", "%.0f" % CRUISE_ALT, "m", "FL360, ISA %.4f kg/m³" % rho),
            ("순항 마하수", "%.2f" % M_CRUISE, "-", "%.1f m/s, %.0f kt" % (c["v"], c["v"] / 0.514444)),
            ("순항 양력계수 C_L", "%.3f" % c["cl"], "-", "질량 %.0f kg" % (MTOW - TAXI_CLIMB)),
            ("순항 항력계수 C_D", "%.4f" % c["cd"], "-", "C_D0 0.019 + 유도 + 조파 %.5f" % c["cd_wave"]),
            ("순항 양항비 L/D", "%.2f" % c["ld"], "-", "C_L/C_D"),
            ("순항 항력", "%.0f" % c["drag"], "N", "2기 합 추력"),
            ("순항 TSFC", "%.2f" % TSFC_LBH, "lb/(lbf·h)", "%.3e kg/(N·s)" % TSFC),
            ("순항 연료소비", "%.0f" % c["ff"], "kg/h", "2기 합계"),
            ("설계 임무 거리", "3500", "km", "180석 + 화물 2 t"),
            ("설계 임무 순항연료", "%.2f" % (tf / 1000.0), "t", "ZFW %.1f t" % (zfw / 1000.0)),
            ("설계 임무 총연료", "%.2f" % (total / 1000.0), "t", "예비 2.5 t + 활주·상승 1.2 t 포함"),
            ("좌석·km 연료", "%.1f" % gsk, "g", "%.1f L/100 seat-km" % (gsk / 0.8 / 10.0)),
            ("좌석·km CO2", "%.0f" % (gsk * 3.16), "g", "연료 1 kg당 CO2 3.16 kg"),
            ("최대 탑재 항속거리", "%.0f" % rfull["range_km"], "km", "탑재 20.5 t, 연료 15.5 t"),
            ("최대 항속거리(페리)", "%.0f" % rmax["range_km"], "km", "연료 21 t, 탑재 0 kg"),
            ("탑재 15 t 항속거리", "%.0f" % r15["range_km"], "km", "연료 21 t, 약 158석"),
        ]
        for r in rows:
            wr.writerow(r)

    # ---------------- CSV 2 ----------------
    with open(os.path.join(HERE, "design_airliner_sweep.csv"), "w", newline="", encoding="utf-8") as fp:
        wr = csv.writer(fp)
        wr.writerow(["group", "key", "mach", "m_dd", "cl", "cd", "cd_wave", "ld", "drag_N",
                     "v_ms", "fuel_flow_kgh", "range_km", "payload_t", "fuel_t", "w0_t", "w1_t",
                     "stage_km", "trip_t", "total_t", "g_per_seat_km", "l_per_100_skm",
                     "co2_g_per_seat_km", "sweep_deg", "tc", "md_super", "md_conv", "tsfc_lbh"])
        for r in ms:
            wr.writerow(["mach", r["wing"], round(r["mach"], 3), round(r["mdd"], 3), round(r["cl"], 4),
                         round(r["cd"], 5), round(r["cd_wave"], 6), round(r["ld"], 2),
                         round(r["drag"], 0), round(r["v"], 1), round(r["ff"], 0),
                         round(r["range_km"], 1), "", "", "", "", "", "", "", "", "", "", "", "", "", "", ""])
        for r in pr:
            wr.writerow(["payload", "range", "", "", round(r["cl"], 4), round(r["cd"], 5), "", round(r["ld"], 2),
                         "", "", "", round(r["range_km"], 1), round(r["payload"] / 1000.0, 1),
                         round(r["fuel"] / 1000.0, 1), round(r["w0"] / 1000.0, 1),
                         round(r["w1"] / 1000.0, 1), "", "", "", "", "", "", "", "", "", "", ""])
        for r in ss:
            wr.writerow(["stage", "pax180", "", "", "", "", "", "", "", "", "", "",
                         "", "", "", "", r["stage"], round(r["trip_t"], 2), round(r["total_t"], 2),
                         round(r["g_per_seat_km"], 2), round(r["l_per_100_skm"], 2),
                         round(r["co2_g_per_seat_km"], 1), "", "", "", "", ""])
        for r in tc_sweep():
            wr.writerow(["tc", "md_dd", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "",
                         "", "", "", r["sweep"], r["tc"], round(r["mdd_super"], 3),
                         round(r["mdd_conv"], 3), ""])
        for r in eng_rows:
            wr.writerow(["engine", r["name"], round(M_CRUISE, 3), round(M_DD, 3), "", "", "", round(r["ld"], 2),
                         "", "", round(r["ff"], 0), round(r["range_km"], 1), "", "", "", "", "", "", "",
                         "", "", "", "", "", "", "", round(r["tsfc"], 2)])
    print("CSV 작성: design_airliner.csv, design_airliner_sweep.csv")


if __name__ == "__main__":
    main()
