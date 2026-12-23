#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_multirotor.py — 17편 3장 「멀티로터 드론」 계산 스크립트
================================================================

제자리 비행(호버)하는 쿼드로터 한 대를 모멘텀 이론으로 설계한다.
표준 라이브러리만 쓴다.  python3 design_multirotor.py

계산하는 것
-----------
1) 모멘텀 이론 (로터 1개):
       T = 2 ρ A v_i²  →  유도 속도 v_i = √(T/(2 ρ A)),  A = π D²/4
       이상 유도 동력  P_i = T v_i = T^{3/2} / √(2 ρ A)
   n 개 로터 전체:  P_i,total = n·(W/n)^{3/2}/√(2 ρ A)
   실제 전기 동력  P = P_i,total / FM + P_av
   FM(성능지수, figure of merit) = 이상 유도동력 ÷ 실제 프로펠러 축동력
   (작은 멀티로터 프로펠러·모터·ESC를 함께 넣은 유효값은 0.45~0.55)
2) 디스크 하중  DL = T/A = W/(n A) [N/m²]
3) 최대 추력과 추력/중량비 TWR:
       n_max = KV · V_bat · 0.65 / 60 [rev/s]
       T_max,rotor = C_T0 ρ n_max² D⁴,   TWR = n·T_max,rotor / W
   프로펠러 계수(2장과 같은 간이 지도):
       C_T0 = 0.065 + 0.055 (P/D),  C_P0 = 0.030 + 0.040 (P/D),
       J0 = 1.10 (P/D) + 0.15
4) 호버 회전수: T_rotor = C_T(J≈0)·ρ·n²·D⁴ → n = √(T/(C_T0 ρ D⁴))
5) 배터리 무게 역설:
       E_usable = e_spec · usable · m_b,   t = E_usable / P(m0 + m_b)
       P ∝ (m0 + m_b)^{3/2}  →  t ∝ m_b/(m0+m_b)^{3/2}
       → m_b = 2 m0 (전체 질량의 2/3)에서 최대, 그 뒤에는 배터리를 더해도 줄어든다.
6) 스윕: 프로펠러 직경 5~22 in × 질량 3종 / 배터리 질량비 0~0.85 /
        직경–KV 매칭(4S) / 탑재하중 0~500 g

공기: 15 °C 해면 ρ = 1.225 kg/m³.
한계: 모멘텀 이론은 이상 유도동력만 준다. 블레이드 프로파일 항력·실속·상호
      간섭·바람은 FM 으로 뭉쳐 넣었다. 수평 비행(hover 보다 필요동력↑)은
      다루지 않고 제자리 비행 기준만 계산한다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_multirotor.csv        — 설계 한 묶음(대표점·질량·동력·시간)
  · design_multirotor_sweep.csv  — group: diameter / battery / match / payload
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G = 9.80665
RHO = 1.225

# ---------------------------------------------------------------------------
# 설계값 — 촬영용 쿼드로터 한 대
# ---------------------------------------------------------------------------
N_ROTOR = 4
D_IN = 10.0            # in
PITCH_IN = 4.5         # in
KV = 920               # rpm/V
V_BAT = 14.8           # V, 4S LiPo (3.7 V × 4)
FM = 0.50              # 프로펠러×모터×ESC 유효 성능지수
P_AVIONICS = 5.0       # W, 비행제어·영상송신·짐벌

M_AIRFRAME = 0.67      # kg — 기체 0.42 + 모터·ESC 4×32 g + 프로펠러 4×10 g + 짐벌·카메라 0.20 + 배선
M_BATTERY = 0.48       # kg — 4S 5000 mAh (74 Wh, 154 Wh/kg)
E_SPEC_BAT = 154.0     # Wh/kg (팩 기준)
USABLE = 0.80


def ct0_cp0(pitch_in, d_in):
    p_over_d = pitch_in / d_in
    return 0.065 + 0.055 * p_over_d, 0.030 + 0.040 * p_over_d


def hover(mass, d_in=D_IN, pitch_in=PITCH_IN, n=N_ROTOR, fm=FM, p_av=P_AVIONICS):
    """제자리 비행: 로터당 추력, 디스크 하중, 유도 속도, 이상·실제 동력."""
    W = mass * G
    T = W / n
    A = math.pi * (d_in * 0.0254) ** 2 / 4.0
    dl = T / A
    vi = math.sqrt(T / (2 * RHO * A))
    p_i = n * T * vi
    p_elec = p_i / fm + p_av
    ct0, cp0 = ct0_cp0(pitch_in, d_in)
    n_rev = math.sqrt(T / (ct0 * RHO * (d_in * 0.0254) ** 4))
    return dict(W=W, T=T, A=A, dl=dl, vi=vi, p_i=p_i, p_elec=p_elec,
                fm=fm, rpm=n_rev * 60.0, ct0=ct0, cp0=cp0)


def tmax(d_in, pitch_in, kv, v_bat=V_BAT, n=N_ROTOR):
    """풀스로틀 정지 최대 추력(로터 1개, 전체)과 TWR."""
    ct0, cp0 = ct0_cp0(pitch_in, d_in)
    n_max = kv * v_bat * 0.65 / 60.0
    t1 = ct0 * RHO * n_max ** 2 * (d_in * 0.0254) ** 4
    return t1, n * t1, n_max * 60.0


def endurance(mass_total, m_bat, d_in=D_IN, pitch_in=PITCH_IN):
    e_wh = E_SPEC_BAT * m_bat
    h = hover(mass_total, d_in, pitch_in)
    t_h = e_wh * USABLE / h["p_elec"]
    return t_h * 60.0, e_wh * USABLE, h


def battery_sweep(d_in=D_IN, pitch_in=PITCH_IN):
    rows = []
    for i in range(0, 86):
        f = i / 100.0            # 배터리 질량비 (전체 질량 대비)
        # 전체 질량 m 에서 배터리 = f·m  →  m = m0/(1−f)
        m = M_AIRFRAME / (1 - f)
        m_b = f * m
        t_min, e_wh, h = endurance(m, m_b, d_in, pitch_in)
        rows.append(dict(f=f, mass=m, m_bat=m_b, dl=h["dl"], vi=h["vi"],
                         p_i=h["p_i"], p_elec=h["p_elec"], t_min=t_min, e_wh=e_wh))
    return rows


def diameter_sweep():
    rows = []
    for m in (0.60, 1.15, 2.00):
        for d10 in range(50, 226, 5):
            d = d10 / 10.0
            h = hover(m, d_in=d)
            rows.append(dict(mass=m, d_in=d, dl=h["dl"], vi=h["vi"],
                             p_i=h["p_i"], p_elec=h["p_elec"], p_per_n=h["p_elec"] / (m * G)))
    return rows


def match_sweep():
    """4S 에서 직경별 호버 회전수와 KV 별 풀스로틀 회전수."""
    m = M_AIRFRAME + M_BATTERY
    rows = []
    for d10 in range(50, 176, 10):
        d = d10 / 10.0
        pitch = 0.45 * d
        h = hover(m, d_in=d, pitch_in=pitch)
        r = dict(d_in=d, pitch_in=pitch, rpm_hover=h["rpm"], dl=h["dl"], p_elec=h["p_elec"])
        for kv in (700, 920, 1200):
            t1, tt, rpm_max = tmax(d, pitch, kv)
            r["rpm_max_%d" % kv] = rpm_max
            r["tmax_%d" % kv] = t1
            r["twr_%d" % kv] = tt / (m * G)
        rows.append(r)
    return rows


def payload_sweep():
    rows = []
    for p_g in range(0, 501, 25):
        m = M_AIRFRAME + M_BATTERY + p_g / 1000.0
        t_min, e_wh, h = endurance(m, M_BATTERY)
        t1, tt, rpm_max = tmax(D_IN, PITCH_IN, KV)
        rows.append(dict(payload=p_g, mass=m, p_elec=h["p_elec"], t_min=t_min,
                         twr=tt / (m * G), dl=h["dl"]))
    return rows


def main():
    mass = M_AIRFRAME + M_BATTERY
    h = hover(mass)
    t1, tt, rpm_max = tmax(D_IN, PITCH_IN, KV)
    t_min, e_wh, _ = endurance(mass, M_BATTERY)
    print("=" * 100)
    print("촬영용 쿼드로터 — %.2f kg, %d× %g in × %g in 프로펠러, %d KV, 4S %.1f V, FM %.2f"
          % (mass, N_ROTOR, D_IN, PITCH_IN, KV, V_BAT, FM))
    print("=" * 100)
    print("로터당 추력 %.2f N, 날개(디스크) 면적 %.4f m², 디스크 하중 %.1f N/m², 유도 속도 %.2f m/s"
          % (h["T"], h["A"], h["dl"], h["vi"]))
    print("이상 유도동력 %.1f W → 실제 전기동력 %.1f W (FM %.2f) + 탑재 %.0f W = %.1f W"
          % (h["p_i"], h["p_i"] / FM, FM, P_AVIONICS, h["p_elec"]))
    print("호버 회전수 %.0f rpm, 소비전력/무게 %.2f W/N (%.1f g/W)"
          % (h["rpm"], h["p_elec"] / (mass * G), 1000.0 / h["p_elec"]))
    print("풀스로틀 최대 추력: 로터당 %.2f N, 전체 %.1f N, TWR %.2f (회전수 %.0f rpm)"
          % (t1, tt, tt / (mass * G), rpm_max))
    print("배터리 4S %d mAh = %.1f Wh, 사용 가능 %.1f Wh → 호버 시간 %.1f 분"
          % (round(E_SPEC_BAT * M_BATTERY / V_BAT * 1000), E_SPEC_BAT * M_BATTERY, e_wh, t_min))
    print()

    bs = battery_sweep()
    best = max(bs, key=lambda r: r["t_min"])
    print("배터리 질량비 스윕 (기체 고정 %.0f g): 최대 호버 시간 %.1f 분 at 질량비 %.2f (배터리 %.0f g, 전체 %.2f kg)"
          % (M_AIRFRAME * 1000, best["t_min"], best["f"], best["m_bat"] * 1000, best["mass"]))
    for f_ in (0.10, 0.20, 0.30, 0.42, 0.50, 0.60, 0.667, 0.70, 0.75, 0.80):
        r = min(bs, key=lambda x: abs(x["f"] - f_))
        print("  질량비 %.3f → 전체 %.2f kg (배터리 %.0f g), 동력 %.1f W, 호버 %.1f 분"
              % (r["f"], r["mass"], r["m_bat"] * 1000, r["p_elec"], r["t_min"]))
    print()

    ms = match_sweep()
    print("직경–KV 매칭 (4S, 호버 질량 %.2f kg)" % mass)
    print("%6s %7s %8s %8s %8s %8s %8s %8s" % ("D[in]", "DL", "호버rpm", "P_elec", "920KV TWR", "1200KV TWR", "700KV rpm", "920/1200 rpm"))
    for r in ms:
        if r["d_in"] in (5, 6, 7, 8, 9, 10, 11, 12, 13, 15):
            print("%6.1f %7.1f %8.0f %8.1f %8.2f %8.2f %8.0f %8.0f / %.0f"
                  % (r["d_in"], r["dl"], r["rpm_hover"], r["p_elec"], r["twr_920"], r["twr_1200"],
                     r["rpm_max_700"], r["rpm_max_920"], r["rpm_max_1200"]))
    print()

    print("탑재하중 스윕 (배터리 %.0f g 고정)" % (M_BATTERY * 1000))
    for r in payload_sweep():
        if r["payload"] in (0, 100, 200, 300, 400, 500):
            print("  +%3d g → 전체 %.2f kg, 동력 %.1f W, 호버 %.1f 분, TWR %.2f"
                  % (r["payload"], r["mass"], r["p_elec"], r["t_min"], r["twr"]))
    print()

    # -------- CSV 1 --------
    p1 = os.path.join(HERE, "design_multirotor.csv")
    with open(p1, "w", newline="", encoding="utf-8") as fp:
        w_ = csv.writer(fp)
        w_.writerow(["item", "value", "unit", "note"])
        rows = [
            ("전체 질량", round(mass, 3), "kg", "기체 %.3f + 배터리 %.3f" % (M_AIRFRAME, M_BATTERY)),
            ("로터 수", N_ROTOR, "개", "쿼드로터"),
            ("프로펠러", "%g×%g" % (D_IN, PITCH_IN), "in", "직경×피치"),
            ("디스크 하중", round(h["dl"], 1), "N/m²", "W/(n·A)"),
            ("유도 속도", round(h["vi"], 2), "m/s", "모멘텀 이론"),
            ("이상 유도동력", round(h["p_i"], 1), "W", "n·T·v_i"),
            ("실제 전기동력", round(h["p_elec"], 1), "W", "FM %.2f + 탑재 %.0f W" % (FM, P_AVIONICS)),
            ("호버 회전수", round(h["rpm"]), "rpm", "C_T0 기준"),
            ("호버 동력/무게", round(h["p_elec"] / (mass * G), 2), "W/N", "%.1f g/W" % (1000.0 / h["p_elec"])),
            ("최대 추력(로터당)", round(t1, 2), "N", "풀스로틀 정지"),
            ("최대 추력(전체)", round(tt, 1), "N", ""),
            ("TWR", round(tt / (mass * G), 2), "-", "최대 추력/무게"),
            ("풀스로틀 회전수", round(rpm_max), "rpm", "KV·V·0.65"),
            ("배터리 에너지", round(E_SPEC_BAT * M_BATTERY, 1), "Wh", "4S 5000 mAh, %.0f Wh/kg" % E_SPEC_BAT),
            ("사용 가능 에너지", round(e_wh, 1), "Wh", "80 %"),
            ("호버 시간", round(t_min, 1), "min", "제자리 비행 기준"),
            ("최대 호버 시간", round(best["t_min"], 1), "min", "질량비 %.2f" % best["f"]),
        ]
        for r in rows:
            w_.writerow(list(r))
    print("saved", p1)

    # -------- CSV 2 --------
    p2 = os.path.join(HERE, "design_multirotor_sweep.csv")
    with open(p2, "w", newline="", encoding="utf-8") as fp:
        w_ = csv.writer(fp)
        w_.writerow(["group", "key", "mass_kg", "d_in", "dl_Nm2", "vi_ms", "p_i_W",
                     "p_elec_W", "t_min", "f_battery", "m_bat_kg", "payload_g",
                     "rpm_hover", "rpm_max_700", "rpm_max_920", "rpm_max_1200",
                     "twr_920", "twr_1200"])
        for r in diameter_sweep():
            w_.writerow(["diameter", "%.2f kg" % r["mass"], r["mass"], r["d_in"],
                         round(r["dl"], 2), round(r["vi"], 3), round(r["p_i"], 2),
                         round(r["p_elec"], 2), "", "", "", "", "", "", "", "", "", ""])
        for r in bs:
            w_.writerow(["battery", "quad 10in", round(r["mass"], 3), D_IN,
                         round(r["dl"], 2), round(r["vi"], 3), round(r["p_i"], 2),
                         round(r["p_elec"], 2), round(r["t_min"], 2),
                         round(r["f"], 3), round(r["m_bat"], 4), "", "", "", "", "", "", ""])
        for r in ms:
            w_.writerow(["match", "4S %.0f kg" % mass, round(mass, 3), r["d_in"],
                         round(r["dl"], 2), "", "", round(r["p_elec"], 2), "",
                         "", "", "", round(r["rpm_hover"]), round(r["rpm_max_700"]),
                         round(r["rpm_max_920"]), round(r["rpm_max_1200"]),
                         round(r["twr_920"], 3), round(r["twr_1200"], 3)])
        for r in payload_sweep():
            w_.writerow(["payload", "10in 920KV", round(r["mass"], 3), D_IN,
                         round(r["dl"], 2), "", "", round(r["p_elec"], 2),
                         round(r["t_min"], 2), "", M_BATTERY, r["payload"],
                         "", "", "", "", round(r["twr"], 3), ""])
    print("saved", p2)


if __name__ == "__main__":
    main()
