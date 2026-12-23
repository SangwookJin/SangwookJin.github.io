#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_small_launcher.py — 17편 9장 「소형 우주발사체 설계」 계산 스크립트
========================================================================

지구 저궤도(LEO 500 km)에 400 kg(300~500 kg)을 올리는 2단 액체 발사체를 설계한다.
표준 라이브러리만 쓴다.  python3 design_small_launcher.py

계산하는 것
-----------
1) 임무 속도와 Δv 예산
   · 원궤도 속도 v_orb = √(μ/(R_E + h)),  μ 3.986004418e14, R_E 6,371 km
   · 상승 궤적 어림: 고도 h, 속도 v, 질량 m을 비행경로각 γ(t) 일정 계획으로 적분
         dv/dt = T/m − ½ρv²C_D A/m − g(h) sinγ,  dh/dt = v sinγ,  dm/dt = −T/(I_sp g₀)
     (처음 8 s 수직, 이어 15°까지 선형 기울기, 2단에서는 0°까지)
   · 중력 손실 = ∫ g sinγ dt,  항력 손실 = ∫ D/m dt  (C_D 0.4, 단면적 1.13 m²)
   · 조향·원궤도 진입 여유 0.25 km/s → 총 Δv = v_orb + 중력 + 항력 + 조향
2) 2단 질량 배분 — 치올콥스키 방정식
        Δv_k = I_sp,k g₀ ln(m₀,k/m_f,k),  구조계수 ε_k = m_구조/(m_구조+m_추진제)
   꼬리 단(2단)부터
        m₀,2 = m_탑재 + p₂/(1−ε₂),  m_f,2 = m_탑재 + ε₂ p₂/(1−ε₂)
   의 질량비 R₂ = exp(Δv₂/(I_sp,2 g₀))로 p₂를 풀고, 1단도 같은 식으로 p₁을 푼다.
   총 Δv를 주고 Δv₁ 분할비를 바꿔 가며 GLOW(총이륙질량)를 최소로 하는 최적 배분을 찾는다.
3) 추진제 비교 — LOX/RP-1(진공 I_sp 320 s·1단 평균 260 s, ε 0.085·0.075)과
   LOX/LCH4(진공 350 s·1단 300 s, ε 0.090·0.080).  메탄은 비추력이 높지만
   밀도(423 vs 790 kg/m³)가 낮아 탱크 구조계수가 조금 커진다고 가정한다.
4) 이륙추력비 T/W 1.25~1.4 — 이륙 추력 T = (T/W) m₀ g₀, 1단 연소시간·중력손실·
   최대 동압의 변화를 본다. 2단 초기 가속도는 1.0 g 가정.
5) 페이로드 분율 = m_탑재/GLOW, 탑재 300~500 kg 스윕, 구조계수·비추력 민감도.

한계: 2차원 궤적·유도(폐루프)·대기 모델·엔진 사이클 손실·페어링 분리·3단 옵션은
      단순화했다. 실제 발사체는 비행 프로그램에 따라 손실이 달라진다.

출력 CSV (이 스크립트와 같은 폴더)
  · design_small_launcher.csv        — 설계 한 묶음(item/value/unit/note)
  · design_small_launcher_sweep.csv  — group: split / payload / tw / eps / isp / prop
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
G0 = 9.80665
MU_E = 3.986004418e14
R_E = 6371000.0

H_ORBIT = 500e3
PAYLOAD = 400.0
DV_TOTAL = 9.30e3          # m/s — 아래 궤적 모델과 어림으로 정한 설계 총 Δv

PROPS = {
    "RP1": dict(name="LOX/RP-1", isp1=260.0, isp2=320.0, eps1=0.085, eps2=0.075,
                rho_fuel=790.0, rho_ox=1141.0, of=2.56),
    "CH4": dict(name="LOX/LCH4", isp1=300.0, isp2=350.0, eps1=0.090, eps2=0.080,
                rho_fuel=423.0, rho_ox=1141.0, of=3.60),
}

TW_DESIGN = 1.30
T2W = 1.00                 # 2단 초기 추력/중량
D_CONST = dict(CD=0.40, DIAM=1.2)
A_REF = math.pi * (D_CONST["DIAM"] / 2.0) ** 2


def isa(h):
    """0~86 km 표준대기 어림 — T, p, ρ, 소리 속도."""
    if h < 0.0:
        h = 0.0
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    elif h <= 20000.0:
        T = 216.65
        p = 22632.0 * math.exp(-G0 * (h - 11000.0) / (287.05 * T))
    elif h <= 32000.0:
        T = 216.65 + 0.001 * (h - 20000.0)
        p = 5474.9 * (T / 216.65) ** (-G0 / (0.001 * 287.05))
    elif h <= 47000.0:
        T = 228.65 + 0.0028 * (h - 32000.0)
        p = 868.0 * (T / 228.65) ** (-G0 / (0.0028 * 287.05))
    else:
        T = 270.65
        p = 110.9 * math.exp(-G0 * (h - 47000.0) / (287.05 * T))
    rho = p / (287.05 * T)
    a = math.sqrt(1.4 * 287.05 * T)
    return T, p, rho, a


def orbital_speed(h):
    return math.sqrt(MU_E / (R_E + h))


def gravity(h):
    return G0 * (R_E / (R_E + h)) ** 2


# ---------------------------------------------------------------------------
# 2단 질량 배분 — 치올콥스키
# ---------------------------------------------------------------------------
def size_launcher(payload, dv_total, dv1, prop_key, eps_scale=1.0, isp_add=0.0):
    """주어진 Δv₁ 분할로 2단 질량을 푼다. 반환: p1, p2, s1, s2, GLOW 등."""
    pr = PROPS[prop_key]
    isp1 = pr["isp1"] + isp_add
    isp2 = pr["isp2"] + isp_add
    e1 = pr["eps1"] * eps_scale
    e2 = pr["eps2"] * eps_scale
    dv2 = dv_total - dv1
    R2 = math.exp(dv2 / (isp2 * G0))
    # 2단: (m_pay + p2/(1−e2)) / (m_pay + e2 p2/(1−e2)) = R2
    #  → p2/(1−e2) · (1 − e2 R2) = m_pay (R2 − 1)
    denom2 = 1.0 - e2 * R2
    if denom2 <= 0.0:
        return None
    x2 = payload * (R2 - 1.0) / denom2          # p2/(1−e2)
    p2 = x2 * (1.0 - e2)
    s2 = x2 * e2
    m02 = payload + p2 + s2
    R1 = math.exp(dv1 / (isp1 * G0))
    # 1단: (m02 + p1/(1−e1)) / (m02 + e1 p1/(1−e1)) = R1
    denom1 = 1.0 - e1 * R1
    if denom1 <= 0.0:
        return None
    x1 = m02 * (R1 - 1.0) / denom1
    p1 = x1 * (1.0 - e1)
    s1 = x1 * e1
    m01 = m02 + p1 + s1
    return dict(payload=payload, dv1=dv1, dv2=dv2, isp1=isp1, isp2=isp2,
                e1=e1, e2=e2, R1=R1, R2=R2, p1=p1, p2=p2, s1=s1, s2=s2,
                m02=m02, mf2=payload + s2, glow=m01,
                payload_frac=payload / m01, prop_frac=(p1 + p2) / m01)


def optimize_split(payload, dv_total, prop_key, eps_scale=1.0, isp_add=0.0):
    """Δv₁을 1.5~5.0 km/s에서 훑어 GLOW 최소(같은 조건이면 탑재 최대) 배분."""
    best = None
    for i in range(200):
        dv1 = 1500.0 + (5000.0 - 1500.0) * i / 199.0
        r = size_launcher(payload, dv_total, dv1, prop_key, eps_scale, isp_add)
        if r and (best is None or r["glow"] < best["glow"]):
            best = r
    return best


# ---------------------------------------------------------------------------
# 상승 궤적 어림 — 중력·항력 손실
# ---------------------------------------------------------------------------
def ascent_sim(design, tw=TW_DESIGN, t2w=T2W):
    """1차원(속도·고도·질량) 상승 적분 — 비행경로각 계획 γ(t)를 따라간다."""
    g0 = G0
    glow = design["glow"]
    p1, p2 = design["p1"], design["p2"]
    s1, s2 = design["s1"], design["s2"]
    payload = design["payload"]
    isp1, isp2 = design["isp1"], design["isp2"]

    T1 = tw * glow * g0
    mdot1 = T1 / (isp1 * g0)
    t1 = p1 / mdot1
    m02 = glow - p1 - s1          # 1단 분리(구조 버림) 직후 질량
    T2 = t2w * m02 * g0
    mdot2 = T2 / (isp2 * g0)
    t2 = p2 / mdot2

    def gamma_of(t):
        if t < 8.0:
            return math.radians(90.0)
        if t < t1:
            frac = (t - 8.0) / max(1e-6, (t1 - 8.0))
            return math.radians(90.0 + (15.0 - 90.0) * min(1.0, frac))
        # 2단
        tau = t - t1
        return math.radians(15.0 * max(0.0, 1.0 - tau / 120.0))

    dt = 0.25
    t = 0.0
    v = 0.0
    h = 0.0
    m = glow
    grav_loss = 0.0
    drag_loss = 0.0
    dv_ideal = 0.0
    qmax = 0.0
    stage = 1
    props = p1
    gams = []
    while t < t1 + t2 + 1.0:
        if stage == 1:
            T, mdot = T1, mdot1
            if t >= t1:
                stage = 2
                m = glow - p1 - s1
                t = t1
                props = p2
                continue
        else:
            if t - t1 >= t2:
                break
            T, mdot = T2, mdot2
        g = gravity(h)
        gam = gamma_of(t)
        rho = isa(h)[2]
        D = 0.5 * rho * v * v * D_CONST["CD"] * A_REF
        q = 0.5 * rho * v * v
        qmax = max(qmax, q)
        a_th = T / m
        # 서브스텝
        v += (a_th - D / m - g * math.sin(gam)) * dt
        h += v * math.sin(gam) * dt
        m -= mdot * dt
        grav_loss += g * math.sin(gam) * dt
        drag_loss += (D / m) * dt
        dv_ideal += a_th * dt
        t += dt
        gams.append(gam)
        if h < 0.0:
            h = 0.0
    return dict(t1=t1, t2=t2, t_total=t + dt, v_end=v, h_end=h,
                grav_loss=grav_loss, drag_loss=drag_loss, dv_ideal=dv_ideal,
                qmax=qmax, gamma_end=math.degrees(gamma_of(t)))


def hohmann_overhead(h_burn, h_target):
    """연소 종료 고도 h_burn에서 목표 원궤도 h_target으로 가는 호만 전이의 Δv 합."""
    r1 = R_E + h_burn
    r2 = R_E + h_target
    vc1 = math.sqrt(MU_E / r1)
    vc2 = math.sqrt(MU_E / r2)
    a = 0.5 * (r1 + r2)
    vp = math.sqrt(MU_E * (2.0 / r1 - 1.0 / a))
    va = math.sqrt(MU_E * (2.0 / r2 - 1.0 / a))
    return vp - vc1, vc2 - va, vp, vc1, vc2


def dv_budget(design, prop_key, sim):
    """총 Δv 예산 — 원궤도 속도 + 중력·항력 손실 + 조향·원궤도 진입 여유."""
    v_orb = orbital_speed(H_ORBIT)
    dvinj, dvcirc, vp, vc1, vc2 = hohmann_overhead(sim["h_end"], H_ORBIT)
    steer = 250.0
    total = v_orb + sim["grav_loss"] + sim["drag_loss"] + steer
    return dict(v_orb=v_orb, grav=sim["grav_loss"], drag=sim["drag_loss"],
                steer=steer, total=total, hohmann_sum=dvinj + dvcirc,
                hohmann_inj=dvinj, hohmann_circ=dvcirc, vp_transfer=vp,
                vc_burn=vc1)


def main():
    # 1) 기준 설계 (RP-1, 400 kg, Δv 9.30 km/s) — Δv 분할 최적화
    base = optimize_split(PAYLOAD, DV_TOTAL, "RP1")
    ch4 = optimize_split(PAYLOAD, DV_TOTAL, "CH4")
    sim = ascent_sim(base, TW_DESIGN, T2W)
    budget = dv_budget(base, "RP1", sim)

    # T/W 스윕 — 같은 질량으로 추력만 바꿀 때의 연소시간·중력손실
    tw_rows = []
    for i in range(8):
        tw = 1.15 + 0.05 * i
        s = ascent_sim(base, tw, T2W)
        tw_rows.append((round(tw, 2), s["t1"] if "t1" in s else 0, s["grav_loss"], s["drag_loss"],
                        s["v_end"], s["h_end"], s["qmax"]))

    # 페이로드 스윕
    payload_rows = []
    for pl in range(250, 601, 50):
        r1 = optimize_split(float(pl), DV_TOTAL, "RP1")
        r2 = optimize_split(float(pl), DV_TOTAL, "CH4")
        payload_rows.append((pl, r1, r2))

    # Δv 분할 스윕
    split_rows = []
    for i in range(21):
        dv1 = 2200.0 + 120.0 * i
        r1 = size_launcher(PAYLOAD, DV_TOTAL, dv1, "RP1")
        r2 = size_launcher(PAYLOAD, DV_TOTAL, dv1, "CH4")
        split_rows.append((dv1, r1, r2))

    # 구조계수·비추력 민감도 (CH4 기준, Δv 9.30)
    eps_rows = []
    for i in range(9):
        sc = 0.7 + 0.1 * i
        r = optimize_split(PAYLOAD, DV_TOTAL, "CH4", eps_scale=sc)
        eps_rows.append((round(sc, 2), r))
    isp_rows = []
    for i in range(9):
        add = -20.0 + 5.0 * i
        r = optimize_split(PAYLOAD, DV_TOTAL, "CH4", isp_add=add)
        isp_rows.append((add, r))

    # ---------- 설계표 ----------
    rows = []

    def add(item, val, unit="", note=""):
        rows.append((item, val, unit, note))

    add("mission_payload", PAYLOAD, "kg", "설계 탑재하중 (LEO 500 km)")
    add("mission_orbit_km", H_ORBIT / 1000.0, "km", "목표 원궤도 고도")
    add("v_orbital", round(budget["v_orb"], 1), "m/s", "500 km 원궤도 속도")
    add("dv_gravity_loss", round(budget["grav"], 0), "m/s", "상승 궤적 적분 중력 손실")
    add("dv_drag_loss", round(budget["drag"], 0), "m/s", "항력 손실 (C_D 0.4, A 1.13 m²)")
    add("dv_steering", round(budget["steer"], 0), "m/s", "조향·원궤도 진입 여유 (500 km 호만 합 %.0f m/s)" % budget["hohmann_sum"])
    add("dv_budget_sum", round(budget["total"], 0), "m/s", "v_orb + 중력 + 항력 + 조향 여유")
    add("dv_total_design", DV_TOTAL, "m/s", "설계 총 Δv (예산 합 + %.0f m/s 여유)" % (DV_TOTAL - budget["total"]))
    add("hohmann_injection", round(budget["hohmann_inj"], 0), "m/s", "연소 종료 고도 %.0f km → 500 km 전이 근지점 Δv" % (sim["h_end"] / 1000.0))
    add("hohmann_circularize", round(budget["hohmann_circ"], 0), "m/s", "원지점 500 km 원궤도 진입 Δv")
    add("hohmann_vp", round(budget["vp_transfer"], 0), "m/s", "500 km 전이 궤도 근지점 속도")
    add("vc_burn_alt", round(budget["vc_burn"], 0), "m/s", "연소 종료 고도 원궤도 속도")
    add("dv1_opt_RP1", round(base["dv1"], 0), "m/s", "최적 1단 Δv (RP-1)")
    add("dv2_opt_RP1", round(base["dv2"], 0), "m/s", "최적 2단 Δv (RP-1)")
    add("dv1_opt_CH4", round(ch4["dv1"], 0), "m/s", "최적 1단 Δv (CH4)")
    add("dv2_opt_CH4", round(ch4["dv2"], 0), "m/s", "최적 2단 Δv (CH4)")

    for key, d in (("RP1", base), ("CH4", ch4)):
        add("%s_glow" % key, round(d["glow"], 0), "kg", "총이륙질량")
        add("%s_payload_frac" % key, round(d["payload_frac"] * 100.0, 2), "%", "페이로드 분율")
        add("%s_prop_frac" % key, round(d["prop_frac"] * 100.0, 1), "%", "추진제 분율")
        add("%s_p1" % key, round(d["p1"], 0), "kg", "1단 추진제")
        add("%s_s1" % key, round(d["s1"], 0), "kg", "1단 구조")
        add("%s_p2" % key, round(d["p2"], 0), "kg", "2단 추진제")
        add("%s_s2" % key, round(d["s2"], 0), "kg", "2단 구조")
        add("%s_m02" % key, round(d["m02"], 0), "kg", "2단 시작 질량 (1단 분리 직후)")
        add("%s_R1" % key, round(d["R1"], 2), "-", "1단 질량비")
        add("%s_R2" % key, round(d["R2"], 2), "-", "2단 질량비")

    add("tw_liftoff_design", TW_DESIGN, "-", "이륙 추력/중량비")
    add("thrust_liftoff_RP1_kN", round(TW_DESIGN * base["glow"] * G0 / 1000.0, 0), "kN", "이륙 추력 (RP-1 설계)")
    add("thrust_liftoff_CH4_kN", round(TW_DESIGN * ch4["glow"] * G0 / 1000.0, 0), "kN", "이륙 추력 (CH4 설계)")
    add("burn_time_1_s", round(sim["t1"], 1), "s", "1단 연소시간 (RP-1, T/W 1.30)")
    add("burn_time_2_s", round(sim["t2"], 1), "s", "2단 연소시간")
    add("sim_gravity_loss", round(sim["grav_loss"], 0), "m/s", "궤적 적분 중력 손실 (기준)")
    add("sim_drag_loss", round(sim["drag_loss"], 0), "m/s", "궤적 적분 항력 손실 (기준)")
    add("sim_qmax_kPa", round(sim["qmax"] / 1000.0, 1), "kPa", "최대 동압")
    add("sim_v_end", round(sim["v_end"], 0), "m/s", "2단 연소 종료 속도 (계획 궤적)")
    add("sim_h_end_km", round(sim["h_end"] / 1000.0, 1), "km", "2단 연소 종료 고도 (계획 궤적)")

    # 탱크 체적 어림 (연료/산화제 밀도·혼합비)
    for key, d in (("RP1", base), ("CH4", ch4)):
        pr = PROPS[key]
        rho_f, rho_ox, of = pr["rho_fuel"], pr["rho_ox"], pr["of"]
        wf = 1.0 / (1.0 + of)
        for st, p in (("1", d["p1"]), ("2", d["p2"])):
            vf = p * wf / rho_f
            vox = p * (1.0 - wf) / rho_ox
            add("%s_stage%s_tank_m3" % (key, st), round(vf + vox, 2), "m3",
                "연료 %.2f + 산화제 %.2f m³ (O/F %.1f)" % (vf, vox, of))

    with open(os.path.join(HERE, "design_small_launcher.csv"), "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["item", "value", "unit", "note"])
        for r in rows:
            w.writerow(r)

    # ---------- 스윕 ----------
    with open(os.path.join(HERE, "design_small_launcher_sweep.csv"), "w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["group", "series", "x", "v1", "v2", "v3", "v4", "note"])

        for dv1, r1, r2 in split_rows:
            w.writerow(["split", "RP1", round(dv1, 0), round(r1["glow"], 0),
                        round(r1["payload_frac"] * 100.0, 3), round(r1["p1"], 0),
                        round(r1["p2"], 0), "Δv1 m/s, GLOW kg, 탑재 % , p1, p2"])
            w.writerow(["split", "CH4", round(dv1, 0), round(r2["glow"], 0),
                        round(r2["payload_frac"] * 100.0, 3), round(r2["p1"], 0),
                        round(r2["p2"], 0), "CH4"])

        for pl, r1, r2 in payload_rows:
            w.writerow(["payload", "RP1", pl, round(r1["glow"], 0),
                        round(r1["payload_frac"] * 100.0, 2), round(r1["dv1"], 0), "",
                        "탑재 kg, GLOW kg, 분율 %, 최적 Δv1"])
            w.writerow(["payload", "CH4", pl, round(r2["glow"], 0),
                        round(r2["payload_frac"] * 100.0, 2), round(r2["dv1"], 0), "", "CH4"])

        for tw, bt1, gl, dl, ve, he, qm in tw_rows:
            w.writerow(["tw", "RP1", tw, round(bt1, 1), round(gl, 0), round(dl, 0),
                        round(qm / 1000.0, 1), "T/W, 1단 연소시간 s, 중력손실 m/s, 항력손실 m/s, 최대동압 kPa"])

        for sc, r in eps_rows:
            w.writerow(["eps", "CH4", sc, round(r["glow"], 0),
                        round(r["payload_frac"] * 100.0, 2), round(r["dv1"], 0), "", "구조계수 배율, GLOW, 탑재 %"])

        for addv, r in isp_rows:
            w.writerow(["isp", "CH4", addv, round(r["glow"], 0),
                        round(r["payload_frac"] * 100.0, 2), round(r["dv1"], 0), "", "Isp 가감 s, GLOW, 탑재 %"])

    print("CSV 작성: design_small_launcher.csv, design_small_launcher_sweep.csv")
    print("원궤도 속도 %.1f m/s, 중력 %.0f, 항력 %.0f, 조향 %.0f → 예산 합 %.0f m/s (설계 %.0f)" %
          (budget["v_orb"], budget["grav"], budget["drag"], budget["steer"], budget["total"], DV_TOTAL))
    for key, d in (("RP1", base), ("CH4", ch4)):
        print("%s: Δv1 %.0f / Δv2 %.0f m/s, R1 %.2f R2 %.2f, p1 %.0f s1 %.0f p2 %.0f s2 %.0f, "
              "GLOW %.0f kg, 탑재 %.2f %%, 추진제 %.1f %%" %
              (key, d["dv1"], d["dv2"], d["R1"], d["R2"], d["p1"], d["s1"], d["p2"], d["s2"],
               d["glow"], d["payload_frac"] * 100, d["prop_frac"] * 100))
    print("기준 궤적: 1단 %.1f s, 2단 %.1f s, 중력 %.0f m/s, 항력 %.0f m/s, qmax %.1f kPa, "
          "v_end %.0f m/s, h_end %.1f km" %
          (sim["t1"], sim["t2"], sim["grav_loss"], sim["drag_loss"], sim["qmax"] / 1000.0,
           sim["v_end"], sim["h_end"] / 1000.0))
    print("이륙 추력: RP-1 %.0f kN, CH4 %.0f kN" %
          (TW_DESIGN * base["glow"] * G0 / 1000.0, TW_DESIGN * ch4["glow"] * G0 / 1000.0))
    for tw, bt1, gl, dl, ve, he, qm in tw_rows:
        print("  T/W %.2f: 1단 %.1f s, 중력 %.0f m/s, qmax %.1f kPa, v_end %.0f, h_end %.0f km" %
              (tw, bt1, gl, qm / 1000.0, ve, he / 1000.0))


if __name__ == "__main__":
    main()
