#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""★ 챌린지 7장 — RC 터빈 압축기 임펠러 3소재(Al 7075-T6 · Ti-6Al-4V · Inconel 718) 비교.

표준 라이브러리만으로 계산한다. 실행하면 같은 폴더에 impeller_material_trade.csv를 쓴다.

======================================================================
1. 기준 계산점 (대표 250 N급 RC 터보제트 원심 압축기 임펠러 — 1차 계산)
   - 외경 D_tip 80 mm (R_tip 40 mm), 내경(보어) 20 mm (R_hub 10 mm)
   - 100,000 rpm  ->  omega = rpm * 2*pi/60 = 10,472 rad/s, U_tip = omega*R_tip = 418.9 m/s
   - 성층권 15 km (ISA) T_s = 216.65 K, gamma = 1.4  ->  T_t2 = T_s (1 + 0.2 M^2)
   - 압축비 PR 4.0, 등엔트로피 효율 eta_c 0.80
       T_t3 / T_t2 = PR ^ ((gamma-1)/(gamma*eta_c)) = 4 ^ (0.4/1.12) = 1.641
   - 압축기 출구 전온도 T_t3 = 1.641 * T_t2  (압축열 = 압축으로 더해진 온도)

2. 원심 응력 (회전 평판 원판, 가운데 구멍)
   sigma_theta,max = rho * omega^2 * (3+nu)/4 * [ R_tip^2 + ((1-nu)/(3+nu)) R_hub^2 ]
   nu = 0.33 (포아송비). 실제 테이퍼 허브·날개가 붙은 일체형 임펠러는
   허브 원심 응력이 평판의 약 0.62배 (테이퍼 허브 보정 taper_factor = 0.62, 1차 대표값).
   sigma_hub = 0.62 * sigma_flat

3. 소재 (상온 항복 Sy_RT, 고온 항복 Sy_hot, 연속 운용 한계 온도 T_limit)
   이름            rho[kg/m3]  Sy_RT[MPa]  T_exit[°C]  Sy_hot[MPa]  T_t2_lim[K]
   Al 7075-T6         2,810       503        180         260         435   (입구 연속 한계, 챌린지 5장)
   Ti-6Al-4V          4,430       880        400         580         540   (입구 일시 한계)
   Inconel 718        8,190     1,035        650         880         923   (입구 단기 한계)
   - T_exit : 임펠러 출구(압축열 포함) 온도로 본 연속 한계 (°C)
   - T_t2_lim : 압축기 입구 정체온도의 단기 한계 (K)

4. 안전율 · 마하 한계
   SF_RT  = Sy_RT  / sigma_hub
   SF_hot = Sy_hot / sigma_hub
   M(T_t2) = sqrt( (T_t2 / T_s - 1) / 0.2 )          (T_s = 216.65 K, 15 km)
   M_exit  = M( (T_exit + 273.15) / (T_t3/T_t2) )     (출구 온도 한계를 입구로 환산)
   M_short = M( T_t2_lim )                            (입구 단기 한계 그대로)

5. 회전수 한계 (테이퍼 보정 응력 = 항복강도가 되는 rpm)
   rpm_limit = rpm * sqrt( Sy / sigma_hub )   (응력은 omega^2, 즉 rpm^2 에 비례)
   SF 1.5 여유를 원하면 rpm_limit / sqrt(1.5) 로 환산한다.

6. 질량 · 관성 · 회전 에너지 (같은 형상, 두께 t_avg 12 mm 로 본 대표값)
   V = pi (R_tip^2 - R_hub^2) t_avg ,  m = rho V
   I = 0.5 m (R_tip^2 + R_hub^2) ,  E = 0.5 I omega^2  (회전 에너지 = 기동에 넣는 일)

7. 스윕
   - rpm 60,000 ~ 120,000 (2,000 간격) : 3소재 허브 응력 · SF_RT · SF_hot
   - 마하 0 ~ 4.2 (0.1 간격)         : T_t2 · T_t3(압축열) · 세 소재 한계 판정

숫자는 1차 계산(초안)이다. 실제 임펠러는 유한요소해석(FEA)과 초과회전 시험으로 확인한다.
"""
import math
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_CSV = os.path.join(HERE, "impeller_material_trade.csv")

# ------------------------------------------------------------------ 기준 조건
D_TIP = 0.080          # m
D_HUB = 0.020          # m
R_TIP = D_TIP / 2
R_HUB = D_HUB / 2
RPM = 100_000
NU = 0.33
TAPER = 0.62           # 테이퍼 허브 보정 (1차 대표값)
T_S = 216.65           # K, ISA 15 km 성층권
GAMMA = 1.4
PR = 4.0
ETA_C = 0.80
T_AVG = 0.012          # m, 대표 평균 두께 (질량·관성 추정용)

# ------------------------------------------------------------------ 소재
MATS = [
    # key            이름            rho     Sy_RT  T_exit_C  Sy_hot  T_t2_lim_K
    ("al7075_t6",   "Al 7075-T6",     2810,    503,     180,      260,    435),
    ("ti6al4v",     "Ti-6Al-4V",      4430,    880,     400,      580,    540),
    ("inconel718",  "Inconel 718",    8190,   1035,     650,      880,    923),
]

OMEGA = RPM * 2 * math.pi / 60.0
U_TIP = OMEGA * R_TIP
DISK_FACTOR = ((3 + NU) / 4.0) * (R_TIP ** 2 + ((1 - NU) / (3 + NU)) * R_HUB ** 2)
COMP_RATIO_T = PR ** ((GAMMA - 1) / (GAMMA * ETA_C))
VOLUME = math.pi * (R_TIP ** 2 - R_HUB ** 2) * T_AVG


def mach_from_Tt(Tt):
    return math.sqrt(max((Tt / T_S - 1.0) / 0.2, 0.0))


def Tt_from_mach(M):
    return T_S * (1.0 + 0.2 * M * M)


def compute_mat(rho, sy_rt, t_exit_c, sy_hot, t_lim_k):
    sig_flat = rho * OMEGA ** 2 * DISK_FACTOR / 1e6      # MPa
    sig_hub = sig_flat * TAPER
    sf_rt = sy_rt / sig_hub
    sf_hot = sy_hot / sig_hub
    rpm_yield_rt = RPM * math.sqrt(sy_rt / sig_hub)
    rpm_yield_hot = RPM * math.sqrt(sy_hot / sig_hub)
    rpm_sf15_rt = rpm_yield_rt / math.sqrt(1.5)
    rpm_sf15_hot = rpm_yield_hot / math.sqrt(1.5)
    T_t2_exit = (t_exit_c + 273.15) / COMP_RATIO_T
    m_exit = mach_from_Tt(T_t2_exit)
    m_short = mach_from_Tt(t_lim_k)
    T_t3_at_short_c = t_lim_k * COMP_RATIO_T - 273.15
    mass = rho * VOLUME
    inertia = 0.5 * mass * (R_TIP ** 2 + R_HUB ** 2)
    energy = 0.5 * inertia * OMEGA ** 2
    return dict(sig_flat=sig_flat, sig_hub=sig_hub, sf_rt=sf_rt, sf_hot=sf_hot,
                rpm_yield_rt=rpm_yield_rt, rpm_yield_hot=rpm_yield_hot,
                rpm_sf15_rt=rpm_sf15_rt, rpm_sf15_hot=rpm_sf15_hot,
                T_t2_exit=T_t2_exit, m_exit=m_exit, m_short=m_short,
                T_t3_at_short_c=T_t3_at_short_c, mass=mass, inertia=inertia, energy=energy)


def main():
    rows = []
    add = lambda *a: rows.append(a)

    # ============================================================ section: design
    add("design", "D_tip", "원심 임펠러 외경", D_TIP * 1000, "mm", "대표 250 N급 RC 터보")
    add("design", "D_hub", "보어(내경)", D_HUB * 1000, "mm", "가운데 구멍 지름")
    add("design", "rpm", "회전수", RPM, "rpm", "기준 계산점")
    add("design", "omega", "각속도", round(OMEGA, 1), "rad/s", "rpm x 2pi/60")
    add("design", "U_tip", "날끝 원주속도", round(U_TIP, 1), "m/s", "omega x R_tip")
    add("design", "T_s", "성층권 15 km 정온", T_S, "K", "ISA")
    add("design", "PR", "압력비", PR, "-", "p_t3 / p_t2")
    add("design", "eta_c", "등엔트로피 효율", ETA_C, "-", "압축기")
    add("design", "T_t3_over_T_t2", "압축열 배율 T_t3/T_t2", round(COMP_RATIO_T, 3), "-",
        "PR^((gamma-1)/(gamma eta_c))")
    add("design", "disk_factor", "평판 원판 응력 계수", round(DISK_FACTOR, 8), "m2", "(3+nu)/4 [R^2 + ((1-nu)/(3+nu)) r^2]")
    add("design", "taper_factor", "테이퍼 허브 보정", TAPER, "-", "1차 대표값")
    add("design", "nu", "포아송비", NU, "-", "3소재 공통 가정")
    add("design", "t_avg", "질량 추정 평균 두께", T_AVG * 1000, "mm", "질량·관성 추정용")
    add("design", "volume", "임펠러 재료 체적", round(VOLUME * 1e6, 2), "cm3", "pi(R_tip^2-R_hub^2) t_avg")

    # ============================================================ section: material
    res = {}
    for key, name, rho, sy_rt, t_exit_c, sy_hot, t_lim_k in MATS:
        r = compute_mat(rho, sy_rt, t_exit_c, sy_hot, t_lim_k)
        res[key] = r
        add("material", key, "name", name, "-", "")
        add("material", key, "rho_kg_m3", rho, "kg/m3", "")
        add("material", key, "rho_ratio_vs_Al", round(rho / 2810.0, 2), "x", "질량·관성·원심력 배율")
        add("material", key, "Sy_RT_MPa", sy_rt, "MPa", "상온 항복강도")
        add("material", key, "T_exit_limit_C", t_exit_c, "degC", "출구(압축열 포함) 연속 한계")
        add("material", key, "Sy_hot_MPa", sy_hot, "MPa", "고온 한계 온도에서의 강도")
        add("material", key, "T_t2_limit_K", t_lim_k, "K", "입구 정체온도 단기 한계")
        add("material", key, "sigma_flat_MPa", round(r["sig_flat"], 1), "MPa", "평판 원판 최대 후프 응력")
        add("material", key, "sigma_hub_MPa", round(r["sig_hub"], 1), "MPa", "테이퍼 보정 허브 응력")
        add("material", key, "SF_RT", round(r["sf_rt"], 2), "-", "Sy_RT / sigma_hub")
        add("material", key, "SF_hot", round(r["sf_hot"], 2), "-", "Sy_hot / sigma_hub")
        add("material", key, "rpm_yield_RT", round(r["rpm_yield_rt"], 0), "rpm", "sigma_hub = Sy_RT (SF 1.0)")
        add("material", key, "rpm_yield_hot", round(r["rpm_yield_hot"], 0), "rpm", "sigma_hub = Sy_hot")
        add("material", key, "rpm_SF15_RT", round(r["rpm_sf15_rt"], 0), "rpm", "SF 1.5 유지 상한 (상온)")
        add("material", key, "rpm_SF15_hot", round(r["rpm_sf15_hot"], 0), "rpm", "SF 1.5 유지 상한 (고온)")
        add("material", key, "T_t2_from_exit_K", round(r["T_t2_exit"], 1), "K", "(T_exit+273.15)/1.641")
        add("material", key, "M_limit_exit", round(r["m_exit"], 2), "-", "출구 온도 한계 기준 M 상한 (15 km)")
        add("material", key, "M_limit_short", round(r["m_short"], 2), "-", "입구 단기 한계 기준 M 상한 (15 km)")
        add("material", key, "T_t3_at_short_C", round(r["T_t3_at_short_c"], 0), "degC", "입구 단기 한계일 때 출구 온도")
        add("material", key, "mass_kg", round(r["mass"], 3), "kg", "12 mm 평균 두께 대표")
        add("material", key, "inertia_kgm2", round(r["inertia"], 6), "kg m2", "0.5 m (R_tip^2+R_hub^2)")
        add("material", key, "spin_energy_kJ", round(r["energy"] / 1000.0, 2), "kJ", "0.5 I omega^2 at 100k rpm")
        add("material", key, "spin_energy_ratio_vs_Al", round(r["energy"] / res["al7075_t6"]["energy"], 2) if "al7075_t6" in res else "", "x", "")

    # ============================================================ section: rpm_sweep
    for rpm in range(60_000, 120_001, 2_000):
        om = rpm * 2 * math.pi / 60.0
        for key, name, rho, sy_rt, t_exit_c, sy_hot, t_lim_k in MATS:
            sig = rho * om ** 2 * DISK_FACTOR / 1e6 * TAPER
            add("rpm_sweep", rpm, key + "_sigma_Mpa", round(sig, 1), "MPa", "테이퍼 보정 허브 응력")
            add("rpm_sweep", rpm, key + "_SF_RT", round(sy_rt / sig, 2), "-", "")
            add("rpm_sweep", rpm, key + "_SF_hot", round(sy_hot / sig, 2), "-", "")

    # ============================================================ section: mach_sweep
    for i in range(0, 43):
        M = round(i * 0.1, 1)
        Tt2 = Tt_from_mach(M)
        Tt3 = Tt2 * COMP_RATIO_T
        add("mach_sweep", M, "T_t2_K", round(Tt2, 1), "K", "T_s (1 + 0.2 M^2), 15 km")
        add("mach_sweep", M, "T_t2_C", round(Tt2 - 273.15, 1), "degC", "")
        add("mach_sweep", M, "T_t3_K", round(Tt3, 1), "K", "1.641 x T_t2 (PR 4.0, eta 0.80)")
        add("mach_sweep", M, "T_t3_C", round(Tt3 - 273.15, 1), "degC", "")
        for key, name, rho, sy_rt, t_exit_c, sy_hot, t_lim_k in MATS:
            add("mach_sweep", M, key + "_exit_ok", 1 if (Tt3 - 273.15) <= t_exit_c else 0, "0/1",
                "출구 T_t3 <= %.0f degC" % t_exit_c)
            add("mach_sweep", M, key + "_short_ok", 1 if Tt2 <= t_lim_k else 0, "0/1",
                "입구 T_t2 <= %.0f K" % t_lim_k)

    # ============================================================ section: key_marks
    for key, name, rho, sy_rt, t_exit_c, sy_hot, t_lim_k in MATS:
        r = res[key]
        add("key_marks", key, "M_at_exit_limit", round(r["m_exit"], 2), "-", "출구 %.0f degC" % t_exit_c)
        add("key_marks", key, "T_t2_at_exit_limit_C", round(r["T_t2_exit"] - 273.15, 0), "degC", "")
        add("key_marks", key, "M_at_short_limit", round(r["m_short"], 2), "-", "입구 %.0f K" % t_lim_k)
        add("key_marks", key, "T_t3_at_short_limit_C", round(r["T_t3_at_short_c"], 0), "degC", "압축열 포함 출구 온도")

    # ============================================================ write csv
    with open(OUT_CSV, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["section", "x", "item", "value", "unit", "note"])
        w.writerows(rows)
    print("wrote", OUT_CSV, len(rows), "rows")

    # ============================================================ console report
    print("\n== 기준 계산점 ==")
    print(f"D_tip {D_TIP*1000:.0f} mm · D_hub {D_HUB*1000:.0f} mm · {RPM:,} rpm · omega {OMEGA:.1f} rad/s · U_tip {U_TIP:.1f} m/s")
    print(f"T_s {T_S} K · PR {PR} · eta_c {ETA_C} · T_t3/T_t2 {COMP_RATIO_T:.3f}")
    print("\n== 3소재 비교 ==")
    hdr = f"{'Material':<14}{'rho':>6}{'xAl':>5}{'sig_flat':>9}{'sig_hub':>8}{'SF_RT':>6}{'SF_hot':>7}{'rpmY_RT':>9}{'rpmY_hot':>9}{'M_exit':>7}{'M_short':>8}{'T_t3@short':>11}"
    print(hdr)
    for key, name, rho, sy_rt, t_exit_c, sy_hot, t_lim_k in MATS:
        r = res[key]
        print(f"{name:<14}{rho:>6}{rho/2810:>5.2f}{r['sig_flat']:>9.1f}{r['sig_hub']:>8.1f}{r['sf_rt']:>6.2f}{r['sf_hot']:>7.2f}"
              f"{r['rpm_yield_rt']:>9.0f}{r['rpm_yield_hot']:>9.0f}{r['m_exit']:>7.2f}{r['m_short']:>8.2f}{r['T_t3_at_short_c']:>10.0f}C")
    print("\n== 마하 → T_t2 → T_t3 (15 km, PR 4.0) ==")
    for M in [0.0, 1.0, 1.17, 1.5, 2.0, 2.11, 2.24, 2.5, 2.73, 2.83, 3.0, 3.5, 4.0, 4.04]:
        Tt2 = Tt_from_mach(M); Tt3 = Tt2 * COMP_RATIO_T
        print(f"M {M:4.2f} -> T_t2 {Tt2:6.1f} K ({Tt2-273.15:6.0f} C) -> T_t3 {Tt3:6.1f} K ({Tt3-273.15:6.0f} C)")


if __name__ == "__main__":
    main()
