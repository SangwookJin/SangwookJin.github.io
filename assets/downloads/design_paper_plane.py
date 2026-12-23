#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
design_paper_plane.py — 17편 1장 「종이비행기 — 손바닥 위의 글라이더」 계산 스크립트
================================================================================

A4 종이 한 장(80 g/m², 5.0 g)으로 접는 네 가지 종이비행기 형상의 설계를
계산한다. 표준 라이브러리만 쓴다.  python3 design_paper_plane.py

계산하는 것
-----------
1) 평면형 기하: 날개 면적 S, 가로세로비 AR = b²/S, 평균 공력 시위 MAC
   (사다리꼴: MAC = (2/3)·c_r·(1+λ+λ²)/(1+λ), λ = c_t/c_r)
2) 날개하중 W/S [N/m²] 및 [kg/m²]
3) 드래그 폴라 (저레이놀즈수 판형 날개 근사):
       C_D(C_L) = C_D0 + C_L² / (π·e·AR)
   C_D0 는 판 마찰(양면 2×1.328/√Re) + 두께·접힘·트림 압력항을 합친 대표값,
   e 는 저가로세로비 델타·직사각 날개의 오즈월드 효율.
4) 정적 안정: 중립점 x_np(≈MAC 기준 비율) 과 무게중심 x_cg 의 차이
       정적 여유 SM = (x_np − x_cg) / MAC
5) 활공 성능:
       양력 = 무게·cosγ, 항력 = 무게·sinγ  →  활공비 L/D = cotγ
       최대 활공비   (L/D)max = 0.5·√(π·e·AR / C_D0),  C_L* = √(C_D0·π·e·AR)
       최소 침하율   C_L,ms = √(3·C_D0·π·e·AR),  w_min = V·C_D/C_L
       최적 활공속도 V* = √(2W / (ρ·S·C_L*))
6) 비행거리·시간: 손을 떠난 뒤의 운동에너지를 ‘유효 높이’로 바꾼다.
       h_eff = h_release + V0²/(2g),   거리 ≈ (L/D) × h_eff
       시간 ≈ 거리 ÷ (V*·cosγ)   (평형 활공에 바로 들어간다고 가정)
7) 스윕: 던지는 속도 2~12 m/s × 방출 높이 1.0·1.4·1.8·2.2 m

공기: 15 °C 해면 ρ = 1.225 kg/m³, ν = 1.46e-5 m²/s (실내 활동 조건).
한계: 평형 활공 가정(가속·천이 구간 무시), 실내 정지 공기, 양력계수는
      선형 구간(실속 C_Lmax 미만)만 쓴다. 기록기(Guinness 98.43 m 등)는
      같은 식으로 ‘역산한 조건’만 비교표에 넣는다.

출력 CSV (이 스크립트와 같은 폴더에 씀)
  · design_paper_plane.csv        — 네 형상의 설계·성능 한 줄씩 + 기록 비교
  · design_paper_plane_sweep.csv  — 던지는 속도 × 방출 높이 스윕 (다트 기준)
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RHO = 1.225       # kg/m³, 공기 밀도 (15 °C, 해면)
NU = 1.46e-5      # m²/s, 공기 동점성계수
G = 9.80665       # m/s²

# ---------------------------------------------------------------------------
# 설계 4종 (A4 1장 5.0 g, 80 g/m²). 길이는 m, 질량은 kg.
#   b, c_r, c_t : 날개폭, 뿌리 시위, 끝 시위 (평면 사다리꼴)
#   mass        : 종이 질량 (접힌 겹침 포함)
#   xcg, xnp    : MAC 기준 무게중심·중립점 위치 (비율, 앞전 0)
#   cd0, e      : 영양력 항력계수, 오즈월드 효율
#   clmax       : 저레이놀즈수 판형 날개의 대략적 최대 양력계수
# ---------------------------------------------------------------------------
DESIGNS = [
    dict(name="교과서 다트",
         note="반으로 접고 양 날개를 삼각으로 접는 기본형",
         b=0.100, c_r=0.150, c_t=0.050, mass=0.0050,
         xcg=0.28, xnp=0.32, cd0=0.040, e=0.55, clmax=0.90),
    dict(name="화살기 델타",
         note="뿌리 시위가 길고 끝이 뾰족한 크롭 델타",
         b=0.115, c_r=0.160, c_t=0.040, mass=0.0050,
         xcg=0.27, xnp=0.31, cd0=0.038, e=0.60, clmax=0.95),
    dict(name="넓은 활공기",
         note="날개 끝을 펴고 뒤쪽에 승강타 접기(캠버)를 넣은 형",
         b=0.140, c_r=0.130, c_t=0.090, mass=0.0052,
         xcg=0.30, xnp=0.33, cd0=0.032, e=0.70, clmax=1.10),
    dict(name="직사각 글라이더",
         note="A4 긴 변을 그대로 날개폭으로 쓰는 직사각 날개",
         b=0.160, c_r=0.095, c_t=0.095, mass=0.0054,
         xcg=0.26, xnp=0.28, cd0=0.030, e=0.75, clmax=1.15),
]

V_RELEASE = 7.0    # m/s, 보통 세게 던지는 속도 (다트 기본)
H_RELEASE = 1.8    # m, 어깨 높이 방출


def geom(d):
    """평면형 기하: S, AR, MAC."""
    S = 0.5 * (d["c_r"] + d["c_t"]) * d["b"]
    lam = d["c_t"] / d["c_r"]
    mac = (2.0 / 3.0) * d["c_r"] * (1 + lam + lam * lam) / (1 + lam)
    ar = d["b"] ** 2 / S
    return S, ar, mac


def cd(cl, d, ar):
    """드래그 폴라 C_D(C_L)."""
    return d["cd0"] + cl * cl / (math.pi * d["e"] * ar)


def glide(d, v_release=V_RELEASE, h_release=H_RELEASE, clmax_cap=True):
    """평형 활공 성능 한 묶음."""
    S, ar, mac = geom(d)
    W = d["mass"] * G
    ws = W / S                       # N/m²
    k = math.pi * d["e"] * ar
    cl_star = math.sqrt(d["cd0"] * k)              # 최대 활공비 C_L
    cl_ms = math.sqrt(3.0 * d["cd0"] * k)          # 최소 침하 C_L
    ld_max = 0.5 * math.sqrt(k / d["cd0"])
    # 실속 상한을 넘으면 실용 최대 양력계수를 쓴다
    if clmax_cap and cl_star > d["clmax"]:
        cl_star = d["clmax"]
        ld_max = cl_star / cd(cl_star, d, ar)
    if clmax_cap and cl_ms > d["clmax"]:
        cl_ms = d["clmax"]
    v_star = math.sqrt(2.0 * W / (RHO * S * cl_star))
    sin_g = cd(cl_star, d, ar) / math.sqrt(cl_star ** 2 + cd(cl_star, d, ar) ** 2)
    cos_g = math.sqrt(max(0.0, 1 - sin_g * sin_g))
    sink = v_star * sin_g
    # 최소 침하율
    cd_ms = cd(cl_ms, d, ar)
    v_ms = math.sqrt(2.0 * W / (RHO * S * cl_ms))
    w_min = v_ms * cd_ms / cl_ms
    # 유효 높이와 거리·시간
    h_eff = h_release + v_release ** 2 / (2 * G)
    # 경사 활공의 수직 성분을 반영: 수평거리 = h_eff × (L/D)
    dist = ld_max * h_eff
    t = dist / (v_star * cos_g)
    re_mac = v_star * mac / NU
    sm = (d["xnp"] - d["xcg"])          # 정적 여유 (MAC 비율)
    return dict(S=S, ar=ar, mac=mac, W=W, ws=ws, ws_kg=ws / G, k=k,
                cl_star=cl_star, cl_ms=cl_ms, ld_max=ld_max, v_star=v_star,
                sink=sink, w_min=w_min, w_min_v=v_ms, h_eff=h_eff,
                dist=dist, t=t, re=re_mac, sm=sm,
                gamma=math.degrees(math.atan(1.0 / ld_max)))


def sweep():
    """던지는 속도 × 방출 높이 스윕 — 네 형상(h = 1.8 m) + 다트 높이 4종."""
    rows = []
    for d in DESIGNS:
        for v0 in [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]:
            g = glide(d, v0, 1.8)
            rows.append(dict(design=d["name"], v0=v0, h=1.8, h_eff=round(g["h_eff"], 2),
                             dist=round(g["dist"], 2), t=round(g["t"], 2)))
    d = DESIGNS[0]
    for v0 in [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]:
        for h in [1.0, 1.4, 2.2]:
            g = glide(d, v0, h)
            rows.append(dict(design=d["name"], v0=v0, h=h, h_eff=round(g["h_eff"], 2),
                             dist=round(g["dist"], 2), t=round(g["t"], 2)))
    return rows


def main():
    print("=" * 100)
    print("종이비행기 설계 4종 — ρ %.3f kg/m³, ν %.2e m²/s, 방출 %.1f m · 던짐 %.1f m/s"
          % (RHO, NU, H_RELEASE, V_RELEASE))
    print("=" * 100)
    hdr = ("%-10s %6s %5s %6s %6s %6s %6s %5s %6s %5s %5s %6s %7s %6s %6s"
           % ("형상", "S[cm²]", "AR", "MAC", "m[g]", "W/S", "Re", "SM%", "L/D", "C_L*",
              "V*", "침하", "거리[m]", "시간[s]", "각도"))
    print(hdr)
    recs = []
    for d in DESIGNS:
        g = glide(d)
        recs.append((d, g))
        print("%-10s %6.1f %5.2f %6.1f %6.2f %6.2f %6.0f %5.1f %6.2f %5.3f %5.2f %6.2f %7.2f %6.2f %6.1f"
              % (d["name"], g["S"] * 1e4, g["ar"], g["mac"] * 1e3, d["mass"] * 1000,
                 g["ws"], g["re"], g["sm"] * 100, g["ld_max"], g["cl_star"],
                 g["v_star"], g["sink"], g["dist"], g["t"], g["gamma"]))
    print()
    print("질량 [g], 날개하중 [N/m²], MAC [mm], Re(최적 활공), SM = 정적 여유 [% MAC],")
    print("V* = 최적 활공 속도 [m/s], 침하 = 침하율 [m/s], 거리·시간 = 방출 1.8 m·7 m/s.")
    print()

    # 기록 비교 (역산)
    print("-" * 100)
    print("공인 기록과 모형의 역산 비교")
    print("-" * 100)
    # 98.43 m 를 L/D 5.5 로 던졌을 때 필요한 던진 속도
    for name, ld, dist, h in [("최장 거리 98.43 m (류리원, 2025.12)", 5.5, 98.43, 1.8),
                              ("이전 기록 88.31 m (D. Ruble, 2022.12)", 5.5, 88.31, 1.8),
                              ("69.14 m (J. Ayoob 'Suzanne', 2012.2)", 5.2, 69.14, 1.8)]:
        v0 = math.sqrt(max(0.0, 2 * G * (dist / ld - h)))
        print("  %-42s  L/D %.1f 가정 → 던진 속도 약 %.1f m/s" % (name, ld, v0))
    # 체공 31.2 s — 침하율 0.2 m/s 인 초저날개하중 글라이더의 유효 높이와 위로 던진 속도
    t_rec, w = 31.2, 0.20
    h_eff = t_rec * w
    vz = math.sqrt(max(0.0, 2 * G * (h_eff - 1.8)))
    print("  체공 31.2 s (2026.2) — 침하율 %.2f m/s 가정 → 유효 높이 %.1f m, 위로 %.1f m/s"
          % (w, h_eff, vz))
    print()

    # CSV 저장
    p1 = os.path.join(HERE, "design_paper_plane.csv")
    with open(p1, "w", newline="", encoding="utf-8") as fp:
        w_ = csv.writer(fp)
        w_.writerow(["design", "note", "span_m", "root_chord_m", "tip_chord_m", "area_m2",
                     "aspect_ratio", "mac_m", "mass_g", "wing_loading_Nm2", "wing_loading_kgm2",
                     "reynolds_mac", "cg_pct_mac", "np_pct_mac", "static_margin_pct",
                     "cd0", "oswald_e", "cd_at_best", "cl_best_glide", "ld_max",
                     "glide_angle_deg", "v_best_ms", "sink_ms", "sink_min_ms",
                     "v_release_ms", "h_release_m", "h_eff_m", "range_m", "time_s"])
        for d, g in recs:
            w_.writerow([d["name"], d["note"], d["b"], d["c_r"], d["c_t"],
                         round(g["S"], 6), round(g["ar"], 3), round(g["mac"], 5),
                         round(d["mass"] * 1000, 2), round(g["ws"], 3),
                         round(g["ws_kg"], 4), round(g["re"]), round(d["xcg"] * 100, 1),
                         round(d["xnp"] * 100, 1), round(g["sm"] * 100, 2),
                         d["cd0"], d["e"], round(cd(g["cl_star"], d, g["ar"]), 4),
                         round(g["cl_star"], 4), round(g["ld_max"], 3),
                         round(g["gamma"], 2), round(g["v_star"], 3),
                         round(g["sink"], 3), round(g["w_min"], 3),
                         V_RELEASE, H_RELEASE, round(g["h_eff"], 3),
                         round(g["dist"], 2), round(g["t"], 2)])
    print("saved", p1, "(%d rows)" % len(recs))

    p2 = os.path.join(HERE, "design_paper_plane_sweep.csv")
    rows = sweep()
    with open(p2, "w", newline="", encoding="utf-8") as fp:
        w_ = csv.writer(fp)
        w_.writerow(["design", "v0_ms", "h_release_m", "h_eff_m", "range_m", "time_s"])
        for r in rows:
            w_.writerow([r["design"], r["v0"], r["h"], r["h_eff"], r["dist"], r["t"]])
    print("saved", p2, "(%d rows)" % len(rows))


if __name__ == "__main__":
    main()
