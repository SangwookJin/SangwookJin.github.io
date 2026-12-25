#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""★ 챌린지 8장(초안) — 기체 공력 DB v0.1 생성기 (aero_db_v0.1.csv)

기준 기체 (★ 챌린지 3·4·5장과 같은 약속)
  W        = 343.2 N  (35.0 kg × 9.80665)
  L_ref    = 2.40 m  (전장 — 기준 길이)
  S_ref    = 0.30 m² (날개 면적)
  S_wet    = 1.95 m² (젖은 표면적 — 마찰 항력)
  A_base   = 0.018 m² (동체 후면 — 기저 항력)
  AR       = 1.65     (이중 델타 유효 가로세로비)
  x_MRC    = 1.236 m  (피칭 모멘트 기준점 — 이륙 무게중심, 3·4장)
  상승 통로: M 0.5→4.5에서 3.0→25.5 km (p21-ch05 / 8장 1차 해석과 같은 표)

출력  aero_db_v0.1.csv  (머리글 1줄 + 112행 = M 14점 × α 8점)
  열: M, alpha_deg, C_L, C_D_on, C_D_off, C_m, L_over_D_on, L_over_D_off
  · C_L     양력계수       = C_Lα(M) · α[rad]           (α −2°~+12°, 선형 1차)
  · C_D_on  항력계수(동력 ON)  = C_D0_on(M) + K(M) · C_L²
  · C_D_off 항력계수(동력 OFF) = C_D0_off(M) + K(M) · C_L²
            C_D0_off = C_D0_on + 0.35 · C_Db  (노즐 닫힘 → 기저 항력 35 % 증가)
  · C_m     피칭 모멘트계수 (x_MRC 기준) = −SM(M) · C_L   (SM = 정적 안정 여유, L의 비)
  · L_over_D_on / L_over_D_off = C_L / C_D

1차 항력 모델 (p21-ch08 3절 · 8장 대화 중 계산과 같은 식)
  마찰  C_Df = C_f · FF · S_wet / S_ref,  C_f = 0.455/(log10 Re)^2.58 × (1+0.144 M²)^-0.65,  FF = 1.15
  조파  M ≤ 0.8: 0 · 0.8 < M < 1.15: 0.042·((M−0.8)/0.35)^1.6 · M ≥ 1.15: 0.042·min(1,(0.568/β)^0.55), β=√(M²−1)
  기저  C_Db = C_Db,local · A_base/S_ref,  C_Db,local = 0.12 (M≤0.8) · 0.25 (M≤1.2) · 0.25/M^0.7 (M>1.2)
  유도  C_Di = K · C_L²,  K = 1/(π·AR·0.78) (M≤1.0) · 1/(π·AR·0.75)+0.03β (M>1.0)

양력 기울기·안정 여유 (1차)
  C_Lα(M) = 2.6 / √(1+0.15 M²) × (1 − 0.15·exp(−((M−1.05)/0.18)²))   [1/rad]  ← 천음속 딥
  SM(M)   = 0.0542 (M≤0.8) → 0.092 (M 1.5) → 0.1292 (M≥2.0)         [L의 비] ← 3·4장 SM 5.42 → 12.92 % L

대기: ISA(USSA1976) 0~32 km (대류 11 km · 등온 20 km · 성층권 하층 32 km)
검증: 4절 표(10개 통로점)의 항력을 이 모델로 다시 계산해 값이 같은지 함께 출력한다.
실행: python3 generate_aero_db_v01.py  →  같은 폴더에 aero_db_v0.1.csv
"""
import csv
import math
import os

W = 35.0 * 9.80665
L_REF = 2.40
S_REF = 0.30
S_WET = 1.95
A_BASE = 0.018
AR = 1.65
GAMMA = 1.4
R_AIR = 287.058
CF_CORR = 1.0
PLUME_OFF_FACTOR = 1.35   # 동력 OFF(노즐 닫힘) 기저 항력 = ×1.35

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "aero_db_v0.1.csv")

# ---- 공력 DB 격자 (14점 × 8점 = 112행)
M_GRID = [0.3, 0.5, 0.8, 1.0, 1.1, 1.2, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
ALPHA = [-2, 0, 2, 4, 6, 8, 10, 12]

# ---- 상승 통로 (p21-ch05 같은 표): M, 고도[m], 공기흡입 추력[N]
CORRIDOR = [
    (0.0, 0.0, 254.0),
    (0.5, 3000.0, 230.0),
    (0.8, 5000.0, 210.0),
    (1.1, 6500.0, 218.0),
    (1.5, 10000.0, 232.0),
    (2.0, 14000.0, 249.0),
    (2.5, 18000.0, 335.0),
    (3.0, 21000.0, 359.0),
    (3.5, 22500.0, 325.0),
    (4.0, 24000.0, 290.0),
    (4.5, 25500.0, 241.0),
    (5.0, 27000.0, 205.0),
]


def isa(h):
    """ISA/USSA1976 0~32 km → T[K], p[Pa], rho[kg/m³], a[m/s], mu[Pa·s]."""
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** (9.80665 / (0.0065 * R_AIR))
    elif h <= 20000.0:
        T = 216.65
        p11 = 101325.0 * (216.65 / 288.15) ** (9.80665 / (0.0065 * R_AIR))
        p = p11 * math.exp(-9.80665 * (h - 11000.0) / (R_AIR * T))
    else:
        T = 216.65 + 0.001 * (h - 20000.0)
        p11 = 101325.0 * (216.65 / 288.15) ** (9.80665 / (0.0065 * R_AIR))
        p20 = p11 * math.exp(-9.80665 * 9000.0 / (R_AIR * 216.65))
        p = p20 * (T / 216.65) ** (-9.80665 / (0.001 * R_AIR))
    rho = p / (R_AIR * T)
    a = math.sqrt(GAMMA * R_AIR * T)
    mu = 1.716e-5 * ((T / 273.15) ** 1.5) * (273.15 + 110.4) / (T + 110.4)
    return T, p, rho, a, mu


def corridor_h(M):
    """마하 → 상승 통로 고도[m] (구간 선형 보간)."""
    for i in range(len(CORRIDOR) - 1):
        m0, h0, _ = CORRIDOR[i]
        m1, h1, _ = CORRIDOR[i + 1]
        if m0 <= M <= m1:
            return h0 + (h1 - h0) * (M - m0) / (m1 - m0)
    return CORRIDOR[-1][1]


def corridor_thrust(M):
    """마하 → 공기흡입 추력[N] (실수 마하는 표 선형 보간)."""
    for i in range(len(CORRIDOR) - 1):
        m0, _, t0 = CORRIDOR[i]
        m1, _, t1 = CORRIDOR[i + 1]
        if m0 <= M <= m1:
            return t0 + (t1 - t0) * (M - m0) / (m1 - m0)
    return CORRIDOR[-1][2]


def cf_turb(Re, M):
    cf = 0.455 / (math.log10(max(Re, 1e5)) ** 2.58)
    return cf * (1.0 + 0.144 * M * M) ** (-0.65)


def cd_wave(M):
    if M <= 0.8:
        return 0.0
    if M < 1.15:
        return 0.042 * ((M - 0.8) / 0.35) ** 1.6
    beta = math.sqrt(M * M - 1.0)
    return 0.042 * min(1.0, (0.568 / beta) ** 0.55)


def cd_base_local(M):
    if M <= 0.8:
        return 0.12
    if M <= 1.2:
        return 0.25
    return 0.25 / (M ** 0.7)


def k_induced(M):
    if M <= 1.0:
        return 1.0 / (math.pi * AR * 0.78)
    return 1.0 / (math.pi * AR * 0.75) + 0.03 * math.sqrt(M * M - 1.0)


def cd_components(M, h, CL):
    """항력 4성분 → dict(cd_f, cd_w, cd_b, cd_i, cd_tot). 동력 ON 기준(기저 항력 전부 포함)."""
    T, p, rho, a, mu = isa(h)
    V = M * a
    Re = rho * V * L_REF / mu
    cdf = cf_turb(Re, M) * 1.15 * (S_WET / S_REF)
    cdw = cd_wave(M)
    cdb = cd_base_local(M) * (A_BASE / S_REF)
    cdi = k_induced(M) * CL * CL
    return dict(cd_f=cdf, cd_w=cdw, cd_b=cdb, cd_i=cdi, cd_tot=cdf + cdw + cdb + cdi)


def cl_alpha(M):
    """양력 기울기 [1/rad] — 천음속 딥 포함 1차 모델."""
    base = 2.6 / math.sqrt(1.0 + 0.15 * M * M)
    dip = 1.0 - 0.15 * math.exp(-((M - 1.05) / 0.18) ** 2)
    return base * dip


def static_margin(M):
    """정적 안정 여유 SM (L의 비) — 아음속 5.42 % → 초음속 12.92 % (3·4장)."""
    pts = [(0.0, 0.0542), (0.8, 0.0542), (1.5, 0.0920), (2.0, 0.1292), (5.0, 0.1292)]
    for i in range(len(pts) - 1):
        m0, s0 = pts[i]
        m1, s1 = pts[i + 1]
        if m0 <= M <= m1:
            return s0 + (s1 - s0) * (M - m0) / (m1 - m0)
    return pts[-1][1]


def aero_row(M, alpha_deg):
    h = corridor_h(M)
    cla = cl_alpha(M)
    CL = cla * math.radians(alpha_deg)
    c = cd_components(M, h, CL)
    cd0_on = c["cd_f"] + c["cd_w"] + c["cd_b"]
    cd0_off = cd0_on + (PLUME_OFF_FACTOR - 1.0) * c["cd_b"]
    K = k_induced(M)
    CD_on = cd0_on + K * CL * CL
    CD_off = cd0_off + K * CL * CL
    Cm = -static_margin(M) * CL
    return dict(M=M, alpha_deg=alpha_deg, C_L=CL, C_D_on=CD_on, C_D_off=CD_off, C_m=Cm,
                L_over_D_on=(CL / CD_on if abs(CL) > 1e-12 else 0.0),
                L_over_D_off=(CL / CD_off if abs(CL) > 1e-12 else 0.0))


def write_csv():
    cols = ["M", "alpha_deg", "C_L", "C_D_on", "C_D_off", "C_m", "L_over_D_on", "L_over_D_off"]
    rows = [aero_row(M, a) for M in M_GRID for a in ALPHA]
    with open(OUT, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([
                f"{r['M']:.2f}", f"{r['alpha_deg']:d}",
                f"{r['C_L']:.4f}", f"{r['C_D_on']:.5f}", f"{r['C_D_off']:.5f}",
                f"{(0.0 if abs(r['C_m']) < 5e-6 else r['C_m']):.5f}",
                f"{(0.0 if abs(r['L_over_D_on']) < 5e-4 else r['L_over_D_on']):.3f}",
                f"{(0.0 if abs(r['L_over_D_off']) < 5e-4 else r['L_over_D_off']):.3f}",
            ])
    return rows


def match_table():
    """4절 표 — 통로 10점의 항력·추력 여유 (대화 계산과 같은 값)."""
    pts = [c for c in CORRIDOR if 0.5 <= c[0] <= 4.5]
    out = []
    for M, h, T_air in pts:
        T, p, rho, a, mu = isa(h)
        V = M * a
        q = 0.5 * rho * V * V
        CL = W / (q * S_REF)
        c = cd_components(M, h, CL)
        D = q * S_REF * c["cd_tot"]
        out.append(dict(M=M, h=h, q=q, CL=CL, **c, D=D, T_air=T_air, margin=T_air - D,
                        LD=CL / c["cd_tot"]))
    return out


def alt_sensitivity():
    """3절 보충 — 고도를 올리면 항력이 얼마나 줄어드나 (같은 M)."""
    res = {}
    for M, hs in [(1.1, [6500, 8000, 10000, 12000]), (1.5, [10000, 12000, 14000]),
                  (4.0, [24000, 26000]), (4.5, [25500, 27500])]:
        row = []
        for h in hs:
            T, p, rho, a, mu = isa(h)
            V = M * a
            q = 0.5 * rho * V * V
            CL = W / (q * S_REF)
            c = cd_components(M, h, CL)
            row.append((h, q, c["cd_tot"], q * S_REF * c["cd_tot"]))
        res[M] = row
    return res


def main():
    rows = write_csv()
    print("wrote", OUT, "rows:", len(rows), f"({len(M_GRID)} M × {len(ALPHA)} α)")
    print("cols:", "M, alpha_deg, C_L, C_D_on, C_D_off, C_m, L_over_D_on, L_over_D_off")

    print("\n--- 4절 통로 표 (1g 수평비행 CL = W/(q·S_ref)) ---")
    print(f"{'M':>4} {'h(km)':>6} {'q(kPa)':>7} {'CL':>6} {'CDf':>7} {'CDw':>7} {'CDb':>7} {'CDi':>7} "
          f"{'CDtot':>7} {'D(N)':>7} {'T_air':>6} {'margin':>8} {'D+400':>8} {'D+440':>8} {'D+580':>8} {'L/D':>5}")
    mt = match_table()
    for r in mt:
        print(f"{r['M']:>4.1f} {r['h']/1000:>6.1f} {r['q']/1000:>7.1f} {r['CL']:>6.3f} {r['cd_f']:>7.4f} "
              f"{r['cd_w']:>7.4f} {r['cd_b']:>7.4f} {r['cd_i']:>7.4f} {r['cd_tot']:>7.4f} {r['D']:>7.1f} "
              f"{r['T_air']:>6.0f} {r['margin']:>+8.1f} {r['T_air']+400-r['D']:>+8.1f} "
              f"{r['T_air']+440-r['D']:>+8.1f} {r['T_air']+580-r['D']:>+8.1f} {r['LD']:>5.2f}")

    print("\n--- 고도 민감도 (같은 M, 고도 상향) ---")
    for M, row in alt_sensitivity().items():
        for h, q, cd, D in row:
            print(f"  M {M:.1f} · {h/1000:5.1f} km : q {q/1000:5.1f} kPa · CD {cd:.4f} · D {D:6.1f} N")

    print("\n--- 공력 DB v0.1 격자 (몇 개 점검) ---")
    for r in rows:
        if (r["M"] in (0.5, 1.1, 3.0, 4.5)) and (r["alpha_deg"] in (0, 4, 8)):
            print(f"  M {r['M']:.1f} α {r['alpha_deg']:>2}°: CL {r['C_L']:+.3f} · CD_on {r['C_D_on']:.4f} · "
                  f"CD_off {r['C_D_off']:.4f} · Cm {r['C_m']:+.4f} · L/D {r['L_over_D_on']:.2f}")

    # 최대 L/D (격자 안)
    best = max(rows, key=lambda r: r["L_over_D_on"])
    print(f"\n  최대 L/D_on (격자): {best['L_over_D_on']:.2f} @ M {best['M']:.1f} · α {best['alpha_deg']}°")
    # 양력 기울기 · SM 점검
    print("  CLα(M): " + " · ".join(f"{M:.1f}→{cl_alpha(M):.2f}" for M in (0.5, 1.1, 2.0, 4.0)))
    print("  SM(M):  " + " · ".join(f"{M:.1f}→{static_margin(M)*100:.2f}%" for M in (0.5, 1.1, 2.0, 4.0)))


if __name__ == "__main__":
    main()
