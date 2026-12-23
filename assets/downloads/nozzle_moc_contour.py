#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nozzle_moc_contour.py — 20편 2장 「노즐 윤곽 설계」 특성선법(MOC) 스크립트
==========================================================================

마하 2.0 평면(2D) 최소길이 노즐(Minimum-Length Nozzle, MLN) 윤곽과 특성선 격자를
특성선법(Method of Characteristics, MOC)으로 직접 만든다. 표준 라이브러리만 쓴다.
    python3 nozzle_moc_contour.py

같은 스크립트로 비교용 윤곽도 만든다
  · 원추형 15° (축대칭, 목 반지름 r* = 10 mm, 면적비 ε = 1.6875)
  · Rao 포물선 근사 80 % 벨 (축대칭, θn 17.0°, θe 8.5° — Sutton & Biblarz 표 3-4의 ε 2.0 행)
  · 특성선법 최소길이 노즐 (평면 2D, 목 반높이 h* = 10 mm)

쓰는 관계식 (γ = 1.4, 공기)
----------------------------
1) 프란틀-마이어 함수 (Prandtl-Meyer function)
      ν(M) = √((γ+1)/(γ−1)) · atan( √((γ−1)/(γ+1)·(M²−1)) ) − atan( √(M²−1) )
   ν는 마하 1에서 0°이고, 마하가 커질수록 증가한다. ν(2.0) = 26.38°.
2) 마하각 (Mach angle)
      μ(M) = asin(1/M)
3) 특성선 두 가족의 방향과 호환식 (2차원 정상 등엔트로피 흐름)
      C+ (오른쪽 위로 달리는 선): 방향각 = θ + μ,  이 선 위에서 θ − ν = 일정
      C− (오른쪽 아래로 달리는 선): 방향각 = θ − μ,  이 선 위에서 θ + ν = 일정
   θ는 유동 방향각(축과 이루는 각, 위쪽 +).  이 두 식을 이어 붙이며 격자점의
   (x, y, θ, ν, M)을 구한다.
4) 최소길이 노즐의 구성 — 목 모서리 A = (0, h*)에 중심 팽창팬을 둔다.
      · 팽창팬을 N개로 나눠 θ_i = ν_i = i·Δθ,  Δθ = (ν_e/2)/N,  i = 1…N.
        마지막 파 i = N이 θ_max = ν_e/2 — 중심선에서 반사된 뒤 ν = 2θ_max = ν_e,
        즉 마하 M_e의 축방향 균일 유동이 된다(최소길이의 조건).
      · C− 파 i는 A에서 방향 (θ_i − μ_i)로 나와 중심선 y = 0의 C_i에서 반사된다.
      · 반사된 C+ 파 i의 호환식 값은 θ − ν = −2θ_i.  파 i가 뒤따르는 C− 파
        j = i+1…N을 차례로 가르며 격자점 (i, j)를 만든다:
              θ_ij = θ_j − θ_i,   ν_ij = θ_j + θ_i.
      · 벽면: A에서 θ_max의 직선으로 출발. 파 i가 벽에 닿는 점 W_i에서 벽 기울기가
        θ_max − θ_i로 꺾이고, 마지막 파 N이 닿는 W_N에서 기울기 0(축과 나란)이
        된다 — 그 뒤는 출구 단면이고 유동은 M_e로 균일하다.
5) 격자점 좌표는 두 직선(현재 특성선과 다음 특성선)의 교점으로 해석적으로 구한다.

한계
----
  · 2차원 평면 유동 정확해. 축대칭 노즐은 연속방정식에 소스항 (ρ v / r)이 붙어
    특성선법이 달라진다(Sauer 방법 — 7장 Sivells 방법이 이 계열). 같은 면적비
    1.6875에서 평면은 반높이비 1.6875, 축대칭은 반지름비 √1.6875 = 1.299다.
  · 파를 N개 직선으로 나눈 근사 — N을 키우면 수렴한다(기본 N = 60).
  · 경계층 배제두께 보정 없음(2장 6절 참고).

출력 CSV (이 스크립트와 같은 폴더)
  · nozzle_moc_m2_coords.csv     — kind(wall/node/centerline), x_mm, y_mm, theta_deg, Mach, nu_deg
  · nozzle_contour_compare.csv   — kind(conical15/rao80/moc_planar), x_mm, y_mm, theta_deg
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

GAMMA = 1.4
M_EXIT = 2.0
N_CHAR = 60
H_STAR = 10.0e-3        # m — 평면 노즐 목 반높이(축대칭 목 반지름 10 mm와 같은 값)
R_STAR = 10.0e-3        # m — 축대칭 비교 윤곽의 목 반지름
AREA_RATIO = 1.6875     # A_e/A* (마하 2.0, γ 1.4) — 1장 계산값


# ---------- 프란틀-마이어 함수와 그 역함수 ----------
def nu_of_mach(M, gamma=GAMMA):
    """프란틀-마이어 함수 ν(M), 라디안."""
    if M <= 1.0:
        return 0.0
    k = math.sqrt((gamma + 1.0) / (gamma - 1.0))
    return k * math.atan(math.sqrt((gamma - 1.0) / (gamma + 1.0) * (M * M - 1.0))) - math.atan(
        math.sqrt(M * M - 1.0))


def mach_of_nu(nu, gamma=GAMMA):
    """ν → M 역함수 (이분법)."""
    if nu <= 0.0:
        return 1.0
    lo, hi = 1.0, 50.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if nu_of_mach(mid, gamma) < nu:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def mach_angle(M):
    return math.asin(1.0 / M)


def isentropic_ratio(M, gamma=GAMMA):
    """A/A* (M ≥ 1)."""
    return (1.0 / M) * ((2.0 / (gamma + 1.0)) * (1.0 + (gamma - 1.0) / 2.0 * M * M)) ** (
        (gamma + 1.0) / (2.0 * (gamma - 1.0)))


def _line_intersect(p, a, q, b):
    """p에서 방향 a, q에서 방향 b인 두 직선의 교점. (단위벡터 a, b)"""
    # p + t a = q + s b
    det = a[0] * (-b[1]) - a[1] * (-b[0])
    if abs(det) < 1e-15:
        return None
    dx, dy = q[0] - p[0], q[1] - p[1]
    t = (dx * (-b[1]) - dy * (-b[0])) / det
    return (p[0] + t * a[0], p[1] + t * a[1])


def design_mln(M_exit=M_EXIT, n_char=N_CHAR, h_star=H_STAR, gamma=GAMMA):
    """마하 M_exit 평면 최소길이 노즐 — 벽면 좌표, 특성선 격자, 중심선 반사점."""
    nu_e = nu_of_mach(M_exit, gamma)
    theta_max = nu_e / 2.0
    dtheta = theta_max / n_char

    A = (0.0, h_star)          # 목 모서리
    rays = []                  # 팽창팬 C− 파 i = 1..N
    for i in range(1, n_char + 1):
        th = i * dtheta
        nu_i = th
        M_i = mach_of_nu(nu_i, gamma)
        mu_i = mach_angle(M_i)
        omega = th - mu_i      # 아래쪽(음의 각)
        # A에서 중심선 y=0 까지
        t = -h_star / math.sin(omega)
        C = (A[0] + t * math.cos(omega), 0.0)
        rays.append(dict(i=i, theta=th, nu=nu_i, M=M_i, mu=mu_i, omega=omega, C=C))

    nodes = []        # (i, j, x, y, theta, nu, M)
    waves = []        # 반사된 C+ 파 i: 마지막 점과 마지막 방향
    for i in range(1, n_char + 1):
        ri = rays[i - 1]
        P = ri["C"]
        theta_cur = 0.0
        nu_cur = 2.0 * ri["theta"]
        for j in range(i + 1, n_char + 1):
            rj = rays[j - 1]
            M_cur = mach_of_nu(nu_cur, gamma)
            alpha = theta_cur + mach_angle(M_cur)
            a = (math.cos(alpha), math.sin(alpha))
            b = (math.cos(rj["omega"]), math.sin(rj["omega"]))
            X = _line_intersect(P, a, A, b)
            nodes.append((i, j, X[0], X[1], theta_cur, nu_cur, M_cur))
            P = X
            theta_cur = rj["theta"] - ri["theta"]
            nu_cur = rj["theta"] + ri["theta"]
        M_last = mach_of_nu(nu_cur, gamma)
        alpha_last = theta_cur + mach_angle(M_last)
        waves.append(dict(i=i, P=P, alpha=alpha_last, theta=theta_cur, nu=nu_cur, M=M_last))

    # 벽면 — A에서 출발, 파 i가 닿을 때마다 θ_wall = θ_max − θ_i 로 꺾인다
    wall = [A]
    W = A
    for i in range(1, n_char + 1):
        wall_angle = theta_max - (i - 1) * dtheta
        a = (math.cos(wall_angle), math.sin(wall_angle))
        wv = waves[i - 1]
        b = (math.cos(wv["alpha"]), math.sin(wv["alpha"]))
        W = _line_intersect(W, a, wv["P"], b)
        wall.append(W)

    return dict(nu_e=nu_e, theta_max=theta_max, dtheta=dtheta, rays=rays, nodes=nodes,
                waves=waves, wall=wall, x_e=wall[-1][0], y_e=wall[-1][1],
                area_ratio_effective=wall[-1][1] / h_star)


def conical15(r_star=R_STAR, area_ratio=AREA_RATIO, half_deg=15.0, n=80):
    """축대칭 원추형 15° 반각 노즐(목에서 곧장 원뿔 — 비교용 단순형)."""
    r_e = r_star * math.sqrt(area_ratio)
    L = (r_e - r_star) / math.tan(math.radians(half_deg))
    pts = []
    for k in range(n + 1):
        x = L * k / n
        y = r_star + x * math.tan(math.radians(half_deg))
        pts.append((x, y, half_deg))
    return pts, L, r_e


def rao80(r_star=R_STAR, area_ratio=AREA_RATIO, bell_fraction=0.8, theta_n_deg=17.0,
          theta_e_deg=8.5, Ru_ratio=1.5, n=120):
    """축대칭 Rao 포물선 근사(80 % 벨) — 목 원호 + 포물선.

    θ_n, θ_e는 Sutton & Biblarz 표 3-4의 ε 2.0 · 80 % 행(17.0°, 8.5°)을 쓴다.
    (표는 ε 2부터 시작 — ε 1.69는 그보다 조금 작다.)
    """
    r_e = r_star * math.sqrt(area_ratio)
    L_cone = (r_e - r_star) / math.tan(math.radians(15.0))
    L = bell_fraction * L_cone
    tn = math.radians(theta_n_deg)
    te = math.radians(theta_e_deg)
    Ru = Ru_ratio * r_star
    pts = []
    # 1) 목 → 변곡점 N: 원호 (중심 (0, r*+Ru), 각 −90° → −90°+θn)
    n_arc = n // 3
    for k in range(n_arc + 1):
        ang = -math.pi / 2.0 + tn * k / n_arc
        x = Ru * math.cos(ang)
        y = r_star + Ru + Ru * math.sin(ang)
        # 벽 기울기 = 탄젠트 각
        slope_ang = math.degrees(ang + math.pi / 2.0)
        pts.append((x, y, slope_ang))
    x_n, y_n, _ = pts[-1]
    x_e, y_e = L, r_e
    # 2) 포물선 N → E: N·E 접선의 교점 Q를 지나는 2차 베지어
    tan_n, tan_e = math.tan(tn), math.tan(te)
    x_q = (y_e - y_n + tan_n * x_n - tan_e * x_e) / (tan_n - tan_e)
    y_q = y_n + tan_n * (x_q - x_n)
    n_par = n - n_arc
    for k in range(1, n_par + 1):
        t = k / n_par
        x = (1 - t) ** 2 * x_n + 2 * t * (1 - t) * x_q + t ** 2 * x_e
        y = (1 - t) ** 2 * y_n + 2 * t * (1 - t) * y_q + t ** 2 * y_e
        dx = 2 * (1 - t) * (x_q - x_n) + 2 * t * (x_e - x_q)
        dy = 2 * (1 - t) * (y_q - y_n) + 2 * t * (y_e - y_q)
        pts.append((x, y, math.degrees(math.atan2(dy, dx))))
    return pts, L, r_e


def main():
    d = design_mln()
    print("=== 평면 최소길이 노즐 (M_e %.1f, γ %.1f, N %d, h* %.0f mm) ===" %
          (M_EXIT, GAMMA, N_CHAR, H_STAR * 1e3))
    print("ν_e %.4f°, θ_max = ν_e/2 %.4f°, Δθ %.4f°" %
          (math.degrees(d["nu_e"]), math.degrees(d["theta_max"]), math.degrees(d["dtheta"])))
    print("벽면 끝 W_N = (%.3f mm, %.3f mm) → 길이 %.3f mm, 반높이비 %.4f (이론 %.4f)" %
          (d["x_e"] * 1e3, d["y_e"] * 1e3, d["x_e"] * 1e3, d["area_ratio_effective"], AREA_RATIO))
    print("특성선 격자점 %d, 중심선 반사점 %d, 벽면 꼭짓점 %d" %
          (len(d["nodes"]), len(d["rays"]), len(d["wall"])))
    print("첫 팽창파 방향(ω_1) %.2f°, 마지막 팽창파 방향(ω_N) %.2f°" %
          (math.degrees(d["rays"][0]["omega"]), math.degrees(d["rays"][-1]["omega"])))
    print("마지막 반사파 방향 %.2f° (= μ_e %.2f°), 출구 마하 %.4f" %
          (math.degrees(d["waves"][-1]["alpha"]), math.degrees(mach_angle(M_EXIT)),
           d["waves"][-1]["M"]))

    # --- 특성선 좌표 CSV ---
    out = os.path.join(HERE, "nozzle_moc_m2_coords.csv")
    n_wall_mid = 0
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["kind", "point", "x_mm", "y_mm", "theta_deg", "Mach", "nu_deg"])
        # 벽면
        for k, (x, y) in enumerate(d["wall"]):
            if k == 0:
                th, nu, M = math.degrees(d["theta_max"]), math.degrees(d["theta_max"]), \
                    mach_of_nu(d["theta_max"])
            else:
                th = math.degrees(d["theta_max"] - k * d["dtheta"])
                nu = math.degrees(d["theta_max"] + k * d["dtheta"])
                M = mach_of_nu(math.radians(nu))
            w.writerow(["wall", "W%d" % k, round(x * 1e3, 3), round(y * 1e3, 3),
                        round(th, 3), round(M, 4), round(nu, 3)])
        # 중심선 반사점
        for r in d["rays"]:
            w.writerow(["centerline", "C%d" % r["i"], round(r["C"][0] * 1e3, 3), 0.0,
                        0.0, round(mach_of_nu(2 * r["theta"]), 4), round(math.degrees(2 * r["theta"]), 3)])
        # 특성선 격자점
        for (i, j, x, y, th, nu, M) in d["nodes"]:
            w.writerow(["node", "N%d_%d" % (i, j), round(x * 1e3, 3), round(y * 1e3, 3),
                        round(math.degrees(th), 3), round(M, 4), round(math.degrees(nu), 3)])
    print("CSV 작성: nozzle_moc_m2_coords.csv (%d행)" % (len(d["wall"]) + len(d["rays"]) + len(d["nodes"]) + 1))

    # --- 비교 윤곽 CSV ---
    con_pts, L_con, r_e = conical15()
    rao_pts, L_rao, _ = rao80()
    out2 = os.path.join(HERE, "nozzle_contour_compare.csv")
    with open(out2, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["kind", "x_mm", "y_mm", "theta_deg"])
        for x, y, th in con_pts:
            w.writerow(["conical15", round(x * 1e3, 3), round(y * 1e3, 3), round(th, 2)])
        for x, y, th in rao_pts:
            w.writerow(["rao80", round(x * 1e3, 3), round(y * 1e3, 3), round(th, 2)])
        for (x, y) in d["wall"]:
            w.writerow(["moc_planar", round(x * 1e3, 3), round(y * 1e3, 3), ""])
    print("비교: 원추 15° L %.2f mm (r_e %.3f mm), Rao 80%% L %.2f mm — Rao는 원추의 %.0f %%, λ(원추) %.4f" %
          (L_con * 1e3, r_e * 1e3, L_rao * 1e3, 100.0 * L_rao / L_con,
           (1.0 + math.cos(math.radians(15.0))) / 2.0))
    print("CSV 작성: nozzle_contour_compare.csv (%d행)" %
          (len(con_pts) + len(rao_pts) + len(d["wall"]) + 1))
    # 표본 출력
    for k in (0, 15, 30, 45, 60):
        x, y = d["wall"][k]
        print("  W%-2d x %.3f mm  y %.3f mm  벽각 %.2f°" %
              (k, x * 1e3, y * 1e3, math.degrees(d["theta_max"]) - k * math.degrees(d["dtheta"])))


if __name__ == "__main__":
    main()
