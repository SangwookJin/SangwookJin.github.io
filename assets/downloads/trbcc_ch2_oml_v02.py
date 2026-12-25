#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""★ 챌린지 13장(초안) — TRBCC v0.2 기체 형상 정의서 · 3D 외형(OML) 생성기
   trbcc_ch2_oml_v02.py  →  trbcc_ch2_oml_v02.obj · trbcc_ch2_oml_stations.csv

무엇을 하나
  · 10장(trbcc_closed_sizing.py)의 기준선 480 kg · 11·12장의 닫힌 해 A(503.8 kg)에 맞춘
    '기체 형상 정의서 v0.2'의 외형(OML, Outer Mold Line)을 파라메트릭하게 만든다.
  · 기준 치수(입력보다 '정합'):
        L_ref 4.463 m · S_ref 1.0375 m² · AR 1.65 → b = √(AR·S_ref) = 1.3084 m
        S_wet 6.744 m² · A_cap 0.1437 m²(자유류 기준 포착 단면) · 둔두 R_n 25 mm
  · 챌린지 1(35 kg)은 같은 형상의 1/1.8597 스케일 사본이다:
        L 2.400 m · b 0.7036 m · S_ref 0.30 m² · S_wet 1.95 m² · AR 1.65
  · 절차
      ① 이중 델타(스트레이크 72° + 주익 60°, 직선 후연)의 스트레이크 끝 y_j를
         '면적 = S_ref'가 되도록 이분법으로 역산한다.
      ② 동체는 스테이션 표(반폭 w · 상단 z_top · 하단 z_bot)를 초타원(superellipse)
         단면으로 로프트한다. 앞전 램프는 θ = 8°(M 4.0에서 충격선–립 체결).
      ③ 젖은 면적 S_wet = ∫P(x)dx(동체) + 2×S_wing,exposed + 4×S_fin 을 수치 적분.
      ④ OBJ 메시(부품별 닫힌 다면체 4개: 동체 · 주익 · 캔트핀 좌/우)와
         스테이션 CSV를 쓴다.

실행  python3 trbcc_ch2_oml_v02.py      (표준 라이브러리만 · numpy 없음)
출력  trbcc_ch2_oml_v02.obj             (수 MB 아님 — 약 200 KB, 5자리)
      trbcc_ch2_oml_stations.csv
      콘솔: 정합 검산표(S_ref · S_wet · MAC · A_lip · 충격파 · 메시 통계)
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# =====================================================================
#  0. 기준 치수 (10장 사이징 · 11·12장 닫힌 해 A 와 같은 값)
# =====================================================================
L_REF = 4.463166          # m   전장 (= 4.20·(M0/400)^(1/3), M0 480 kg)
S_REF_TARGET = 1.037492   # m²  기준 날개 면적
S_WET_TARGET = 6.743699   # m²  젖은 면적 (8장 v0.1 1.95×1.8597²)
AR = 1.65                 # 가로세로비 (aero_db_v0.1 8장 확정값)
B_SPAN = math.sqrt(AR * S_REF_TARGET)          # 1.3084 m  정합 날개폭
A_CAP = 0.143719          # m²  자유류 기준 포착 단면 (η_cap 0.95 를 곱해 ṁ)
R_NOSE = 0.025            # m   둔두 반경 (12장 C/C+UHTC 캡 확정)
SCALE_CH1 = L_REF / 2.40  # 1.8597 — 챌린지 1(2.40 m)은 이 형상의 1/s 스케일
L1 = 2.400

# =====================================================================
#  1. 날개 — 이중 델타(cranked-arrow, 직선 후연)
#       스트레이크 앞전 후퇴각 72° · 주익 60° · 끝은 뾰족(현 0)
#       후연은 x_TE = (2.0/2.4)·L = 0.8333 L (챌린지 1의 2.00 m를 그대로 스케일)
# =====================================================================
SWEEP_STRAKE_DEG = 72.0
SWEEP_MAIN_DEG = 60.0
T72 = math.tan(math.radians(SWEEP_STRAKE_DEG))
T60 = math.tan(math.radians(SWEEP_MAIN_DEG))
HALF_SPAN = B_SPAN / 2.0            # 0.65419 m
X_TE = L_REF * (2.00 / 2.40)        # 3.7193 m  (날개 후연 · 챌린지 1 2.00 m)
X_APEX = X_TE - (T72 * HALF_SPAN)   # 1차 식 (스트레이크만) — 아래에서 y_j로 다시 계산
WING_Z = 0.10                       # m  날개 두께 중심선 높이
WING_TAU = 0.04                     # 두께비 4 % (다이아몬드 단면)


def wing_planform(yj):
    """y_j(스트레이크→주익 이음)를 받아 날개 평면형을 돌려준다."""
    x_apex = X_TE - (T72 * yj + T60 * (HALF_SPAN - yj))
    return x_apex


def wing_area(yj):
    """직선 후연 x_TE 기준 · 이중 델타의 총면적(중심선까지) — 닫힌 식.
       앞전 꼭짓점 x_apex = X_TE − (t72·yj + t60·(h−yj)) 이므로
       S = 2[ (X_TE − x_apex)·h − (½t72·yj² + t72·yj(h−yj) + ½t60(h−yj)²) ]."""
    hh = HALF_SPAN
    len_apex_te = T72 * yj + T60 * (hh - yj)
    under = (0.5 * T72 * yj * yj
             + T72 * yj * (hh - yj)
             + 0.5 * T60 * (hh - yj) ** 2)
    return 2.0 * (len_apex_te * hh - under)


def solve_yj(target_area):
    """면적 = target_area 가 되는 스트레이크 끝 y_j — 이분법."""
    lo, hi = 1e-6, HALF_SPAN - 1e-6
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if wing_area(mid) < target_area:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# =====================================================================
#  2. 동체 — 스테이션 표 (x, 반폭 w, 상단 z_top, 하단 z_bot)  [m]
#       x=0 기수 끝(둔두 R 25 mm) · z=0 기수축
#       전압축 램프: x 0.85 → 1.75, θ = 8° (z_top 0.071 → 0.1995)
#       립 평면: x 1.79 (카울 상단 0.4095 → 립 높이 0.210) · 배면 2D 흡입구 폭 0.330
#       후미: 하단은 6.0° 단일팽창 램프(SERN) · 상단은 카울
# =====================================================================
BODY_STATIONS = [
    # x      w       z_top    z_bot    구역
    (0.000, 0.0000, 0.0000, 0.0000, "기수 끝(둔두 중심)"),
    (0.025, 0.0250, 0.0250, -0.0250, "기수 캡 R25"),
    (0.250, 0.0700, 0.0410, -0.0470, "전동체"),
    (0.600, 0.1180, 0.0560, -0.0760, "전동체"),
    (0.850, 0.1500, 0.0710, -0.0900, "전압축 램프 시작"),
    (1.750, 0.1760, 0.1995, -0.1140, "램프 끝(θ 8°)"),
    (1.790, 0.1760, 0.4095, -0.1150, "립 평면(카울)"),
    (2.400, 0.1800, 0.4100, -0.1280, "최대 단면"),
    (3.200, 0.1760, 0.3900, -0.1420, "동체"),
    (3.550, 0.1720, 0.3600, -0.1480, "SERN 목(램프 시작)"),
    (3.950, 0.1680, 0.3100, -0.1060, "SERN 램프(6°)"),
    (L_REF, 0.1450, 0.2200, -0.0520, "SERN 출구"),
]
SUPER_N = 2.6                     # 단면 초타원 지수 |y/w|^n + |(z−zc)/h|^n = 1
RAMP_THETA_DEG = 8.0
RAMP_X0, RAMP_X1 = 0.850, 1.750   # 램프 길이 L_r = 0.900 m
INLET_W = 0.330                   # m  배면 2D 흡입구 폭
LIP_X = 1.790
LIP_H = 0.4095 - 0.1995           # 0.210 m  립 높이(램프 끝 → 카울 립)

# =====================================================================
#  3. 꼬리 날개 — 캔트핀 2장 (바깥으로 30° 기울임)
# =====================================================================
FIN_CANT_DEG = 30.0
FIN_ROOT_X0, FIN_ROOT_X1 = 3.300, 4.000    # 근현 0.70 m
FIN_TIP_X0, FIN_TIP_X1 = 3.660, 3.940      # 말현 0.28 m (앞전 후퇴 45°)
FIN_SPAN = 0.380                           # m  핀 스팬(기울인 방향)
FIN_ROOT_Y, FIN_ROOT_Z = 0.090, 0.255      # 근호 위치(동체 안쪽에 15 mm 묻힘)
FIN_TAU = 0.04


# =====================================================================
#  유틸 — 초타원 단면
# =====================================================================
def _interp(x, col):
    xs = [s[0] for s in BODY_STATIONS]
    vs = [s[col] for s in BODY_STATIONS]
    if x <= xs[0]:
        return vs[0]
    for i in range(1, len(xs)):
        if x <= xs[i]:
            f = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            return vs[i - 1] + f * (vs[i] - vs[i - 1])
    return vs[-1]


def body_w(x):
    return _interp(x, 1)


def body_zt(x):
    return _interp(x, 2)


def body_zb(x):
    return _interp(x, 3)


def section_points(x, nseg=72, n=SUPER_N):
    """x 단면의 닫힌 폴리곤 (y, z) — 초타원. 반시계 방향."""
    w = body_w(x)
    zt, zb = body_zt(x), body_zb(x)
    zc = 0.5 * (zt + zb)
    hh = 0.5 * (zt - zb)
    e = 2.0 / n
    pts = []
    for i in range(nseg):
        t = 2.0 * math.pi * i / nseg
        ct, st = math.cos(t), math.sin(t)
        y = w * (abs(ct) ** e) * (1.0 if ct >= 0 else -1.0)
        z = zc + hh * (abs(st) ** e) * (1.0 if st >= 0 else -1.0)
        pts.append((y, z))
    return pts


def perimeter_area(x, nseg=720):
    pts = section_points(x, nseg)
    per = 0.0
    area = 0.0
    for i in range(nseg):
        y1, z1 = pts[i]
        y2, z2 = pts[(i + 1) % nseg]
        per += math.hypot(y2 - y1, z2 - z1)
        area += 0.5 * (y1 * z2 - y2 * z1)
    return per, abs(area)


def _trapz(y, x):
    s = 0.0
    for i in range(1, len(x)):
        s += 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1])
    return s


# =====================================================================
#  경사 충격파 (θ–β–M) — 전압축 램프 · 충격선–립 체결 · 포착 비
# =====================================================================
def theta_beta_M(M, theta_deg, gamma=1.4):
    """약한 충격파 해 β[deg]. θ–β–M 관계식의 표준 꼴."""
    th = math.tan(math.radians(theta_deg))
    mu = math.asin(1.0 / M)
    def f(b):
        sb = math.sin(b)
        return (2.0 / math.tan(b)) * (M * M * sb * sb - 1.0) / (M * M * (gamma + math.cos(2 * b)) + 2.0) - th
    # 약한 충격파 가지: β = μ 에서 f<0, β 가 커지며 처음 f=0 을 지나는 곳
    n = 20000
    b_prev = mu + 1e-9
    f_prev = f(b_prev)
    for i in range(1, n + 1):
        b = mu + (math.radians(89.0) - mu) * i / n
        fb = f(b)
        if fb >= 0.0:
            lo, hi = b_prev, b
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if f(mid) < 0.0:
                    lo = mid
                else:
                    hi = mid
            return math.degrees(0.5 * (lo + hi))
        b_prev, f_prev = b, fb
    raise ValueError("no weak-shock solution (theta too large for M=%.2f)" % M)


def shock_state(M, beta_deg, theta_deg, gamma=1.4):
    """경사 충격파 뒤의 상태와 유동압축비 σ = ρ₂V₂cosθ/(ρ∞V∞)."""
    b = math.radians(beta_deg)
    th = math.radians(theta_deg)
    mn1 = M * math.sin(b)
    p21 = 1.0 + 2.0 * gamma / (gamma + 1.0) * (mn1 * mn1 - 1.0)
    r21 = (gamma + 1.0) * mn1 * mn1 / ((gamma - 1.0) * mn1 * mn1 + 2.0)
    t21 = p21 / r21
    mn2sq = (1.0 + 0.5 * (gamma - 1.0) * mn1 * mn1) / (gamma * mn1 * mn1 - 0.5 * (gamma - 1.0))
    mn2 = math.sqrt(mn2sq)
    m2 = mn2 / math.sin(b - th)
    pt21 = ((gamma + 1.0) * mn1 * mn1 / ((gamma - 1.0) * mn1 * mn1 + 2.0)) ** (gamma / (gamma - 1.0)) \
        * ((gamma + 1.0) / (2.0 * gamma * mn1 * mn1 - (gamma - 1.0))) ** (1.0 / (gamma - 1.0))
    v2v1 = (m2 / M) * math.sqrt(t21)
    sigma = r21 * v2v1 * math.cos(th)
    return dict(beta=beta_deg, mn1=mn1, p21=p21, r21=r21, t21=t21, m2=m2, pt21=pt21, v2v1=v2v1, sigma=sigma)


# =====================================================================
#  적분 — 날개(면적·MAC·노출 면적) · 동체(젖은 면적·체적) · 항력 기준
# =====================================================================
def wing_props(yj):
    """이중 델타: 총면적 · MAC · x_LE_MAC · ¼MAC · 면적 중심 · 노출 면적."""
    xa = wing_planform(yj)
    n = 200000
    dy = HALF_SPAN / n
    s = m1 = m2 = mxle = mxmid = 0.0
    for i in range(n):
        y = (i + 0.5) * dy
        xle = wing_le_y(xa, yj, y)
        c = X_TE - xle
        wgt = 2.0 * dy
        s += c * wgt
        m1 += c * c * wgt
        m2 += c * wgt
        mxle += xle * c * wgt
        mxmid += (xle + 0.5 * c) * c * wgt
    mac = m1 / s
    x_lemac = mxle / s            # 면적 가중 앞전(캠버선이 아니라 'MAC 앞전 점')
    x_qc = x_lemac + 0.25 * mac
    x_cent = mxmid / s
    return dict(x_apex=xa, area=s, mac=mac, x_lemac=x_lemac, x_qc=x_qc, x_centroid=x_cent)


def wing_le_y(xa, yj, y):
    if y <= yj:
        return xa + T72 * y
    return xa + T72 * yj + T60 * (y - yj)


def wing_exposed(yj, xa, n=2400):
    """동체 스킨 바깥으로 드러난 날개 면적과 그 중심 (y ≥ w_body(x))."""
    dy = HALF_SPAN / n
    area = 0.0
    mx = 0.0
    for i in range(n):
        y = (i + 0.5) * dy
        xle = wing_le_y(xa, yj, y)
        # [xle, X_TE] 를 잘게 나눠 동체 반폭보다 바깥인 부분만 센다
        mm = 120
        h = (X_TE - xle) / mm
        for j in range(mm):
            x = xle + (j + 0.5) * h
            if body_w(x) < y:
                area += 2.0 * dy * h
                mx += 2.0 * dy * h * x
    return area, (mx / area if area else 0.0)


def body_integrals(n=6000):
    """동체 젖은 면적 · 체적 · 젖은 면적 중심 · 체적 중심."""
    x0, x1 = 0.025, L_REF
    dx = (x1 - x0) / n
    sw = vol = msw = mvol = 0.0
    for i in range(n):
        x = x0 + (i + 0.5) * dx
        per, ar = perimeter_area(x, 360)
        sw += per * dx
        vol += ar * dx
        msw += x * per * dx
        mvol += x * ar * dx
    return sw, vol, msw / sw, mvol / vol


def fin_props():
    area = 0.5 * ((FIN_ROOT_X1 - FIN_ROOT_X0) + (FIN_TIP_X1 - FIN_TIP_X0)) * FIN_SPAN
    return area


# =====================================================================
#  메시 (OBJ) — 부품별 닫힌 다면체 4개
# =====================================================================
def _ring_body(x, nseg):
    pts = section_points(x, nseg)
    return [(y, z) for (y, z) in pts]


def build_body_mesh(nx=40, nseg=36):
    """동체: x 스테이션 링 + 기수 팬 + 꼬리 캡. (verts, faces)"""
    x0 = 0.025
    xs = [0.025, 0.05, 0.10, 0.15, 0.20, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85,
          1.00, 1.15, 1.30, 1.45, 1.60, 1.72, 1.750, 1.765, 1.790, 1.90, 2.10, 2.25,
          2.40, 2.60, 2.80, 3.00, 3.20, 3.38, 3.55, 3.75, 3.95, 4.10, 4.25, 4.36, L_REF]
    xs = [x for x in xs if x <= L_REF]
    verts = []
    faces = []
    # 기수 팬 중심 (0,0,0)
    verts.append((0.0, 0.0, 0.0))
    ring_start = []
    for x in xs:
        ring_start.append(len(verts))
        for (y, z) in _ring_body(x, nseg):
            verts.append((x, y, z))
    nr = len(xs)
    # 기수 팬
    r0 = ring_start[0]
    for j in range(nseg):
        j2 = (j + 1) % nseg
        faces.append((0, r0 + j, r0 + j2))
    # 링 사이
    for k in range(nr - 1):
        a = ring_start[k]
        b = ring_start[k + 1]
        for j in range(nseg):
            j2 = (j + 1) % nseg
            faces.append((a + j, b + j, b + j2))
            faces.append((a + j, b + j2, a + j2))
    # 꼬리 캡 (중심점)
    c = len(verts)
    xl = xs[-1]
    verts.append((xl, 0.0, 0.5 * (body_zt(xl) + body_zb(xl))))
    rl = ring_start[-1]
    for j in range(nseg):
        j2 = (j + 1) % nseg
        faces.append((c, rl + j2, rl + j))
    return verts, faces


def _wing_mesh(yj, nspan=14, tau=WING_TAU, zc=WING_Z, nx_chord=2):
    """주익: 다이아몬드 단면(ξ=0, 0.5, 1) · 스팬 방향 스트립 · 루트 캡 · 끝점 팬."""
    xa = wing_planform(yj)
    ys = []
    y_root = 0.060
    for i in range(nspan + 1):
        ys.append(y_root + (HALF_SPAN - y_root) * i / nspan)
    verts = []
    faces = []
    rows = []   # (le, mid_up, mid_lo, te)
    for y in ys[:-1]:
        xle = wing_le_y(xa, yj, y)
        c = X_TE - xle
        t = tau * c
        l = len(verts)
        verts.append((xle, y, zc))
        verts.append((xle + 0.5 * c, y, zc + 0.5 * t))
        verts.append((xle + 0.5 * c, y, zc - 0.5 * t))
        verts.append((X_TE, y, zc))
        rows.append(l)
    tip = len(verts)
    verts.append((X_TE, HALF_SPAN, zc))
    for i in range(len(rows) - 1):
        a = rows[i]
        b = rows[i + 1]
        # 위 표면: LE–mid_up, mid_up–TE
        faces.append((a + 0, a + 1, b + 1)); faces.append((a + 0, b + 1, b + 0))
        faces.append((a + 1, a + 3, b + 3)); faces.append((a + 1, b + 3, b + 1))
        # 아래 표면
        faces.append((a + 0, b + 2, a + 2)); faces.append((a + 0, b + 0, b + 2))
        faces.append((a + 2, b + 3, a + 3)); faces.append((a + 2, b + 2, b + 3))
    # 끝 팬 (경계 고리 a0→a1→a3→a2→a0 의 반대 방향)
    a = rows[-1]
    for tri in [(a + 2, a + 0, tip), (a + 3, a + 2, tip), (a + 1, a + 3, tip), (a + 0, a + 1, tip)]:
        faces.append(tri)
    # 루트 캡 (경계 고리 a0→a1→a3→a2→a0 의 반대 방향 → a0→a2→a3→a1)
    a = rows[0]
    faces.append((a + 0, a + 3, a + 1))
    faces.append((a + 0, a + 2, a + 3))
    return verts, faces


def _fin_mesh(sign, nspan=8, tau=FIN_TAU):
    """캔트핀: 스팬 방향 스트립 + 루트 캡 + 말단 캡. sign=+1 오른쪽, -1 왼쪽(거울)."""
    cant = math.radians(FIN_CANT_DEG)
    dy, dz = math.sin(cant), math.cos(cant)
    verts = []
    faces = []
    rows = []
    for i in range(nspan + 1):
        s = FIN_SPAN * i / nspan
        f = s / FIN_SPAN
        x0 = FIN_ROOT_X0 + f * (FIN_TIP_X0 - FIN_ROOT_X0)
        x1 = FIN_ROOT_X1 + f * (FIN_TIP_X1 - FIN_ROOT_X1)
        c = x1 - x0
        t = tau * c
        y = FIN_ROOT_Y + s * dy
        z = FIN_ROOT_Z + s * dz
        l = len(verts)
        verts.append((x0, y, z))
        verts.append((x0 + 0.5 * c, y + 0.5 * t, z + 0.5 * t))
        verts.append((x0 + 0.5 * c, y - 0.5 * t, z - 0.5 * t))
        verts.append((x1, y, z))
        rows.append(l)
    for i in range(len(rows) - 1):
        a = rows[i]
        b = rows[i + 1]
        faces.append((a + 0, a + 1, b + 1)); faces.append((a + 0, b + 1, b + 0))
        faces.append((a + 1, a + 3, b + 3)); faces.append((a + 1, b + 3, b + 1))
        faces.append((a + 0, b + 2, a + 2)); faces.append((a + 0, b + 0, b + 2))
        faces.append((a + 2, b + 3, a + 3)); faces.append((a + 2, b + 2, b + 3))
    # 루트 캡 · 말단 캡 (사각형 LE→mid_up→TE→mid_lo)
    for row, flip in ((rows[0], True), (rows[-1], False)):
        if not flip:
            faces.append((row + 0, row + 1, row + 3))
            faces.append((row + 0, row + 3, row + 2))
        else:
            faces.append((row + 0, row + 3, row + 1))
            faces.append((row + 0, row + 2, row + 3))
    if sign < 0:
        verts = [(x, -y, z) for (x, y, z) in verts]
        faces = [(a, c, b) for (a, b, c) in faces]
    return verts, faces


def _orient(verts, faces):
    """닫힌 메시의 부호 있는 부피가 양(바깥 법선)이 되게 권선을 고른다."""
    bad, vol = watertight(verts, faces)
    if vol < 0.0:
        faces = [(a, c, b) for (a, b, c) in faces]
    return faces


def _mirror_y(verts, faces):
    v2 = [(x, -y, z) for (x, y, z) in verts]
    f2 = [(a, c, b) for (a, b, c) in faces]
    return v2, f2


def build_all():
    yj = solve_yj(S_REF_TARGET)
    parts = []
    vb, fb = build_body_mesh()
    parts.append(("body", vb, _orient(vb, fb)))
    vw, fw = _wing_mesh(yj)
    parts.append(("wing_r", vw, _orient(vw, fw)))
    vwl, fwl = _mirror_y(vw, fw)
    parts.append(("wing_l", vwl, _orient(vwl, fwl)))
    vfr, ffr = _fin_mesh(+1)
    parts.append(("fin_r", vfr, _orient(vfr, ffr)))
    vfl, ffl = _fin_mesh(-1)
    parts.append(("fin_l", vfl, _orient(vfl, ffl)))
    return yj, parts


def watertight(verts, faces):
    """모든 모서리가 정확히 2개 면에 공유되는가 + 부호 있는 부피."""
    edges = {}
    for f in faces:
        for a, b in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
            k = (a, b) if a < b else (b, a)
            edges[k] = edges.get(k, 0) + 1
    bad = sum(1 for v in edges.values() if v != 2)
    # 권선 일관성: 방향 있는 모서리가 정확히 1번씩 나와야 한다
    de = {}
    for f in faces:
        for a, b in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
            de[(a, b)] = de.get((a, b), 0) + 1
    bad += sum(1 for k, v in de.items() if v != 1 or de.get((k[1], k[0]), 0) != 1)
    vol = 0.0
    for f in faces:
        x1, y1, z1 = verts[f[0]]
        x2, y2, z2 = verts[f[1]]
        x3, y3, z3 = verts[f[2]]
        vol += (x1 * (y2 * z3 - y3 * z2) - y1 * (x2 * z3 - x3 * z2) + z1 * (x2 * y3 - x3 * y2)) / 6.0
    return bad, vol


def write_obj(path, parts):
    lines = ["# TRBCC v0.2 OML (Outer Mold Line) — ★ 챌린지 13장 형상 정의서 v0.2",
             "# units: metre · x: 0 = nose tip, +x aft; y: right; z: up (nose axis z=0)",
             "# L 4.463166 · b 1.308382 · S_ref 1.037492 m2 · S_wet ~ 6.74 m2 · R_n 0.025",
             "# components: body, wing_r, wing_l, fin_r, fin_l — each a closed (watertight) solid"]
    off = 1
    for name, verts, faces in parts:
        lines.append("o %s" % name)
        for (x, y, z) in verts:
            lines.append("v %.5f %.5f %.5f" % (x, y, z))
        for (a, b, c) in faces:
            lines.append("f %d %d %d" % (a + off, b + off, c + off))
        off += len(verts)
    open(path, "w", encoding="utf-8").write("\n".join(lines) + "\n")


def write_stations_csv(path, yj):
    xlist = [0.000, 0.025, 0.100, 0.250, 0.400, 0.600, 0.850, 1.000, 1.200, 1.400, 1.600,
             1.750, 1.790, 2.000, 2.200, 2.400, 2.600, 2.800, 3.000, 3.200, 3.400, 3.550,
             3.700, 3.800, 3.950, 4.100, 4.250, 4.400, L_REF]
    out = ["# TRBCC v0.2 OML station table — ★ 챌린지 13장 형상 정의서 v0.2 (trbcc_ch2_oml_v02.py)",
           "# x=0 nose tip (blunt R 0.025 m), +x aft; w = body half width; z_top/z_bot = upper/lower OML",
           "# area = superellipse cross-section area (n=2.6); perim = OML perimeter; cum = integral of perim (body wetted)",
           "x_m,x_over_L,half_width_m,z_top_m,z_bot_m,height_m,area_m2,perimeter_m,cum_wetted_body_m2,region"]
    xs_prev = None
    cum = 0.0
    prev = None
    for x in xlist:
        if x == 0.0:
            w = zt = zb = 0.0
            area = per = 0.0
            reg = "기수 끝(둔두 중심 · R_n 25 mm)"
        else:
            w, zt, zb = body_w(x), body_zt(x), body_zb(x)
            per, area = perimeter_area(x, 720)
            reg = "기수 캡" if x <= 0.025 else ""
            if x == 0.85: reg = "전압축 램프 시작(θ 8°)"
            if x == 1.75: reg = "램프 끝"
            if x == 1.79: reg = "립 평면(카울 상단 · 립 높이 0.210)"
            if x == 2.40: reg = "최대 단면(폭 0.360 × 높이 0.538)"
            if x == 3.55: reg = "SERN 목(하단 램프 시작)"
            if x == L_REF: reg = "SERN 출구(폭 0.290 × 높이 0.272)"
        if prev is not None:
            cum += 0.5 * (per + prev[0]) * (x - prev[1])
        prev = (per, x)
        out.append("%.3f,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f,%.4f,%.4f,%s" % (
            x, x / L_REF, w, zt, zb, zt - zb, area, per, cum, reg))
    # 요약 블록
    wp = wing_props(yj)
    sexp, xexp = wing_exposed(yj, wp["x_apex"], n=1200)
    fa = fin_props()
    sw, vol, xsw, xvol = body_integrals(2000)
    out += ["# --- SUMMARY ---",
            "# group,item,value,unit,note",
            "SUMMARY,L_ref,%.6f,m,sizing baseline" % L_REF,
            "SUMMARY,b_span,%.6f,m,sqrt(AR*S_ref)" % B_SPAN,
            "SUMMARY,AR,%.2f,-,aero_db_v0.1" % AR,
            "SUMMARY,S_ref_gross_wing,%.5f,m2,integral 2*int c(y)dy (target %.5f)" % (wp["area"], S_REF_TARGET),
            "SUMMARY,MAC,%.4f,m,(2/S)*int c^2 dy" % wp["mac"],
            "SUMMARY,x_LE_MAC,%.4f,m,%.1f%% L" % (wp["x_lemac"], 100 * wp["x_lemac"] / L_REF),
            "SUMMARY,x_quarter_MAC,%.4f,m,%.1f%% L" % (wp["x_qc"], 100 * wp["x_qc"] / L_REF),
            "SUMMARY,S_wing_exposed,%.4f,m2,outside body skin" % sexp,
            "SUMMARY,S_wing_wetted,%.4f,m2,2*S_wing_exposed (thin diamond 4%%)" % (2 * sexp),
            "SUMMARY,S_fin_each,%.4f,m2,root 0.70 tip 0.28 span 0.38 canted 30deg" % fa,
            "SUMMARY,S_fin_wetted,%.4f,m2,4*S_fin (2 fins x 2 sides)" % (4 * fa),
            "SUMMARY,S_body_wetted,%.4f,m2,int P(x)dx x=0.025..L" % sw,
            "SUMMARY,S_wet_total,%.4f,m2,body+wing+fins (target %.4f ; err %+.2f%%)" % (
                sw + 2 * sexp + 4 * fa, S_WET_TARGET, 100 * ((sw + 2 * sexp + 4 * fa) / S_WET_TARGET - 1)),
            "SUMMARY,volume_body,%.4f,m3,int A(x)dx" % vol,
            "SUMMARY,x_centroid_body,%.4f,m,wetted-area centroid" % xsw,
            "SUMMARY,A_exit,%.4f,m2,SERN exit section" % perimeter_area(L_REF)[1],
            "SUMMARY,A_lip,%.4f,m2,inlet face 0.330 x 0.210" % (INLET_W * LIP_H),
            "SUMMARY,A_cap_target,%.6f,m2,freestream capture area (sizing)" % A_CAP,
            "SUMMARY,y_j_strake,%.4f,m,strake-main junction half span" % yj,
            "SUMMARY,x_apex_wing,%.4f,m,wing leading-edge apex" % wp["x_apex"]]
    open(path, "w", encoding="utf-8").write("\n".join(out) + "\n")


def main():
    yj = solve_yj(S_REF_TARGET)
    wp = wing_props(yj)
    sexp, xexp = wing_exposed(yj, wp["x_apex"])
    fa = fin_props()
    sw, vol, xsw, xvol = body_integrals()
    tot = sw + 2 * sexp + 4 * fa
    print("=" * 72)
    print(" TRBCC v0.2 OML — ★ 챌린지 13장 형상 정의서 v0.2")
    print("=" * 72)
    print(" L_ref            %.4f m      (챌린지 1 = %.3f m · 스케일 1/%.4f)" % (L_REF, L1, SCALE_CH1))
    print(" AR 1.65 → b      %.4f m      (챌린지 1 %.4f m)" % (B_SPAN, B_SPAN / SCALE_CH1))
    print(" ----- 날개 이중 델타 (72° / 60°) -----")
    print("  y_j (스트레이크 끝) %.4f m   이음 x %.4f m   끝 (x_TE %.4f, y ±%.4f)" % (
        yj, wp["x_apex"] + T72 * yj, X_TE, HALF_SPAN))
    print("  앞전 꼭짓점 x      %.4f m" % wp["x_apex"])
    print("  S_ref(총) %.5f m²  (목표 %.5f, %+.3f %%)" % (
        wp["area"], S_REF_TARGET, 100 * (wp["area"] / S_REF_TARGET - 1)))
    print("  MAC %.4f m   x_LE_MAC %.4f (%.1f %%)   x_¼MAC %.4f (%.1f %%)   면적중심 %.3f" % (
        wp["mac"], wp["x_lemac"], 100 * wp["x_lemac"] / L_REF, wp["x_qc"],
        100 * wp["x_qc"] / L_REF, wp["x_centroid"]))
    print("  노출 날개 %.4f m² (wicked 2× %.4f)   핀 1장 %.4f m² (4× %.4f)" % (
        sexp, 2 * sexp, fa, 4 * fa))
    print(" ----- 동체 -----")
    print("  젖은 면적 %.4f m²   체적 %.4f m³   (젖은면 중심 x %.3f · 체적 중심 x %.3f)" % (
        sw, vol, xsw, xvol))
    print("  최대 단면 폭 %.3f × 높이 %.3f (x 2.40)   출구 폭 %.3f × 높이 %.3f · A_exit %.4f" % (
        2 * body_w(2.40), body_zt(2.40) - body_zb(2.40), 2 * body_w(L_REF),
        body_zt(L_REF) - body_zb(L_REF), perimeter_area(L_REF)[1]))
    print(" ----- 젖은 면적 검산 -----")
    print("  동체 %.4f + 날개 %.4f + 핀 %.4f = %.4f m²  vs 목표 %.4f → %+.2f %%" % (
        sw, 2 * sexp, 4 * fa, tot, S_WET_TARGET, 100 * (tot / S_WET_TARGET - 1)))
    print(" ----- 전압축 램프 · 흡입구 -----")
    print("  θ %.1f° · L_r %.3f m (x %.3f→%.3f) · 립 x %.3f · h_lip %.3f m · 폭 %.3f → A_lip %.4f m²" % (
        RAMP_THETA_DEG, RAMP_X1 - RAMP_X0, RAMP_X0, RAMP_X1, LIP_X, LIP_H, INLET_W, INLET_W * LIP_H))
    tb = math.radians(math.degrees(math.atan(math.tan(math.radians(RAMP_THETA_DEG)) + LIP_H / (RAMP_X1 - RAMP_X0))))
    # 충격선–립 체결 β (기하) → 같은 θ·β를 주는 M 을 찾는다
    beta_sol = math.degrees(math.atan(math.tan(math.radians(RAMP_THETA_DEG)) + LIP_H / (RAMP_X1 - RAMP_X0)))
    lo, hi = 1.5, 8.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if theta_beta_M(mid, RAMP_THETA_DEG) > beta_sol:
            lo = mid
        else:
            hi = mid
    M_sol = 0.5 * (lo + hi)
    print("  충격선–립 체결: tanβ = tanθ + h_lip/L_r = %.4f → β %.2f° → M %.2f" % (
        math.tan(math.radians(beta_sol)), beta_sol, M_sol))
    for M in (4.0, 5.0, 6.0, 10.0):
        b = theta_beta_M(M, RAMP_THETA_DEG)
        st = shock_state(M, b, RAMP_THETA_DEG)
        print("  M %4.1f: β %5.2f°  p2/p1 %5.2f  ρ2/ρ1 %4.2f  T2/T1 %4.2f  M2 %4.2f  pt2/pt1 %.3f  σ %.3f → A_cap(σ·A_lip) %.4f" % (
            M, b, st["p21"], st["r21"], st["t21"], st["m2"], st["pt21"], st["sigma"],
            st["sigma"] * INLET_W * LIP_H))
    # 스테이션 CSV · OBJ
    csv_path = os.path.join(HERE, "trbcc_ch2_oml_stations.csv")
    write_stations_csv(csv_path, yj)
    parts = build_all()[1]
    obj_path = os.path.join(HERE, "trbcc_ch2_oml_v02.obj")
    write_obj(obj_path, parts)
    print(" ----- 메시 -----")
    nv = sum(len(p[1]) for p in parts)
    nf = sum(len(p[2]) for p in parts)
    for name, v, f in parts:
        bad, vv = watertight(v, f)
        print("  %-7s verts %5d  faces %5d  비다양체(edge≠2) %d  부피 %+.4f m³" % (name, len(v), len(f), bad, vv))
    print("  합계 verts %d faces %d · OBJ %.0f KB · CSV %.1f KB" % (
        nv, nf, os.path.getsize(obj_path) / 1024.0, os.path.getsize(csv_path) / 1024.0))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
