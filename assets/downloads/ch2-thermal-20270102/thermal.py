# -*- coding: utf-8 -*-
"""thermal.py — 별도 장 ⑥ (2027-01-02) 열 관리 모듈

 · ① 공력 가열: Sutton–Graves 정체점 열유속 · 복사 평형 온도 · 누적 열부하
 · ② 둔두 항력: 수정 뉴턴 구형 캡 (spherically blunted cone) 이론 + 상한(원판)
 · ③ 연소기 내부 Bartz 대류 열유속 (재생냉각)
 · ④ 부위별 1-D 일시 열전도 + 복사 경계 TPS 두께 (양함수 미분 · bisection)

표준 라이브러리만 사용.
"""
import math

SIGMA = 5.670374419e-8
K_SUTTON = 1.83e-4
G0 = 9.80665

# ============================================================================ 복사
def T_rad(q, eps=0.85):
    """복사 평형 온도 [K] — q = ε σ T⁴."""
    if q <= 0.0:
        return 0.0
    return (q / (eps * SIGMA)) ** 0.25


def q_from_T(T, eps=0.85):
    """복사 평형 열유속 [W/m²] at T [K]."""
    return eps * SIGMA * T ** 4


# ============================================================================ 공력 가열
def sutton_graves(rho, V, Rn):
    """정체점 열유속 [W/m²] — q_w = K √(ρ/R_n) V³ (Sutton–Graves, K 1.83e-4)."""
    if V <= 1.0 or rho <= 0.0:
        return 0.0
    return K_SUTTON * math.sqrt(rho / Rn) * V ** 3


def dcd_blunt_nose(Rn, S_ref, theta_deg=8.0, cp_max=1.9, Rn_ref=0.002, upper=False):
    """둔두 반경 R_n 의 증가가 만드는 조파 항력 계수 증분 ΔC_D (R_n_ref 대비).

    수정 뉴턴 (modified Newtonian) 구형 캡 + 원뿔대 (spherically blunted cone) 이론.
      Cp = Cp_max cos²φ (φ = 표면 법선과 자유류의 각)
      구형 캡: D_cap = q Cp_max (π R_n²/2)(1 − cos⁴θ)
      원뿔대:  D_cone = q Cp_max sin²θ π (R_b² − R_n² sin²θ)
      뾰족 원뿔: D_sharp = q Cp_max sin²θ π R_b²
      → ΔD/q = Cp_max π R_n² [ (1 − cos⁴θ)/2 − sin⁴θ ]
    upper=True 이면 보수 상한 — 둔두 정면 원판 전체 π R_n² 가 새 항력이라고 본다.
    """
    if upper:
        return cp_max * math.pi * (Rn * Rn - Rn_ref * Rn_ref) / S_ref
    th = math.radians(theta_deg)
    c4 = math.cos(th) ** 4
    s4 = math.sin(th) ** 4
    k = 0.5 * (1.0 - c4) - s4
    return cp_max * math.pi * (Rn * Rn - Rn_ref * Rn_ref) * k / S_ref


# ============================================================================ 기체 물성 (연소 가스 근사)
def mu_gas(T):
    """Sutherland 점성 [Pa·s] (공기 근사)."""
    return 1.458e-6 * T ** 1.5 / (T + 110.4)


def cp_gas(T):
    """연소 가스 정압비열 [J/(kg·K)] 1차 근사 (연소 생성물, 1000~2600 K)."""
    return 1100.0 + 0.32 * T


def k_gas(T):
    """열전도율 [W/(m·K)] 1차 근사."""
    return 0.020 + 6.0e-5 * T


def Pr_gas(T):
    return mu_gas(T) * cp_gas(T) / k_gas(T)


# ============================================================================ Bartz 대류 (내벽)
def bartz_h(D_t, p_c, c_star, T_wg, T_0, M_flow=0.3, A_t_over_A=1.0, rc_ratio=2.5, gamma=1.3):
    """Bartz (1957) 대류 열전달 계수 h_g [W/(m²·K)] — Sutton 8식 형태.

    h_g = (0.026/D_t^0.2)(μ^0.2 c_p / Pr^0.6)(p_c/c*)^0.8 (D_t/r_c)^0.1 (A_t/A)^0.9 σ
    σ   = 1 / { [ ½ (T_wg/T_0)(1 + (γ−1)/2 M²) + ½ ]^0.68 [1 + (γ−1)/2 M²]^0.12 }
    가스 물성은 T_0 기준.
    """
    T = T_0
    mu = mu_gas(T)
    cp = cp_gas(T)
    Pr = Pr_gas(T)
    mterm = 1.0 + 0.5 * (gamma - 1.0) * M_flow * M_flow
    sig = 1.0 / (((0.5 * (T_wg / T_0) * mterm + 0.5) ** 0.68) * (mterm ** 0.12))
    h = (0.026 / D_t ** 0.2) * (mu ** 0.2 * cp / Pr ** 0.6) * (p_c / c_star) ** 0.8
    h *= rc_ratio ** 0.1
    h *= A_t_over_A ** 0.9
    h *= sig
    return h


# ============================================================================ TPS 1-D 열전도 (층상: 외피 + 단열재)
class TPS1D:
    """1-D 일시 열전도 + 복사 경계 (유한체적 · 음함수 후진 오일러 · Thomas).

    layers: [(mat, thickness_m), ...] — 마지막 층의 두께를 size() 가 찾는다 (L_var).
       · 외피(skin): C/C+UHTC · C-SiC CMC — 고온 복사 외피 (두께 고정)
       · 단열재: LI-900 실리카 타일 · 세라믹 절연 블랭킷 (뒤 구조 접합면 450 K 이하가 되게 사이징)
    표면 셀:  ρc dx dT/dt = q_conv(t) − εσ(T⁴ − T_env⁴) + G(T_1 − T_0)
    내부 셀:  ρc dx dT/dt = G_L(T_L − T) + G_R(T_R − T)
    배면 셀:  단열 (G_R = 0)
    접촉 열저항: R = dx_i/(2k_i) + dx_j/(2k_j)  (이상 접촉)
    """
    def __init__(self, layers, t_back_limit=450.0, T0=300.0):
        self.layers = layers
        self.t_back_limit = t_back_limit
        self.T0 = T0

    def _grid(self, L_var, n1=8, n2=22):
        cells = []   # (dx, mat)
        for idx, (mat, t) in enumerate(self.layers):
            t = L_var if idx == len(self.layers) - 1 else t
            n = n1 if idx == 0 else n2
            if len(self.layers) == 1:
                n = n2
            for _ in range(n):
                cells.append((t / n, mat))
        return cells

    def solve(self, q_hist, dt_hist, L_var, dt_max=0.5):
        cells = self._grid(L_var)
        N = len(cells)
        dx = [c[0] for c in cells]; mat = [c[1] for c in cells]
        C = [mat[i]['rho'] * mat[i]['cp'] * dx[i] for i in range(N)]
        G = [0.0] * (N - 1)
        for i in range(N - 1):
            R = dx[i] / (2.0 * mat[i]['k']) + dx[i + 1] / (2.0 * mat[i + 1]['k'])
            G[i] = 1.0 / R
        em = mat[0]['eps']
        T = [self.T0] * N
        Ts_max = self.T0; Tb_max = self.T0
        env4 = self.T0 ** 4

        def step(q, dt, T):
            a = [0.0] * N; b = [0.0] * N; c = [0.0] * N; d = [0.0] * N
            T0n = T[0]
            arad = 4.0 * em * SIGMA * T0n ** 3
            b[0] = C[0] / dt + arad + G[0]
            c[0] = -G[0]
            d[0] = C[0] / dt * T0n + q - em * SIGMA * (T0n ** 4 - env4) + arad * T0n
            for i in range(1, N - 1):
                a[i] = -G[i - 1]; b[i] = C[i] / dt + G[i - 1] + G[i]; c[i] = -G[i]
                d[i] = C[i] / dt * T[i]
            a[N - 1] = -G[N - 2]; b[N - 1] = C[N - 1] / dt + G[N - 2]
            d[N - 1] = C[N - 1] / dt * T[N - 1]
            for i in range(1, N):
                w = a[i] / b[i - 1]
                b[i] -= w * c[i - 1]
                d[i] -= w * d[i - 1]
            xn = [0.0] * N
            xn[N - 1] = d[N - 1] / b[N - 1]
            for i in range(N - 2, -1, -1):
                xn[i] = (d[i] - c[i] * xn[i + 1]) / b[i]
            return xn

        for q, dur in zip(q_hist, dt_hist):
            if dur <= 0.0:
                continue
            nsub = max(1, int(math.ceil(dur / dt_max)))
            dt = dur / nsub
            for _ in range(nsub):
                T1 = step(q, dt, T)
                if T1[0] != T1[0] or T1[0] > 6000.0:
                    return 6000.0, 6000.0
                T = T1
                if T[0] > Ts_max:
                    Ts_max = T[0]
                if T[N - 1] > Tb_max:
                    Tb_max = T[N - 1]
                if Tb_max > self.t_back_limit * 4.0:
                    return Ts_max, Tb_max
        return Ts_max, Tb_max

    def size(self, q_hist, dt_hist, t_lo=0.0008, t_hi=0.15, dt_max=0.5):
        """마지막 층 두께를 배면 최고 온도 ≤ t_back_limit 가 되게 bisection."""
        ts, tb_hi = self.solve(q_hist, dt_hist, t_hi, dt_max=dt_max)
        tries = 0
        while tb_hi > self.t_back_limit and tries < 8:
            t_hi *= 1.8
            ts, tb_hi = self.solve(q_hist, dt_hist, t_hi, dt_max=dt_max)
            tries += 1
        if tb_hi > self.t_back_limit:
            return None, tb_hi
        ts, tb_lo = self.solve(q_hist, dt_hist, t_lo, dt_max=dt_max)
        if tb_lo <= self.t_back_limit:
            return t_lo, tb_lo
        for _ in range(16):
            mid = 0.5 * (t_lo + t_hi)
            _, tb = self.solve(q_hist, dt_hist, mid, dt_max=dt_max)
            if tb > self.t_back_limit:
                t_lo = mid
            else:
                t_hi = mid
        ts, tb = self.solve(q_hist, dt_hist, t_hi, dt_max=dt_max)
        return t_hi, tb
