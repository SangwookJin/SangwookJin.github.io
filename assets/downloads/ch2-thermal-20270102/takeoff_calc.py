# -*- coding: utf-8 -*-
"""챌린지 2 자력 이륙 활주 재계산 (2027-01-02 보정)
해수면 표준대기, 힘 평형 RK4 적분. 공기항력(C_D0+유도), 구름마찰, 로테이션 포함.
"""
import math, json, os
_HERE = os.path.dirname(os.path.abspath(__file__))

RHO = 1.225       # kg/m3 (sea level)
A_SOUND = 340.3   # m/s
G = 9.78
S_REF = 1.0375    # m2
AR = 1.65
K_IND = 0.2473    # 1/(pi e AR), e~0.78 (13장 K 값)
CLMAX = 0.70

def v_stall(m, clmax=CLMAX, rho=RHO, s=S_REF):
    return math.sqrt(2.0*m*G/(rho*s*clmax))

def simulate(m=528.0, F0=3400.0, mu=0.025, cd0=0.0325, cl_roll=0.15,
             v_lof=None, t_rot=1.5, thrust_slope=0.0, dt=0.002,
             clmax=CLMAX, k_ind=K_IND, s=S_REF, rho=RHO, g=G):
    """thrust_slope: F(V)=F0*(1+thrust_slope*V/v_lof)  (음수=저하, 양수=증가)"""
    if v_lof is None:
        v_lof = 1.1*v_stall(m, clmax, rho, s)
    cl_lof = clmax/(1.1**2)  # CL at 1.1 Vs
    def accel(V, cl, phase):
        q = 0.5*rho*V*V
        L = q*s*cl
        D = q*s*(cd0 + k_ind*cl*cl)
        F = F0*(1.0 + thrust_slope*V/v_lof)
        N = max(m*g - L, 0.0)
        Fr = mu*N if phase == 'roll' else mu*N
        return (F - D - Fr)/m, D, Fr, L, F

    # rotation start speed: choose V_R so that rotation lasts about t_rot up to v_lof
    a_est, *_ = accel(v_lof, cl_roll, 'roll')
    v_r = max(v_lof - a_est*t_rot, 0.90*v_lof)

    x = 0.0; V = 0.0; t = 0.0
    # ground roll (RK4 on x,V)
    while V < v_r:
        def f(V, t):
            a, *_ = accel(V, cl_roll, 'roll')
            return a
        def rk4(V, t, h):
            k1 = f(V, t)
            k2 = f(V + 0.5*h*k1, t + 0.5*h)
            k3 = f(V + 0.5*h*k2, t + 0.5*h)
            k4 = f(V + h*k3, t + h)
            return h/6*(k1 + 2*k2 + 2*k3 + k4)
        h = dt
        # simple step: x advances with average velocity
        a1 = rk4(V, t, h)
        Vn = V + a1
        if Vn > v_r:
            # linear interpolate to v_r
            frac = (v_r - V)/(Vn - V)
            h = h*frac
            a1 = rk4(V, t, h)
            Vn = V + a1
        x += 0.5*(V + Vn)*h
        V = Vn; t += h
    x_r, t_r, V_r = x, t, V
    # rotation phase: CL ramps linearly to cl_lof over t_rot, then held;
    # liftoff when L >= m g (and V >= 1.05 V_stall)
    rot_t0 = t
    while (t - rot_t0) < 12.0:
        frac = min((t - rot_t0)/t_rot, 1.0)
        cl_t = cl_roll + (cl_lof - cl_roll)*frac
        a, D, Fr, L, F = accel(V, cl_t, 'rotate')
        Vmid = V + 0.5*dt*a
        frac_mid = min((t + 0.5*dt - rot_t0)/t_rot, 1.0)
        cl_mid = cl_roll + (cl_lof - cl_roll)*frac_mid
        a_mid, Dm, Frm, Lm, Fm = accel(Vmid, cl_mid, 'rotate')
        Vn = V + dt*a_mid
        qn = 0.5*rho*Vn*Vn
        frac_n = min((t + dt - rot_t0)/t_rot, 1.0)
        cl_n = cl_roll + (cl_lof - cl_roll)*frac_n
        Ln = qn*s*cl_n
        if Ln >= m*g and Vn >= 1.05*v_stall(m, clmax, rho, s):
            # interpolate liftoff within step
            h = dt*(m*g - Lm)/(Ln - Lm) if Ln > Lm else 0.5*dt
            h = max(min(h, dt), 0.0)
            Vn = V + h*a_mid
            x += 0.5*(V + Vn)*h
            V = Vn; t += h
            break
        x += 0.5*(V + Vn)*dt
        V = Vn; t += dt
    x_lof, t_lof = x, t
    rot_time = t_lof - rot_t0
    v_lof_actual = V
    return dict(m=m, v_stall=v_stall(m, clmax, rho, s), v_lof=v_lof_actual, v_lof_1p1=v_lof, cl_lof=cl_lof,
                v_r=v_r, x_roll=x_r, t_roll=t_r, x_lof=x_lof, t_lof=t_lof,
                rot_time=rot_time, rot_dist=x_lof-x_r,
                mu=mu, cd0=cd0, cl_roll=cl_roll, t_rot=t_rot, thrust_slope=thrust_slope)

def ideal(m=528.0, F=3400.0, v_lof=None):
    if v_lof is None: v_lof=1.1*v_stall(m)
    a=F/m
    return dict(x=v_lof*v_lof/(2*a), t=v_lof/a, a=a, v_lof=v_lof)

if __name__ == '__main__':
    v528 = 1.1*v_stall(528.0)
    print('V_stall 528 =', v_stall(528.0), 'V_LOF=', v528)
    print('V_stall 517.7 =', v_stall(517.7), 'V_LOF=', 1.1*v_stall(517.7))
    print('V_stall 521 =', v_stall(521.0), 'V_LOF=', 1.1*v_stall(521.0))
    print('WS 528=',528/S_REF,'517.7=',517.7/S_REF,'521=',521/S_REF)
    print('ideal 528:', ideal(528.0))
    print('ideal 521:', ideal(521.0))
    print('ideal 118 m/s, 528:', 118**2/(2*3400/528), 118/(3400/528))

    cases = []
    cases.append(('기준(현실) m528 μ0.025 CD0.0325 CLr0.15 rot1.5', dict(m=528, mu=0.025, cd0=0.0325, cl_roll=0.15, t_rot=1.5)))
    cases.append(('μ 0.02', dict(m=528, mu=0.02, cd0=0.0325, cl_roll=0.15, t_rot=1.5)))
    cases.append(('μ 0.03', dict(m=528, mu=0.03, cd0=0.0325, cl_roll=0.15, t_rot=1.5)))
    cases.append(('CD0 0.025', dict(m=528, mu=0.025, cd0=0.025, cl_roll=0.15, t_rot=1.5)))
    cases.append(('CD0 0.04', dict(m=528, mu=0.025, cd0=0.04, cl_roll=0.15, t_rot=1.5)))
    cases.append(('CLroll 0.10', dict(m=528, mu=0.025, cd0=0.0325, cl_roll=0.10, t_rot=1.5)))
    cases.append(('CLroll 0.20', dict(m=528, mu=0.025, cd0=0.0325, cl_roll=0.20, t_rot=1.5)))
    cases.append(('rot 1.0 s (V_R 0.95)', dict(m=528, mu=0.025, cd0=0.0325, cl_roll=0.15, t_rot=1.0)))
    cases.append(('rot 2.0 s', dict(m=528, mu=0.025, cd0=0.0325, cl_roll=0.15, t_rot=2.0)))
    cases.append(('추력 -10% (V 비례)', dict(m=528, mu=0.025, cd0=0.0325, cl_roll=0.15, t_rot=1.5, thrust_slope=-0.10)))
    cases.append(('추력 +10% (V 비례)', dict(m=528, mu=0.025, cd0=0.0325, cl_roll=0.15, t_rot=1.5, thrust_slope=+0.10)))
    cases.append(('m 521 μ0.025', dict(m=521, mu=0.025, cd0=0.0325, cl_roll=0.15, t_rot=1.5)))
    cases.append(('m 528 μ0.03 CD0.04 CLr0.2 rot2.0 (최악)', dict(m=528, mu=0.03, cd0=0.04, cl_roll=0.20, t_rot=2.0)))
    cases.append(('m 528 μ0.02 CD0.025 CLr0.1 rot1.0 (최선)', dict(m=528, mu=0.02, cd0=0.025, cl_roll=0.10, t_rot=1.0)))
    out=[]
    print('\n%-46s %8s %7s %8s %8s %8s'%('case','x_roll','x_total','t_roll','t_total','V_LOF'))
    for name, kw in cases:
        r = simulate(**kw)
        out.append((name, r))
        print('%-46s %8.1f %7.0f %8.2f %8.2f %8.2f  rot %.2f s'%(name, r['x_roll'], r['x_lof'], r['t_roll'], r['t_lof'], r['v_lof'], r['rot_time']))
    json.dump([{'name':n, **r} for n,r in out], open(os.path.join(_HERE,'takeoff_results.json'),'w'), ensure_ascii=False, indent=1)
