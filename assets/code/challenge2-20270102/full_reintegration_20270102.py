#!/usr/bin/env python3
"""Challenge-2 full trajectory re-integration from exact anchor -12.1 m/s.
Corridor point-mass integration (turbo->extension->DMRJ->rocket), self takeoff
with separable dolly, JP-7 single fuel, rocket JP-7/LOX 335 s.
Calibration: nominal DMRJ + rocket 330 s case is offset to anchor -12.1 m/s
(exact_recalc_20270102); all other cases are deltas from same integration.
Thrust tables from blog via reintegrate.py. DMRJ thrust held at table value
(throttle to accel target); lower Isp therefore burns JP-7 faster and may
force early rocket transition - this is the point of the comparison.
"""
import math, json
G0=9.80665; RE=6371000.0; S=1.0375
def atm(h):
    pts=[(0,1.225),(2000,1.0065),(5000,0.7364),(10000,0.4135),(15000,0.1948),
         (20000,0.08891),(25000,0.04008),(30000,0.01841),(40000,0.003996),
         (50000,0.001027),(60000,0.0003097),(70000,0.00008283)]
    if h<=0: rho=1.225
    elif h>=70000: rho=pts[-1][1]*math.exp(-(h-70000)/7000)
    else:
        for (h0,r0),(h1,r1) in zip(pts,pts[1:]):
            if h0<=h<=h1:
                rho=math.exp(math.log(r0)+(math.log(r1)-math.log(r0))*(h-h0)/(h1-h0)); break
    T=288.15-0.0065*h if h<11000 else 216.65 if h<20000 else 216.65+0.001*(h-20000) if h<32000 else 228.65+0.0028*(h-32000) if h<47000 else 270.65
    return rho,math.sqrt(1.4*287.05*T)
def interp(x,xs,ys):
    if x<=xs[0]: return ys[0]
    if x>=xs[-1]: return ys[-1]
    for i in range(len(xs)-1):
        if xs[i]<=x<=xs[i+1]:
            t=(x-xs[i])/(xs[i+1]-xs[i]); return ys[i]+t*(ys[i+1]-ys[i])
def h_star(M):
    if M<=2.5: return interp(M,[0.3,0.6,0.85,1.1,1.5,2.0,2.5],[2.0,3.4,5.8,9.5,12.9,16.3,18.6])*1000
    return interp(M,[2.5,3,3.5,4,4.5,5,5.5,6],[18.6,20.9,22.9,24.6,26.1,27.5,28.7,29.9])*1000
def cd(M): return interp(M,[0.3,0.85,1.1,1.5,2.5,5,6,8,10],[0.030,0.038,0.045,0.036,0.030,0.0272,0.0266,0.0343,0.0432])
def Fmax(M,mode):
    if mode=='turbo': return interp(M,[0.3,0.85,1.1,1.5,2.0,2.5],[2956,8000,11451,11200,10600,10139])
    if mode=='ext': return interp(M,[2.5,2.824,3.2,3.5],[7500,6668,5475,4614])
    return interp(M,[2.5,3,3.5,4,4.5,5,5.5,6],[10140,8500,6582,4800,3400,2300,1550,1081])
ISP={
 'nominal': ([2.5,3.5,4.5,5.5,6.0],[1881,1987,1926,1736,1539]),
 'corrected':([3.5,4.5,5.5,6.0],[1400,1350,1200,1100]),
 'measured': ([3.5,4.0,5.0,5.2,6.0],[1200,1074,826,800,650]), # 3.5/6.0 extrapolated, flagged
}
# mass ledger (exact recalc): dry incl growth margin, hardware inside residual
DRY=233.01; JP7=87.47; RP=172.8; RESERVE=9.6; RUNWAY=11.37
M0=DRY+JP7+RUNWAY+RP+RESERVE
def takeoff(m=M0,Tsl=3400,clmax=0.70,mu=0.03):
    rho,a=atm(0); W=m*G0; Vs=math.sqrt(2*W/(rho*S*clmax)); Vlof=1.1*Vs
    V=x=t=fuel=0.0; dt=0.05
    while V<Vlof:
        M=V/a; q=0.5*rho*V*V; CL=min(clmax,0.25+0.5*V/Vlof); L=q*S*CL; D=q*S*0.033
        T=Tsl*interp(M,[0,0.3,0.5,0.7],[1.0,1.06,1.43,2.07])
        acc=(T-D-mu*max(0,W-L))/m; V+=acc*dt; x+=V*dt; t+=dt; fuel+=1.68e-4*T*dt
    return dict(m0=m,Vs=Vs,Vlof=Vlof,roll=x,t=t,fuel=fuel,TW=Tsl/W)
def run(dmrj='nominal',rocket_isp=335,extra_jp7=0.0,extra_rp=0.0):
    tk=takeoff(M0+extra_jp7+extra_rp*1.1)
    jp7=JP7+extra_jp7; rp=RP+extra_rp; dry=DRY+0.1*extra_rp
    t=tk['t']; segs=[]; min_margin=(1e9,None)
    # airbreathing segments along corridor, throttle to accel target
    plan=[('turbo',0.35,2.5,4.7,1900),('ext',2.5,3.5,3.4,2035),('dmrj',3.5,6.0,3.4,None)]
    M_start=0.35; M_rocket=3.5
    for mode,M1,M2,a_tgt,isp_fixed in plan:
        t0=t; f0=jp7; M=M1; exhausted=False
        while M<M2:
            h=h_star(M); rho,a=atm(h); V=M*a; q=0.5*rho*V*V; D=q*S*cd(M)
            m=dry+jp7+rp+RESERVE
            dh_dM=(h_star(M+0.01)-h_star(M-0.01))/0.02
            sin_gam=max(0,min(0.45,dh_dM*a_tgt/(a*V))) if V>0 else 0
            Fm=Fmax(M,mode); isp=isp_fixed or interp(M,*ISP[dmrj])
            F_req=m*(a_tgt+G0*sin_gam)+D; F=min(Fm,F_req)
            a_net=(F-D)/m-G0*sin_gam
            if mode=='dmrj': min_margin=min(min_margin,(Fm-D,M))
            if a_net<=0.05: exhausted=True; break
            dM=0.005; dt=dM*a/a_net; mdot=F/(G0*isp)
            if mdot*dt>jp7: # fuel out mid-step
                dt=jp7/mdot; M+=a_net*dt/a; jp7=0; t+=dt; exhausted=True; break
            jp7-=mdot*dt; t+=dt; M+=dM
        segs.append(dict(mode=mode,t0=t0,t1=t,M_end=M,h_km=h_star(M)/1000,
                         jp7_burn=f0-jp7,jp7_left=jp7,m=dry+jp7+rp+RESERVE,exhausted=exhausted))
        if exhausted and mode!='dmrj': break
        if mode=='dmrj': M_rocket=M
    # rocket segment: prescribed h(V) to 60 km at M10, F=4800
    h=h_star(M_rocket); rho,a=atm(h); V=M_rocket*a; t0=t; rp0=rp
    V10=10*atm(60000)[1]
    while rp>0 and V<V10*1.05:
        rho,a=atm(h); M=V/a; q=0.5*rho*V*V; D=q*S*cd(M); m=dry+jp7+rp+RESERVE
        # flight path angle to reach 60km by V10
        dh_dV=(60000-h)/max(V10-V,50); sin_gam=max(0.02,min(0.35,dh_dV*10.0/max(V,100)))
        F=4800; a_net=(F-D)/m-G0*sin_gam; mdot=F/(G0*rocket_isp); dt=0.5
        if mdot*dt>rp: dt=rp/mdot
        V+=a_net*dt; h+=V*sin_gam*dt; rp-=mdot*dt; t+=dt
        if h>=60000: break
    # equivalent velocity at 60 km (energy), margin vs M10 there
    Veq=math.sqrt(max(V*V-2*9.5*(60000-h),0))
    m_end=dry+jp7+rp+RESERVE
    if rp>0: Veq+=rocket_isp*G0*math.log(m_end/(m_end-rp))  # unburned propellant as excess dv
    segs.append(dict(mode='rocket',t0=t0,t1=t,M_end=V/atm(h)[1],h_km=h/1000,
                     rp_burn=rp0-rp,rp_left=rp,m=dry+jp7+rp+RESERVE))
    return dict(takeoff=tk,segs=segs,M_rocket=M_rocket,Veq60=Veq,V10=V10,
                raw_margin=Veq-V10,min_thrust_margin=min_margin,jp7_left=jp7,rp_left=rp)
if __name__=='__main__':
    base=run('nominal',330)  # anchor case
    offset=-12.1255-base['raw_margin']
    print('M0',round(M0,1),'takeoff',{k:round(v,2) for k,v in base['takeoff'].items()})
    print('calibration offset',round(offset,1),'raw nominal330 margin',round(base['raw_margin'],1))
    out={'offset':offset,'cases':{}}
    for name in ISP:
        r=run(name,335); r['margin']=r['raw_margin']+offset
        out['cases'][name]=r
        print('\n',name,'margin',round(r['margin'],1),'M_rocket',round(r['M_rocket'],2),
              'min F-D',round(r['min_thrust_margin'][0]),'N at M',round(r['min_thrust_margin'][1],2))
        for s in r['segs']:
            print(' ',s['mode'],round(s['t0']),'-',round(s['t1']),'s M_end',round(s['M_end'],2),
                  'h',round(s['h_km'],1),'km m',round(s['m'],1),
                  'burn',round(s.get('jp7_burn',s.get('rp_burn',0)),1))
    # recovery: extra rocket propellant (tank 10% + carry) to margin 0 / +50, by bisection on integration
    def solve_rp(name,target):
        lo,hi=0.0,300.0
        if run(name,335,extra_rp=hi)['raw_margin']+offset<target: return None
        for _ in range(24):
            mid=(lo+hi)/2
            if run(name,335,extra_rp=mid)['raw_margin']+offset<target: lo=mid
            else: hi=mid
        return (lo+hi)/2
    def solve_jp7(name,target):
        lo,hi=0.0,200.0
        if run(name,335,extra_jp7=hi)['raw_margin']+offset<target: return None
        for _ in range(24):
            mid=(lo+hi)/2
            if run(name,335,extra_jp7=mid)['raw_margin']+offset<target: lo=mid
            else: hi=mid
        return (lo+hi)/2
    out['recovery']={}
    for name in ISP:
        rec={f'rp_to_{tg}':solve_rp(name,tg) for tg in (0,50)}
        rec.update({f'jp7_to_{tg}':solve_jp7(name,tg) for tg in (0,50)})
        out['recovery'][name]=rec; print(name,'recovery',{k:(round(v,1) if v is not None else None) for k,v in rec.items()})
    out['combos']={}
    for name in ISP:
        for ej,erp in [(0,0),(5,5),(10,10),(15,10),(15,15),(20,15),(20,20),(25,25)]:
            r=run(name,335,extra_jp7=ej,extra_rp=erp)
            out['combos'][f'{name} JP7+{ej} RP+{erp}']=dict(margin=r['raw_margin']+offset,M_rocket=r['M_rocket'])
            print(name,'JP7+',ej,'RP+',erp,'margin',round(r['raw_margin']+offset,1),'M_rocket',round(r['M_rocket'],2))
    json.dump(out,open('/home/hatch/workspace/challenge2-traj/full_reintegration_20270102.json','w'),indent=1,default=str)
