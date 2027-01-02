#!/usr/bin/env python3
"""Challenge-2 exact ledger/anchor recalculation (2027-01-02).
Inputs are blog-stated anchors; every delta is recomputed here.
Key ledger rule: growth margin is ALREADY inside dry mass flown in the
3-DOF anchor, so hardware charged against residual margin adds 0 kg.
"""
import math, json
G0=9.80665; RE=6371000.0
out={}

# ---- 1. Dry-mass ledger (blog ch10 table 6-1 / ch12 table 9-1) ----
items={'airframe_TPS':60.7,'AB_turbojet_core':38.5,'DMRJ_duct':35.9,
 'rocket_engine':15.6,'SERN_splitter':17.0,'systems_RCS_skid_recovery_FTS':24.0,
 'tanks':20.1}
subtotal=sum(items.values())          # 211.8 (blog precise 211.83)
growth=21.18; dry=233.01
alloc={'TVC':3.65,'TPS_delta':0.87,'variable_inlet':8.12,'derivative_parts':5.75,
       'dolly_hardpoint':2.00}
residual=growth-sum(alloc.values())
out['ledger']=dict(items=items,subtotal_rounded=subtotal,subtotal_blog=211.83,
 growth=growth,dry=dry,allocations=alloc,allocated=sum(alloc.values()),
 residual_after_all=residual,
 residual_before_dolly=growth-(3.65+0.87+13.87),
 hardware=13.87,hardware_fits_residual=13.87<=growth-4.52,
 mass_delta_if_charged_to_residual=0.0)
# A takeoff ledger check
A=dict(dry=233.01,JP7=87.47,RP=172.8,reserve=9.6,stated_M0=503.8)
A['sum']=A['dry']+A['JP7']+A['RP']+A['reserve']; A['unexplained']=A['stated_M0']-A['sum']
out['A_mass']=A

# ---- 2. Anchor deltas ----
segs=[('turbo',420,17000),('dmrj',1270,11300),('rocket',2475,30100)]
curv=sum(V*dh/RE for _,V,dh in segs)
def interp(x,xs,ys):
    for i in range(len(xs)-1):
        if xs[i]<=x<=xs[i+1]:
            t=(x-xs[i])/(xs[i+1]-xs[i]); return ys[i]+t*(ys[i+1]-ys[i])
    return ys[-1]
def segment(mode,m=425.,dt=0.01):
    V=738.;t=fuel=loss=0.
    while V<1035:
        M=V/295.;D=30000*1.0375*0.032
        if mode=='turbo':
            F=interp(M,[2.5,2.824,3.2,3.5],[7500,6668,5475,4614]);isp=2035
        else:
            F=interp(M,[2.5,3,3.5],[10140,8500,6582]);isp=1950
        a=(F-D)/m-0.27;V+=a*dt;t+=dt;fuel+=F/(G0*isp)*dt;loss+=(D/m+0.27)*dt
    return dict(t=t,fuel=fuel,loss=loss)
et,ed=segment('turbo'),segment('dmrj')
ext_gain=(ed['loss']-et['loss'])+(ed['fuel']-et['fuel'])*1900*G0/400
hw_rocket=330*G0*(math.log(415.3/243.4)-math.log(429.2/257.3))
isp_cap_loss=38.9*(1900-1500)*G0/412*0.65
out['deltas']=dict(curvature=curv,extension_turbo=et,extension_dmrj=ed,
 extension_gain=ext_gain,hardware_rocket_loss_if_added=hw_rocket,
 hardware_total_if_added=hw_rocket+15,hardware_correct_delta=0.0,
 dolly_correct_delta=0.0,dolly_if_added=-12.0,isp1500cap_loss=isp_cap_loss)
anchor_A=2.5
margin_air=anchor_A+curv+ext_gain          # extension, hardware in residual
out['margins']=dict(
 A_anchor=anchor_A,A_curv=anchor_A+curv,
 A_ext_hardware_in_residual=margin_air,
 A_ext_hardware_double_counted=margin_air-(hw_rocket+15),
 ground_dolly_in_residual=margin_air,   # runway fuel loaded=burned, see below
 isp1500cap=margin_air-isp_cap_loss,
 required_recovery_to_zero=max(0,-margin_air),
 required_recovery_cap=max(0,-(margin_air-isp_cap_loss)))

# ---- 3. Propellant to recover R m/s (rocket eq + tank + carry + extension) ----
# ignition/end masses from blog 5.2 anchor (528kg state): 435.53 / 262.73
mi,mf,ve=435.53,262.73,330*G0
def gain(P,tank=0.10,carry=1.0815,ext_kg_per_L=0.0,burn_loss=False):
    vol=P/1.014; struct=tank*P+ext_kg_per_L*vol
    g=ve*(math.log((mi+P+struct)/(mf+struct))-math.log(mi/mf))
    g-=carry*(P+struct)
    if burn_loss: g-=0.57*(P/1.483)   # extra burn seconds * blog 0.57 m/s/s
    return g
def solve(R,**kw):
    lo,hi=0.,500.
    for _ in range(80):
        mid=(lo+hi)/2
        if gain(mid,**kw)<R: lo=mid
        else: hi=mid
    return (lo+hi)/2
cases={}
for name,R in [('to_zero',out['margins']['required_recovery_to_zero']),
               ('to_plus50',out['margins']['required_recovery_to_zero']+50),
               ('cap_to_zero',out['margins']['required_recovery_cap'])]:
    cases[name]=dict(R=R,
      P_tank10=solve(R),P_tank0=solve(R,tank=0),
      P_plus_extension_0p10kgL=solve(R,ext_kg_per_L=0.10),
      P_plus_extension_and_burnloss=solve(R,ext_kg_per_L=0.10,burn_loss=True))
out['propellant_cases']=cases
# blog 5.2 check: R=112/162/341/353 with their stated method
out['blog52_check']={str(R):solve(R) for R in (112,162,341,353)}

# ---- 4. Runway fuel: two TSFC assumptions, ground roll only ----
# full-AB static TSFC 1.68e-4 kg/N/s at 3.4kN -> 0.5712 kg/s
out['runway_fuel']=dict(
 fullAB_kg_per_s=1.68e-4*3400,
 roll_19p9s_kg=1.68e-4*3400*19.9,
 note='loaded=burned before anchor state => margin delta ~0; '
      'takeoff mass/TW/roll must include it. Earlier 3.49kg used Isp1650 '
      'throttle model - inconsistent with static AB TSFC, do not mix.')
print(json.dumps(out,indent=1))
json.dump(out,open('/home/hatch/workspace/challenge2-traj/exact_recalc_20270102.json','w'),indent=1)
