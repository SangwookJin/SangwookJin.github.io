# -*- coding: utf-8 -*-
"""챌린지 2 LFRJ — 전환 목표 마하수 M_hand 스윕 (downloads/ch2_lfrj_mhand_sweep_20270102.json)

ch2_verify_lfrj_20270102.py 의 Sim4·질량·활주 함수를 그대로 재사용해, LFRJ ①~③b 네 안에 대해
전환 목표 M_hand 를 4.8 ~ 5.4 로 바꿔 가며 명목 3-DOF 를 다시 적분한다.
목적: 「전환 M 5.0 고정」에서 JP-7 이 남아 죽은 질량이 되는 효과와, JP-7 소진점(전환 M 5.1~5.2)에서
      전환했을 때의 이득을 정량화한다.
"""
import importlib.util
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('lfrj', os.path.join(HERE, 'ch2_verify_lfrj_20270102.py'))
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)

OUT = os.path.join(HERE, 'ch2_lfrj_mhand_sweep_20270102.json')
MH_LIST = [4.8, 4.9, 5.0, 5.1, 5.2, 5.4]

aero_cache = {}
out = dict(meta=dict(title='챌린지 2 LFRJ 전환 목표 마하수 M_hand 스윕', date='2027-01-02',
                     script='downloads/ch2_lfrj_mhand_sweep_20270102.py', M_hand=MH_LIST,
                     note='명목 조건(민감도 없음) · 3-DOF 재적분 · 나머지 파라미터는 ch2_verify_lfrj_20270102.py 와 같다'),
           rows=[])
for p in M.CANDIDATES:
    for mh in MH_LIST:
        pp = dict(p)
        pp['mh'] = mh
        r = M.run_case(pp, M.SENS_CASES[0], aero_cache)
        r.pop('_rows')
        out['rows'].append(dict(key=p['key'], label=p['label'], mh=mh, m0=round(r['takeoff']['m0_to'], 1),
                                M_max=r['M_max'], h_max_km=r['h_max_km'], lfrj_end_M=r['lfrj_end_M'],
                                lfrj_end_by=r['lfrj_end_by'], jp7_left=r['jp7_left_at_lfrj_end'],
                                rp_left=r['rp_left_at_burnout'], lfrj_dur=r['lfrj_dur'],
                                ok_mission=r['ok_mission'], ok_takeoff=r['ok_takeoff']))
        print('%s mh %.1f | M_max %.3f h_max %.2f | LFRJ 끝 M %.3f (%s) JP-7 잔량 %.2f | 로켓 잔량 %.2f'
              % (p['key'], mh, r['M_max'], r['h_max_km'], r['lfrj_end_M'], r['lfrj_end_by'], r['jp7_left_at_lfrj_end'], r['rp_left_at_burnout']))

json.dump(out, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('saved', OUT)
