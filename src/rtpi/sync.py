"""Conservative ordered angular alignment of active XCC samples to planned CPs.
Research only: compatible candidate sets, never time synchronization or delivered MLC.
"""
from itertools import permutations
from math import isfinite
import numpy as np


def feasible_members(candidates):
    """All candidates belonging to at least one nondecreasing path.
    Rows without local candidates are omitted (but returned empty). None = conflict.
    """
    c=np.asarray(candidates,dtype=bool)
    if c.ndim!=2: raise ValueError('Expected candidate matrix')
    present=np.flatnonzero(c.any(axis=1));out=np.zeros_like(c)
    if not len(present):return None
    low=[];lo=0
    for i in present:
        a=np.flatnonzero(c[i,lo:])
        if not len(a):return None
        lo+=int(a[0]);low.append(lo)
    high=[];hi=c.shape[1]-1
    for i in present[::-1]:
        a=np.flatnonzero(c[i,:hi+1])
        if not len(a):return None
        hi=int(a[-1]);high.append(hi)
    for i,l,h in zip(present,low,high[::-1]):out[i,l:h+1]=c[i,l:h+1]
    return out


def prepare_plan(rows):
    """Validate explicitly declared CW/CC/NONE and shortest CP steps; retain positive MU."""
    beams={}
    for row in rows:
        beams.setdefault(int(row['beam_number']),[]).append(row)
    if not beams or len(beams)>4:raise ValueError('Need 1–4 beams for exhaustive order search')
    plan=[];any_rotation=False
    for beam,items in sorted(beams.items()):
        items=sorted(items,key=lambda r:int(r['cp_from']));prev=None;direction_prev=None;block=0
        for r in items:
            i,j=int(r['cp_from']),int(r['cp_to'])
            a,b=float(r['gantry_angle_from_deg']),float(r['gantry_angle_to_deg']);mu=float(r['delta_mu'])
            dr=str(r.get('gantry_rotation_direction','')).strip().upper()
            if not all(map(isfinite,(a,b,mu))) or not 0<=a<=360 or not 0<=b<=360 or mu<0 or j!=i+1:
                raise ValueError('Invalid plan interval')
            if prev is not None and (i!=prev[0] or abs((a-prev[1]+180)%360-180)>1e-5):raise ValueError('Noncontiguous CP geometry')
            prev=(j,b);step=(b-a+180)%360-180
            expected='CW' if step>1e-5 else 'CC' if step< -1e-5 else 'NONE'
            if abs(step)>=180-1e-5 or dr!=expected:raise ValueError('Missing or ambiguous declared rotation direction')
            if dr!=direction_prev:block+=1;direction_prev=dr
            any_rotation|=abs(step)>1e-5 and mu>0
            if mu>0:plan.append({'beam_number':beam,'cp_from':i,'cp_to':j,'direction_block':block,'direction':dr,'midpoint':(a+step/2)%360,'sweep':step,'delta_mu':mu})
    if not any_rotation:raise ValueError('No rotating positive-MU intervals; angular CP alignment not applicable')
    return plan


def align_ordered(plan_rows, measured_rows, *, tolerance_deg=2., direction_deadband_deg=.5):
    """Search all beam permutations; retain all feasible CP candidates, never a best guess.
    Direction deadband means no direction constraint for small recorded steps.
    Activity is supplied by XCC proxy, not inferred beam-on. No local match rows are
    excluded from the monotone path and explicitly reported. Path may skip CPs.
    """
    if not all(map(isfinite,(tolerance_deg,direction_deadband_deg))) or not 0<=tolerance_deg<180 or not 0<=direction_deadband_deg<180:raise ValueError('Invalid angular parameters')
    plan=prepare_plan(plan_rows)
    m=[r for r in measured_rows if int(r['activity_proxy_1pct'])==1]
    m=sorted(m,key=lambda r:int(r['frame_from']))
    if not m:raise ValueError('No active XCC intervals')
    if len(m)*len(plan)>10_000_000:raise ValueError('Candidate search exceeds local size limit')
    f0=np.array([int(r['frame_from']) for r in m]);f1=np.array([int(r['frame_to']) for r in m]);t0=np.array([float(r['time_from_s']) for r in m]);t1=np.array([float(r['time_to_s']) for r in m]);a=np.array([float(r['recorded_angle_from_deg']) for r in m]);b=np.array([float(r['recorded_angle_to_deg']) for r in m]);w=np.array([float(r['signed_net_channel_sum_change']) for r in m])
    if not np.all(np.isfinite(np.r_[t0,t1,a,b,w])) or np.any(f1!=f0+1) or np.any(np.diff(f0)<=0) or np.any(t1<=t0) or np.any(t0[1:]<t1[:-1]-1e-8) or np.any((a<0)|(a>360)|(b<0)|(b>360)) or np.any(w<=0):raise ValueError('Invalid active XCC intervals')
    md=(b-a+180)%360-180
    if np.any(abs(md)>=180-1e-5):raise ValueError('Ambiguous measured angle step')
    mid=(a+md/2)%360;pm=np.array([r['midpoint'] for r in plan]);ps=np.array([r['sweep'] for r in plan]);bn=np.array([r['beam_number'] for r in plan])
    dist=np.maximum(0,np.abs((mid[:,None]-pm[None,:]+180)%360-180)-abs(ps[None,:])/2)
    direction=(abs(md[:,None])<=direction_deadband_deg+1e-8)|((np.sign(md[:,None])==np.sign(ps[None,:])) & (abs(ps[None,:])>1e-5))
    c=(dist<=tolerance_deg+1e-8)&direction
    union=np.zeros_like(c);orders=[]
    for order in permutations(sorted(set(bn.tolist()))):
        ix=np.concatenate([np.flatnonzero(bn==i) for i in order]);possible=feasible_members(c[:,ix])
        if possible is not None:union[:,ix]|=possible;orders.append(order)
    local=c.sum(axis=1);count=union.sum(axis=1);den=float(w.sum());rows=[]
    for i,r in enumerate(m):
        ids=np.flatnonzero(union[i]);blocks=sorted({(plan[j]['beam_number'],plan[j]['direction_block']) for j in ids});beams={z[0] for z in blocks}
        p=plan[ids[0]] if len(ids)==1 else None
        rows.append({'frame_from':int(r['frame_from']),'frame_to':int(r['frame_to']),'time_from_s':float(t0[i]),'time_to_s':float(t1[i]),'recorded_angle_mid_deg':float(mid[i]),'recorded_signed_step_deg':float(md[i]),'positive_signal_weight':float(w[i]),'local_candidate_count':int(local[i]),'ordered_candidate_count':int(count[i]),'ordered_candidate_ids':';'.join(f"{plan[j]['beam_number']}:{plan[j]['cp_from']}-{plan[j]['cp_to']}" for j in ids),'candidate_direction_block_count':len(blocks),'unique_beam_number':next(iter(beams)) if len(beams)==1 else None,'unique_direction_block':blocks[0][1] if len(blocks)==1 else None,'unique_cp_from':p['cp_from'] if p is not None else None,'unique_cp_to':p['cp_to'] if p is not None else None,'status':'no_local_candidate' if local[i]==0 else 'order_conflict' if not orders else 'one_cp_candidate' if p is not None else 'one_direction_block_multiple_cp' if len(blocks)==1 else 'multiple_direction_blocks'})
    unique_block=np.array([r['candidate_direction_block_count']==1 for r in rows])
    return {'summary':{'active_intervals':len(m),'positive_active_signal':den,'planned_positive_mu_intervals':len(plan),'planned_direction_blocks':len({(r['beam_number'],r['direction_block']) for r in plan}),'tolerance_deg':tolerance_deg,'direction_deadband_deg':direction_deadband_deg,'feasible_beam_orders':len(orders),'beam_orders':';'.join('-'.join(map(str,o)) for o in orders),'no_local_candidate_intervals':int((local==0).sum()),'ordered_match_signal_fraction':float(w[count>0].sum()/den),'unique_block_signal_fraction':float(w[unique_block].sum()/den),'unique_cp_signal_fraction':float(w[count==1].sum()/den),'possible_planned_cp_fraction':float(union.any(axis=0).mean()),'status':'order_conflict' if not orders else 'partial_local_coverage' if (local==0).any() else 'compatible_all_active_intervals','cp_time_sync_verified':False},'intervals':rows,'plan':plan}
