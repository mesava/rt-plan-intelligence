import itertools
import numpy as np
import pytest
from rtpi.sync import align_ordered, feasible_members


def plan(beam,angles):
    out=[]
    for i,(a,b) in enumerate(zip(angles,angles[1:])):
        d=(b-a+180)%360-180
        out.append(dict(beam_number=beam,cp_from=i,cp_to=i+1,gantry_angle_from_deg=a,gantry_angle_to_deg=b,gantry_rotation_direction='CW' if d>0 else 'CC' if d<0 else 'NONE',delta_mu=2.))
    return out


def measured(angles):
    return [dict(frame_from=i,frame_to=i+1,time_from_s=i*.2,time_to_s=(i+1)*.2,recorded_angle_from_deg=a,recorded_angle_to_deg=b,activity_proxy_1pct=1,signed_net_channel_sum_change=1.) for i,(a,b) in enumerate(zip(angles,angles[1:]))]


def test_wrap_and_direction_change():
    p=plan(1,[358,0,2,0,358]);m=measured([358.5,359.5,.5,1.5,.5,359.5,358.5]);r=align_ordered(p,m,tolerance_deg=.1,direction_deadband_deg=.1)
    assert r['summary']['status']=='compatible_all_active_intervals'
    assert r['summary']['planned_direction_blocks']==2
    assert r['summary']['unique_block_signal_fraction']==1.
    assert r['summary']['cp_time_sync_verified'] is False


def test_repeated_angle_ambiguous_orders():
    p=plan(1,[10,20,30])+plan(2,[10,20,30]);r=align_ordered(p,measured([11,12,13]),tolerance_deg=.1)
    assert r['summary']['feasible_beam_orders']==2
    assert r['summary']['unique_block_signal_fraction']==0.
    assert r['summary']['unique_cp_signal_fraction']==0.
    assert r['intervals'][0]['ordered_candidate_ids']=='1:0-1;2:0-1'


def test_conflicting_order_no_forced_assignment():
    p=plan(1,[0,10,20,30]);m=measured([21,22])+[{**measured([1,2])[0],'frame_from':4,'frame_to':5,'time_from_s':.8,'time_to_s':1.}]
    r=align_ordered(p,m,tolerance_deg=.1)
    assert r['summary']['status']=='order_conflict'
    assert all(x['ordered_candidate_count']==0 for x in r['intervals'])


def test_no_local_candidate_remains_unassigned():
    p=plan(1,[0,10,20]);m=measured([1,2])+[{**measured([100,101])[0],'frame_from':4,'frame_to':5,'time_from_s':.8,'time_to_s':1.}]
    r=align_ordered(p,m,tolerance_deg=.1)
    assert r['summary']['status']=='partial_local_coverage'
    assert r['summary']['ordered_match_signal_fraction']==.5
    assert r['intervals'][1]['status']=='no_local_candidate'


def test_fixed_or_ambiguous_rotation_rejected():
    with pytest.raises(ValueError):align_ordered(plan(1,[90,90]),measured([90,90]))
    p=plan(1,[0,10]);p[0]['gantry_rotation_direction']='CC'
    with pytest.raises(ValueError):align_ordered(p,measured([1,2]))


def test_feasible_members_agrees_with_exhaustive_search():
    rng=np.random.default_rng(42)
    for _ in range(250):
        c=rng.random((4,4))<.45;present=np.flatnonzero(c.any(axis=1));out=np.zeros_like(c);found=False
        if len(present):
            for choice in itertools.product(*(np.flatnonzero(c[i]) for i in present)):
                if list(choice)==sorted(choice):
                    out[present,choice]=True;found=True
        actual=feasible_members(c)
        if found:np.testing.assert_array_equal(actual,out)
        else:assert actual is None
