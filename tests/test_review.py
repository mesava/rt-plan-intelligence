"""Synthetic technique-aware review ordering."""
from rtpi.review import rank_transitions, classify_delivery
import pytest


def row(mu, step, angle=2, active=None):
    return {"delta_mu":mu,"max_single_leaf_step_mm":step,
            "max_active_leaf_step_mm":step if active is None else active,
            "gantry_sweep_shortest_deg":angle}


def test_static_reposition_not_risk():
    result=rank_transitions([row(0,100,0),row(10,0,0),row(4,1,0)],"STATIC_FIXED")
    assert result[0]["review_interval_class"]=="zero_mu_reposition"
    assert result[1]["review_reason"]=="static_segment_no_leaf_motion"
    assert result[2]["review_reason"]=="static_positive_mu_leaf_motion_review"
    assert all(r["review_relative_index"] is None for r in result)


def test_dynamic_ranking_excludes_zero_and_small_positive_mu():
    rows=[row(0,200,0),row(.1,50,0),row(2,1,0),row(2,2,0),row(2,3,0)]
    result=rank_transitions(rows,"DYNAMIC_FIXED")
    assert result[0]["review_order"] is None
    assert result[1]["review_reason"]=="positive_mu_below_review_floor"
    assert result[4]["review_order"]==1
    assert result[2]["review_order"]==3
    assert result[4]["review_angle_percentile"] is None
    assert result[4]["review_pool_size"]==3


def test_vmat_pools_separate_rotating_and_stationary():
    rows=[row(2,1),row(2,2),row(2,3),row(2,200,0)]
    result=rank_transitions(rows,"VMAT")
    assert result[2]["review_order"]==1
    assert result[2]["review_angle_percentile"] is not None
    assert result[3]["review_relative_index"] is None
    assert result[3]["review_reason"]=="fewer_than_three_eligible_intervals"


def test_no_active_pair_no_rank_and_missing_not_zero():
    r=row(1,100); r["max_active_leaf_step_mm"]=None
    out=rank_transitions([r,row(None,1),row(1,1)],"VMAT")
    assert out[0]["review_reason"]=="no_open_active_pair_at_either_endpoint"
    assert out[1]["review_reason"]=="missing_mu_or_leaf_motion"
    assert out[2]["review_order"] is None


def test_ties_and_no_gamma_leakage():
    rows=[row(1,1),row(1,1),row(1,3)]
    result=rank_transitions(rows,"VMAT")
    assert result[0]["review_order"]==result[1]["review_order"]==2
    assert result[2]["review_order"]==1
    enriched=[dict(r,gamma_pass_percent=99-i*10) for i,r in enumerate(rows)]
    assert result==rank_transitions(enriched,"VMAT")
    assert all(r["review_order"] is None for r in rank_transitions([row(1,1)]*3,"VMAT"))


def test_technique_and_input_validation():
    assert classify_delivery("DYNAMIC",[359,1])=="VMAT"
    assert classify_delivery("DYNAMIC",[90,90])=="DYNAMIC_FIXED"
    assert classify_delivery("STATIC",[90,90])=="STATIC_FIXED"
    assert classify_delivery("",[90,90])=="UNKNOWN"
    assert classify_delivery("DYNAMIC",[None,90])=="UNKNOWN"
    with pytest.raises(ValueError):
        rank_transitions([row(1,1)],"VMAT",min_mu=0)
    with pytest.raises(ValueError):
        rank_transitions([row(-1,1)],"VMAT")


def test_angular_option_changes_only_relative_rank():
    rows=[row(2,1,.1),row(2,2,2),row(2,3,4)]
    with_angle=rank_transitions(rows,"VMAT")
    without=rank_transitions(rows,"VMAT",use_angular=False)
    assert all(r["review_use_angular"] for r in with_angle)
    assert all(not r["review_use_angular"] for r in without)
    assert all(r["review_angle_percentile"] is None for r in without)
    assert [r["review_active_mm_per_degree"] for r in with_angle]==[r["review_active_mm_per_degree"] for r in without]
