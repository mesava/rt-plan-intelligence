"""Technique-aware *relative* review ordering of planned CP transitions.

No GPR, measured data, patient identifiers, machine tolerances or clinical
pass/fail decisions are used. One beam at a time; scores are not comparable
across beams or techniques. CP geometry is not a time series.
"""
from __future__ import annotations
from bisect import bisect_left, bisect_right
from math import isfinite
from statistics import mean

METHODS = {"VMAT", "DYNAMIC_FIXED", "STATIC_FIXED", "UNKNOWN"}
MOTION_EPS_MM = 1e-6
ANGLE_EPS_DEG = 1e-5


def _value(row, key):
    value = row.get(key)
    if value is None:
        return None
    try:
        v = float(value)
    except (ValueError, TypeError):
        return None
    return v if isfinite(v) else None


def _percentile(sorted_values, value):
    """Empirical midrank fraction, equal values get equal ranks."""
    return (bisect_left(sorted_values, value) +
            bisect_right(sorted_values, value)) / (2 * len(sorted_values))


def classify_delivery(beam_type, angles):
    """Geometry + declared BeamType; no inference of physical delivery."""
    if len(angles) < 2 or any(a is None or not isfinite(a) for a in angles):
        return "UNKNOWN"
    if any(abs(((b-a+180.) % 360.)-180.) > ANGLE_EPS_DEG
           for a,b in zip(angles[:-1],angles[1:])):
        return "VMAT"
    return {"DYNAMIC":"DYNAMIC_FIXED", "STATIC":"STATIC_FIXED"}.get(
        str(beam_type).strip().upper(), "UNKNOWN")


def rank_transitions(rows, delivery_group, *, min_mu=0.5, use_angular=True):
    """Return ONLY derived diagnostic fields aligned with the input rows.

    Positive MU below min_mu is retained, but not divided into a rank.
    Repositioning at zero MU is never included in the irradiation ranking.
    STATIC_FIXED has no dynamic rank: nonzero beam-on leaf motion is flagged
    as a declared-type/geometry inconsistency requiring review, not failure.
    For VMAT, rotating and stationary positive-MU intervals are ranked
    separately. Missing angular or active-pair data remain unranked.
    The equally weighted midranks are heuristic review ordering, not a
    calibrated risk score. At least three eligible intervals per pool.
    """
    if delivery_group not in METHODS:
        raise ValueError("Unsupported delivery group")
    if not isfinite(min_mu) or min_mu <= 0:
        raise ValueError("min_mu must be finite and positive")
    result=[]
    pools={}
    for i, row in enumerate(rows):
        mu=_value(row,"delta_mu")
        step=_value(row,"max_single_leaf_step_mm")
        active=_value(row,"max_active_leaf_step_mm")
        angle=_value(row,"gantry_sweep_shortest_deg")
        if any(v is not None and v < 0 for v in (mu,step,active,angle)):
            raise ValueError("Negative transition metric")
        out={"review_delivery_group":delivery_group,
             "review_interval_class":"unknown",
             "review_reason":"",
             "review_min_mu":float(min_mu),
             "review_use_angular":bool(use_angular),
             "review_active_mm_per_mu":None,
             "review_active_mm_per_degree":None,
             "review_step_percentile":None,
             "review_mu_percentile":None,
             "review_angle_percentile":None,
             "review_relative_index":None,
             "review_pool_size":None,
             "review_order":None}
        result.append(out)
        if mu is None or step is None:
            out["review_reason"]="missing_mu_or_leaf_motion"
            continue
        if mu == 0:
            out["review_interval_class"]="zero_mu_reposition" if step > MOTION_EPS_MM else "zero_mu_no_leaf_motion"
            out["review_reason"]="no_incremental_mu"
            continue
        if delivery_group == "UNKNOWN":
            out["review_reason"]="delivery_group_unconfirmed"
            continue
        if delivery_group == "STATIC_FIXED":
            out["review_interval_class"]="static_positive_mu"
            out["review_reason"]="static_positive_mu_leaf_motion_review" if step > MOTION_EPS_MM else "static_segment_no_leaf_motion"
            continue
        if delivery_group == "VMAT" and angle is None:
            out["review_reason"]="missing_gantry_sweep"
            continue
        rotating=delivery_group=="VMAT" and angle > ANGLE_EPS_DEG
        pool="rotating_positive_mu" if rotating else "fixed_angle_positive_mu"
        out["review_interval_class"]=pool
        if mu < min_mu:
            out["review_reason"]="positive_mu_below_review_floor"
            continue
        if active is None:
            out["review_reason"]="no_open_active_pair_at_either_endpoint"
            continue
        out["review_active_mm_per_mu"]=active/mu
        if rotating:
            out["review_active_mm_per_degree"]=active/angle
        values=[active, active/mu]
        if rotating and use_angular:
            values.append(active/angle)
        pools.setdefault(pool,[]).append((i,values))
    for pool, items in pools.items():
        n=len(items)
        for i,_ in items:
            result[i]["review_pool_size"]=n
        if n<3:
            for i,_ in items:
                result[i]["review_reason"]="fewer_than_three_eligible_intervals"
            continue
        axes=[sorted(v[k] for _,v in items) for k in range(len(items[0][1]))]
        if all(a[0]==a[-1] for a in axes):
            for i,_ in items:
                result[i]["review_reason"]="all_eligible_indicators_tied"
            continue
        ranked=[]
        for i,v in items:
            ps=[_percentile(axis,x) for axis,x in zip(axes,v)]
            out=result[i]
            out["review_step_percentile"]=ps[0]
            out["review_mu_percentile"]=ps[1]
            if len(ps)==3:
                out["review_angle_percentile"]=ps[2]
            out["review_relative_index"]=mean(ps)
            out["review_reason"]="relative_within_beam_only"
            ranked.append((i,mean(ps)))
        ranked.sort(key=lambda t:(-t[1],t[0]))
        # Ties deliberately share the same competition rank.
        previous=None
        order=0
        for position,(i,score) in enumerate(ranked,1):
            if previous is None or score != previous:
                order=position
            result[i]["review_order"]=order
            previous=score
    return result
