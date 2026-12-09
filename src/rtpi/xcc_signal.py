"""Local research analysis of accumulated PTW XCC channel readings.

A channel sum is not dose to a patient, dose rate or reconstructed fluence.
Recorded angles are compared to an unordered planned angular union only.
No synchronization to CPs, gamma calculation or treatment decision.
"""
from __future__ import annotations

import base64
import csv
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
import numpy as np
from defusedxml import ElementTree as SafeET


@dataclass
class XCCSignalAnalysis:
    summary: dict
    intervals: list[dict]
    sectors: list[dict]


def _number(text):
    if text is None:
        raise ValueError("Missing XCC Time/Angle")
    v=float(text.strip().replace(",","."))
    if not isfinite(v):
        raise ValueError("Non-finite XCC Time/Angle")
    return v


def _decode(text, dtype):
    if not text or len(text)>10_000_000:
        raise ValueError("Missing or oversized XCC payload")
    b=base64.b64decode(text.strip(),validate=True)
    size=np.dtype(dtype).itemsize
    if not b or len(b)%size:
        raise ValueError("Invalid XCC payload byte count")
    return np.frombuffer(b,dtype=dtype)


def _distance_to_union(midpoints, plan_intervals):
    """Minimum circular distance to positive-MU shortest-arc intervals."""
    intervals=list(plan_intervals)
    eligible=[r for r in intervals if r.get("delta_mu") is not None
              and float(r["delta_mu"])>0]
    if not eligible:
        raise ValueError("No positive-MU planned angular intervals")
    center=np.array([r["gantry_midpoint_deg"] for r in eligible],dtype=float)
    sweep=np.array([r["gantry_sweep_shortest_deg"] for r in eligible],dtype=float)
    if not np.all(np.isfinite(center)) or not np.all(np.isfinite(sweep)) or np.any(sweep<0) or np.any(sweep>=180):
        raise ValueError("Missing or ambiguous shortest-arc geometry")
    # Chunk both axes to bound temporary memory.
    out=np.full(len(midpoints),np.inf)
    for i in range(0,len(midpoints),512):
        m=midpoints[i:i+512,None]
        for k in range(0,len(center),512):
            d=np.abs((m-center[None,k:k+512]+180)%360-180)
            d=np.maximum(0,d-sweep[None,k:k+512]/2)
            out[i:i+len(m)]=np.minimum(out[i:i+len(m)],d.min(axis=1))
    return out


def analyze_xcc(source: str|Path, *, plan_intervals=None) -> XCCSignalAnalysis:
    """Parse accumulated samples and preserve signed changes (no clipping).

    The first sample is the baseline; no unrecorded initial interval is invented.
    Activity = signed net channel-sum rate > 1% of its positive P95.
    This is an exploratory activity proxy, not a beam-on detector.
    """
    source=Path(source)
    if source.stat().st_size>100_000_000:
        raise ValueError("XCC exceeds local 100 MB signal-analysis limit")
    root=SafeET.parse(source).getroot()
    if root.tag!="PTW" or root.find("Content") is None:
        raise ValueError("Expected PTW Content")
    c=root.find("Content")
    if c.findtext("DetectorArray/DeviceStoreMode")!="DoseAccumulated":
        raise ValueError("Signal differencing requires DoseAccumulated")
    if c.findtext("MeasurementPreset/MeasUnit")!="PTW_MEASUNIT_GY":
        raise ValueError("Unrecognized XCC measurement unit")
    numbers=_decode(c.findtext("DetectorArray/DetectorNumbers"),"<u2")
    n=len(numbers)
    if len(np.unique(numbers))!=n:
        raise ValueError("Duplicate detector numbers")
    frames=c.findall("MeasData/Measurement")
    if not 2<=len(frames)<=20000:
        raise ValueError("Need 2 to 20000 measurement frames")
    times=[]; angles=[]; sums=[]; changes=[]
    negative_channels=0; negative_mass=0.; positive_mass=0.
    previous=None
    for f in frames:
        t=_number(f.findtext("Time")); a=_number(f.findtext("Angle"))
        if times and t<=times[-1]:
            raise ValueError("XCC timestamps must increase strictly")
        if not 0<=a<=360:
            raise ValueError("XCC angle outside 0-360 degrees")
        x=_decode(f.findtext("Data"),"<f4").astype(float)
        if len(x)!=n or not np.isfinite(x).all():
            raise ValueError("Invalid detector count or non-finite signal")
        if previous is not None:
            d=x-previous
            neg=d<0; pos=d>0
            negative_channels+=int(neg.sum())
            negative_mass-=float(d[neg].sum())
            positive_mass+=float(d[pos].sum())
            changes.append(float(d.sum()))
        times.append(t); angles.append(a); sums.append(float(x.sum()))
        previous=x
    t=np.array(times); a=np.array(angles); s=np.array(sums)
    dt=np.diff(t); ds=np.array(changes); rate=ds/dt
    da=(np.diff(a)+180)%360-180
    mid=(a[:-1]+da/2)%360
    positive=rate[rate>0]
    p95=float(np.percentile(positive,95)) if len(positive) else None
    active=rate>p95*.01 if p95 is not None else np.zeros(len(rate),dtype=bool)
    w=np.where(active,np.maximum(ds,0),0)
    active_s=float(dt[active].sum())
    den=float(w.sum())
    pos_net=float(ds[ds>0].sum())
    dist=_distance_to_union(mid,plan_intervals) if plan_intervals is not None else None
    summary={
        "frames":len(t),"channels":n,"mode":"DoseAccumulated","unit":"PTW_MEASUNIT_GY",
        "first_time_s":float(t[0]),"last_time_s":float(t[-1]),"elapsed_s":float(t[-1]-t[0]),
        "median_interval_s":float(np.median(dt)),"min_interval_s":float(dt.min()),"max_interval_s":float(dt.max()),
        "first_sum":float(s[0]),"last_sum":float(s[-1]),"net_sum_change":float(s[-1]-s[0]),
        "final_peak_ratio":float(s[-1]/s.max()) if s.max()>0 else None,
        "negative_net_step_fraction":float(np.mean(ds<0)),
        "negative_channel_step_fraction":negative_channels/(len(ds)*n),
        "negative_net_mass_ratio":float(-ds[ds<0].sum()/pos_net) if pos_net>0 else None,
        "negative_channel_mass_ratio":negative_mass/positive_mass if positive_mass>0 else None,
        "positive_rate_p95":p95,"activity_threshold_1pct":p95*.01 if p95 is not None else None,
        "signal_active_s_1pct":active_s,"signal_active_fraction_1pct":active_s/float(dt.sum()),
        "signal_active_s_0p5pct":float(dt[rate>p95*.005].sum()) if p95 is not None else 0.,
        "signal_active_s_2pct":float(dt[rate>p95*.02].sum()) if p95 is not None else 0.,
        "active_rate_cv":float(np.std(rate[active])/np.mean(rate[active])) if active.any() else None,
        "recorded_angle_sweep_shortest_deg":float(np.abs(da).sum()),
        "recorded_angle_max_step_deg":float(np.abs(da).max()),
        "signal_active_angle_sweep_deg":float(np.abs(da[active]).sum()),
        "signal_active_rotating_time_fraction":float(dt[active & (np.abs(da)>.1)].sum()/active_s) if active_s>0 else None,
        "angular_match_basis":"unordered_plan_union_no_sync" if dist is not None else "not_requested",
        "first_sample_is_baseline":True,"measured_cp_sync":False,"measured_gamma_reconstructed":False,
    }
    for tol in (1,2,3,5):
        summary[f"active_positive_signal_within_{tol}deg_fraction"]=(
            float(w[dist<=tol].sum()/den) if dist is not None and den>0 else None)
    summary["active_positive_signal_weighted_nearest_deg"]=float(np.dot(w,dist)/den) if dist is not None and den>0 else None
    rows=[{
        "frame_from":i,"frame_to":i+1,"time_from_s":float(t[i]),"time_to_s":float(t[i+1]),
        "recorded_angle_from_deg":float(a[i]),"recorded_angle_to_deg":float(a[i+1]),
        "recorded_angle_mid_deg":float(mid[i]),"recorded_shortest_sweep_deg":float(abs(da[i])),
        "channel_sum_at_end":float(s[i+1]),"signed_net_channel_sum_change":float(ds[i]),
        "signed_net_channel_sum_rate":float(rate[i]),"activity_proxy_1pct":int(active[i]),
        "nearest_planned_positive_mu_angle_distance_deg":float(dist[i]) if dist is not None else None,
    } for i in range(len(ds))]
    sectors=[]
    sec=(mid//30).astype(int)*30
    for k in sorted(set(sec)):
        sel=sec==k
        sectors.append({
            "sector_start_deg":int(k),"sector_end_deg":int(k+30),"interval_count":int(sel.sum()),
            "signed_net_channel_sum_change":float(ds[sel].sum()),
            "active_positive_net_channel_sum_change":float(w[sel].sum()),
            "active_time_proxy_s":float(dt[sel&active].sum()),
            "recorded_sweep_deg":float(np.abs(da[sel]).sum()),
        })
    return XCCSignalAnalysis(summary,rows,sectors)


def main():
    """Private numbered-folder import; pairing by folder, not independently verified."""
    import argparse
    from .dicom import read_rtplan
    parser=argparse.ArgumentParser(description="Research-only XCC signal analysis in numbered case folders")
    parser.add_argument("case_root",type=Path)
    parser.add_argument("--output-dir",required=True,type=Path)
    parser.add_argument("--no-plan",action="store_true",help="Skip angular union comparison")
    args=parser.parse_args()
    if not args.case_root.is_dir():
        parser.error("Case root must be a directory")
    if args.output_dir.resolve().is_relative_to(args.case_root.resolve()):
        parser.error("Output must be outside raw case tree")
    cases=sorted((p for p in args.case_root.iterdir() if p.is_dir() and p.name.isdecimal()),key=lambda p:int(p.name))
    if not cases or len({int(p.name) for p in cases})!=len(cases):
        parser.error("Need unique numbered case folders")
    summaries=[]; intervals=[]; sectors=[]
    for p in cases:
        key={"case_index":int(p.name)}
        xs=[f for f in p.iterdir() if f.is_file() and (f.suffix.lower()==".xcc" or f.name.lower().endswith(".xcc.xml"))]
        plans=[f for f in p.iterdir() if f.is_file() and f.suffix.lower()==".dcm" and not f.name.lower().endswith("_dose.dcm")]
        try:
            if len(xs)!=1 or (not args.no_plan and len(plans)!=1):
                raise ValueError("Ambiguous input bundle")
            plan=None
            if not args.no_plan:
                beams=read_rtplan(plans[0],include_transitions=True)
                plan=[row for beam in beams for row in beam["transition_data"]]
            r=analyze_xcc(xs[0],plan_intervals=plan)
            summaries.append({**key,**r.summary,"pairing_basis":"numbered_folder_not_verified"})
            intervals.extend({**key,**x} for x in r.intervals)
            sectors.extend({**key,**x} for x in r.sectors)
        except Exception as exc:
            raise SystemExit(f"Case {key['case_index']}: {type(exc).__name__}; review input locally") from None
    args.output_dir.mkdir(parents=True,exist_ok=True)
    for name,rows in [("xcc_case_summary.csv",summaries),("xcc_intervals.csv",intervals),("xcc_sectors.csv",sectors)]:
        with (args.output_dir/name).open("w",encoding="utf-8",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader(); writer.writerows(rows)
    print(f"Analyzed {len(summaries)} XCC files; {len(intervals)} intervals. No raw channels or patient IDs exported.")


if __name__=="__main__":
    main()
