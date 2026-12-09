"""Conservative DICOM RTPLAN MLCX extraction, with no patient identifiers."""
from __future__ import annotations
from io import BytesIO
from pathlib import Path
from typing import BinaryIO
import numpy as np
from .metrics import Aperture, calculate_beam, control_point_records
from .transitions import MachineLimits, analyze_transitions
from .review import classify_delivery, rank_transitions

def _positions(sequence,previous:dict) -> dict:
    result=previous.copy()
    for item in sequence:
        result[str(item.RTBeamLimitingDeviceType)]=np.asarray(item.LeafJawPositions,dtype=float)
    return result

def _jaw(positions:dict, keys:tuple[str,...], default:tuple[float,float]) -> tuple[float,float]:
    for key in keys:
        if key in positions:
            jaw=positions[key]
            if len(jaw)!=2 or not np.all(np.isfinite(jaw)):
                raise ValueError(f"Invalid {key} jaw positions")
            return float(jaw[0]),float(jaw[1])
    return default

def read_rtplan(source:str|Path|BinaryIO|BytesIO, *, include_control_points:bool=False,
                include_transitions:bool=False, sector_width_deg:int=30,
                machine_limits:MachineLimits|None=None, review_min_mu:float=0.5,
                require_all_mlcx:bool=False) -> list[dict]:
    """Read supported MLCX beams; skip non-MLCX; reject malformed structures."""
    import pydicom
    from pydicom.errors import InvalidDicomError
    try:
        ds=pydicom.dcmread(source,stop_before_pixels=True)
    except InvalidDicomError:
        # Some clinical TPS exports contain a valid implicit-VR dataset
        # without the 128-byte Part-10 preamble or file meta information.
        # Read conservatively and validate SOP Class/Modality afterwards.
        if hasattr(source,"seek"):
            source.seek(0)
        ds=pydicom.dcmread(source,stop_before_pixels=True,force=True)
        from pydicom.uid import RTPlanStorage
        if str(getattr(ds,"SOPClassUID",""))!=str(RTPlanStorage):
            raise ValueError("Headerless input is not a validated RTPLAN SOP Class")
    if str(getattr(ds,"Modality",""))!="RTPLAN":
        raise ValueError("Expected a DICOM RTPLAN file")
    if not getattr(ds,"BeamSequence",None):
        raise ValueError("RTPLAN has no BeamSequence")
    mu_by_beam={}
    for fg in getattr(ds,"FractionGroupSequence",[]):
        for ref in getattr(fg,"ReferencedBeamSequence",[]):
            number=int(ref.ReferencedBeamNumber)
            if not hasattr(ref,"BeamMeterset"): continue
            mu=float(ref.BeamMeterset)
            if number in mu_by_beam and not np.isclose(mu_by_beam[number],mu):
                raise ValueError("Conflicting BeamMeterset between fraction groups")
            mu_by_beam[number]=mu
    summaries=[]
    for beam in ds.BeamSequence:
        devices={str(d.RTBeamLimitingDeviceType):d for d in getattr(beam,"BeamLimitingDeviceSequence",[])}
        if "MLCX" not in devices:
            if require_all_mlcx: raise ValueError("Unsupported beam in strict MLCX analysis")
            continue
        boundaries=np.asarray(devices["MLCX"].LeafPositionBoundaries,dtype=float)
        n=len(boundaries)-1
        if n<1 or not np.all(np.isfinite(boundaries)) or not np.all(np.diff(boundaries)>0):
            raise ValueError("Invalid MLCX leaf boundaries")
        cps=getattr(beam,"ControlPointSequence",None)
        if not cps: raise ValueError("MLCX beam has no control points")
        prior={}; aps=[]; cmw=[]; angles=[]; angle=None; directions=[]; direction=None
        for cp in cps:
            prior=_positions(getattr(cp,"BeamLimitingDevicePositionSequence",[]),prior)
            if "MLCX" not in prior:
                raise ValueError("Missing MLCX positions at initial control point")
            leaf=prior["MLCX"]
            if len(leaf)!=2*n:
                raise ValueError("MLCX leaf position count mismatch")
            xjaw=_jaw(prior,("ASYMX","X"),(-np.inf,np.inf))
            yjaw=_jaw(prior,("ASYMY","Y"),(float(boundaries[0]),float(boundaries[-1])))
            aps.append(Aperture(leaf[:n].copy(),leaf[n:].copy(),boundaries,xjaw,yjaw))
            if not hasattr(cp,"CumulativeMetersetWeight"):
                raise ValueError("Control point missing CumulativeMetersetWeight")
            cmw.append(float(cp.CumulativeMetersetWeight))
            if hasattr(cp,"GantryAngle"): angle=float(cp.GantryAngle)
            angles.append(angle)
            if hasattr(cp,"GantryRotationDirection"): direction=str(cp.GantryRotationDirection).strip().upper()
            directions.append(direction)
        if hasattr(beam,"FinalCumulativeMetersetWeight") and not np.isclose(float(beam.FinalCumulativeMetersetWeight),cmw[-1],atol=1e-5):
            raise ValueError("Final cumulative meterset weight does not match last CP")
        num=int(beam.BeamNumber)
        out=calculate_beam(num,f"Beam {num}",aps,cmw,mu_by_beam.get(num)).to_dict()
        # The VMAT interval MCSv is not a score for static-gantry IMRT.
        # Infer arc rotation only from actual changes in gantry angle at CPs.
        rotates = any(
            a is not None and b is not None and
            abs(((b-a+180.) % 360.) - 180.) > 1e-5
            for a,b in zip(angles[:-1],angles[1:])
        )
        if not rotates:
            out["mcs_vmat_jaw_clipped"] = None
            out["notes"] = (
                "No changing gantry angle: VMAT MCSv not applicable. "
                "LSV/beamAAV are geometric CP descriptors only."
            )

        if include_transitions:
            summary=analyze_transitions(
                aps,cmw,angles,mu_by_beam.get(num),
                final_cmw=float(beam.FinalCumulativeMetersetWeight)
                          if hasattr(beam,"FinalCumulativeMetersetWeight") else None,
                sector_width_deg=sector_width_deg,limits=machine_limits)
            out["transition_summary"]=summary.summary
            group=classify_delivery(getattr(beam,"BeamType",""),angles)
            out["transition_summary"]["review_delivery_group"]=group
            for i,row in enumerate(summary.transitions):
                row["gantry_rotation_direction"]=directions[i]
            diagnostics=rank_transitions(summary.transitions,group,min_mu=review_min_mu)
            out["transition_data"]=[{**row,**review}
                                    for row,review in zip(summary.transitions,diagnostics)]
            out["sector_data"]=summary.sectors
        if include_control_points: out["control_point_data"]=control_point_records(aps,cmw,angles)
        summaries.append(out)
    if not summaries:
        raise ValueError("No supported MLCX beams found (MLCY/non-MLC unsupported in v0.1)")
    return summaries
