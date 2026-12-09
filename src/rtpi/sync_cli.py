"""Local VMAT angular/order compatibility. No clock synchronization or QA verdict."""
import argparse
import csv
from pathlib import Path
from .dicom import read_rtplan
from .xcc_signal import analyze_xcc
from .sync import align_ordered


def main():
    parser=argparse.ArgumentParser(description="Research-only ordered XCC / RTPLAN angle candidates")
    parser.add_argument("plan",type=Path)
    parser.add_argument("measurement",type=Path)
    parser.add_argument("--output-dir",required=True,type=Path)
    parser.add_argument("--tolerance-deg",type=float,default=2.)
    parser.add_argument("--direction-deadband-deg",type=float,default=.5)
    args=parser.parse_args()
    try:
        beams=read_rtplan(args.plan,include_transitions=True,require_all_mlcx=True)
        if not all(b["transition_summary"]["review_delivery_group"]=="VMAT" for b in beams):
            raise ValueError("Only all-VMAT plans supported")
        plan=[{"beam_number":b["beam_number"],**r} for b in beams for r in b["transition_data"]]
        measurement=analyze_xcc(args.measurement)
        result=align_ordered(plan,measurement.intervals,tolerance_deg=args.tolerance_deg,
                             direction_deadband_deg=args.direction_deadband_deg)
    except Exception as exc:
        raise SystemExit(f"Cannot analyze supplied pair ({type(exc).__name__}); review locally.") from None
    args.output_dir.mkdir(parents=True,exist_ok=True)
    for name,rows in [("ordered_summary.csv",[result["summary"]]),
                      ("ordered_candidates.csv",result["intervals"]),
                      ("ordered_planned_intervals.csv",result["plan"])]:
        with (args.output_dir/name).open("w",encoding="utf-8",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
            writer.writeheader();writer.writerows(rows)
    print(result["summary"]["status"])
    print("Candidate compatibility only: clock synchronization and actual MLC unverified.")


if __name__=="__main__":
    main()
