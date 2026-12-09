import base64
import numpy as np
import pytest
from rtpi.xcc_signal import analyze_xcc


def blob(values,dtype):
    return base64.b64encode(np.array(values,dtype=dtype).tobytes()).decode()


def make(tmp_path,values=((0,0),(2,1),(1,3),(3,3)),times=(.2,.4,.6,.8),
         angles=(359,1,3,5),mode="DoseAccumulated",numbers=(0,1)):
    frames="".join(f"<Measurement><Time>{t}</Time><Angle>{a}</Angle><Data>{blob(x,'<f4')}</Data></Measurement>"
                   for t,a,x in zip(times,angles,values))
    text=f"<PTW><Content><DetectorArray><DeviceStoreMode>{mode}</DeviceStoreMode><DetectorNumbers>{blob(numbers,'<u2')}</DetectorNumbers></DetectorArray><MeasurementPreset><MeasUnit>PTW_MEASUNIT_GY</MeasUnit></MeasurementPreset><MeasData>{frames}</MeasData></Content></PTW>"
    p=tmp_path/"synthetic.xcc";p.write_text(text);return p


def test_signed_channel_changes_and_wrap(tmp_path):
    p=make(tmp_path)
    r=analyze_xcc(p,plan_intervals=[{"delta_mu":2,"gantry_midpoint_deg":2,"gantry_sweep_shortest_deg":6}])
    assert r.summary["frames"]==4
    assert r.summary["channels"]==2
    assert r.summary["net_sum_change"]==6
    assert r.summary["negative_channel_mass_ratio"]==pytest.approx(1/7)
    assert r.summary["recorded_angle_sweep_shortest_deg"]==6
    assert r.summary["active_positive_signal_within_2deg_fraction"]==1
    assert sum(x["signed_net_channel_sum_change"] for x in r.intervals)==6
    assert sum(x["signed_net_channel_sum_change"] for x in r.sectors)==6
    assert r.summary["measured_cp_sync"] is False


def test_negative_net_increments_not_clipped(tmp_path):
    r=analyze_xcc(make(tmp_path,values=((0,0),(2,2),(1,1),(3,3))))
    assert [x["signed_net_channel_sum_change"] for x in r.intervals]==[4,-2,4]
    assert r.summary["negative_net_mass_ratio"]==.25
    assert r.intervals[1]["activity_proxy_1pct"]==0


def test_stationary_angle_match_and_no_positive_signal(tmp_path):
    p=make(tmp_path,angles=(90,90,90,90))
    r=analyze_xcc(p,plan_intervals=[{"delta_mu":1,"gantry_midpoint_deg":91,"gantry_sweep_shortest_deg":0}])
    assert r.summary["active_positive_signal_within_1deg_fraction"]==1
    assert r.summary["signal_active_rotating_time_fraction"]==0
    q=analyze_xcc(make(tmp_path,values=((1,1),)*4))
    assert q.summary["signal_active_fraction_1pct"]==0
    assert q.summary["positive_rate_p95"] is None
    assert q.summary["negative_net_mass_ratio"] is None


@pytest.mark.parametrize("kwargs",[
    {"mode":"Other"},{"numbers":(0,0)},{"times":(.2,.2,.6,.8)},
    {"values":((0,0),(1,),(1,1),(1,1))},
    {"values":((0,0),(float("nan"),1),(1,1),(1,1))},
])
def test_bad_input_rejected(tmp_path,kwargs):
    with pytest.raises(ValueError):
        analyze_xcc(make(tmp_path,**kwargs))


def test_ambiguous_angle_rejected(tmp_path):
    with pytest.raises(ValueError):
        analyze_xcc(make(tmp_path),plan_intervals=[{"delta_mu":1,"gantry_midpoint_deg":0,"gantry_sweep_shortest_deg":180}])
