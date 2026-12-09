# XCC signal v0.7

Local research only. Read PTW XML with DoseAccumulated and PTW_MEASUNIT_GY, finite little-endian float32 frames, unique detector numbers (uint16 in the studied format), strictly increasing Time, recorded Angle in degrees. Unsupported modes are rejected. No raw detector arrays exported. The first stored frame is a baseline; its preceding acquisition interval is unknown.

For adjacent samples compute signed channel changes, their sum and the sum divided by recorded time difference. Do not clip negative increments. Negative mass ratio means magnitude of negative changes divided by positive changes, separately at channel and summed levels. These are signal diagnostics, not patient dose or machine output errors.

Activity proxy: positive net sum rate > 1% of its positive P95. Also compute time above 0.5% and 2% for sensitivity. This is not a calibrated beam-on flag or machine dose rate. Rotation proxy uses recorded shortest angular changes greater than 0.1° per sample interval; actual gantry motion needs independent verification.

Angular check: nearest circular distance of recorded interval midpoint to union of shortest-arc intervals with positive planned ΔMU. Tolerances 1, 2, 3, 5° are exploratory; weights are positive summed increments above the activity threshold. No correction for angle convention, no time offset fit, no exact CP/beam association. Long/ambiguous planned intervals are rejected. Matching angular sets cannot verify temporal sequence, overlapping arcs, actual MLC motion or QA correctness.

Sector width 30°, each interval assigned to midpoint (signed sums preserved). It is not a fluence map, a dose calculation or a comparison of signal to MU.

Run on a secure workstation:

    rtpi-xcc /secure/numbered-cases --output-dir /secure/private-xcc-results

Each numbered folder must contain exactly one XCC and one RTPLAN, or use --no-plan. Pairing is by folder and not independently verified; RTPLAN parsing inherits current MLCX support and shortest-angle limitations. Three CSVs contain case index, aggregate signals, intervals and angular sectors only. All derived clinical research data remain confidential. Never upload to public GitHub or public demo.

Synthetic tests check shape, metadata, negative increments, angle wrap, union and missing signal. They do not constitute clinical or device validation.