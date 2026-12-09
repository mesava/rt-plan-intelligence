# Ordered angular compatibility — v0.8

Research-only. This is a set-valued angular alignment, not a time synchronization, delivery log, fluence reconstruction, dose measurement by CP, or QA verdict.

1. Read all MLCX beams, inherited planned GantryAngle and GantryRotationDirection. Validate that direction agrees with the signed shortest CP-to-CP step, reject missing/ambiguous directions including possible full revolutions in one interval. Partition each beam into successive direction blocks (CW/CC/NONE); consider only planned positive-MU intervals. Fixed-gantry plans are not applicable.
2. Select measured intervals using the existing XCC positive net channel-sum activity proxy (1% of positive rate P95). This is not a beam-on indicator. No clinical tolerance is implied.
3. For each recorded midpoint and planned interval, compute circular distance to the planned arc segment. Candidate if distance <= angle tolerance, and signs agree for recorded steps exceeding the direction deadband. For small steps direction is unknown, not zero motion.
4. For each possible beam permutation (up to 4 beams), retain all candidates that can belong to a nondecreasing path. Forward minimum and backward maximum feasible indices give exact candidate membership for the stated constraints. Rows with no local candidate are not forced into the path; such results are explicitly partial. If no chronological path exists, no ordered matches are returned. The path permits skips and repeated indices; compatibility is not evidence that every planned CP was delivered.
5. The union over feasible beam orders is used. A unique direction block or CP candidate is conditional on the assumptions. Even one candidate does not establish a time or MLC measurement. Signal-weighted fractions use positive active increments; these weights are not MU and not patient dose.

Default parameters: 2 degrees angular tolerance and 0.5 degrees direction deadband per recorded interval (exploratory choices, not machine limits). Repeat with different parameters to evaluate sensitivity. Do not select parameters merely to maximize matching. The CLI runs a single parameter pair; cohort sensitivity calculations can call the same library repeatedly. No angular offset fit or interpolation of MU/time.

Local invocation:

    rtpi-sync plan.dcm measurement.xcc --output-dir /secure/private-sync
    rtpi-sync plan.dcm measurement.xcc --output-dir /secure/private-sync --tolerance-deg 1 --direction-deadband-deg 0.2

Files: ordered_summary.csv, ordered_candidates.csv, ordered_planned_intervals.csv. No raw channels, names or UIDs are exported. Pairing is supplied by the user, not independently established. Export remains sensitive research data. The public website remains synthetic-only.

Synthetic tests include ambiguous beam order, direction changes, wrap, partial/no match, and comparison of the forward/backward candidate set with exhaustive enumeration. No clinical or device validation is claimed.

`ordered_candidate_ids` contains all compatible beam:CP-from–CP-to IDs separated by semicolons. Empty means no ordered candidate, not a measured zero signal. These are feasible candidates, not an inferred actual trajectory.
