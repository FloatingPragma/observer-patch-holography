# Can a receiver infer gravity from a fair repair?

**A conditional field works. The tested entropy balance fails.**
On 137 complete L2 Spindle histories, one driven massless
quantum field in 3+1 dimensions accounts for 77,688 angular
readings with the supplied small action and clock calibration.
A classical Gaussian instrument also fits. Under the first
radial interpretation, treating one write's conditional
record as the full inside entropy gives too little entropy
response for the proposed area change. This tests the
decoder. The repair and memory law is unchanged. The final
law and an expanding spacetime with physical gravity remain open.

| Question | What the receivers can check |
|---|---|
| [2a · One field across all sampled cuts](FIELD.md) | Predict two angular bands including the following opening loop, check time correlations and change the action scale. |
| [2b · What a source would imply](AREA.md) | Bound relative entropy and a corrected area response from paired electric powers. The ordinary area remains ambiguous. |
| [1 and 2a · Fair choices](FAIR.md) | Isolate a binary choice made in the repair and check its trace in the other readings. |
| [2b · Entropy limit](CAPACITY.md) | Compare the largest conditional entropy change of the affected hands with the inferred area difference using measured loop traces. |
| [2a and 2b · One complete history](HISTORY.md) | Remove field forecasts from the weights as well as the outcome. Use every eligible pair through the stop. |
| [2a and 2b · Changing the action](SCALE.md) | Give the hands the largest allowance compatible with the single-cut noise budget. |

## What remains open

The [OPH theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360)
and [Lean implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
carry an independently saturated stock at fixed volume to a
balance of entropy and area. A fair label saturates its own
small stock. To connect it to geometry one still needs a
record boundary, independent volume matching, an area
calibration and a preparation variation that the same law
admits. Our two conditional choices have the same current
load histogram. This property alone cannot match proper
volumes. The registers tested here also leave open the
entropy of later comparisons.

An independent test would match two preparations by
calibrated ranges, infer an area response from a separate
optical measurement and reserve another range or clock
measurement for prediction. The responses in enough
independent frames and the refinement estimates required
by the [spacetime argument](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2630)
are still missing. There is no inference here to cosmological
expansion, the observed particle spectrum or a benchmark grade.

## Replay

**1 · Evidence and clocks.** Use the original complete
settlements and two delivered journals per history.
[The receiver check](../clock_trial.py) reconstructs the
active payload independently at homes 0 and 319, compares
the reports and checks the stopping condition. These
comparisons use the active origin clocks after delivery.
The two copies count once. Home numbers identify distinct
observers within one sphere. Panels compare independent
experiments across spheres.

- The original 28 and 12 clock manifest SHA-256 values are
  in [the previous replay](../regular_ball/loop.json) under
  `pins`. See the [regular ball instructions](../regular_ball/REPLAY.md).
- Generate the two panels of 48 with the
  [standalone Collider instructions](../wall_clock/REPLAY.md)
  from [Mario Poneder's calibration](https://github.com/FloatingPragma/observer-patch-holography/pull/1380).
  Keep `DATA` pointing to their common parent.
  [The four SHA-256 pins](../wall_clock/replication.py)
  cover both laws. The analogue deliveries agree on the
  matched Loom controls. The Spindle records alone supply
  the scores. No distinction between the hands follows
  from these common readings.
- For `RUN` follow the [32-booking generation](../regular_ball/REPLAY.md#one-receiver-on-a-fresh-selection)
  and verify [the manifest](../regular_ball/receiver/manifest.json),
  SHA-256 `a815c668be5ff4c8056e68fdbf9d22384717153ebca47e9e32edbd4c60fd2c0f`.
  L2-788093 was selected by the previous work test. It
  contributes once. Only the full-history study includes
  the other 31.

From the repository root, with the model environment active,
run the following to replace the derived reports.

~~~sh
m=model.candidate_laws.unison_spindle.diamond
python -m "$m.trial" "$DATA"
python -m "$m.fair" "$DATA"
python -m "$m.capacity" "$DATA"
python -m "$m.history" "$DATA" "$RUN"
python -m "$m.scale" "$DATA" "$RUN"
python -m pytest -q model/candidate_laws/unison_spindle/diamond
(cd Lean && lake env lean ../model/candidate_laws/unison_spindle/diamond/Diamond.lean)
~~~

The [finite algebra](Diamond.lean) checks scalar identities
and implications. The wave construction, instrument, analytic
estimates and interpretation of measured inputs are separate
arguments. The experiments reuse archived measurements and
the quoted confidence levels apply to each named family of
comparisons under its specified error law.
