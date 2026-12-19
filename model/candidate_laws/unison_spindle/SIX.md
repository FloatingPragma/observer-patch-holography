# Can home 319 measure its distance to home 0?

**One receiver has evidence for a return through its partner. Neither
receiver can assign it a reliable distance.** On Spindle L2-113093,
home 319's opening affects the predicted response of home 0 at its
write 32. By write 62 the loop measurements at 319 favour keeping
that contribution by more than 20 to 1. This is the strongest case
among eight comparisons. The advantage for the full panel disappears
on removing that sphere. There is no commanded reply in this law.

**Deliberately leave out the last pair.** Use four other homes to
locate 0 and 319 from fourteen pair comparisons. Predict the remaining
return at 0 and at 319. A plane, a curved surface, three coordinates
and even a constant time all survive. On each of the eight held
records, the 95% confidence set for the response centroid covers
the entire 32-write window. A physical radial coordinate remains open.

![On four spheres the long return comparison favours a relay. Removing one sphere removes the advantage. Every trial centroid is compatible with the held readings.](six_returns.png)

[Initial plan](SIX_PLAN.md) · [Timing follow-up](SIX_TIMES_PLAN.md)
· [Detector code](six_stations.py) · [Checks](test_six_stations.py)
· [Earlier two-way comparison](ROUND_TRIP.md) · [Depth criterion](CENTRED.md#which-law-to-keep-and-what-would-prove-depth)

## 2a · What did the two observers measure?

Reopen the twelve local settled 320-home histories. This is a
retrospective experiment on active measurements made during repair.
After settlement both 0 and 319 verify the files, complete public
histories and receipts. Use each meter once even if several homes
carry its answer. The [reader](clock_trial.py) checks that the
archives agree on the active stop and that opposite defects do
not coexist at settlement. It removes the random seed.

| Local manifest | SHA-256 |
|---|---|
| [Originals](manifest.json) | ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767 |
| [Replicas](clock_replica/manifest.json) | e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c |

* Calibrate on 6093, 7093 and 8093. Test on 106093, 109093,
  110093, 111093, 112093 and 113093. Runs 9093, 107093 and 108093
  ended at writes 44, 39 and 34. They cannot supply the primary
  window. The longer comparison also loses 106093 and 109093.
* One admitted active write advances each local hand by the
  [calibrated modular increment](README.md) π/(6 log 3). Compare
  corresponding service labels. No absolute origin, moving clock,
  optical speed or SI distance follows from that correspondence.
* The anchors are homes 199, 242, 133 and 115. We used their angular
  separation to choose them. None of the six homes shares a detector
  corner with another of the six. Use all three loops at each anchor,
  and only loops 0 and 123 at the two test homes for fitting. Erase
  loops 46 and 43 of 0 and 121 and 125 of 319 before fitting. The
  reader checks that the fitted inputs are identical with them erased.
  These four loops alone score the held pair in both directions.
* The [opening comparison](TWO_CENTRES.md) changes the three first
  contrast magnitudes at the source together. Swap the halves of
  the half-normal percentile and keep each sign. Each winner, transfer
  and stopping decision stays fixed. Both readings of the source use
  the same disclosed other settings. The source here is a random
  experimental setting recorded in the repair.

### Which part came back?

On the actual opening calculate the ordinary field report and the
one for the other opening. At the remote home use the three incident
central terms from the [loop calculation](ROUND_TRIP.md). For triplet
and doublet traces A and D the term is (2 Im A − 3 Im D)/5. Replace
each term on one write by the mean of the two predictions. This
removes the part that changes sign under the exchange. Its contribution
to the kick is a circulation, so the modification preserves the
measured divergence. Propagate forward and compare with the **same**
measured sender reports. A second control restores the removed kick
one write later.

This comparison needs the full calibrated interaction. Only the
predictor changes. The remote meter noise never drives the repair.
There is no second measured sphere, programmed mirror or separately
timed response to a received word. The turn at 26 or 32 is chosen by
the analyst. The measurements alone do not say when the station
received the opening. This matters even if the response is strong.

Let p and q be the ordinary and changed predictions for the sender's
eight retained quadratures per write. Given settings and transfers,
the detector variance per component is 3. Sum the inner product of
p − q with the measured reading minus their midpoint and divide by
3 for the log likelihood ratio. The outward test compares the two
openings on the partner's meters through the chosen write. The return
test uses the sender's subsequent writes through twice that label.

| Comparison | Through 52, six spheres | Through 64, four spheres |
|---|---:|---:|
| Outward log likelihood ratio | 8.91 | 40.71 |
| Return versus removed contribution | 1.43 | 6.93 |
| Return versus one write late | 1.25 | −1.19 |
| Return versus removal without 113093 | 0.49 | −0.08 |
| Timing contrast against a late contribution at arbitrary gain, in SD | 1.13 | 1.18 |

[Measurements and controls](six_stations.json) · [Scores](six_ranges.json)
· [Timing reader](six_timing.py) · [Time series and omissions](six_timing.json)

These windows overlap. Count neither the scores nor the other uses
of these measurements as independent experiments. For the last row
project the prompt change perpendicular to the delayed change separately
for each directed leg. This permits an arbitrary multiplier for each
delayed signal. Under that family the projection has zero mean. The
partner's own measurement of the marked central term is also
inconclusive, at −0.75 and −1.14 SD from the midpoint. At write 64
the strongest leg contributes 6.56 log units while the same direction
on 112093 contributes −4.27. Selecting the strongest example does
not provide an independent confirmation.

**How early could any reader discriminate these alternatives?**
For these two specified Gaussian predictions the optimal equal-prior
classification accuracy is Φ(‖p − q‖/(2√3)). Project on their
difference and split at the midpoint to obtain the formula. In the
first half of the return window the accuracies against removal are
50.17% and 50.36%, even pooling both directions on all eligible test
spheres. The full windows give 89.31% and 98.98%. These are limits
for these selected meters and conditional means. A likelihood
crossing dates the accumulation of evidence, not the wavefront.

## 2b · Predicting a measurement withheld in both directions

[Range reader](six_ranges.py) · [Per-sphere forecasts](six_ranges.json)

For each loop and time project the four readings onto the unit
direction of the difference of the forecasts perpendicular to their
sum. At projected norms below 0.00001 use a quarter turn of the
normalized sum in each quadrature pair. No response magnitude enters
as an observation. The directions themselves require the interaction
calculation. Average these signed readings over the first 44 writes
for the outward response and 27–52 for the return. When coefficients
reuse a meter, their covariance is three times their dot product in
the original quadratures.

On the fourteen other pairs fit an intercept minus a slope times
angular separation, using the [three slow directions](SPREAD.md)
to set the angles. Repeat with the chord. Fit the return separately.
The angular slope is 0.200 ± 0.029 outward and 0.059 ± 0.036 on
return. With the chord it is 0.421 ± 0.060 and 0.142 ± 0.077.
Both return slopes fail the planned two-sided 95% resolution test.
These averages can also change with signal strength. They supply
no independently calibrated conversion to length.

For the diagnostic forecasts combine the two directions by generalized
least squares on each test sphere. Fit coordinates to the fourteen
outward comparisons by minimizing their joint squared error from
twelve fixed starts per dimension. The geometry fit gets the scalar
calibration and detector estimates, without the bearing table.
Translate to each test home as origin. The two charts are translations
of a single fit. Their agreement by construction earns no evidence.
The actual test is on each receiver's held measurements.

For the arc calibration the 12 held outward scores give χ² of 10.38
in three coordinates and 13.85 on the fixed curved surface. The
difference is 3.47 ± 5.91 given these frozen forecasts. On return
the corresponding scores are 8.42 and 6.87. The constant gives
6.88. The chord comparison also leaves the surface competitive.

**What the dimension theorem would require.** The [surface history
theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L948)
and [Lean reconstruction](../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean)
need a positive rank-three anchor block and a compatible full table
along with the panel and clock hypotheses. Form the [anchor Gram
matrix](CENTRED.md#a-sufficient-test-in-a-locally-euclidean-regime)
from the six outward deficits, before dividing by the common slope.
Propagate six simultaneous 95% intervals for those deficits through
the squared distances, allowing for intercept noise. Bound the
spectral error by the norm of the entrywise error matrix. No sphere
clears that sufficient test in either calibration. This already
assumes a valid ruler and omits routing, motion and curvature errors.
A rank-three chord fit could itself describe a two-dimensional shell.

## 2a and 2b · Timing from returns alone

[Follow-up plan](SIX_TIMES_PLAN.md) · [Moments](six_moments.py)
· [Measurements](six_moments.json) · [Fits](six_times.py)
· [Intervals and forecasts](six_times.json)

The follow-up uses the longer window because we saw the larger
return score. On the same fourteen other pairs use only returns
for the placement. Let x be the measured signed loop average at
lag t after write 32. Record U = Σx and V = Σ(t − 16.5)x for
t from 1 to 32. At a proposed response centroid T the contrast
V − (T − 16.5)U has zero mean for every strength with that
centroid. This also handles a zero signal, where the centroid
cannot be identified. The centroid of a signed response need
not lie in the window. The trial family restricts it to that window.

For each held leg the exact conditional variances of U and V are 48
and 4092, with zero covariance. Invert the normal test without ever
dividing by a noisy U. On **every held leg** the 95% set includes
the entire window. On 41 of the 56 other reciprocal pairs it does
too. For each such pair the two directions' moments are added before
the test, allowing separate amplitudes with a common centroid.

On the three training histories the fitted time rises from 18.41
writes at zero angle to the window boundary of 32 at π. This gains
only 0.57 in squared error over one constant time. Freeze this
conversion. Place the stations from the other pairs on each check
history and score the held contrasts with both strengths free.

| L2 history | Plane, writes | Three coordinates, writes | Fixed surface, writes | Constant, writes |
|---|---:|---:|---:|---:|
| 110093 | 32.0 | 28.8 | 26.2 | 24.7 |
| 111093 | 26.2 | 26.2 | 26.2 | 24.7 |
| 112093 | 32.0 | 32.0 | 26.2 | 24.7 |
| 113093 | 30.3 | 30.3 | 26.2 | 24.7 |
| Held χ² for eight readings | 3.46 | 3.35 | 2.58 | 2.09 |

The numerical fits give examples. They neither certify global
minima nor establish a time of flight. The two active clocks time
a response within a selected window. They still need an independently
identifiable emission at the partner, a calibrated turnaround and a
test against surface routing. A useful next comparison is a reply
whose sign depends on a locally *detected* opening, with an independent
record of the decision write. If that needs feedback beyond Spindle,
it is a new instrument and requires its own settlements.

## Reproduce

The independent implementation uses the other end's ledger, a
second derivative calculation by prefix and suffix products and
a Taylor matrix exponential. Across the six checks the maximum
absolute numerical difference in the tested predictions is below
0.00000006. A known noncoplanar survey, a planar control and a
synthetic pulse check the instruments. None enters the measured
scores. The local floating point archives and pinned environment
matter for the late nonlinear predictions.

~~~sh
p=model.candidate_laws.unison_spindle
for step in six_stations six_ranges six_timing six_moments six_times six_plot
do
  python -B -m "$p.$step"
done
python -B -m pytest -q model/candidate_laws/unison_spindle/test_six_stations.py
~~~
