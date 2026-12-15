# Can the earliest return on one launch be a sharp geometric clock?

**No on the signed pulse if the entire reading is one fixed binary measurement of that launch.** As the deadline approaches the blank radial return from above, an ordinary delayed spherical light front predicts a finite loss of yes answers per unit drive. The maximum possible loss on the prepared pairs tends to zero. This separates an individual return from a travel time that observers infer statistically. It does not rule out a gravitational response of the inferred geometry.

[Forecast](deadline_floor.json) · [Calculation](deadline_floor.py) · [Independent ray shooting](test_deadline_floor.py) · [Probability implication](DeadlineFloor.lean) · [Smooth display control](smooth_tag.md)

## 2a · The detector restriction

C and D compare the [two hidden-sign pulses](six_marks.md) on separate copies. Allow Middle any fixed protocol using **all** directions, fresh independent probes, feedback and all outcomes of one launch. The extra apparatus is identical on the blank and drive. The drive enters only through the signed preparation. Clocks, addressing, station keeping and the choice of responder must either be part of that protocol or independent of the drive. The protocol may vary with the deadline. An externally repositioned rim depending on the drive, a selected rare subensemble or a time extracted from estimated frequencies need separate analysis.

Write p for the blank yes probability and a dot for the right derivative in pulse strength t. On the [normalized product](mark_limit.md) the [effect bound](early_weight.md) gives, even with unbounded angular coverage,

    −ṗ ≤ b[p+√(2p(1−p))],        b=‖BΩ‖².

Here b tends to .14567148 at either width. Only finiteness is needed. This bound also applies on the coherent limiting field. Expand a coherent displacement of amplitude ±√(tb) on the one normalized packet mode, average over the sign, and retain the first derivative. The blank diagonal has coefficient −b, the one-packet diagonal +b and the blank to two-packet entry has modulus b/√2. For any yes effect Y, the off-diagonal matrix element is at most √[p(1−p)] by Y²≤Y. The [thermal tangent](pulse_curve.md) agrees on bounded regional readings. Applying the argument to it requires factoring the entire protocol through that regional algebra with a common apparatus.

**A more general proof needs only positivity.** Suppose the difference quotients at sufficiently small t agree with the right derivatives within ε, uniformly over the chosen detectors. Pick one such positive t. Nonnegative probabilities give −ṗ≤p/t+ε. Send p to zero first, then ε to zero. With a two-sided uniform derivative this also bounds increases near a blank null. Uniformity matters. The [thermal construction, step 4](thermal_curve.md) proves it on bounded effects. An unbounded or nonlinear estimate has no such guarantee.

## 2b · A different prediction for the same yes rate

In the [stationary shell test](mark_profile.md) suppose the two metric responses m and D have the constant value T=E/(4η)>0. The comparison uses both the radial release law and the common physical light geometry. Inner, Middle and Outer have independently fixed radii u=1/4, w=3/8 and v=1/2. Middle chooses a uniformly addressed respondent on the other rim, sends at the [specified early time](one_threshold.md), and asks if the corrected round trip beats **one** deadline on Middle's own clock. Retain all misses. Assume direct reciprocal propagation, no earlier path and a sharp boundary in delay at each angle. No angle measurement is needed on a trial.

Set h=1−r², C=1/(rh). For endpoint a=u or v choose a blank ray of impact α in (0,1/8]. In the integrals below integrate positively between w and a. Set c=√(1−α² h/r²). The reference angle, half deadline in units of √h(w), and the change of half travel time at fixed angle per T are

    Θ = α∫dr/(r²c),         τ = ∫dr/(hc),
    K = ∫[c C+(C−C(w))/c] dr/h.

The time derivative with respect to endpoint angle is α by the [optical length variation](one_threshold.md). Holding the deadline fixed gives

    p=sin²(Θ/2),             ṗ/T=−K sin(Θ)/(2α).

Set A=|1/a−1/w|. As α decreases to zero, Θ/α→A, p/α²→A²/4, and K tends to the radial delay J per T. Here J is .56416144 at Inner and .39998322 at Outer. Thus **ṗ/T tends to −.37610763 and −.13332774**, respectively. Each derivative is taken at fixed positive slack before decreasing the slack. The exact radial deadline has zero right derivative. Interchanging the operations would miss the obstruction.

| Inner impact | Half deadline above radial | Blank yes | Required loss per T | Minimum η for one launch, wide | Minimum η, narrow |
|---:|---:|---:|---:|---:|---:|
| 1/8 | .01188048 | .008261613 | .38458148 | 68.79 | 137.57 |
| 1/32 | .00065598 | .000438358 | .37654124 | 305.50 | 611.00 |
| 1/128 | .00004071 | .000027144 | .37613443 | 1239.72 | 2479.44 |

These are necessary sensitivity limits in unit horizon coordinates, never estimates of η. At finite time resolution and unknown η they cannot reject any particular physical clock. For any fixed finite η and either pulse the necessary lower limit diverges as the slack decreases. At fixed positive slack the same conflict arises if arbitrarily narrow rescalings of the pulse are admitted with common calibration, since E grows inversely with width while b stays fixed. The first argument needs only one width.

## How observers can still infer a clock

On n independent copies with separate hidden signs, the one-packet diagonals add positively and the n orthogonal two-packet amplitudes add in quadrature. Any one binary answer processed jointly satisfies −ṗ≤b[np+√(2np(1−p))]. For required loss d>0 put H=√((1−p)/2). Then n≥(√(H²+d/b)−H)²/p. This lower bound concerns realizing the sensitivity in **one output bit**. It is not a shot-noise calculation. A fixed finite number still fails in the sharp limit. The recorded example sets η=1 solely to illustrate the resource bound. At impact 1/8 on Inner the wide example requires at least 720 copies at that chosen scale. Sharing one common sign across n copies changes the bound to nb[p+√(2p(1−p))] by combining them into one packet with n times the squared norm. The analogous necessary minimum there is 69. A finite test needs an upper confidence limit for p on the small-p branch, a lower limit on the required loss and controlled timing uncertainty relative to the positive slack.

The result leaves two operational routes. Characterize a smooth distribution of recorded intervals and predict its changes with independent controls for service delay. The [signed detector example](smooth_tag.md) shows that the entire smoothed shift can come from the display. Alternatively reconstruct a time from many clock records and compare the inferred causal geometry across observers. The [same-rim deadline survey](mark_geometry.md) takes a different limit in which the predicted absolute change vanishes with p. Its premises still need independent tests on v4. Neither an unchanging earliest contact nor a shift of later samples alone establishes or excludes gravity.
