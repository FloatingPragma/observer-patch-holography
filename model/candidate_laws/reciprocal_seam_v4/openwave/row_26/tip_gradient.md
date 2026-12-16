# One clock comparison beyond the two planes

**2b · One independent midpoint rate would complete the quadratic lapse
calibration.** Even 34 endpoint rates can miss it. A single directional
gradient is another sufficient reading, provided the direction and the
instrument have independent calibrations.

[Calculation](tip_gradient.py) · [Controls](tip_gradient.json) ·
[Exact rank and weights](test_tip_gradient.py) · [Echo algebra](RadarClock.lean)

## What the holders can supply

Take [entry 1235](survey_rank.md) on Level 202 r13952, release
`20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Use the shared electric slots on the [saved extract](../row_27/guide_scale.json).
Place holder 2 (1370901768) at the origin and 1 (1370901816) at
(0,−1,0). The 41 enrolled links within the extract give consistent
integer coordinates for 34 holders. Exactly 17 have coordinate sum
ℓ=0 and 17 have ℓ=−1. No holder is at the midpoint of 21.

Grant stationary reciprocal propagation, a uniform static blank and the
[echo survey](radar_clock.py) with its calibrated Gram G and blank step r.
For each clock compare its elapsed interval between two received tags to
the interval at 2 between their emissions. Under stationary delays,
the first log-ratio change gives the lapse slope n relative to 2.
The [visitor experiment](visitor_echo.md) counts local records. Its
matched appointments supply no such lapse response.

Use the quadratic approximation n(x)=L·x+Q(x) in dimensionless coordinates.
The 34 endpoint evaluations have rank eight on nine coefficients. Their
only invisible direction is ℓ(ℓ+1), whose dimensionless Laplacian
Λ=tr(G⁻¹ Hess n) is 30+12√5. Even with the same optical metric the physical
scalar slope changes by −4Λ/r². With the [small-ball hypotheses](survey_rank.md),
the resulting leading fixed-volume area correction is +8πr²Λ/15.

## Two ways to close the gap

* **Clock only.** With the additional stations 4 and W, the one-chord
  formula `ONE` in [the decoder](radar_clock.py) uses rates 13456XYW and
  Q(x₁). A separate stationary clock at the calibrated blank midpoint
  gives Q(x₁)=2n₁−4n_mid. This follows by evaluating the quadratic at
  x₁ and x₁/2. First-order station motion drops out at a uniform blank.
  The hidden slope gives n_mid=−1/4. Replacing this clock by the mean
  of the two endpoint reports gives zero and misses the area correction.
  An edge would need its own independently demonstrated midpoint response.
* **One direction.** Use weights w from [four_chords](RadarClock.lean)
  on 1,5,6,X. Their sum against Q is Λ. Put
  μ=Σ wᵢ xᵢ=−((5+3√5)/2,(45+19√5)/2,5+√5),
  m=√(μᵀGμ)=38.07905 and e=μ/m. Then
  Λ=Σ wᵢ nᵢ−m g with g=L·e. Two independent clocks at ±e/2 give
  g=n(e/2)−n(−e/2). Alternatively, in static geometry with light
  speed one, g is r times the slope of the proper acceleration needed
  to hold 2 along e. The released acceleration has opposite sign.
  Inferring g from the attraction one aims to predict would assume
  that component of the answer. The clock construction avoids it.

Both recover the supplied area on all four unit-step controls.
An error ε in g alone costs at most 38.08ε in Λ. A midpoint-rate error
alone costs 4(30+12√5)ε. Include the other clock and optical errors and
bound higher derivatives separately. For example ℓ(ℓ+1)(ℓ+1/2) vanishes
on both planes and at the midpoint but has a nonzero Laplacian at 2.
The formulas are exact on quadratic slopes. No interior clock or
gravitational response was measured.

Replay with
`python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.tip_gradient`.
