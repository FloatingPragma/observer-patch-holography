# What two field panels can extrapolate from seven placements

**2a → 2b.** P and Q compare calibrated signed electric readings at matched
static unit transfers on the second guide of [the field experiment](field_positions.md).
The source is Reciprocal Seam v4, release `20261203-electric-seams-v1`,
seed 2026120202, Level 202 at radius 3,000. The run manifest SHA-256 is
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
[The receipt](eleven_chart.json) binds the cyclic neighbourhood extract,
tap addresses, and seven overlapping calibrations by digest.

Use order GABCDEFJKLH. G and H are the ends in [the seven-site comparison](field_seven.py).
F is the other enrolled neighbour of E. J, K and L branch from A, B and D.
The other contact at C is absent. Each fixture applies a signed electric
difference of minus one on the tree path from G, in path orientation,
with zero face difference. Hold the preparation fixed over two free field
writes. P and Q each record four distinct taps off the tree and one internal
tap (BC for P, CD for Q) at write one. P repeats its first tap and Q its
second at write two. Multiply by 18 and 162 respectively. These are exact
rational follow-ups on the archived contacts. The seven overlapping
fixtures agree with the millionth-unit bins within half a bin. No elapsed
time or additional moving particle is inferred from the order of writes.

## Predicting four placements

For any reading column set \(S_i r=\sum_{j\sim i}(r_j-r_i)\).
At an interior site the sum of input differences is the gradient of
minus a unit at that site. The sum around each face vanishes by
telescoping, so the free update preserves this gradient at every write.
For a tap oriented from \(a\) to \(b\) the unscaled result is
\(S_i r=\delta_{ib}-\delta_{ia}\). Thus at A, B, D and E solve
for the one missing reading. For example, off tree
\(r_K=3r_B-r_A-r_C\), with a correction of minus one on BC.
All 48 predicted entries match the replay. The comparison is retrospective.
Only the seven calibration rows enter this prediction. The held placements
are supplied, and the gradient identity gives the prediction independently
of any assumed spatial dimension.

## Which coordinates support fixed quadratic detectors?

Each panel with a constant has determinant 288 on GABCDEF. A plane
supplies at most six quadratic columns. The joint rank on eleven is
eight. The three shared relations are \(S_A,S_B+S_C+S_D,S_E\).
The two spaces of affine readings intersect in dimension six.
The five exterior columns including the delayed tap, plus a constant,
span precisely the functions harmonic at the five inner sites.

Take A as origin and \(x=AB,y=BC=CD,z=DE\) as an oblique basis with
Gram matrix \((2I+\mathbf1\mathbf1^\top)/2\). Supply either
\(t=\pm\sqrt{30}/20\) and choose
\[
G=-x/2+t(x-6y+z),\qquad F=E+z/2+t(z-x).
\]
Each team separately determines its affine map from G,A,B,C,E,F,
recovering D by harmonicity at C. The internal readings can be hidden.
For any coordinate functional, a star of its square is the sum of
the squared incident increments. Substitution gives
\[
 W=-10S_A+9(S_B+S_C+S_D)-10S_E,\qquad W r=0
\]
for every square and hence every quadratic by polarization.
The determinant of all ten quadratic monomials on the first ten
placements is \(63/8\). Every required column obeys the sole relation
and therefore has a unique quadratic representation on that chart.
The tests solve with each of J,K,L,H omitted in turn. Both choices agree
between teams yet give different squared GA to AB ratios
\(51/20\pm\sqrt{30}/30\). The extension is a calibration choice.
The comparison leaves the measured proper range open.

**Why one more exterior reading helps.** Center and normalize the last
three first-write exterior readings on the three pilots. Append the
scaled first reading minus their sum. The receipt gives the moment
matrix \(S\) of these four columns weighted by any combination
\(u,v,w\) of the three shared relations. Any three-coordinate quadratic
fit has a nonzero such relation. If the chart is affine on the four
columns, its three-dimensional coefficient subspace is totally
isotropic for \(S\), forcing rank at most two. The adjugate entries
13, 24 and 44 force \(v=0\), then 22 gives \(uw(u+w)=0\).
A lone end is semidefinite of rank two. With \(w=-u\) the form
on coefficients factors as \(2u(a-c)(a+c-d)\).
On each possible hyperplane the quadratic design has rank nine and
the combined rank with the actual readings is ten. The receipt gives
both violating contrasts. Thus the failure includes every affine
choice of the direction removed from the first four taps.

## Two controls on the same transfers

The unscaled AB tap at write one has star values \((-1,1,0)\).
On the displayed charts \(Wr_{AB}=19\) and \(\|W\|_1=192\).
The least possible worst error is exactly \(19/192\), attained by
subtracting that magnitude with the signs of \(W\) on its support.
More generally AB forces \(u=v\). For any common affine decoder
spanning ABCDE, the first four inner stars together are positive
definite on squares since their increments include the three pilots.
The E star is nonzero of rank at most two. These forms cannot cancel.
Giving AB to one team preserves the same six-dimensional intersection.

Add GA at the same write. Rank ten leaves only \(S_E\).
In any sharp three-coordinate model the ten quadratic columns would
obey this relation. Each coordinate at E and its square would be
the averages at D,F,H, giving zero variance despite distinct readings
at D and E. This excludes even nonlinear assignment of sharp positions.
Four coordinates suffice by direct rank eleven on the quadratic design
of the first four taps. This is interpolation capacity. The conclusion
depends on the fixed quadratic detector hypothesis. Additional internal
responses, nonquadratic functions, or distributions in place of sharp
placements require separate tests.

## Replay

Run from the repository root.

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.eleven_chart" | cmp - "$k/eleven_chart.json"
.venv/bin/python -B -m pytest -q "$k/test_eleven_chart.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/ElevenChart.lean")
```

[Exact replay and rank certificates](eleven_chart.py) ·
[Independent quadratic solves](test_eleven_chart.py) ·
[Lean scalar identities and implications](ElevenChart.lean)
