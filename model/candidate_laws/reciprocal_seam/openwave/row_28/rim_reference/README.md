# Does the fixed-volume reference also read a static temperature?

**The five-contact reference passes the entropy balance. It cannot
simultaneously give positive inverse temperature on its own three
material lines.** Conversely, two preparations with a common positive
temperature on those lines fail that entropy balance. A single pair of
phase readings suffices to see the discrepancy. The conclusion concerns
one proposed identification of the reference.

[Design](DESIGN.md) · [Raw counts and bounds](readings.json) ·
[Calculation](check.py) · [Lean algebra](Reference.lean)

## Why compare these readings?

The [spacetime paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2646-L2715)
at a18470064 connects the [rim first law](../../row_26/vacuum_release/resonant/modular/Transfer.lean)
to the [small-ball theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L98-L138).
With the proper area and stress dictionary it predicts a change
δGᵤᵤ = 8πG δTᵤᵤ. Shifting the background by a common vacuum term
leaves this difference unchanged. The [horizon theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32-L55)
still uses a physical reference area.

Test a possible independent calibration. Suppose the *same* material
generator and observers also read the static thermal response of the
[de Sitter invariant reference](../vacuum_balance/README.md). For a
supported station at lapse q let ν convert exchange exposure to radians
per proper second. The [static clock relation](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L215-L243)
redshifts the central inverse temperature 2π/HΛ to 2πq/HΛ in local time
units. Hence a dimensionless inverse temperature β on these transitions
would give K = 2πν/β = HΛ/q. For a central geodesic K = HΛ. For a
supported station in the pure round static branch the proper acceleration
α obeys α/c = K r/R, so HΛ² = K²−(α/c)². This route would still need
independent support, clock, stress and branch identification. The first
check for any finite positive β uses no unit conversion.

**This thermal identification is an additional hypothesis.** The
fixed-volume result does not require a thermal material clock. An
observer's modular generator for a small region can differ from the
generator of time translations of a static patch.

## The two stationarity tests

Use the [ten placements](../../row_26/vacuum_release/resonant/RELEASE.md)
of the vacancy, lower and three symmetric colours on owners 0, 256,
512, 768 and 1024. Each contact is read on fresh copies. Let pₑ be
the chance of odd exchange, and uₑ,vₑ the joint chances of even or odd
exchange respectively **with two flanking colours**. For any opening
in this sector let B denote the mean exchange energy minus 52.

The [contact rule](../../row_26/vacuum_release/resonant/modular/README.md)
gives E = 50+Σpₑ. In each placement one setting is quiet, two have
one flanking colour and two have both. The one-colour settings split
evenly, contributing one to Σpₑ. The two-colour settings carry the
phase-dependent part. Their probabilities sum to two. Therefore

    Σ pₑ = 2+B,       Σ uₑ = 1−B,       Σ vₑ = 1+B.

At each contact, vary the real coherence of its two placements with
the same vacancy and the lower exchanged across that contact. Their
exchange overlap F₄ is nonzero. This moves probability between uₑ
and vₑ, with all other probabilities unchanged. The two signs can be
tested by admixing opposite superpositions on separate copies and
subtracting their derivatives. The [weighted work comparison](../../row_26/vacuum_release/resonant/modular/stress/README.md)
then has no vacancy correction. Assume a faithful reference and that
these directions are admitted at fixed volume. The two tests are

* The slope of the entropy of all five joint outcomes per unit change
  of pₑ is log(uₑ/vₑ). Stationarity requires uₑ=vₑ on each contact.
* With the [binary and ternary area rule](../../row_26/vacuum_release/resonant/modular/capacity/README.md),
  the slope of binary entropy plus the normalized area change is
  log((1−pₑ)/pₑ)−log(3/2). Stationarity requires pₑ=2/5 on each
  contact. Any nonzero common weight at that contact cancels.

Either condition forces B=0. Quantitatively, the largest absolute
joint slope is at least 2|B|, since the ratio of the sums lies between
the extreme ratios and |log((1−B)/(1+B))| ≥ 2|B|. The largest absolute
area residual is at least 4|B|/5, since some pₑ differs from 2/5 by
at least |B|/5 and 1/[p(1−p)] ≥ 4. These statements concern gradients
where defined. Absent letters at a singular opening require a separate
support test.

## What a single phase comparison determines

Use the [orientation experiment](../../row_26/vacuum_release/resonant/modular/balance/README.md).
Observer 0 records whether the lower follows the vacancy by two or three
places. Apply one of the opening phases (I±iZ)/√2 for that sign Z and
read it again after exposure 1/2. Let R be the difference of the two
terminal plus frequencies. For line k put xₖ = gₖ/2, Pₖ its total
population and wₖ the lower minus upper population. The orientation
interchanges the two energies on each line. Thus

    R = Σ wₖ sin xₖ,       B = −Σ wₖ xₖ,       Σ |wₖ| ≤ Σ Pₖ = 1.

Strictly positive inverse temperature gives wₖ=Pₖ tanh(βxₖ).
All populated lines then contribute with the same sign and B<0.
This contradicts either stationarity test above even if the positive
temperatures differ. The exact statement concerns the reduced release.

For a finite test, 0 < xₖ ≤ 1 by the two exchange overlaps. Uniformly
on this interval |x−8 sin(x)/7| ≤ 1/20. Use the cubic and quintic
alternating bounds on sine. [Lean](Reference.lean) checks the
polynomial envelope, joint sums, sign contradiction and scalar shift
bound. Consequently the measured phase difference gives

    |B| ≥ (8/7)(|R_measured|−0.00030) − 1/20.

No line fit, population assumptions or later exposures enter this bound.
Opposite phase responses force opposite signs of the work change where
the bound is positive.

| Opening | Measured R | Lower bound on absolute shift | Joint slope bound | Area residual bound |
| --- | ---: | ---: | ---: | ---: |
| Ordinary uniform | 0.000000163 | 0 | 0 | 0 |
| Stationary parity preparation | 0.424836 | 0.435183 | 0.870367 | 0.348147 |
| Short monitoring | 0.206198 | 0.185312 | 0.370624 | 0.148249 |
| Long monitoring | 0.380213 | 0.384186 | 0.768372 | 0.307348 |

The last two preparations reproduce inverse temperatures near 0.5 and
1 in the earlier three-line test. Both violate the reference condition.
The ordinary preparation gives five equal letters and exact balance
on this reader. Its finite counts alone allow sufficiently small β.
If one identifies the entropy slope log(3/2) itself with β in these
exchange units, the unit meter gives xₖ > 0.3 on all three lines.
Then R ≥ sin(0.3) tanh(0.12) > 0.035, resolved well beyond the
allowance. Use log(3/2)>0.4, sin t ≥ t−t³/6 and tanh t ≥ t−t³/3
on this interval. The exact uniform opening has equal populations
within each line.

## Precision, inputs and scope

The [two sign counts](../../row_26/vacuum_release/resonant/modular/balance/readings.json)
per opening use 2³⁸ simulated trials each. Hoeffding gives a joint
failure bound 24 exp(−8) < 0.01 for frequency errors of 0.000004 over
twelve banks. Include rounding and the previous finite-law bounds for
2³² field steps. At half exposure the release error is below 0.000076.
The preparation error before conditioning is below 0.0000263 with
retained fraction above 0.16. The code uses the tighter rational
bounds, doubles the trace-distance allowance and adds the count
errors, giving less than 0.00030. The prior gap calibration costs a
further 0.01 when used. These budgets refer to the simulated banks
and the reduced comparison. They exclude any physical calibration error.

The replay checks release 20261203-electric-seams-v1, Level 4 seed
2026120113, manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`,
its archive and the three input receipts. The preparations, phase
operations and clocks are commissioned. This tests one proposed
physical identification. A different regional entropy, a separate
clock generator or a reference on a larger algebra need not obey
this test. Level 202 is fixed. Its horizon area cannot be inferred
from these Level 4 temperatures.

From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/rim_reference
python3 -B "$d/check.py" --verify
python3 -B "$d/test_check.py"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Reference.lean")
~~~
