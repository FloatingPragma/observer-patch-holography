# Four clock comparisons can establish a local vacuum curvature

[The common list](../../../horizon_response/normalization/pulse/README.md) allows a test without a calibrated lapse. [Journal triggers](ray/recurrence/commits/README.md) distinguish the hand mark from a phase rate.

[Matched trials on the ground](ray/transfer/ground/scale/README.md) recover the phase scale and decode the two [local arrivals](ray/first/README.md). The [sending end](ray/recurrence/sender/README.md) dates the same transfer from a different contact.

[Two quiet clock contacts](ray/transfer/README.md) distinguish field counts zero through three on matched trials of the pulse assay. The proper time unit is open.

Three additional tests compare [one propagating pulse](ray/README.md), [the journal at observer 0](origins/README.md) and [a thermal clock](temperature/README.md) with the physical premises.

There is also a [four-input detector proof](detector/README.md) of the statistical interval. The [short central test](fast/README.md) checks exact integer clocks and the cost of making the interval small.

**A stationary light cone, a focusing sign and four clock ratios
suffice in this chart.** One proper interval at the centre then sets
the absolute curvature. This route uses no horizon, shell area or
entropy calibration. The ratios can be combined into one inequality.
It does not assume spherical symmetry or the vacuum equation.

On the Level 202 follow-up, four colour preparations give the required
dimensionless ratios, each **4/5**. The independent clock identification
is still open. With the same number of visits and the same absolute
pulse exposures, reversing two signs on each of two ports changes the
elapsed time required by a factor **5.190893**. Counting the work of the
apparatus would give the same time on both.

[Question](DESIGN.md) · [Data](record.json) · [Replay](read.py) ·
[Tensor and detector checks](test_read.py) · [Scalar inequalities](Stationary.lean)

## What four clocks would prove

Take the [continuation records](../README.md) with surviving fraction
u and signed sums v. Set x = v/u with |x| < 1. Require three physical
premises on a connected open region enclosing the comparisons.

1. **Cone.** The same light comparisons have the continuation null
   cone du² = |dv|² in a smooth four-dimensional metric.
2. **Stationarity.** Common rescalings (u,v) ↦ (bu,bv) preserve the
   metric wherever defined. The fixed x histories are stationary.
3. **Focusing.** Ric(k,k) ≥ 0 for all null directions throughout this
   region. This concerns light propagation. It does not require a
   prescribed stress tensor. See the [null comparisons in the Einstein paper](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4990-L5045)
   and the [bisected diamond identities](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/BisectedDiamonds.lean).

Use negative-time signature and proper times in light-distance units.
The common cone fixes the metric up to a positive function F. Indeed,
vanishing on (1,±n) for every unit n eliminates the mixed terms and
fixes the spatial block. Stationarity then gives

    g = (−du² + |dv|²)/F²,      F = u f(x),      f > 0.

The focusing sign has a particularly strong consequence here.
For η = diag(−1,1,1,1), direct differentiation gives

    Ric = 2 Hess(F)/F + η [□F/F − 3 |dF|²_η / F²].

Along a straight null line with tangent k = (1,n), |n| = 1, the
second derivative of F is (n−x)ᵀ Hess(f) (n−x)/u. The terms with first
derivatives cancel. The [tensor check](test_read.py) contracts the
Christoffel symbols independently. Since |x| < 1, every direction from
x meets the unit sphere. Thus the sign of Ric(k,k) for every n makes
f **convex** on the tested tetrahedron.

Write N(x) = √(1−|x|²) and s = −log u. A clock at constant x records
proper interval N(x) Δs / f(x). For equal stationary intervals Δs let
qᵢ be the measured proper duration at xᵢ divided by that at the centre.
Use four affinely independent xᵢ averaging to zero and let

    aᵢ = N(xᵢ)/qᵢ = f(xᵢ)/f(0).

The decisive measurement is **mean(aᵢ²) ≤ 1**. Convexity gives
mean(aᵢ) ≥ 1. Therefore mean((aᵢ−1)²) ≤ 0 and all four aᵢ = 1.
Convexity now gives f(x) ≤ f(0) throughout the tetrahedron. For every
such x the point −x/3 is also inside. Since 0 = (x + 3(−x/3))/4,
convexity forces f(x) = f(0) everywhere inside. The
[Lean proof](Stationary.lean) checks the scalar comparisons.

Hence F = u f(0). Substitution gives constant sectional curvature
f(0)² and Ric = 3 f(0)² g, since the conformal metric has zero Weyl
tensor. The result is local. It determines the effective vacuum
curvature of the metric. Separating a cosmological term from a
uniform stress with the same equation of state still uses a fixed
stress reference. If one central clock records a proper duration T
in seconds between weights u₁ > u₂, then

    Λ = 3 [log(u₁/u₂)/(c T)]².

For a halving, Λ c² T² = 1.4413590418. Testing a predicted T against
a held proper clock would be independent of any area measurement.
Fitting T to Λ cannot select the physical scale.

**Why four?** In this class, up to three distinct noncentral clock
locations with even the exact target ratios cannot force the result.
If their vectors span a plane or less, add a small linear term
perpendicular to that span to f = 1. If three span space, add
ε(|x|² + b·x), solving b·xᵢ = −|xᵢ|². Both changes keep f positive
on a bounded neighbourhood for small ε, preserve all the clock
comparisons and respect convexity. The first changes curvature and
the second gives nonzero null contractions. A mean alone also fails.
The flat choice f = 1 + x₁ on our tetrahedron has mean(aᵢ) = 1
and mean(aᵢ²) = 1.12.

**Resolution.** An upper bound 1 + δ instead yields
mean((aᵢ−1)²) ≤ δ. Inside, f/f(0) ≤ 1 + 2√δ and reflection gives
f/f(0) ≥ 1 − 6√δ. Such value bounds alone cannot bound pointwise
curvature. For example 1 + ε(√(|x|² + d²) − d) changes very little
at the four clocks for small ε, but its central second derivatives
are ε/d. Finite errors require additional regularity information.

## Which of those readings does the law supply?

Use the [three-colour apparatus](../reference/README.md) on the
verified path a–b–j–w, at 1597151118 (observer 0), 1597151106,
1597150785 and 1597150787. The hand k = 1597151113 is enrolled with a.
These are simulated follow-ups on release `20261203-electric-seams-v1`.
The receipt checks both Level 202 manifests including radius 7,904
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The colour frames, coherent preparation, parked contacts, selected
exposures, repeated copies, detectors and later disclosure are supplied.

Keep the first j filter at π/3 and then make j and b visits at π/4.
The home weights relative to the reference are (1/4,1) and
(1/8,1/2). Each of their negative logarithms increases by log 2.
Take four active frames at a sending the brighter direction to
n = (±1,±1,±1)/√3 with sign product +1. The frames act only at home
and commute with the remote filters. In each frame the two surveys
return x = (3/5)n. This identifies a tetrahedron containing a ball
of radius 1/5. Its stationary time coordinates −log(uN) are log 2 and
log 4. A balanced word of weight 1/2 followed by 1/4 has the same
coordinates at the centre.

For the independent hand use the [selective exchange](../ports/read.py#L65-L81)
on b,j in a permuted frame to interchange the tags (R,A) and (A,R)
with phase i. The other tags (B,R) and (B,A) are untouched. Read j.
On R the two active labels at a now have distinct tags on b alone.
On A the home reference remains. Keep all outcomes. The R weights
per original trial are 5/12 then 5/24. On the active copies use the
[calibrated first hand marks at k](../../README.md#2-how-fast-do-two-hands-separate)
after aligning the two-stock frames by sign tomography. All eight
hand ratios are 4/5. Erasing the relative phase before the two shifts
preserves the aligned populations and sends the difference to zero.

This returns exactly the target moment if these marks are proper
clock ratios. They are responses per controlled contact. The
statistical continuation order and its dilations are known. A
physical light cone with this order, stationarity in proper units,
null convergence and a proper clock calibration on the same records
remain premises. In particular these are four preparations on the
same enrolled path. The experiment has not identified four distinct
stationary observers by the signs.

## Can equal work calibrate the central interval?

Compare two balanced words. One block uses one j and one b visit,
each at π/4. On each visit keep the same exchanges and six π/6
pulses on each of antipodes 1 and 2. With all signs positive, the
active colour phase relative to R is β = π. Reverse the last two
pulses on each antipode and it is β = π/3. Both use the
[signed port rule](../../../../../SPEC.md#material-repair-and-booked-measurements).
The replay verifies their exact action in the native frame.

The diagonal survival amplitude for opposite labels at echo angle h
is a weighted sum of two phases with weights cos²(h/2), sin²(h/2).
The survival probability is 1 − sin² h sin²(β/2). A full block
multiplies both active weights by this factor while the reference
is untouched. Observer 0 compares the two opposite transition counts
on fresh copies. The forward count per trial divided by the reverse
count is the balanced weight.

| Pulse signs per antipode | After one block | After two | Required central interval in units 1/f(0) |
|---|---:|---:|---:|
| ++++++ | 1/2 | 1/4 | log 2 |
| ++++−− | 7/8 | 49/64 | log(8/7) |

The required ratio is log 2 / log(8/7) ≈ 5.190893. A clock charging
the same elapsed time for those two blocks cannot calibrate both on
the same stationary central history. The [record clock](../../../../../CLOCKS.md)
counts actual commits. No proper interval for these selected words
was archived. This test excludes that equal-duty assignment only.
It leaves open a different physical identification or an independent
proper clock that actually gives the required ratio.

## Replay

From the research repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Stationary.lean")
~~~
