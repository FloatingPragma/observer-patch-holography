# Can one loss identify the whole horizon?

[Five sky marks](normalization/README.md) or [eight straight tracks](normalization/INCIDENCE.md) can place points on the horizon under distinct physical assumptions.

**Yes, if two supported clocks and one entropy meter respond to the
same source on the specified exterior.** One first variation suffices.
An exact finite loss also works. Neither method needs an absolute mass
unit, an elapsed time in seconds or an inventory of all possible messages.

**One Level 202 comparison has a decisive internal check.** The first
two colour hands and the entropy of one delivered bit would suggest
a positive mass. At two settings which must respond equally, the
fractional squared hand readings differ by **49/225**. No calibration
of that entropy into area can fix this disagreement. The experiment
tests this particular interpretation of the records. OW-28 stays open.

[Design](DESIGN.md) · [Scalar proofs](Response.lean) · [Predictions](record.json)
· [Calculation](read.py) · [Checks](test_response.py)

## What would establish the area?

Use the [two exterior equations](../parity_lapse/README.md) and the
[cosmological root](../horizon_loss/README.md). Take a spherical vacuum
exterior with the same positive Λ on an empty reference and a trial.
Include the supports in the complete source of mass length μ. There
must be no independent exterior field term. For R² = 3/Λ, set x = r/R
and m = μ/R. Stationary proper time per common interval is proportional
to √(1−x²−2m/x) in the static region. The proportionality can change
between trials.

Two supported stations keep their **areal** radii. The x values must
be independently known, for example by clock ratios to the regular
centre on the empty reference with common proper units. Those ratios
are √(1−x²). The trial needs no surviving central clock. At each
station divide its recorded interval by its own blank interval and
square, giving Fᵢ. An unknown gain per station cancels if it does
not change between trials. Use the same two stationary transfers for
both receivers in each trial. With a free common squared gain A,

    cᵢ = 1/[xᵢ(1−xᵢ²)],        Fᵢ = A(1−2cᵢ m).

Let S = πR²/ℓP² denote the *geometric* quarter-area in nats. Let y be
the trial cosmological radius divided by R. Require that the measured
loss D really is the loss of quarter-area on this same horizon. The
[ordinary G calibration](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4783-L4796)
must apply here. Then

    y−y³ = 2m,          y > 1/√3,          D = S(1−y²).

**One first variation.** At the empty reference y = 1, m = 0, A = 1.
Differentiation gives y′ = −m′, D′ = 2S m′ and Fᵢ′ = A′−2cᵢ m′.
For a nonzero rate contrast,

    S = D′ (c₂−c₁)/(F₁′−F₂′),        Λ ℓP² = 3π/S.

This needs only the horizon **differential**, so a constant entropy
offset cancels. Alternatively one can use the reversible horizon law
D′ = 2πR μ′/ℓP² with μ the complete mass length. An independent
measurement of D′ in nats is essential. Computing it from the R one
wants to verify supplies the answer. The
[finite bulk and edge first law](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L103-L135)
concerns a specified algebra and split. Its conclusion alone does
not identify a boundary with this cosmological horizon. A one-sided
maximum alone also gives no equality of slopes.

**One finite loss.** If the full finite area difference is measured,
eliminate A to get

    m = (F₂−F₁) / [2(c₁F₂−c₂F₁)],        S = D/(1−y²).

Use distinct cᵢ, positive rates and a nonzero subcritical source. The
outer root is unique since y−y³ decreases above 1/√3. A single
station with unknown A permits continuously different masses. Without
D the clocks still permit rescaling all lengths together. A local
first law at the blank alone does not imply the finite formula for D.
[Lean](Response.lean) checks the scalar implications given the stated
response equations.

The fixed [Level 202](../static_cap/README.md) value S★ = 20·4²⁰² P★/4
therefore predicts D′(c₂−c₁) = S★(F₁′−F₂′). This is an independent
test if the source, exterior, clock and entropy identifications hold.
It would set the absolute vacuum scale. Identifying an entire
recoverable message space or a specific boundary tessellation requires
further information. With finite errors the contrast denominator must
exclude zero and the resulting interval for S limits the precision.

## Two settings that must agree

Take x₁ = 3/7 and x₃ = 5/7. Both have x(1−x²) = 120/343. Hence F₁ = F₃
even for an unknown mass already present on the reference. Indeed, for
fixed radii and the same vacuum R, Fᵢ = A(1−2cᵢm)/(1−2cᵢm₀) for
background m₀. This test needs no entropy or mass calibration. With a
nonempty reference the x values must be supplied independently of the
empty-centre formula. A third station at x₂ = 1/2 has a different c
and permits mass inference on the empty branch.

## What does the Level 202 pulse do to the same hand?

Use the [existing delivery](../record_ball/delivery/README.md) at observer
0 (1597151118), partner 1597151106, probe 1597150785 and converter
neighbour 1597150796. The hand at 1597151113 uses the
[first signed comparison](../record_ball/README.md#2-how-fast-do-two-hands-separate).
We replay the path and electric signal on the two Level 202 surveys of
release `20261203-electric-seams-v1`. The [receipt](record.json) pins
both manifests, including radius 7904 SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The settings, pure preparations, controlled exposures, frames, sorted
comparisons and disclosure are supplied follow-ups. The numbers are
predictions calculated from the operations. These trials were not
recorded in the release.

Prepare the pair at measured mean Z = x. Use a balanced probe in the
+Z frame with t = sin(h/2). Read the first electric change at observer
0 on the hand link, 4/9 on a hit and zero otherwise. On matched copies
keep both outcomes and determine the hand mark in each group using
the original two-stock tomography and aligned first comparison. The
field step carries no further matter current. Average the marks with
the actual outcome probabilities. The unconditioned home signs stay
fixed. Test whether that mean could be the supported clock rate.

For either sign the [probe operator](../record_ball/OPTICS.md)
has determinant magnitude √(1−t²)/2. For normalized pure pair matrix
g the original hand reads N = 2|det g| = √(1−x²). In a branch with
operator K and probability p the new hand reads N |det K|/p.
Consequently

    pulse probability = (1+xt)/2,       mean hand = N √(1−t²).

More generally any common finite set of fully resolved operations
Kⱼ on the partner, including a tree of pure outcomes, multiplies
the mean by the single factor ∑ⱼ |det Kⱼ|. Fixed exposure therefore
cannot yield a relative rate change by this protocol. The common
π/3 control gives F = 3/4 everywhere, with unequal delivered weights.

Instead keep the **delivered probability** fixed across the stations.
Choose t = b/x. The blank b = 0 has equal probabilities. The signal
b = 1/4 gives 5/8 hits at every station and a first mean of 5/18.
Reversing the probe axis gives 3/8 and 1/6 with the same hand responses.
The signal at x = 1/2 reproduces the original π/3 experiment. All
three fractional squared readings are F(x) = 1−b²/x².

| x | c | F |
|---|---|---|
| 3/7 | 343/120 | 95/144 |
| 1/2 | 8/3 | 3/4 |
| 5/7 | 343/120 | 351/400 |

**If we stop at the first two**, the inferred m is 195/1661 and y is
about 0.850920. As a test only, assign the information loss of the
received bit D = log 2 − H(5/8) ≈ 0.031584 nats to the horizon.
It would imply S ≈ 0.114462 nats. In the weak limit the bit loss
is b²/2 + O(b⁴), giving a limiting inferred S of 69/1040. That is
a ratio of leading coefficients. Both first derivatives in b vanish
at zero. Changing to b² creates a one-sided parameter and supplies
no reversible first-law premise.

**The third station rules out that inference before using D.** The
difference from the prediction at x = 5/7 is (784/225)b² = 49/225.
Absolute errors of 1/10 on each squared ratio still leave a gap at
these exact x values. The disagreement persists at any nonzero b
with exact readings. The [positive control](test_response.py) recovers
S = 1000 from y = 9/10 and D = 190 with unknown common gain and passes
the third station.

Equal pulse probabilities need not imply equal complete stress. The
blank still sends pulses, a hit and a miss need not share a geometry,
and the sorted hand response is a controlled measurement. The x
settings are preparations on the same path. Assigning them fixed
proper radii, interpreting the mean as the proper clock, treating
the blank as empty and equating the loss of this bit with a horizon
loss are all additional hypotheses. The result excludes their joint
use. A calibrated change of the same physical horizon remains open.

## Replay

From the research repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Response.lean")
~~~
