# A delay and a bend through the source

**A single interior path would test both readings in OW-27.** The bound needs no exterior vacuum, equality of local clock units or conversion to kilograms. At a calibrated flat area budget of at most one nat, the same ray must bend by more than **.000061 rad** and take at least **.000317 R/c** longer than in flat space. The clock envelope, physical area calibration and path remain hypotheses on v4.

[Bounds and controls](rim_chord.json) · [Calculation](rim_chord.py) · [Tests](test_rim_chord.py) · [Finite inequalities in Lean](RimChord.lean) · [Source and pressure test](../row_26/interior_stress.md)

## 2a · Acquired and prospective readings

The [1% experiment](../row_26/interior_stress.md) uses observers 0, 16 and 12 on Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Two colour frequencies constrain an entropy gain. [Two timing trials](paired_lapse.md) give the same 2²⁹-count interval on reception as on emission. Both are prepared simulations.

**Held test.** At the changed rim, 12 would send a marked ray inwards at local sine b=3/4 to the radial direction. A second rim receiver B records its arrival direction and returns its identifier along the reverse path. Remove a calibrated turnaround. Observer 12 times the return on its own clock. Let T be the resulting half interval divided by R/c, with R independently determined by circumference. Register the angular sweep Φ from a separate survey of the rim stations. Identify a direct single-turn branch with 0≤Φ≤2π. The local arrival sine should also be b. Compare

    bend = Φ − 2 acos b,       excess time = T − 2 sin(Φ/2).

The flat time comparison uses the **same endpoints**. The bend includes the change in direction relative to the radial axes. Both vanish for a flat transparent ball. The registered path has no identified B, calibrated angle or reversible optical probe. A recorded colour pulse needs a propagation check before it can serve as that ray.

## 2b · What would follow in the shared spacetime

Use a transparent, nondispersive static spherical ball. Assume the [common volume and clock interpretation](../row_26/interior_stress.md) for the source including the apparatus. In units c=1 write x=r/R, U=dℓ/dr positive and N for the lapse normalized at the centre. Require

    D = ∫₀¹ 3x²(U−1) dx ≥ 3d/(2P★),   d=.00089 nats,
    1 ≤ N(x) ≤ N(1)=z ≤ 1+ε,          ε=3.353 × 10⁻⁸,
    W=NU nondecreasing,                W(0)=1.

Here P★ bounds η times the flat area for the same volume. An independent volume survey giving the same D suffices for the first line. The second includes an **interior envelope** separate from the endpoint test. Static nonnegative time-time Ricci contraction would suffice by integrating the radial lapse equation (x²N′/U)′≥0 from a regular centre. The third follows from [radial null convergence](exterior.md#what-two-directions-give). These signs, or comparisons implying the bounds, need establishing on this preparation.

**Why the extra envelope matters.** Take the control below and add 10⁻⁵ x⁴(1−x²)⁴ to log N. Both endpoint clocks, the rim derivative, volume and proper energy are unchanged. This perturbation preserves increasing NU because (log U)′≥.020 x³ dominates the negative part of the added derivative, at most .00008 x³. Yet at x=1/√3 the new lapse exceeds even 1+ε by more than 1.8 × 10⁻⁷. The two tag intervals alone therefore leave a premise open.

For every h between zero and one,

    ∫ₕ¹ x²(W−1) dx ≥ (1−h³)D/3.

Indeed W≥U, and in the measure 3x² dx the outer mean of W dominates the whole mean by order. [Lean](RimChord.lean) checks the finite comparison, the pressure inequality, the change of weights below and the final margins. The optical identification and calculus are separate arguments.

## Follow the same identified signal

Along the null geodesic the conserved ratio of angular momentum to temporal frequency fixes the local sine q=bN/(xz). At the turning point x₀, q=1, so x₀≤b. Assume a simple turn and a return. The two radial legs give

    Φ = 2∫ₓ₀¹ Uq/(x√(1−q²)) dx,
    T = 2∫ₓ₀¹ U(z/N)/√(1−q²) dx.

On [b,1], use Uq=bW/(xz) and q≥b/(xz). The W=1 term then gives at least 2[acos(b/z)−acos(1/z)]. The coefficient of W−1 in each leg is at least b/√(z²−b²)>1.13. Drop the positive inner integral. Since acos(1/z)<.00026 by the cosine Taylor bound,

    Φ − 2 acos b ≥ 2·1.13 (1−b³) D/3 − .00052.

For the time put g=√max(0,1−b²/x²). The two integrals cancel their common singularity in

    T − bΦ = 2∫ₓ₀¹ U(z/N)√(1−q²) dx ≥ (2/z)∫₀¹ Wg dx.

This uses q≤b/x and U(z/N)≥W/z. Put C=∫g dx=√(1−b²)−b acos b between .119 and .120 (use .7227<acos b<.7228). Then g−3Cx² changes sign once inside (0,1), from negative to positive. Indeed g/x² first increases on [b,1] then decreases, ending at √(1−b²)>3C. Subtract W at the crossing from W in the integral against this zero-mean difference to obtain ∫Wg≥3C∫Wx²≥C(1+D).

The tangent to 2 sin(Φ/2) at 2 acos b is 2C+bΦ. By concavity and D>ε,

    T − 2 sin(Φ/2) ≥ 2C(D−ε)/(1+ε).

| Upper bound P★ in nats | Bend lower bound, rad | Excess time lower bound, R/c |
|---:|---:|---:|
| .614 | .000426 | .000517 |
| 1 | .000061 | .000317 |
| 20 | −.000491 | .0000158 |

The last angle bound allows zero. These are conditional sensitivity requirements. The first cap is consistent with the [zero-offset hypothesis](../row_26/flat_strength.md). No absolute area calibration is supplied by the colour readings.

**Controls.** In the [interior with tension](../row_26/interior_stress.md#a-control-with-bounded-pressure-relative-to-density), xN′/N<.011 ensures a single turn. Integrating in local angle gives a bend of .003699 rad and a delay of .000841 R/c. [Independent radial integration](test_rim_chord.py) checks both, including a comparison with varying interior lapse. The synthetic example can give a delay far below one count on a ball only a few light ticks across. It demonstrates compatibility. To credit this implication we still need the calibrated volume or area premise, the lapse and radial bounds, and identification of the clocks and direct light path in the same observer reconstruction.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.rim_chord"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_rim_chord"
(cd Lean && ELAN_NO_NET=1 lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_27/RimChord.lean)
~~~
