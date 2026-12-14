# A clock test of the proposed boundary area

**The information balance passes on two preparations. Treating that information as area imposes a clock change that the recorded tags cannot reproduce with a stable tick conversion and stable delay.** With zero area offset the required ratio exceeds 1.0119. The conditional observed upper bound is 1.00392. Allowing a fixed finite offset changes the needed observation time.

[Calculation](paired_shells.py) · [Input and bounds](paired_shells.json) · [Checks](test_paired_shells.py) · [Scalar implications in Lean](PairedShells.lean) · [Tagged clock experiment](../row_27/paired_tags.md)

## 2a · A code at two boundaries

Compare the [two stationary preparations](lag_reserve.md) A and B on 291–290–481–483–480. These are simulated follow-ups on the registered Level 4 bridges, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use different copies for each instrument. Apply the [randomized port code](phase_capacity.md) at 290 on the middle triple and at 291 on the full five. Reconstruct each joint register **at launch**, before exchanging with a neighbour outside it. The full register also preserves the code information through all subsequent unitary visits. This need not hold after discarding neighbours.

For entropy H of the register and H′ after tracing out the sender, the Holevo information is χ = log 3 + H′ − H. This is a collective discrimination bound. It is possible to read less at an individual receiver. The same code and a uniform average over its axes give the following nats.

| Register | H on A | H on B | χ on A | χ on B |
|---|---:|---:|---:|---:|
| 290, 481, 483 | 3.21315273 | 3.21315273 | .05381012 | .05381012 |
| All five | 5.14537991 | 5.14859286 | .16431080 | .16109785 |

The decrease in χ cancels the increase in H at both boundaries to the displayed precision. [The control](phase_capacity.md) shows why that cancellation on this family cannot supply the missing geometric identification. The [third cut](third_cut.md) tests a separate intermediate area hypothesis. A four-holder register containing 291 need not be the interior of a sphere smaller than the rim on which we place 291 below.

## 2b · A consequence independent of the area zero

Assume concentric, static spherical reconstructions. Use the *same* affine conversion from χ to area with positive slope. Allow 10⁻⁶ nats at each reading including all errors in this correspondence, in units of χ. This error budget is a test specification. Choose R as the outer areal radius of B. The inner radii of A and B in units of R are x and y, the outer radii k and 1. Both inner radii are strictly between 0 and 1 in the test below. With L = 1−x² the table gives

    T = (k²−1)/L = (χ₅A−χ₅B)/(χ₅B−χ₃A) ∈ (.02992,.02997),
    |y²−x²|/L < .000019,             1 < k < 1.015.

Here and below ratios use the true readings within their intervals. Both the common offset and the gain cancel.

The [single-boundary control](contrast_mass.md) permits redistribution at fixed total mass. Use a second comparison to remove the unknown interior. Require equal proper **shell** volume to within 4πR³L × .0001. Matching the balls separately with controlled errors would suffice. Suppose each shell is outside the source and obeys the [static vacuum rest equation](../row_27/contrast_exterior.md) with common G and Λ. With t = r/R set

    hᵢ = 2G Mᵢ/R,   λ = ΛR²/3,   fᵢ(t) = 1−hᵢ/t−λt²,
    wᵢ = √fᵢ = dr/dℓ,             Uᵢ = 1/wᵢ.

Take hᵢ ≥ 0 and b = .9 ≤ wᵢ ≤ 1 on the integration ranges, including the small endpoint extensions needed for subtraction. For the clock test use 0 ≤ λ ≤ .01. Let Δ indicate B minus A. Subtracting shell volumes gives

    I = ∫ₓ¹ t² ΔU dt = ∫₁ᵏ t² U_A dt + ∫ₓʸ t² U_B dt + e,    |e| ≤ .0001 L.

The first term is between TL/2 and kTL/(2b) by integrating over t². The absolute second term is below .000019 L/(2b). In particular I > 0. The same Λ cancels in the numerator on rationalizing the difference,

    I = Δh ∫ₓ¹ t / [w_A w_B (w_A+w_B)] dt.

The integral is between L/4 and L/(4b³). This forces **.0433 < Δh < .0681**, regardless of the distribution inside the inner boundary. The conclusion needs the stated exterior equation across the annulus. If matter extends through it, this calculation constrains a weighted radial integral of the mass change and cannot be used for a total mass.

At q = kR, extend the regular static vacuum to 2q, with the [remaining exterior premises](../row_27/contrast_exterior.md). In particular use geodesic release and light, the same calibrated units and the two surveyed locations. Then Δh/k > .0426. At q one would have q Δj(q) = 4q Δj(2q) > .0213. For launch sine 1/2 the extra bend would exceed .00576 radians, and the increase in received over emitted proper interval would exceed .0082. These are **predictions of the proposed interpretation**. No independent value of G or material mass has been inferred.

## 2b · What 290 and 291 would have to record

Place 290 on the inner rim and 291 on the outer rim in each reconstruction. Require their static lapse to be proportional to w in each shell. The proportionality can differ between preparations. For a stationary path from 290 to 291, the ratio of received to emitted proper interval is then

    z_A = √[f_A(k)/f_A(x)],   z_B = √[f_B(1)/f_B(y)],   Z = z_B/z_A.

Substitution gives the identity

    N = y f_A(k) f_B(y) (Z²−1)
      = Δh [f_A(k)−y f_A(x)] − y f_A(x)[f_A(k)−f_A(1)]
        + y f_A(k)[f_A(x)−f_A(y)].

For x ≥ 1/2, divide the bound on |x²−y²| by x+y. For x < 1/2, use L > .75 and |x−y|² ≤ |x²−y²|. Either gives |x−y| < .006 L. Also 1−y ≥ (1−.000019)L/2. The possible loss from Λ in f_A(k)−f_A(x) is at most .01(k²−x²) < .0103 L. Use h_A/x ≤ .19 and k−1 ≤ TL/2 < .015 L for the second term, and y|1/x−1/y| = |x−y|/x for the last. Hence

    N/L ≥ .0433[.81(1−.000019)/2−.0103]−.19(.015+.006)−.01×.000019
        > 1.0064²−1.

Since y f_A(k) f_B(y) ≤ 1 and 0 < L ≤ 1, this proves **Z > 1 + .0064 L**.

For zero offset the readings force .5779 < x,y < .5780 and 1.0099 < k < 1.010. Put a = .578 × .19 ≥ h_A. The same identity, now divided by y, gives

    N/y ≥ .0433[.81(1/.578−1)−.01×1.01²]−.01a−.0001(a/.5779²+.02)
        > 1.0119²−1.

Thus **Z > 1.0119**. There is a second prediction for the proper radial lengths ℓ in units of R. Subtract the volume equation from the length difference to obtain

    ℓ_B−ℓ_A = e + ∫ₓ¹ (1−t²)ΔU dt + ∫₁ᵏ(t²−1)U_A dt + ∫ₓʸ(t²−1)U_B dt.

The first integral is at least Δh(1−x)²/2 since 1/t−t ≥ 2(1−t). The next is nonnegative. The last has absolute value below .0001/.9. Consequently

    ℓ_B/ℓ_A > 1 + .9[.0433(1−.578)²/2−.0001−.0001/.9]/(1.01−.5779) > 1.0075.

A fixed positive radial length made by summing the same nonnegative functions of the individual [contact angles](../row_27/contact_ruler.md) cannot do this. The [weak contact reading](../row_27/weak_contact.md) checks those angles without earlier marks.

As a geometric control, put x=y at the central zero-offset reading, λ=0 and h_A=.04. Numerical volume matching gives h_B ≈ .093716 and a length ratio near 1.0154. Even the inside volumes can match. At inner radius d choose enclosed fraction (1−u)(r/d)³+u(r/d)¹³ with u=0 in A. The test brackets a solution 0 < u < 1 in B with positive density. This checks the volume construction only.

## A comparison that can fail

The [two tagged transmissions](../row_27/paired_tags.md) from 290 to 291 produce distinguishable responses on the same A and B. Let g be proper duration per count at 291 divided by that at 290. For a stable path delay within each preparation and events within their one-count bins, a spacing D requires

    Z/(g_B/g_A) ≤ [(D+1)/(D−1)]².

At D=1024 the right side is below 1.00392. To keep the zero-offset geometry and the timing assumptions requires **g_B/g_A > 1.0079**. A common change of units leaves this discrepancy intact. The [two shared frequency bands](pair_beat.md) give a second comparison without timed transmissions. It requires the same unaliased phase at both clocks and shares the exchange schedule.

For D ≥ 1024 the upper excess above one is below 4.01/D. For **each** fixed finite affine calibration in the domain, choose an even D ≥ 1024 exceeding 627/L. The signal test would then conflict with the area prediction if g stayed unchanged. This extension needs the same physical preparation, clock stability and propagation assumptions throughout the longer trial. No single finite trial excludes every offset.

## Reverse the test and let the volume change

Keep the area map, placements and exterior and clock equations. **Drop the requirement of equal shell volumes.** Now the clock comparison puts a lower bound on how much shell volume is lost. These are predictions to test with a separate survey.

Take V_A and V_B in units of 4πR³L. Let E be the sum of the two endpoint integrals divided by L, and J the positive integral multiplying Δh divided by L. Then

    V_A−V_B = E−J Δh,    E ≥ .02992/2−.000019/1.8,    J ≤ 1/(4×.9³).

The [second frequency band](pair_beat.md) gives Z/(g_B/g_A) < 1.00224 under its phase interpretation. The [direct local sign calibration](local_gain.md) gives g_B/g_A < 1.000048 under its assumptions on converting modular steps and waits to durations. Together they give Z < 1.0024. At zero offset the bound on N/y above, with Δh replacing .0433 when Δh is positive, implies

    Δh ≤ [1.0024²−1 + .01a + .0001(a/.5779²+.02)] / [.81(1/.578−1)−.01×1.01²]
       < .01022.

The upper bound holds immediately for Δh ≤ 0. Since V_A ≤ (1.01³−.5779³)/[2.7(1−.578²)], **V_B < .9755 V_A**. [Lean](PairedShells.lean) checks this last scalar implication. No part of this reverse calculation uses the positive mass increment derived under volume matching.

There are two ways to handle an unknown area zero.

* **A coarse radial survey.** Suppose 481 is at a regular centre and 290 and 291 are on the same outward ray in B. If 0 < dr/dℓ ≤ 1 inside the inner rim, the inner proper length is at least y in units of R. The shell length is at most (1−y)/.9. If the outer leg is at least half the inner leg, y ≤ 1/1.45, giving L > .524. The earlier general numerator bound gives

      Δh ≤ [(1.0024²−1)/.524 + .19(.015+.006)+.01×.000019] / [.81(1−.000019)/2−.0103].

  Using V_A ≤ 1.015 × 1.03/1.8 gives **V_B < .994 V_A**. The half-length condition is a separate calibration. If the two [weakly measured short angles](../row_27/weak_contact.md) directly measured the two proper lengths with the same scale, the ratio would exceed .9976. That stronger hypothesis gives y < .527 and itself conflicts with every nonnegative area offset, which requires y > .5779.
* **An exact common phase.** A nonzero cross term in the [frequency test](pair_beat.md) requires a transition present at both stations, with the same discrete phase step. Suppose this very transition represents one nonzero unaliased coordinate frequency Ω at both stations in a given preparation. Its phase then satisfies 2Ωτ₂₉₀/N₂₉₀ = 2Ωτ₂₉₁/N₂₉₁, where τ is proper duration per count and N is lapse. Thus z = g in each trial. Ω may change between A and B. If g is exactly stable, Z = 1. The term (1.0024²−1)/.524 above becomes zero for **any** L > 0. This yields **V_B < .9803 V_A** with no radial length ratio supplied. This stronger identification can fail if the stations only agree on scheduling, if phases wind differently between samples, or if the physical signals merely lie in the same frequency band.

**Flat control.** Set h_A=h_B=λ=0 and x=y at the central readings to within their errors. Then Z=1 and the volume loss fraction is (k³−1)/(k³−x³). The boundaries move even though gravity is absent. The tested bounds hold in this example. This is why a decrease in a volume selected by the code cannot by itself prove curvature, an increase in mass or an inverse-square pull. The fixed-volume comparison in the Einstein argument must specify what stays fixed independently of the area and clock measurements.

## What remains open

The comparison rules out keeping all the tested hypotheses together at zero offset. The code has yet to identify the proper areas of the two rims or show that the preparations have matched shell volume. Contact and code measurements do not establish that the holders are static stations on those rims, or that the tags propagate as light. The [local modular construction](pair_clock.md) reproduces the exchanges but supplies no independent value of g. A comparison of clock gains or proper volumes independent of the proposed area rule could decide which identification fails. The inverse-square and light predictions above still depend on the exterior premises. OW-26 and OW-27 remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.paired_shells"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_paired_shells"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/PairedShells.lean)
~~~
