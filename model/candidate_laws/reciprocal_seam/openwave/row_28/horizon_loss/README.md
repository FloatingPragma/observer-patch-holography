# Can two losses reveal the absolute horizon area?

[One measured horizon loss](../horizon_response/README.md) and two clock responses can eliminate the source mass. A third response rules out the tested Level 202 assignment.

**Yes, if observers can calibrate what the same cosmological horizon loses when a spherical source is increased.** A reference and two equal mass increments suffice when the reference is empty. The comparison needs the changes in area or in horizon entropy. Neither the total number of recoverable messages nor the absolute source mass unit enters. There is a second inversion if the starting mass is unknown.

The [five-owner exchange comparison](../../row_26/vacuum_release/resonant/modular/README.md) supplies a way to test one proposed identification. Those observers have measured an exact first-order balance of two information readings with material work. **The conditional information they lose has the wrong dependence on work for a direct measurement of horizon loss.** A fourth setting on that instrument rules out the identification even allowing for a pre-existing mass, an unknown initial area and arbitrary positive constant gains. This is a Level 4 test. It leaves the Level 202 horizon and OW-28 open.

[Input calibration](../../row_26/vacuum_release/resonant/README.md) · [Bounds](readings.json) · [Replay](check.py) · [Scalar proofs](Response.lean) · [Tests](test_loss.py)

## Which record would settle the physical premise?

Use the [two-frame exterior implication](../../experiments/static_exterior/README.md) with the same constant vacuum term as in the [supported clock test](../parity_lapse/README.md). A central observer compares several stationary preparations through their common spherical exterior. For each preparation the horizon must be the outer cosmological root of the same vacuum solution, with no other independent exterior fields. Let R be the empty radius, μ the complete mass in length units and r the horizon radius. The zero of the radial coefficient gives

    1 − 2μ/r − r²/R² = 0,      2R²μ = (R²−r²)r,       R/√3 < r ≤ R.

The exterior calibration, continuation to that root, spherical symmetry, fixed Λ and the identification of the source **including supports** are physical premises. A comparison at one interior interface need not measure a change of that horizon. Nothing requires a stationary detector to sit on the null surface. A checked implication from the observers' local records can supply the area differences.

Write s = π/ℓP², S = sR² and D = s(R²−r²). This is the quarter-area convention in nats. Alternatively use s = 4π for proper areas throughout. Then

    D²(S−D) = 4s³R⁴ μ².

For the empty reference and two source settings with masses m and 2m, call the losses a and b. For m positive, b > 2a because r decreases. Eliminating the unknown m gives

    S = (b³−4a³)/(b²−4a²),        Λ = 3s/S.

[Lean](Response.lean) proves the scalar steps. Check that b < 2S/3 on the cosmological branch. With a single loss a, any S > 3a/2 can reproduce it by choosing the mass conversion, so the second loss matters. At very small a/S the method is ill-conditioned. The distinguishing difference b−2a is of order a²/S. Without a calibrated bound resolving that difference, a finite measurement cannot establish the absolute scale. The [fixed Level 202 test](../static_cap/README.md) would compare the inferred S to 20 × 4²⁰² P★/4 nats, without fitting Λ.

**Control.** Start at S = 1,271 nats. Losses 171 and 380 imply exactly that S, with the complete mass doubling. Tripling the mass then predicts a loss between 734.6983 and 734.7002 nats. The replay brackets the physical root by rational bisection. These are constructed controls.

### Even an unknown starting mass can be eliminated

Let d be loss from the first preparation, u the entropy of its horizon, t the change of the mass meter from its first reading. Suppose scaled mass is m + kt with unknown m and k > 0. Here the scale absorbs the factor 2s^(3/2)R². Then

    (m + kt)² = (u−d)(S−u+d)²,       m² = u(S−u)².
    U d + V d² − 2mk t − k² t² = d³,
    U = 2u(S−u) − (S−u)²,      V = 3u − 2S,      S² = V² + 3U.

Four nonzero pairs (d,t) giving an invertible linear system suffice. The proof is an implication on a qualified branch. For a proposed fit check positivity, u = (V+2S)/3, u−d in (S/3,S], the unsquared response, the inferred gain and any held readings. A singular system supplies no such inversion. This method still needs a known unit for **loss** to give S in physical units.

A second control uses radii 99 through 95, R = 100 and s = 1. The detector reports only changes relative to radius 99. From the four pairs in the [receipt](readings.json) the rational calculation returns S² = 100,000,000. [Further controls](test_loss.py) vary both starting radius and gain and include a singular response.

## A check with no absolute calibration

The observers can test the shape first. Let x increase as the horizon loses area. Up to a positive gain and an offset, x is minus r². Let y be the mass reading, also up to a positive gain and an offset. For successive radii a > b > c > d > 0 write H = R². In units x = −r² and y = (H−r²)r, the first and second divided differences of y against x are

    L(a,b) = (a²+ab+b²−H)/(a+b),
    B(a,b,c) = [L(b,c)−L(a,b)]/(a²−c²)
             = −(ab+ac+bc+H)/[(a+b)(a+c)(b+c)].

The next second difference **must be smaller**. Subtraction gives

    B(a,b,c) − B(b,c,d)
      = (a−d)[abc+abd+acd+bcd+H(a+b+c+d)]
        /[(a+b)(a+c)(b+c)(b+d)(c+d)] > 0.

The sign survives the gains and offsets. The [finite proof](Response.lean) uses only positive radii, H > 0 and a > d for this last inequality. No differentiation, extrapolation, or estimate of a tiny absolute curvature enters this check.

## What the five observers can actually compare

Use owners 0, 256, 512, 768 and 1024 on the fully enrolled Level 4 rim. On separate copies each neighbouring pair compares even or odd exchange while the two flanking owners report the number of colours there. The existing [joint readings](../../row_26/vacuum_release/resonant/modular/readings.json) cover the uniform incoherent preparation and the alternating coherent preparation. They also include a separate check of material energy by opposite phase kicks and motion. The two endpoints were known before this analysis. The intermediate preparations are calculated mixtures, without additional shots.

On setting j = 0,1,2,3 use the alternating preparation with probability j/4 and the ordinary preparation otherwise. Keep the label out of the detector. The material energy change is e = j(F₁+F₄)/8. This follows because each of the five contacts has two quiet placements, four exits and two resonant pairs of opposite orientation with overlaps F₁ and F₄. Each resonant pair shifts probability F/10 from even to odd at the alternating endpoint. In order even with 0, 1, 2 and odd with 1, 2 flanking colours, each contact gives

    p = (1, 1, 1−e, 1, 1+e)/5,      parity = (3−e, 2+e)/5.

The conditional information in the neighbour report given parity is C(e) = 5[H(p)−H(parity)], using Shannon entropy in nats. The factor five sums five separately sampled settings. A random single setting gives one fifth of that number and the same sign test. The reported loss x = C(0)−C(e) increases since its derivative is log[(1+e)(3−e)/((1−e)(2+e))] > 0 here.

| Setting j | Conditional loss in nats |
| --- | ---: |
| 0 | 0 |
| 1 | 0.135209–0.135263 |
| 2 | 0.351246–0.351409 |
| 3 | 0.682245–0.682627 |

Take y = j. The first two losses alone would infer S between **0.663896 and 0.667623** on an empty reference at unit gain. The third loss exceeds even that whole budget. More generally the two second differences of j against loss lie in **[−7.887949, −7.862663]** and **[−2.947665, −2.927746]**. They increase. The linearized reading log(3/2)e has both differences zero and also fails as an exact finite response. A first variation can still hold.

This discrepancy tolerates errors in source identity. The third divided difference of j against x is the difference of the two second differences divided by x₃−x₀. Its coefficient on reading j is the reciprocal of the product of all three xⱼ−xᵢ for i ≠ j, by expansion. Divide its positive lower bound by the sum of upper absolute coefficient bounds. Each mass reading can differ from an affine function of j by **5% of one step**, in either direction independently, and the contradiction persists. No claim is made that all unmeasured stresses obey that allowance.

**Scope.** This tests assigning the entropy of the unlabelled preparation to a single stationary exterior whose mass tracks mean material work. If observers instead assign a different geometry to each realization, average horizon losses before mixing, retain the preparation label or use another regional algebra, this calculation need not describe their results. Neither the [local entropy derivative](../../row_26/vacuum_release/resonant/modular/README.md) nor [fixed-volume equilibrium](../rim_reference/README.md) implies the tested identification. The remaining problem is to qualify a record of the same horizon's response or its area on the Level 202 branch.

## A stationary comparison at exactly the same work

There is another way for the detector to disagree. Use the [reduced rim release](../../row_26/vacuum_release/resonant/RELEASE.md) and label the two orientations at vacancy i by Lᵢ and Rᵢ, i modulo five. Define the reflection Jₖ interchanging Lᵢ and Rₖ₋ᵢ. The only couplings connect Lᵢ to Rᵢ and Rᵢ₋₁ with respective overlaps F₄ and F₁. Each reflection preserves both types, hence commutes with the release generator. The code checks this on all directed transitions.

Compare the ordinary preparation I/10 with an equal mixture of (I+J₀)/10 and (I−J₁)/10. Each term can be prepared by choosing one of the five reflected pairs uniformly and using its normalized sum or difference. These are stationary in the reduced motion and have the same ten placement probabilities. Rotation by three steps conjugates J₀ to J₁. Their contributions to every spectral probability of the material generator therefore cancel in the mixture. All total material energy statistics agree.

Only contact 512–768 sees the J₀ exchange coherence and only 0–256 sees the J₁ term. In the five-letter formula above substitute e = −(F₁+F₄)/4 and its opposite on these contacts and zero on the other three. The conditional information loss is **0.059934–0.059974 nats** at unchanged energy. The bounds use the fact that the sum of opposite losses increases with positive displacement, since the entropy loss derivative above is increasing there and on the reflected interval. This is a calculated preparation on the measured contacts. It excludes even a nonlinear function of the material energy distribution as the sole predictor of this entropy on these preparations. A spherically symmetric exterior for a changed angular distribution and constancy of the complete stress still require separate justification.

## Precision and replay

Release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The replay checks the manifest, archive and both input receipts. The [simulated unit meter](../../row_26/vacuum_release/resonant/README.md) gives 331,611,915 odd outcomes in 2³⁸ trials. With frequency error 0.000004 including rounding, Hoeffding bounds failure below 2 exp(−8) < 0.01. The same calibrated F₁ = 1−2p and F₄ = F₁¹⁶ enter all settings. Their half sum is in [0.9797, 0.9800]. This uncertainty covers simulated count noise on the specified symmetric instrument. It excludes physical calibration, geometry and preparation errors.

The script uses the positive series for −log p with z = (1−p)/(1+p), summing 2z^(2k+1)/(2k+1) for k = 0 through 119. Bound the remaining terms by a geometric tail using the first omitted denominator. All interval endpoints are rounded outwards. From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_loss
python3 -B "$d/check.py" --verify
python3 -B "$d/test_loss.py"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Response.lean")
~~~

## Does asking a better question rescue the horizon reading?

**Every fixed finite report of the three outside charges that passes the
two exchange contrasts fails this horizon test on the alternating line.**
This includes a [single neighbour's colour bit](../../row_26/vacuum_release/resonant/modular/partition/bit/NOTE.md)
and all its parity-independent stochastic refinements from the three
charges. Any of them can retain the correct first variation. The
following obstruction concerns the next, finite comparison.

Use four mixtures with alternating fraction j/300 for j = 0,1,2,3. These
are exact predictions from the same two calibrated endpoints. There is
no request to resolve the small divided difference in a new count bank.
The [independent replay](test_reports.py) enumerates all 4,140
deterministic partitions of the eight outside triples, using the
[record classification](../../row_26/vacuum_release/resonant/modular/partition/NOTE.md).
Of these, 1,694 satisfy the two contrasts, including 296 that also pass
the diagonal check. Directly summing each joint probability table at
the central calibration gives a **positive** third divided difference
for all 1,694, ranging from 10.25 to 1,428.20 in the normalization below.
The spherical control gives a negative sign. Erasing the report gives
zero loss and fails the contrast requirement.

### Why the sign holds even with random reporting

Keep the mixing label hidden. Use the same channel at each fixed outside
charge triple in both parities and in every preparation, including the
pure alternating endpoint. The report probabilities stay fixed. Quiet
words are even, exits split evenly, and the resonant pairs are evenly
split at the reference. Hence each report's reference even mass is at
least its odd mass. For the joint entropy to have zero slope when odd
mass increases on a resonant triple, the weighted sum of the logs of
these ratios must be zero. All terms are nonnegative. Thus any label
that receives a changing pair must have equal even and odd masses.
This conclusion uses the outside-charge channel, beyond the fact of a
first variation alone.

Write t for the increase in odd probability at one contact. It equals
the mixture fraction times (F₁+F₄)/10, with that factor between 0.19
and 0.20 under the measured calibration. At changing label i let mᵢ
be its total probability and 1/2 + aᵢt its conditional odd probability.
Both resonant transfers increase on this line, so aᵢ ≥ 0. Positivity at
the full endpoint gives aᵢ ≤ 3. Also Σmᵢaᵢ = 1 and Σmᵢ ≤ 4/5 since
the reference odd probability is 2/5. Ignore zero-probability labels.
For the average over five contacts use the joint label of the setting
and the report, with weights divided by five. This allows different
qualified channels at different contacts.

With h binary entropy in nats, the loss **per contact** in conditional
information is exactly

    x(t) = h(2/5+t) − h(2/5) + Σmᵢ [log 2 − h(1/2 + aᵢt)].

On 0 ≤ t ≤ 1/500 let zᵢ = 1/4 − (aᵢt)² and X = Σmᵢaᵢ²/zᵢ.
Cauchy gives X ≥ 4/Σmᵢ ≥ 5. Since zᵢ > 0.249, X ≤ 29. Each contribution
to X is increasing with its derivative at most 0.15 times itself.
Using h″(p) = −1/[p(1−p)] and h‴(p) = 1/p² − 1/(1−p)² gives

    x″ ≥ X − 25/6,       x‴ ≤ 7/2 + 0.15 X,
    0.4 < log(3/2) ≤ x′ ≤ 0.41 + X/500.

The upper slope follows by integrating the increasing X from zero.
[Refinements.lean](Refinements.lean) checks the scalar bounds on zᵢ,
the contribution derivative and the resulting polynomial inequality

    3(x″)² − x′ x‴ > 12(x′)⁵.

By differentiating the inverse, d³t/dx³ > 12. Thus for any four distinct
settings here the third divided difference of t against x exceeds two
by the mean value theorem. On the specified exterior it must be negative
when complete mass tracks t by an increasing affine calibration and
horizon loss tracks x by another. This uses the [finite radius sign](Response.lean)
and tolerates unknown positive gains and offsets. The chosen x spacings
exceed 0.4 × 0.19 / 300 > 1/4000. Even perturbing each t ordinate by
2 × 10⁻¹¹ changes that divided difference by less than two, using the
sum of the absolute interpolation weights bounded by (4/3) × 4000³.
The earlier large-step test has much better resolution for its one report.

This excludes a **particular identification** across an entire report
class. It leaves the local area derivative intact. It also leaves open
a record of the actual horizon, other regional readings, an instrument
using electric data beyond the outside charges, or a different relation
of material work to total exterior mass. No Level 4 entropy has been
substituted for a Level 202 area.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_loss
python3 -B "$d/test_reports.py"
python3 -B -m pytest -q "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Refinements.lean")
~~~
