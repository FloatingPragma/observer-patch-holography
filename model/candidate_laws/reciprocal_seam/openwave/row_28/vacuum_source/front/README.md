# Three areas on one advancing light front

[On Level 202](../../light_area/collective/README.md#consequence-for-the-vacuum-proof) four-decimal probes suffice to test a peak on the same measured wiring. Under the tested joint reading this would require Λ times the screen area to exceed 162 × 12π.

**Three equal total areas imply ΛA = 12π** on the branch below. The light must advance to three distinct cuts of the same front. The spacing need not be known. Neither a stationary shell nor a round front is required.

A single simulated Level 2 launch exposes an important distinction. Four groups receiving the pulse for the first time all infer **160 face units** for the whole chart. The newly responding groups themselves weigh **43/2, 233/6, 265/6 and 161/6**. If these latter readings measured the area of the advancing front on the expanding branch, even *unknown* spacings would require a vacuum term more than **320/43 times** the value obtained by treating the full chart as the horizon. The chart does not establish that physical interpretation.

[Recorded readings](record.json) · [Replay](read.py) · [Controls](test_front.py) · [Lean algebra](Front.lean) · [General vacuum surface identity](../README.md)

## The three comparisons

Start with a smooth connected spacelike two-sphere Σ of proper area A. Use signature −+++ and the [same vacuum stress convention](../README.md#which-constant-needs-a-measurement) in four dimensions. Choose a future unit timelike normal u and a continuous unit spacelike normal n orthogonal to u. Send the null generators with initial direction k = u + n. Thus −u·k = 1 **everywhere at launch**. Either choice of n works if kept consistent.

Track the same labelled generators before any caustic, crossover or loss of generators. Survey their full transverse areas at launch and at two distinct nonzero affine advances s and t. Each advance must be common across the front in that normalization. A common unknown rescaling of the affine parameter preserves the comparison. An observer's journal version supplies no such normalization. A common detector gain cancels in testing equality. An absolute area calibration is needed to express Λ in physical units.

A sufficient branch is constant sectional curvature κ = Λ/3, of unknown sign and size. At launch require the timelike shape U of Σ to be hI for a **single constant h on this cut**. No time derivative of h or time symmetry is required. The next section gives weaker hypotheses and the correction if U varies.

## Why totals suffice

Take the shape convention U(v) = (∇ᵥu) tangent to Σ, with the analogous S for n. Then B = U + S is the initial optical shape. A transverse Jacobi matrix in a parallel frame begins at I with derivative B. In constant curvature the null tidal operator R(·,k)k vanishes on the transverse screen. Hence the Jacobi matrix is exactly I + sB. Its determinant stays positive before a focal point. With K the intrinsic Gaussian curvature, the Gauss equation gives

    K = κ + det S − det U,
    det B = K − κ + h tr B    when U = hI.

Integrating the two-by-two determinant and using Gauss–Bonnet gives an exact quadratic in the common advance,

    A(s) = A + sL + s²D,     L = ∫Σ tr B dA,
    D = 4π − ΛA/3 + hL.

Two nonzero distinct roots of A(s) − A force L = D = 0, so **ΛA = 12π**. This yields the strength associated with the measured A. It does not require every generator to have zero expansion. It does not establish that the front is the reception boundary of a particular observer. For the Level 202 prediction, the same A must still equal the calibrated area of that screen. [Area implication](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L15-L54)

**A rise followed by a fall is also decisive.** For 0 < s < t and A < A(s) > A(t), the two successive secant slopes L + sD and L + (s+t)D have opposite signs in that order. Thus D < 0 and L > 0. With h ≥ 0 this forces **ΛA > 12π**. A reversal of the time orientation would change the sign test. A future inward front is allowed with the same future u. No equality of the two time gaps is needed.

### What can be weakened

Only a zero transverse tidal operator **along the tested sheet** is needed for the quadratic. In an Einstein vacuum the tangential sectional curvature on Σ is X = Λ/3 + W, where W is the tangent-plane component of the Weyl tensor. Write B in a tangent orthonormal basis. The full Gauss equation gives

    det B = K − X + tr(adj(U) B).
    D = 2πχ(Σ) − ΛA/3 + hL + R,
    R = ∫Σ [ tr(adj(U) B) − h tr B − W ] dA.

The same proof works with the independently known correction R, giving ΛA = 3[2πχ(Σ) + R] for equal areas. In particular a vanishing **integral** of W suffices with U = hI at launch. A varying h cannot in general be taken outside the integral. If U = h(x)I then L = 0 leaves the correlation of h(x) with tr B open.

A sufficient way to get the uncorrected branch uses a geodesic, twist-free, shear-free congruence of observers in an open Einstein vacuum neighbourhood. In synchronous proper time its spatial slices have shape h times their metric. The momentum constraint gives ∇h = 0 on each connected slice. Integrating the spatial metric derivative gives a(t)² times a fixed three-metric. The trace-free spatial Einstein equation makes that three-metric Einstein, hence of constant sectional curvature in three dimensions. The resulting spacetime has zero Weyl tensor by the warped-product curvature equations. Its Einstein equation then gives sectional curvature Λ/3. These are sufficient reconstruction premises. A single shape measurement on the initial cut alone cannot establish the ambient curvature conditions.

### Precision and failure controls

* In flat-slicing de Sitter of radius 2, the inward front of an initial radius-2 sphere has h = 1/2, S = −I/2 and B = 0. Its area stays constant. Reversing the spatial direction gives B = I and area factor (1+s)². In Minkowski space an outward radius-2 sphere gives area 4π(2+s)².
* In the product dS₂(R) × S²(R), a null line in the first factor transports a whole sphere unchanged, including its total area and transverse Jacobi matrix. Yet ΛA = 4π because W = 2/(3R²). A flat two-torus translated by a null direction in the remaining two dimensions also keeps its area. Its Euler characteristic and Λ both vanish.
* Repeating a stroke is insufficient. The scalar polynomial 1 − s + s² gives the same reading at 0, 1, 1. A blank signal gives no labelled progression at all.
* **Different affine advances at different points can fake the result even in flat spacetime.** At time zero take a smooth outward-oriented sphere with a dimple, so H = tr S takes both signs. For example add twice the squared cylindrical radius times a smooth cutoff to the height of a unit sphere near its north pole, equal to that addition near the axis and zero outside a small cap. The outward shape is negative there and positive near the south pole. A section at variable advance λ(x) has area change ∫(λH + λ²K) dA since terms in the null direction do not change the transverse metric. Pick smooth f > 0 with ∫fH = 0 by weighting a region of the required sign. Put λ = sf + zH. The area change has z derivative ∫H² > 0 at zero, so the implicit function theorem gives z(s) with unchanged area and z(0) = z′(0) = 0. For small positive s all generators advance strictly without caustics. This breaks the conclusion while retaining the three equal totals.
* Exact equality is special. For differences d₁ = A(s) − A and d₂ = A(t) − A, one has D = (d₂/t − d₁/s)/(t − s) and L = d₁/s − sD. Propagate area and timing boxes through these formulas and ΛA = 3(4π + hL + R − D). For this inversion near equality, the advances and their separation need bounds away from zero. A strict rise and fall with disjoint error boxes retains the sign inference without that inversion.

## One free pulse, two area measurements

On the complete registered Level 2 chart of release `20261203-electric-seams-v1`, owners 2, 14, 17, 22, 28 and 9 compare a unit electric circulation around rim 3 against a parked copy with zero magnetic difference. The preparation is commissioned. After launch there is no further write. Every rim group records signed electric differences on its own seams after each free c2 step on the declared comparison calendar. The groups pool the readings with observer 0. This is an exact simulated follow-up on archived enrolment. The [receipt](record.json) binds the manifest and archive hashes.

The following is a retrospective choice of pulse and times after inspecting the chart. Use comparisons 1 through 4, after the immediate response at release. A group belongs to the first-arrival layer at t if its signed sum first becomes nonzero there. Separately mark the lowest numbered unit face in that layer. Each of the four layers is connected by rim adjacency. The first marked face includes observer 0. The distinct response times are measured in free updates. They are not inferred proper times or affine advances.

| Comparisons after release | Newly responding rims | Marked face | First signed sum there | Inferred whole chart | Weight of the new group |
|---:|---:|---:|---:|---:|---:|
| 1 | 15 | 1 | −1/7 | 160 | 43/2 |
| 2 | 18 | 17 | −1/54 | 160 | 233/6 |
| 3 | 27 | 26 | −13/17010 | 160 | 265/6 |
| 4 | 14 | 47 | −746/2219805 | 160 | 161/6 |

### Reading the weights from the signed sums

Use the [inverse-response certificate](../../operational_endpoint/README.md). For signed incidence C, diagonal weights F and K₀ = C F⁻¹ Cᵀ, launch X = C e₃. The 187 source sums certify P(K₀/9)X = 0 for a polynomial of degree 93 with nonzero constant term by checking its squared norm. The same polynomial therefore recovers YᵀK₀⁺X from the first 93 cross readings at **any** receiver Y, by multiplying the inverse identity by Yᵀ. A cross sum by itself would not certify a squared norm.

For a group of faces disjoint from the launch face take Y to be the sum of its oriented rim columns. By polarization of the connected-chart response, the inverse reading is −a/W, where a is the group's weight and W the full weight, since the launch face has weight one. Each marked unit face gives −1/160. Dividing the pooled inverse reading by the marked one gives the last column. Independent corner counts confirm every result. The source certificate, the unit weights of the marker and launch, and the association with the common calendar are part of the test. The long records are read retrospectively. Their estimates do not belong to the instant of first contact.

Reversing the pulse reverses all first readings. A second free background cancels in the paired comparison. Altering distant face 70 from weight one to two keeps **all** readings through comparison 4 fixed and changes the inferred whole-chart weight to 161, while leaving the four first-arrival weights unchanged. This is a changed-weight control. The first-arrival detector could tolerate errors strictly below 1/76545 per signed sum with threshold 1/76545 through comparison 4. The long inverse calculation uses exact arithmetic and has no such noise guarantee.

### Which claim survives?

The four equal readings of W are measurements of one chart by different receiving groups. Assigning W to each physical cross-section would require an independent reason that a single newly responding rim surveys the **entire** moving section. The chart has a fixed total under other arrivals as well.

If instead the new groups give the areas of one null front in common units, take comparisons 1, 3 and 4. The strict peak requires ΛA₁ > 12π on the uncorrected expanding branch. With A₁/A_chart = (43/2)/160 this gives ΛA_chart > (320/43)12π. If successive comparisons are also equally spaced in affine parameter, the first three predict a fourth weight 75/2. The measured fourth is lower by 32/3. Thus those assignments cannot all hold. Neither the native chart's Euler count 317 − 409 + 94 = 2 nor the connectedness of a group establishes the proper topology of an advancing section. This test establishes first response and aggregate weights on this construction. The null identification, affine cuts, curvature premises, proper-area calibration and transfer to Level 202 remain open.

The [Lean file](Front.lean) checks the determinant and Gauss algebra, equality and peak implications, and fourth-reading discrepancy. The differential geometry is derived above. From the RER root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/vacuum_source/front
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_source.front.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Front.lean")
~~~
