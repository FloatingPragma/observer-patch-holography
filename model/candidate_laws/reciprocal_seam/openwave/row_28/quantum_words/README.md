# How much launch information does a pair of charged circuits need?

Two writers on the Level 202 survey can encode **one joint bit** with 99% recovery on a single quantum field copy if the receiver knows the age to within two consecutive possibilities. A third consecutive possibility leaves **no recoverable bit** at that threshold. This is an exact conditional code size for nine allowed signed choices, even giving the receiver all the radiation. It tests the record capacity premise of [OW-28](../README.md).

| Possible numbers of elapsed comparisons | Largest code at 99% success on each preparation and age |
| --- | ---: |
| n | 2 |
| n or n+1 | 2 |
| n, n+1 or n+2, or any superset | 1 |

The result applies to any known n. It requires one decoder for all unannounced ages. A public record giving the age changes the question. The positive result allows a calibrated joint quantum measurement. The negative result applies even to that receiver, hence also to two private readers with no extra information. The nine input words are definite choices. They carry no auxiliary phase reference, stored commands, entangled pilot or earlier samples. The two writers must coordinate to achieve the bit. Either writer alone cannot attain 99% here.

[Question and assumptions](DESIGN.md) · [Port records](ports.json) · [Survey](survey.py) · [Detector readings](readings.json) · [Calculation](measure.py) · [Finite inequalities in Lean](Window.lean)

## The first return changes on the larger chart

Observer 0 (1597151118) and neighbour 1597151106 collect the two signed sums around their respective hexagons. The writers at 1597150784 and 1597151114 park or wind the same −3 stock once in either direction, restoring all stocks. Use the balanced [two-writer preparation](../central_capacity/README.md), with a separate stationary Gauss reference on the extended chart and the transverse ground calibration. Complete a winding as one prepared displacement before the free comparison sequence. The component shifts are the actual returned exchange differences. This commissioning and the ground, chart, schedule and action premises are supplied.

The [earlier test](../central_capacity/README.md) used exactly three intact faces, a classical tolerance, and six readings on a private link. Here we extend the [c2–c5 construction](../../../SPEC.md#declared-construction) to the surveyed patch. c2 joins neighbouring faces across omitted contacts. Fourteen elementary walks that hit a missing port were excluded by the three-face setup. Joined faces can carry a return through those boundary seams. The two experiments have different readers and dynamics at that boundary.

On release `20261203-electric-seams-v1`, the two independent reads of the nested cuts agreed on 378 owners' three reciprocal slots, neighbours and service classes. The radius-3,000 and radius-7,904 manifest SHA-256 values are `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. We check manifest and geometry identity, array lengths, the queried rows and their reciprocity. We do not hash the entire external drives. The circuits, quantum operation and ideal measurement are calculated comparisons on these enrolments.

Let C be oriented seam by joined face incidence, A the diagonal matrix of corner counts divided by six and M = A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ². Every face uses at most six times its area in seam incidences. Squaring a difference at each seam and summing gives 0 ≤ M ≤ 12 I. The two unit faces have disjoint owners. For a signed pair w supported on them, the prepared shift is 3 Cw. On the opposed launch w = (1,−1) the observers pool the oriented scalar S = (Cw)ᵀ E in thirds of a charge unit. The blank has zero mean circulation. The first step from zero magnetic difference gives

    S₀ = 36,     S₁ = 36 − m₂/3,     m₂ = wᵀ M² w.

| Mean return | Three intact faces | Joined c2 faces |
| --- | ---: | ---: |
| S₁ | 12 | 911/90 = 10.12222… |
| m₂ | 72 | 2329/30 |

Only **S₁ ≥ 10** is needed for the positive proof. This is an exact simulation mean. A physical test would need a lower confidence bound of 10. Measuring twelve commuting outward electric components on fresh calibration copies is sufficient. Below we bound the variance by 459 even before applying that acceptance cut. Under independent ground sampling, two million calibration copies would give a Gaussian two-sided 99% error bound below 0.05 by 2 exp(−N ε²/(2·459)). No such sample was taken. Calibration copies carry no unknown message.

For replay, [the Collider step](https://github.com/muellerberndt/large-defect-collider/blob/1c724992895ff8009c1926ba991090cf89e76334/science/sphere_light/light.py#L530) takes all nine launches. The first response also follows by exact signed summation over the joined faces, and reversing both winds reverses the response. We keep four face layers to hold out the next seven returns. A comparison at appointment i uses powers through i+1 of M. No walk between the two marked faces can leave these layers and return in fewer than ten steps. We use no spectral data of an arbitrarily cut exterior to prove the bounds.

## A single unknown field copy

Use the [quantized electric step](https://github.com/muellerberndt/large-defect-collider/blob/1c724992895ff8009c1926ba991090cf89e76334/science/pair_field/model.py#L1) with h = 1/3, κ = 18. At squared frequency x, cos φ = 1−x/18 and the shifted oscillator rate is Ω = √(x(1−x/36)). For a projection wₓ the mean number of quanta is x |wₓ|²/(4Ω). Thus

    f(x) = √(x/(1−x/36)),    μ = ‖α‖² = wᵀ f(M) w / 4.

Indeed the mode kick is 3x times the projection of w, and its intensity is kick²/(2κ x Ω). Set f(0)=0. The overlap squared of two coherent fields equals exp(−D) with D the squared distance of their amplitudes, by summing the normalized oscillator series. Free comparison multiplies each amplitude by exp(−iφ). We compare outcomes of measurements on these fields. Their amplitudes are calculation coordinates.

The sum S has variance κ wᵀ M f(M) w / 2 on the ground and on each displacement, independent of age. This follows by adding the independent position variances κ/(2Ω) with weights x². For the opposed wind wᵀ M w = 12, and f(12)=√18 gives the preceding variance ceiling. After S₁ ≥ 10 the bound improves to 305. At a **known launch appointment**, even a simple sign reader averaging two independent copies then has error below 0.0018. This is a control on a different copy budget.

## Why a third possible age erases the bit

A binary test with worst error 0.01 needs a probability difference of at least 0.98. For any binary effect, the largest difference on two pure preparations is √(1−exp(−D)). Diagonalize the difference of their two rank-one projections on their span. Its eigenvalues are this number and its negative. Taking the positive eigenspace realizes the bound. In particular **D ≤ 3 forbids the requested reliability**. A larger code would also have to distinguish every pair.

At equal age put d = w−w′. On [0,12] we have

    f(x) ≤ 3(x+4)/(5√5).

After clearing denominators in the squared inequality the spare term is 9(16−x)(x−6)². Since dᵀ M d = 6 ‖d‖², D ≤ (6/√5) ‖d‖²/4. This excludes all 26 pairs with squared difference at most four. Each three-word subset contains one. Every pair differing on just one writer fails this test.

The other ten pairs have (‖d‖², ‖w+w′‖²) equal to (5,1) or (8,0). Let their ages differ by two. In a mode put c = cos φ. Four times the contribution to D is

    f(x)c² (w−w′)² + f(x)(1−c²)(w+w′)²

in mode coordinates. Here f c² ≤ 3/2. On each integer bin [j,j+1] the code checks f(j+1)²(1−j/18)⁴ ≤ 9/4 as a rational inequality. The other coefficient is bounded by √18 < 17/4. Thus both types have D ≤ 3. This uses two allowed ages directly. No averaging over an infinite wait, phase randomness or unknown cosmological clock is needed.

## Constructive receiver for two consecutive ages

Use w = (1,−1) and its negative. Remove the known common free evolution. Put β = exp(−iφ)α componentwise and z = ⟨α,β⟩. Define b = μ−Re z. The moment of order one fixes Im z = −1 exactly since f sin φ = x/3. Then

    μ ≥ 3/√(q(1−q/36)) ≥ 1.299,     q = m₂/12 ≤ 6.5,
    0.447 < b = wᵀ M f(M) w / 72 < 0.47.

For the first inequality use the spectral weights x|wₓ|²/12, which sum to one, and convexity of (x(1−x/36))⁻¹ᐟ². This is a decreasing convex function of a positive concave quadratic. For the second, x f(x) is convex on [0,12] by its positive power series in x times x³ᐟ². Use ordinary spectral weights |wₓ|²/2 of mean six for the lower bound. For the upper bound multiply the linear majorant above by x and use m₂ ≤ 78.

For each calibrated completion, build the four-by-four Gram matrix of the alternative preparations α, β, −α, −β. It has diagonal blocks G with diagonal 1 and upper off-diagonal exp(z−μ), and cross blocks H with diagonal r = exp(−2μ) and upper off-diagonal exp(−z−μ). Both are Hermitian. The receiver compares the positive and negative eigenspaces of the difference of the two equally weighted sign mixtures. Randomize a tie. Parity swaps the signs. Complex conjugation with a separate phase choice per mode exchanges α and β while preserving sign. These symmetries make the individual errors equal to the average.

For clarity, split each positive vector into its parity-even and parity-odd halves. Their column matrices U and V have Gram matrices P = (G+H)/2 and Q = (G−H)/2. The mixture difference has off-diagonal block UV†. Its half trace norm F is the sum of the two singular values of that block. Squaring gives F² = tr(PQ)+2√(det P det Q). Writing t = exp(−b), u = exp(−2μ+b), d = 1+r²−t²−u² and p = 2r²(1−cos 2)² gives

    1−F² = u² + p/(d+√(d²−2p)).

Rational Taylor bounds give r < 0.075, t < 0.64, u < 0.121 and cos 2 > −0.42. Thus d > 0.575, the square root exceeds 0.533 and F > 0.982. Each error (1−F)/2 is below 0.009. This is existence for each calibrated field. The first return proves the margin, without determining the receiver's eigenvectors or providing the apparatus to perform this collective measurement.

## Exact recovery on the combined instruments

[Common outputs of 18,840 terminal trials and coherent radiation](SUPPORT.md) gives a stronger result at the paper’s **zero-error** standard. For fixed primary signs, adding any finite number of sharp closed radiation writes and terminal comparisons with private commands cannot guarantee a second message. With the registered count readouts exposed, there are four distinguishable timing classes per grant. This restriction and the two-word result apply at different error tolerances.

## Calibration checks and scope

On the complete 80-owner Level 1 sphere the Collider's chart has eleven intact unit hexagons and 47 pairs with no common owner. The joint effect constructed directly from the four coherent overlaps gives worst error below 0.007751 across all 188 conditional readings. Only four pairs pass the simple sufficient cut m₂ ≤ 78. A missing sufficient certificate would therefore discard real successes. A separate synthetic closure of the Level 202 patch gives an error near 0.00730. Neither calibration substitutes for measuring a joint receiver on the physical sphere.

The [Lean checks](Window.lean) cover the scalar majorant, first-return threshold, two-step identity and decision margins. The code checks the finite alphabet and Taylor inequalities. The spectral and receiver derivations above are informal. [Public capacity](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex) also needs a law-selected family of writers, access rules, continued recoverability and a whole-screen entropy on the same measured horizon. The timing result shows why even one extra age can matter. It supplies no multiplication rule across tiles or physical horizon area. **OW-28 stays Open.**

From RER, with the project Python packages, Node and the sibling Collider checkout, run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/quantum_words
m=model.candidate_laws.reciprocal_seam.openwave.row_28.quantum_words
python3 -B -m "$m.measure"
python3 -B -m unittest "$m.test_window"
python3 -B "$d/survey.py" "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Window.lean")
~~~

The third command verifies the saved local ports against the two mounted cuts. The first works offline from those ports and the deposited pilot.
