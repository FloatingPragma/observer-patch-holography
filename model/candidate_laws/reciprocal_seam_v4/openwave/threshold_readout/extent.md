# What sets the scale of a charge response?

**Two opposite launch phases on 4–7 suffice to recover eleven separate exchange rates from charge reports.** The first charge line moves by almost a factor of eight when the mobile region grows from four to twelve holders. On the same wave of the same path the integrated response falls by a factor of three. All eleven exchange rates still read π/4. Replacing just the final rate by .67 changes the corresponding inferred value to .67.

[Design](extent_plan.md) · [Chart and predictions](extent.py) · [Frequency-free decoder](extent_inverse.py) · [Records](extent.json) · [Independent tests](test_extent.py) · [Four-holder comparison](spectral.md)

## A common preparation

Use Level 1 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive fixes the enrolled edges and priorities. The measurements here are calculated follow-ups on supplied preparations under the [registered tree rule](../../SPEC.md#the-local-comparison).

    4 → 7 → 6 → 20 → 78 → 37 → 39 → 36 → 74 → 33 → 13 → 10

Release the first N holders, with N = 4, 8 or 12. Keep every other stock and contact fixed in a trial. Priorities (16,17,28,23,21,24,4,1,3,38,33) give three layers for each prefix. A sweep is three continuing records on each participating clock including waits, aligned from release. Each terminal comparison uses a fresh copy.

Put one negative lower in the released region and eleven identical colours on the other sites of the whole path. With i = 0,…,N−1 its position and j = 1,…,N−1 a released cut, let Sᵢⱼ be +1 if i ≥ j and −1 otherwise. The forward electric reading is 2Sᵢⱼ. All unused path links stay at −2. Give holders 0, 1 and 2 charge −3 each and 3 charge +1, in thirds. The receipt supplies the same signed exterior tree for all trials. The outward sums then match every sharp placement. Every internal square is four. The price gives only a common phase. Keeping the inventory fixed still permits changing which part moves, the location of the end and the support of the launch.

At release use equal coherent amplitudes vᵢ = 1/√N with the corresponding electric writes. Multiply them by (1 ± i Sᵢ₁)/√2. These two preparations have identical initial location probabilities. At each stop t sweeps later record the minus launch probability minus the plus launch probability of finding the lower at each holder. Multiply those differences by Sᵢⱼ and sum over i. The result yⱼ(t) is a signed electric contrast divided by two. Leaving an unread record of the starting position instead produces the same uniform mixture on both arms and identically zero contrast.

## Results with a separate ruler

The [neutral ruler](../probe_scale/README.md#which-comparison-sets-the-scale) measures h = 1−cos k as the sum of the odd probabilities of the complete exchanges across the prefix. Use one neutral upper among vacancies with normalized amplitudes proportional to cos((i+½)k) at release and zero fields. The link waves are qⱼ(k) = √(2/N) sin(jk) for k = πr/N, r = 1,…,N−1. The link metric, coherent preparation and the three-count convention are supplied.

Define the integrated contrast as the limit of Σₜ≥₁ zᵗ y(t) as real z tends up to one. The finite decoder below gives this limit from finitely many reports. Project on q and divide by the input projection q₁. The table gives the resulting signed response. The first line is in radians per sweep. The last column gives the signed first-cut contrast at sweep 4N+1, predicted from earlier stops and checked directly to below 10⁻¹².

| Released holders | First line | k = π/4 | k = π/2 | k = 3π/4 | Later first cut |
|---:|---:|---:|---:|---:|---:|
| 4 | .523599 | −5.828427 | −.500000 | −.171573 | −1.000000 |
| 8 | .146975 | −2.914214 | −.250000 | −.085786 | .192219 |
| 12 | .067037 | −1.942809 | −.166667 | −.057191 | −.078413 |

The original [four-holder guide](README.md) took **two** counts per sweep. Its first line is also π/6 per sweep. The current comparison keeps the counts per sweep fixed across lengths. Frequencies per matched count follow by division by three.

## Why the measurement identifies every contact

Write bⱼ = (eⱼ−eⱼ₋₁)/√2, B with rows bⱼᵀ, H = BBᵀ, and F for the free sweep with the common phase removed. Each link acts once by exp(−2igⱼ bⱼ bⱼᵀ). Permit different rates in (0,π/2) for inference. Denote by wⱼ the centered vector (I−vvᵀ) S[:,j]/√N. Then Bwⱼ = √(2/N)eⱼ. Expanding the two probabilities gives

    yⱼ(t) = 2 Im(wⱼᵀ Fᵗ w₁).

Let w be any real centered input and write w = Bᵀc. Consider a periodic amplitude f in the centered subspace that undergoes the visits and then receives −iw, so f = Ff−iw. This is a resolvent calculation for the two terminal preparations. No repeated physical drive is needed. To see that 1 is absent on this subspace, note that for Ff=f the sum of all updates is zero. Each update is along its own independent bⱼ, hence zero. This forces every adjacent difference of f to vanish.

Each update of the periodic amplitude must now be i cⱼ bⱼ, independent of ordering. The real part of f is unchanged throughout. Immediately before visit j,

    bⱼᵀ f_before = i cⱼ / [exp(−2igⱼ)−1],
    B Re f = −diag(cot gⱼ)c / 2.

Integrating the terminal contrast gives 2 Re(wⱼᵀ f) since the zero delay contributes no imaginary part. For all columns together the exact response matrix is

    R = −(2/N) H⁻¹ diag(cot gⱼ) H⁻¹.

The measured column R e₁ determines every cotangent by multiplying by −NH/2 and dividing componentwise by H⁻¹e₁, whose entries are 2(N−j)/N. Thus the comparison does not need uniform rates or a known frequency list. The change to .67 on the last contact is an out-of-law detector control. An additional phase depending on position, unequal electric prices, repeated use of a contact or a different generator needs a separate inference.

For a common rate, Hq = hq and the response on a single wave is **−2 cot(g)/(N h²)**. Once g and the neutral ruler are given, the entire table follows. The length dependence at fixed k is the dilution of this one mobile perturbation. The h dependence comes from solving for the adjacent differences twice.

### Where the first line comes from

In the balanced case each visit can be commuted past distant visits. Cyclically moving the first to last conjugates the sweep. These two operations suffice to reach an alternating order. Indeed the order is specified up to commutations by arrows between neighbouring links pointing from earlier to later. A source or sink can be moved across the end to reverse its incident arrows. This reverses a run boundary in the arrow string, swapping any two unlike adjacent arrows. Flipping an end arrow is also possible, so any arrow string is reached.

In alternating order the two layers act on projectors P and Q onto the corresponding disjoint differences. The nonconstant eigenvectors of P+Q = BᵀB are the neutral waves with eigenvalues h. The operator P−Q exchanges the h and 2−h spaces, since it anticommutes with P+Q−I and its square is (P+Q)(2I−P−Q). On each paired plane both projectors have rank one and tr(PQ) = cos² k. The sweep determinant is exp(−4ig) and its trace is 2 exp(−2ig)(1−2 sin²g cos²k). The possible unpaired h=1 gives phase 2g. Consequently the angles relative to v are

    ω(k) = 2g − 2 asin(sin g cos k).

At g = π/4 all nonzero angles lie between zero and π. The first line is at π/N in wave number and decreases as tan(g)π²/N² to leading order. Its signed sine weight at cut one is nonzero in every trial. Inverting a single measured nonzero angle gives cot g = [cos(ω/2)−cos k]/sin(ω/2). In particular the low-wave curvature and the scale dependence of the charge contrast have a common source. In counted link units ω/3 ≈ k²/(2m) gives the inertial parameter m = 3 cot(g)/2. This inference uses the quadratic coefficient on this family of guides. A constant rest price per stock drops out of every report.

## Two finite decoders and resolution

1. Transfer g = π/4 from the [separate calibration](origin.md) on its stated branch and matched count. Fit the sine and cosine coefficients of all N−1 predicted lines to sweeps 1 through 4N. Their integrated weights are cot(ω/2)/2 and −1/2 respectively by the geometric series. Moving only the first frequency up by .02 gives an absolute residual above .12 in each guide. At exact frequencies, absolute error ε per position probability gives at most 2Nε per signed cut. Multiply this by the sum of absolute time weights and by ‖q‖₁/|q₁| for a bound per wave. At ε = 10⁻⁶ the largest bound is below .0137. This conditional precision excludes launch and calibration errors.
2. Without supplying g, each real signal has at most d = 2(N−1) exponential components. Solve y(t+d) = Σᵢ₌₀ᵈ⁻¹ cᵢ y(t+i), stacking every cut at t = 1,…,4N−d. The design has full column rank on the calculated reports, hence the recurrence is unique. With C the subdiagonal shift with last column c, Y = [y(1),…,y(d)], the integrated column is Y(I−C)⁻¹e₁. The upper half-plane eigenangles of C give the measured lines on the stated branch. Both decoders predict the held stop and recover the same column.

For the second method write Ac = b, J = ‖(I−C)⁻¹‖₂. Bound each perturbation of A,b,Y by 2Nε times the square root of its entry count. Then δc ≤ (δb+δA‖c‖)/(σ_min(A)−δA). With u = Jδc < 1, the resolver error in the integrated column is at most ‖(I−C)⁻¹e₁‖(δY+u‖Y‖)/(1−u). Multiplying by N²/2 bounds each inferred rate error by the inverse formula and the unit Lipschitz constant of inverse cotangent. At ε = 10⁻¹³ the forward bound is below .04 radians even on twelve holders and the changed-rate control. The true model probabilities make this high-precision check possible. No finite laboratory shot budget is inferred.

## Does the same scale enter a continuously applied price?

For the [interpolated experiment](spectral.md) only, vary the electric field by αu through L visits per sweep. Use χ = 1/108 from [the independently calibrated electric step](origin.md#what-fixes-the-field-origin). The balanced charge data alone cannot determine this coefficient. The direct curvature is 2Lχ‖u‖². The predicted relative stationary curvature on an eigenwave of H is

    G = 1 − (32χ/N) [L a/h² + 2b/h − b/L],
    a = cot(g)/2,       b = 1/(2g)−a.

To see this put w = 4χ Σ uⱼ wⱼ = Bᵀc. The centered derivative f of the uniform stationary mode is periodic and obeys i f′ = 2g P_active f + w during each visit. Each contact now adds iL cⱼ bⱼ on top of the drift −iw over its visit. At layer boundaries write Re f = Bᵀr. Solving the projected driven rotation on contact j gives Hr = −L a c − b Hc. The active projection averaged over the visit is −L cⱼ/(2g), by periodicity. Hence the integral of Re f over a sweep is Bᵀ[L r + b(H−LI)c]. The added curvature is twice its product with w. Using Hc = 4χ√(2/N)u gives G above. At k = π/4 and L = 3, G is −.360936, .319532 and .546355 for 4, 8 and 12 released holders respectively. The change of sign is compatible with one fixed coefficient. The tests differentiate the full sweep products numerically for every measured wave. This derivative requires extending the integer displacement between settings. The preceding two-launch comparison has no such premise.

**Implication for [row 23](../row_23/README.md).** The phase and length tests separate polarization from a variation of the exchange rates on this family. They give no evidence that the moving region is selected by the law, that the first line is a creation threshold or that the inferred low-wave inertia fixes absolute rest energy. The [bare price comparison](inverse.md) and these induced responses answer different questions. The [gauge paper](../../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex#L223) distinguishes bare and renormalized normalization. [RGRepresentationFrontier](../../../../../Lean/Screen/RGRepresentationFrontier.lean) leaves the matching and thresholds supplied. A universal coupling onset set by the lightest charged excitation remains open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.extent" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_extent"
~~~
