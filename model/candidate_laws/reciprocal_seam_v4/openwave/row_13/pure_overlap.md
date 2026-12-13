# Can two pure launches give the same seven phase readings?

**Yes. One pure compact launch and one pure separated launch can agree at every delay through seven sweeps.** This holds for every calibration within the [port tolerances](phase_witness.md), with a possibly different pair for each calibration. Eight sweeps are necessary and sufficient for uniform separation by the exact phase means on these two families. No uncertainty in the choice of a mixture is needed.

[Integer certificate and replay](test_pure_overlap.py) · [Calibrated ports](../row_15/phase_price.json) · [Separating score](phase_witness.md)

## What the observers compare

Use the twelve holders, four matched continuing counts per sweep U and coherent bypass of the [phase measurement](../row_15/phase_price.md#what-the-holders-can-compare). The two alternatives are normalized superpositions within the six signed launch columns or within the sixteen minimum-price determinant splits. Each uses the same initial preparation on every fresh trial, with all final addresses included. Calibration gives the complex return matrices Lⱼ on all 22 columns.

For each delay j, compare each launch with its own held copy. The two port differences read the real and imaginary parts of its expectation of Lⱼ. Agreement through j=7 implies identical probabilities for **every** phase-only report of trigonometric degree at most seven. Further classical processing of those reports cannot resolve the pair. The [eighth-sweep score](phase_witness.md) separates the entire families by a mean gap greater than .0000129. This concerns repeated ensemble comparisons with a phase reference. It supplies neither single-attempt identification nor a conserved breakup energy. A detector using final addresses or a different coherent reference for each launch can ask additional questions.

## Why a pure match exists despite calibration error

Combine the two launch vectors into z with 22 complex entries. For each of the first seven delays take the Hermitian real and imaginary quadratures of Lⱼ, keeping their compact blocks and subtracting their separated blocks. Discard off-block terms. Append the two block identity projectors divided by ten. Call these sixteen Hermitian matrices Aᵢ. In real coordinates x, ordered real parts then imaginary parts, write

    Qᵢ(x) = z† Aᵢ z,    F(x) = Q(x) − (0,…,0,.1,.1).

A zero gives unit norms in both blocks and seven matching complex returns. The [test](test_pure_overlap.py) stores a numerical search proposal v in units of 10⁻⁸. Put J = F′(v) and Gᵢⱼ = Re tr(Aᵢ†Aⱼ). Integer products and leading minors certify on the deposited calibration

    ‖v‖ < 1.415,        ‖F(v)‖ < 10⁻⁷,
    JJᵀ > I/300²,       G < 18² JJᵀ.

Thus the right inverse B = Jᵀ(JJᵀ)⁻¹ has norm below 300. Also ‖BQ(h)‖ ≤ 18 ‖h‖². Indeed the linear map from a Hermitian matrix to its trace pairings with the Aᵢ has row Gram G, so its composition with B has squared norm at most 18². Apply it to the outer product of the complex vector represented by h, whose Frobenius norm is ‖h‖².

Allow absolute error 10⁻⁷ per calibrated probability including rounding. The resulting quadrature errors are below 3×10⁻⁷ per complex entry. The Frobenius norm of the entire perturbation is below δ = .000020 since 3×10⁻⁷√[14(6²+16²)] < δ. Write ΔQ for its quadratic evaluation. Seek a correction h via

    h ↦ −B [F(v) + Q(h) + ΔQ(v+h)].

On the closed ball of radius r=.025 its norm is bounded by 300(10⁻⁷+δ·1.44²)+18r² < r. The map contracts there with factor below 2·18r+2·300δ·1.44 < .92. Both bounds use the corresponding outer-product difference estimate (‖x‖+‖y‖)‖x−y‖. The fixed point solves the perturbed equations by JB=I and the exact quadratic expansion. This proves existence for the entire error set independently of numerical convergence of the original search.

At the central calibration eight correction steps reproduce the first seven complex moments within 10⁻¹² in a separate direct port check. At delay eight the two moments differ by about .004561 + .003281i, and the normalized score gap is .000694. These describe one constructed pair. The smaller uniform bound comes from the separate score certificate.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pure_overlap"
~~~
