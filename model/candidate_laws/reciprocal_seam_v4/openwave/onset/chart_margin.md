# How reliable is the private answer when chart tests have errors?

Use the [same two calibrated charts](two_charts.md) on the 16–12 and 0–16 contacts. Now test all nine ordered input pairs in **each** chart separately on each contact. Each holder reports one label in the preparation chart. Any wrong unordered pair, loss or extra answer fails. A true average failure probability at most 10⁻⁶ over the 18 launches per contact guarantees **more than 99.04% private recovery at every stop through 15 contacts**. At 10⁻⁸ the same guarantee covers 150 contacts. These are required precisions, including preparation, calibration and statistical errors.

[Exact margin](chart_margin.py) · [Native contacts and controls](test_chart_margin.py) · [Private detector](../row_04/SCOPE.md)

The test assumes the same local quantum channel for every input on a given contact. Its setting is hidden from the channel. A channel can lose a label or leave an unread record. During the release each visit acts on its pair alone with fresh environment, including when the pair is entangled with other holders. No intermediate private answer is read. As in the sharp experiment the exterior is fixed, the three colour charges agree and the receiver collects every answer.

## Bound on one contact

Write V for an isometry with Kraus components K. For chart a let Tₐ retain just those matrix elements from an input pair to the same unordered output pair, setting all others to zero. It is an orthogonal projection on matrices in Frobenius norm. With ε the average failure, the 18 preparations give exactly

    18ε = Σ_K (‖K−T₀K‖² + ‖K−T₁K‖²).

Each allowed subspace has dimension 15. A basis consists of matrices |i⟩⟨j| for ordered pairs i,j with the same two labels. The overlap C of the two bases has entries ω^(i·k−j·l)/9, with ω = exp(2πi/3). The [integer calculation](chart_margin.py) counts the exponents modulo three. In 81 CC† the two nonzero residues occur equally often. The resulting integer matrix has eigenvalues 81, 27, 9 and 0 with multiplicities 2, 2, 1 and 10. The calculation verifies the annihilating polynomial and traces of its four spectral projections.

The common space therefore has dimension two, spanned by identity and swap S. On its orthogonal complement the least eigenvalue of 2I−T₀−T₁ is γ = 1−1/√3. Indeed each matched pair of singular vectors with overlap c strictly between zero and one gives eigenvalues 1∓c on their sum and difference. The remaining directions cost at least one. Extra output channels outside the nine accepted words cost two.

Project V onto this common space componentwise. Write P± = (I±S)/2, W = P₊⊗e₊ + P₋⊗e₋ and R = V−W. Then

    ‖R‖² ≤ L = 18ε/γ,
    d±(1−‖e±‖²) = ‖RP±‖²,     d₊ = 6, d₋ = 3.

The second equality follows from orthogonality within each parity and V†V = I. Thus W is a contraction. The leakage constant is sharp even for unitary channels. Set X diagonal on label pair i,j with values 0,1,−1 for j−i equal to 0,1,2 modulo three. The integer check gives T₀T₁X = X/3. Hence H = X+√3 T₁X is Hermitian and lies in the γ eigenspace. For exp(itH) the ratio ‖R‖²/L tends to one as t tends to zero by the first-order expansion.

## Repeated contacts

Prepare one private answer against two background labels. A product of the W maps only combines permutations of the holders, so every component retains exactly one copy of the answer, also for a superposition of the two non-background colours. Replacing one visit at a time in n contacts changes the output vector by at most n√L since the operator norm is bounded by the Frobenius norm. Use actual later operations after each replacement, so only the inputs to the ideal prefix need occupy the tested sector. The failure detector annihilates that ideal output. Its actual failure probability is at most n²L. This bound also applies to a private answer entangled with a reference when one tests the recovered joint answer.

For comparison to a trace-preserving channel on **all** inputs, normalize each e± separately when L < 3. Call the resulting isometry U. Then

    ‖V−U‖² = 2 Σ± d± (1−‖e±‖) ≤ 2L/(1+√(1−L/3)) = δ².

This follows by expanding the two orthogonal errors and using the lower bound on each environment length. Any terminal effect probability differs by at most nδ from that of this normalized process, even with a reference. A purification and the vector distance bound suffice.

## What the test misses

Holding, whole exchange, a fair mixture and the registered partial exchange all pass exactly. The private answer alone cannot select movement or spatial interference. The [separate duration tests](gauge_duration.md) ask for specific motion. A memory that changes later operations after calibration breaks the repeated-contact inference.

Even identical operations can accumulate error. Give each active holder the diagonal phase (1,1,exp(iπ/1500)) in the sharp chart at each visit. The sharp test passes. In the Fourier chart the one-holder probability for each other label is q = 4 sin²(π/3000)/9. Including the reversed pair when the labels differ gives average failure 2q−7q²/3 over both charts, below 10⁻⁶. At holder 16 the sum of the two private labels becomes their difference after 1,500 contacts, since this holder participates each time. No permanent guarantee follows from this precision.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.onset
.venv/bin/python -B -W error -m "$m.chart_margin"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_chart_margin"
~~~
