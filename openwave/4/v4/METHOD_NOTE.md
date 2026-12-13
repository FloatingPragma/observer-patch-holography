# A sharp colour signal on a three-holder path

**Scope**: one sharp colour disturbance on a closed three-holder path. Each terminal experiment uses a new launch. The result permits spreading and does not establish binding or a species identification.

    Sᵢⱼ exchanges positions i and j, including the electric write
    Hᵢⱼ = (5/108) I + (π/4)(I − Sᵢⱼ)
    Uᵢⱼ = exp(−i 5/108) [(1−i)I + (1+i)Sᵢⱼ]/2

The link readings −1 and −2 contribute the common square sum five. Neither changes under equal-charge swaps. The identity and exchange eigenspaces have phases 1 and −i after stripping that scalar. The colour 2 and 3 sectors have the same three positions and the same matrix, so every receiver block is a scalar times the two-level identity. Unitarity makes the sum of squared block coefficients one. The two private settings are sharp colour and its equal sum/difference basis. A colour record inserts the sharp projections before decoding. Summing over their two alternatives gives perfect sharp and half-correct complementary responses.

## Local comparisons

For the spatial setting use the ordered basis (background 1, prepared sharp colour). Use product settings ZZZ, XXX, XYY and XXY in owner order 0,16,12. The eight sign tuples run from +++ to −−− with the last sign varying fastest. Require one minus in Z. The [private receipt](data/read.json) instead lists positions as 0,12,16. For i < j the terminal estimators are

    Rᵢᵢ = Pr(only i reports minus in Z)
    Rᵢⱼ = (mean XᵢXⱼ − i mean XᵢYⱼ)/2
    Oᵢⱼ = (Rᵢᵢ + Rⱼⱼ)/2 − Re Rᵢⱼ
    Qᵢⱼ = (Rᵢᵢ + Rⱼⱼ)/2 + Im Rᵢⱼ   (quarter turn on i)
    C(m,n) = (1 − tr(RₘRₙ))/2.

The unqueried sign is summed out. In the one-excitation space XX exchanges the two positions and XY does so with opposite imaginary factors. Thus R = aa† for three location amplitudes a. These equations require a common chart and equal link readings in all branches. The conditional derivation uses no unknown fitted direction.

Each swap fixes the uniform vector. The sharp launch has |Σ aᵢ|² = 1 at every wait. Hence Σ Oᵢⱼ = (3 − |Σ aᵢ|²)/2 = 1. The triangle inequality squared gives O₀,₁₂ ≤ 2(O₀,₁₆ + O₁₆,₁₂). The original endpoint is untouched by the first contact. After the second it has overlap squared 1/2 with the initial launch. Period two and unitarity keep that overlap for any two stops one sweep apart. An unread position record at two leaves two equally weighted orthogonal components, with tr(R²) = 1/2 thereafter.

## Three consecutive stops

On a contact let p be the sum of endpoint probabilities, O the odd probability and Q the same probability with a quarter turn on one endpoint. Their two quadratures give J = hypot(O − p/2, Q − p/2) = |Rᵢⱼ|. For a pure signal at that contact the normalized two-position component has a unit Bloch vector r when p > 0. Pull the population axis after contact back to the input. Its dot product with the initial axis is 1 − 2T where T is the transfer probability. The sum of the two axis projectors has largest eigenvalue 1 + |1 − 2T|. The larger J before or after is therefore at least p√min(T,1−T)/2, also true at p = 0. Across two consecutive contacts at least one such p is ≥1/2 because the first spectator becomes an endpoint of the next. This gives **J ≥ √(1/2)/4** somewhere in every three-stop window at T = 1/2. It bounds the maximum over both contacts and their two endpoints in time.

## Code and uncertainty

[headline.py](headline.py) uses only hashlib, itertools, json, pathlib and NumPy. `source` verifies the mounted manifest copy, archive digest, reciprocal slots, enrollment and order. `replay` builds S and U, propagates all three sharp starts, recomputes private probabilities and compares each of the 18 stored sign banks. `reconstruct` and `score` use recorded outcomes. The window check evaluates |aᵢaⱼ*| by the proved identity, a calculated prediction. The producer uses [full finite sectors](https://github.com/FloatingPragma/observer-patch-holography/blob/0cc3bd671f05b5541a84924cdd6b0ae9cad2abaf/model/candidate_laws/reciprocal_seam_v4/dynamics.py). The offline script uses the equivalent equal-charge reduction and imports no producer or reviewer script.

If each diagonal and sign mean has absolute error ε then the Frobenius error of R is at most √6 ε. C has error at most √6 ε + 3ε². If each endpoint probability, O and Q has error ε, J has error at most 2√2 ε. These are conditional sensitivity bounds. The receipt uses computed Born probabilities without sampled uncertainties. No physical count rate, orbit, detector loss, deployment, full-sphere matter evolution or infinite laboratory record was measured.
