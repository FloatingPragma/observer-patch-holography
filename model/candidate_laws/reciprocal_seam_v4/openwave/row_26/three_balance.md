# A steady entropy balance on both halves of the six-holder guide

**At a particular preparation the two halves have maximum entropy on their accessible colour space, before and after every visit.** The change of the logical entropy cancels the change of the shared colour contribution to first order. A single terminal colour comparison reads the varying parameter in the steady family. The same reference fails on the two shifted triples and on adjacent pairs.

[Exact readings](three_balance.json) · [Calculation](three_balance.py) · [Full word checks](test_three_balance.py) · [Adjacent pairs](pair_balance.md) · [Sector identity](sector_area.md)

## 2a · One chart, two independent readings

Use the [occupied Level 4 path](six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Observers 288, 291, 290 form half 012 and 481, 483, 480 form half 345. Keep the same exterior and two parked lowers. A serves 12 and 34. B serves 01, 23 and 45. Each holder counts continuing records including waits. This is a simulated follow-up with supplied coherent colour launches. Use fresh copies for each stop with no earlier reading.

On a common terminal basis let eᵢⱼ be the probability of the same name at i and j. One setting gives all the comparisons. For a six-colour singlet, the pair odd probability is 1−2eᵢⱼ by common colour rotation symmetry. The shared determinant weight on either triple is

    p = 1 − (4/3) Σ eᵢⱼ,

summing its three internal pairs. Indeed a triple has only the alternating singlet and two octets. The fully symmetric decuplet has no conjugate on the other side. The sum of the three odd projectors has values 3 on the determinant and 3/2 on either octet. The two halves have matching sectors, even for coherent combinations. These are frequencies on the ensemble, not a simultaneous label assigned to each trial.

For every singlet preparation unchanged by A and B separately we find **p = e₂₃**. Thus 290 and 481 alone can predict what the two halves independently report. Here are the ideal readings before A. Only the first two rows use steady preparations.

| Preparation | 23 equality | 01 and 45 equality | 12 and 34 equality | Determinant on each half | Determinant on 123 and 234 |
|---|---:|---:|---:|---:|---:|
| Balanced | 1/17 | 4/17 | 4/17 | 1/17 | 5/17 |
| Nearby steady | 1/9 | 2/9 | 2/9 | 1/9 | 7/27 |
| Preparation mark | 1/17 | 3/17 | 5/17 | 7/51 | 7/51 |

An absolute error ε on each equality costs at most 4ε on each inferred determinant. The mark changes the agreement by 4/51, resolvable with ε=.005 even allowing 5ε on each of two trials' ensemble comparisons. This assumes the singlet sector and matched preparations. A few rates cannot certify the sector or stationarity of arbitrary inputs.

## 1 · Why the same preparation works at every visit

Write Dᵢⱼₖ for the product of the two alternating colour tensors on that triple and its complement, both ordered by increasing holder index. The 36 nonzero entries are ±1. Let P project onto the [five-dimensional six-colour singlet](../row_13/collective.md). Put

    z = (D₀₁₄ − D₀₂₃)/√48,      Z = |z⟩⟨z|.

After removing the common electric phase the registered turns give Az=−iz and Bz=−z. Both preserve P. The [integer-basis calculation](three_balance.py) stacks the equations XA=AX and XB=BX on the 25 complex coefficients in this sector. Their rank over the Gaussian rationals is 23. Hence P and Z span all simultaneous steady operators there. Normalization and positivity give exactly

    ρ(p) = pP + (1−5p)Z,        0 ≤ p ≤ 1/4.

Its eigenvalues are p four times and 1−4p once. This classification requires steadiness under each visit. Returning only after BA is a weaker hypothesis.

For either reference in the table, choose one of the ten determinant products uniformly with total probability 5p, otherwise supply z. The uniform ensemble is P/5. Discard the choice. The marked control replaces z by an equal incoherent mixture of the two normalized determinant products in its definition, preserving the chosen branch weight. These controls use separate normalized preparations. In fact each single determinant product gives determinant probability 1 or 1/9 on 012, so no mixture of those ten alone attains 1/17.

## 2a · What cancels

Let D denote the one-dimensional determinant projector on one half and O the rank-16 projector on both octets. The [full 729-word check](test_three_balance.py) contracts the two halves independently and gives

    tr_other P = D + O/4,       tr_other Z = O/16,
    ρ_half = pD + (1−p)O/16.

The logical colour-invariant comparison resolves the common sector and the two octet copies. The eight representation components contribute the maximally mixed edge factor. Count the sector uncertainty once. With binary entropy H in nats,

    S_logical = H(p) + (1−p) ln 2,
    edge      = (1−p) ln 8,
    S_half    = H(p) + (1−p) ln 16.

At p=1/17, S_half=ln 17. For **every** singlet perturbation, steady or otherwise, the deficit from ln 17 equals the relative entropy of its reduced reading against (D+O)/17. It is nonnegative and vanishes exactly at the same marginal. The full first derivative vanishes and the logical and edge derivatives are +ln(8) δp and −ln(8) δp. This uses the same fixed support. At p=1/9 the full derivative is −ln(2) δp. At the balanced reference the shifted triples have determinant weight 5/17, incompatible with the same flat marginal. Full rank on all 27 words is impossible here.

## Visit price and conserved reading

Subtract the common electric term. From the terminal comparisons the outer, next and central odd rates are o=m=(1+p)/2 and i=1−2p. The [active exchange prices](stress_balance.md) on A and B in radians per continuing record are respectively

    (π/2)(1+p),       (π/2)(2−p).

They change oppositely, so the total exchange action over a sweep stays 3π/2. The [steady central score and conserved sum](steady_source.md) are o+m+i=2−p and 10o+4m+2i=9+3p. The sum includes the wall contribution. Changing from 1/17 to 1/9 raises that reading by 8/51. Thus the nonzero logical and edge slopes can accompany a measured conserved-score change even with unchanged sweep action. The marked matching sums in the receipt are both evaluated at launch.

The [direct volume experiment](dual_face.md) uses the same stock and tests the inverse response matrix on four divisions. This establishes an entropy identity on a specified split and a supplied reference. Interpreting the edge term as geometric area at fixed proper volume requires an independent calibration. The guide does not select this reference or identify the changing score with gravitational stress. It gives no common balance on overlapping balls and no measurement of rest mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.three_balance"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_three_balance"
~~~
