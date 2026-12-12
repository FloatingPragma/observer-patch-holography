# Can six independently retained references select the same colour reading?

**Yes, on 2/32805 attempts with the specified Bell measurements.** Announcing a successful comparison can be delayed. Nobody has to send a correction to the six material holders. A different two-reference measurement reaches **4/32805**, the maximum for the independent projective comparison below.

[Parent preparation and chart](../README.md) · [Exact census](study.py) · [Receipt under references](../result.json) · [Independent tensor checks](test_references.py)

## Which records agree?

Use the [six colour holders](../../field_tags/README.md) in order 33, 35, 14, 15, 29, 31. Each material holder is independently paired with its own retained reference in the normalized sum of three equal colours. Continue to label colours 0–2 here, corresponding to 1–3 in the repair code. The three material contacts compare only their SWAP signs, at slots 01, 23, 45. Retain three odd signs, called OOO. Independently the reference team chooses one of all 15 perfect matchings uniformly, irrespective of those contacts. On each matched pair in increasing slot order read the basis

    |a,b⟩ = Σ_x ω^(bx) |x,x+a⟩ / √3,     ω = exp(2πi/3).

Here both indices and additions are modulo three. The convention applies X^a Z^b on the second index. The two teams act on different systems and their projectors commute. Sorting later gives the same correlations in either order. The six material holders alone, with no information about the references, still see the maximally mixed input. They cannot tell which matching or measurement the reference team chose.

The complete paired input is the normalized vectorization of I₇₂₉. At fixed matching each triple of Bell labels has marginal probability 1/729. Its conditional material amplitudes are the **complex conjugates** of the three Bell amplitudes, because the retained measurement acts by a bra. To get the exact [48 signed words](../../field_tags/study.py) up to normalization and overall phase, require all of the following.

* The matching shares no material contact. Eight matchings pass.
* All three labels agree and have a = 0. In concatenated pair order the labels are 000000, 010101 and 020202.
* The material readers report OOO. Its conditional probability for these labels is 1/36.

Thus 24 of 10,935 equiprobable matching and label choices can succeed. The resulting rate is (8/15)(3/729)(1/36). This also checks the [direct symmetric source](../README.md) independently. Fix the three 00 labels first and the conditional rate is 2/135. For every trial including failures the accounting is

| Report | Probability |
|---|---:|
| At least one material sign even | 26/27 |
| OOO but wrong conditional signal | 1213/32805 |
| OOO with exact target | 2/32805 |

Only **2/1215** of all OOO records pass the reference test. The probability of selecting that pure signal differs from the mean squared overlap of the unlabelled odd mixture with it, 1/27.

## Exact discrimination and aliases

For each Bell triple enumerate the 27 terms x. Sort the colours in each material pair, drop equal entries and multiply by the three sorting signs. The missing colours index 27 normalized odd basis vectors. Accumulate the phases ω^(−Σ b x) as integer coefficients of 1 and ω. This gives v before the common factor 1/√216, from three normalized Bell kets and three odd bras. Each squared modulus of A+Bω is A²−AB+B². Thus N = ‖v‖² gives probability N/216. In the same coordinates the signed target d has norm squared six. Exactly the positive N with |d†v|² = 6N qualify. To identify coincident rays multiply v by the conjugate of its first nonzero entry and divide all integer coefficients by their common divisor.

The census gives 1,971 impossible OOO events and 8,964 positive ones, representing 675 different rays. It checks every branch directly. Among positive events **192 false alternatives** have the same uniform distribution on all 48 ordinary words as the target. They arise on the eight disjoint matchings with all shifts zero but unequal phases. For each disjoint matching the three b indices give the following second reading on fresh copies, using the [two colour settings](../../released_colours/README.md).

| b pattern | Count | OOO given labels | Fourier pass | Squared overlap |
|---|---:|---:|---:|---:|
| All equal | 3 | 1/36 | 1 | 1 |
| Exactly two equal | 18 | 1/36 | 0 | 0 |
| All different | 6 | 1/36 | 1/2 | 1/4 |

For a unitary U the antisymmetric two-colour basis transforms by det(U) times its complex conjugate in cyclic missing-colour convention, by the cofactor formula. In sorted convention there is one extra minus sign at missing colour 1. On permutations the three signs give a constant. Thus the restricted Fourier matrix, apart from global phase, is ω^(−r·s)/√27 for permutations r,s. It is constant on equal and opposite parities respectively, with the two different nontrivial cube roots. The alternating and constant vectors have singular values 1 and 1/√3. Four others vanish. This proves the sole common certainty line after OOO. The independent test applies all six local Fourier matrices in the full 729-dimensional space.

## A sharp alternative if the retained basis can change

Keep uniform matching, fixed independent orthonormal bases on the three separate reference pairs, no correction and OOO. The [necessity argument](../README.md) requires the three conditional pure pair matrices on a crossed assignment to be proportional, symmetric and invertible. The first basis contains at most six symmetric rays, by dimension. Each has at most one partner in each other basis. No label triple has probability above 1/729 before the material test, and its OOO probability for a successful ray is at most 1/36 by the determinant bound. Hence the overall exact selection rate is at most (8/15)(6/729)(1/36) = **4/32805**.

To attain this, take the six normalized real directions v given by cyclic permutations of (0,1,±φ), φ = (1+√5)/2. Distinct squared dot products equal 1/5. Use the normalized vectorizations of

    U_v = I + (η−1) vvᵀ,      η = (−7+i√15)/8.

They are symmetric unitary matrices. For distinct directions the trace inner product is 3−(4/5)|η−1|² = 0. Complete the basis by the three normalized antisymmetric differences. The six identical-label successes on crossed matchings attain the determinant bound. The last three vectors have rank two, so this alternative is a different measurement from the specified Bell bases. The numerical test checks all matchings and every label in both constructions. The embedded receipt uses the original Bell bases only.

Both tests assume the six entangled pairs, common colour calibration, comparison apparatus and independent repetitions. They identify a conditional preparation. No spontaneous production of the pairs, inter-holder signal from the delayed choice or free material evolution follows.

From the repository root run

    p=model.candidate_laws.reciprocal_seam.openwave.row_13.colour_selection.references
    .venv/bin/python -B -m "$p.study"
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$p.test_references"
