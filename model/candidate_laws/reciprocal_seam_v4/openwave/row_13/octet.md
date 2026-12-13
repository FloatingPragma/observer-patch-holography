# Can two separated groups still share three bits?

**Yes. Two local colour comparisons detect a shared signal even when two empty holders separate the groups and the active price is minimal.** On the [signed ten](escape.md) the observers can also distinguish which initial nine was released using the same terminal copies. An independent pair of fragments can reproduce the two electrical readings and even the entire price distribution before and after a switch. It fails the colour comparison.

[Calculation](octet.py) · [Predicted readings](octet.json) · [Exact tensor tests and integer bounds](test_octet.py)

## What the holders can compare

Use the six signed columns, releases and four matchings of [the breakup test](escape.md#one-launch-and-one-release). The twelve observers run from 1557806156 to 1557806862. Release `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the route and priorities. These are simulated follow-ups on fresh copies with the faces parked, the exterior fixed and no measurement in flight. Count continuing records including waits. Compare at the chosen matched count after release.

First record the two outward readings before site 3 and after site 8. Their difference divided by three gives [Q/e on sites 3–8](../row_14/class_charge.md). Resolve which sites have charge +1/3, leaving the three colour names at each such site indistinguishable until the terminal setting. The first three such holders form the left team and the last three the right. Their common boundary can depend on the charge record. On separate copies use one of two agreed settings, with no exchange of answers before the reports.

* **Ordinary.** Each of the six holders reads its colour. On the left count a repeat R if exactly two of the three names agree.
* **Fourier.** Each applies the same three-colour matrix with entries exp(2πi jk/3)/√3 for j,k = 0,1,2 before reading. This needs a calibrated common colour chart.

In either case a wrong total means that the teams together fail to record exactly two of each name. The predicted wrong probability is **zero in both settings at every wait**. A separate test below explains how a stronger local analyser on each triple could recover a common three-bit answer.

At every full sweep 52, 56, 60, 64, 68, 72 and 76 the simulation gives the following bounds per attempt. The source can use any minority amplitudes or mixtures within the indicated class. The joint rows allow arbitrary coherent combinations of all six launches.

| Comparison | Bound |
|---|---:|
| R on the ordinary setting, joint | > .497 |
| R and −1 ≤ Q/e < 0 after N | > .10814 |
| R and −1 ≤ Q/e < 0 after P | < .10788 |
| Shared eight-level signal, joint | > .663 |
| Same signal, all six in nine consecutive holders, third and fourth adjacent, joint | > .155 |
| Same signal, middle vacancies and minimum electric price, joint | > .000012 |

The **.108** cut on the rate of the joint repeat and charge report is exploratory. It retains all attempts. It fails for some N at 48 and P at 80. Even using the stronger signal flag, dividing by its pass rate makes the corresponding signed intervals overlap at 52. The ordinary unfiltered mean Q/e keeps its .15 separation on these same trials. These tests address ensemble memory. The aperture measures six positive positions in a short guide. It leaves the weak members unassigned.

## Why two local settings test more than common names

The supplied six-colour tensor lies in the span of products of two alternating triples. A common colour rotation multiplies each product by its determinant squared. Exchanging colours permutes the span. Exchanging a colour with another charge transports the ordered slots. Every electric phase is blind to names. Thus the span survives the entire release and every terminal selection by charge and position. This proves the two count rules.

Consider instead any mixture of products across the two teams, conditioned on the same position records. The mixture may depend on those records. Keep the preparation independent of the terminal setting. Write W₀ and W₁ for the two wrong probabilities. Then

    W₀ + W₁ ≥ (1 − 1/√3) Pr(R).

For a product, draw a hypothetical left result in each setting independently using that team's two distributions. The right has to supply the complementary counts. If R occurred on the first draw, its right complement also has exactly two names alike. The first required projector has three ordinary words. For a valid Fourier complement the other projector has three or six Fourier words. The overlap norm with three is at most 3/√27 by the Frobenius bound. With six the overlap matrix times its adjoint is (9I − 3J)/27, where J is all ones. Indeed the three rows select the position of the exceptional name, and summing over the six permutations gives 6 on the diagonal and −3 elsewhere before normalization. This gives the same norm bound 1/√3. The sum of two projector probabilities is at most one plus the overlap norm, by taking the Gram matrix of their two bases. An impossible complement only lowers success. Average the inequality over the draws and then over products. No simultaneous actual reading of two bases is assumed.

Thus any such independent explanation matching the predicted ordinary repeat rate incurs a combined error **above .21**. The same reasoning applies to each charge-selected sample if it is prepared identically for both settings. Classical records of the common charge and the moving boundary are allowed. The proof uses trusted local measurements. It does not address arbitrary hidden responses to the chosen setting.

## Where the three bits come from

For a team of three colours use the following two maps on traceless 3×3 matrices X with the ordinary sum-of-squares norm. Write ε for the alternating tensor.

    A(X)[a,b,c] = Σᵣ ε[a,b,r] X[r,c] / √2
    B(X)[a,b,c] = Σᵣ (ε[b,c,r] X[r,a] − ε[c,a,r] X[r,b]) / √6.

Their images are orthogonal eight-dimensional spaces, odd and even respectively on the first pair. Both are orthogonal to the local determinant ε/√6. The [integer checks](test_octet.py) verify the isometries. For a real orthonormal basis Xⱼ of the traceless matrices, form four unit vectors, choosing U and V independently from A and B,

    Φ(U,V) = Σⱼ U(Xⱼ) ⊗ V(Xⱼᵀ) / √8.

These four vectors and the product of the two local determinants exhaust the five-dimensional colour span. To check with integers, let D contain the ten unnormalized determinant products. DDᵀ acts as 72 times the identity on all five unnormalized columns. Their squared norms in the test are 36, 288, 864, 864 and 2592. They are orthogonal and tr(DDᵀ) = 360. The projection onto traceless matrices removes one third of the trace times the identity, so all four sums can be formed before any square roots.

Consequently a local projection onto the determinant or its two octets on each side yields either both determinants or an octet on each side. On any octet result, the eight labels agree uniformly. Applying the same real orthogonal basis change on the two label spaces leaves the answer paired. In particular the three binary digits agree in the sharp and the threefold Hadamard settings. This is a shared random answer, with no private input chosen at launch. The observer would need coherent access within each team for that stronger comparison. All claims about the two simple name counts above use single-holder readings alone.

The first three ordinary names repeat on six of the eight labels, the six off-diagonal matrix units. The other two labels are traceless diagonals. Hence every charge-selected repeat probability is exactly three quarters of the corresponding octet probability. A separate ordinary-name sum in the calculation checks the factor. A uniform random partition of the six holders would give octet probability 4/5 on every charge record by DDᵀ/360. Such a partition can mix the two fragments, which is why the comparison here uses the groups in path order.

## A control at the exact split price

At count 20 every six-column launch gives the two empty middle sites, squared cut sum 12 and two octets with probability above **66 per million**. Both determinants on that same charge gate occur above 37 per million. Each test has fourth-matching price 1/9. The [earlier lower bound on the next price](herald.md) includes the determinant selection.

For an independent terminal control prepare the allowed word CCLCU 00 UCCLC, using C for a positive colour, L for a lower, U for an upper. The next matching acts at 0, 4 and 8. The outer two signs s and t are the first-pair signs of the two colour teams. The middle exchange swaps U with a vacancy at unchanged electric price. Starting from the sharp word it gives either sign b with probability one half. Thus the two next prices, with g = π/4, are

    1/9 + g (3 − s − t − b),     b = ±1.

Both determinants and Φ(A,A) have gains 4g and 6g with the same probabilities. Φ(B,B) gives 0 and 2g. The minimum **mean** rise allowing both kinds of octet is g. On the entire two-vacancy floor subspace the expectation of the exchange at 4 vanishes because it sends an occupied report into the gap. The other two signs are bounded above by one. Φ(B,B) on the displayed word attains the resulting lower bound.

A closer control replaces Φ(A,A) by an equal classical mixture of its eight product terms, using the six matrix units and the two diagonal choices in [the calculation](octet.py). It preserves the two price distributions, all charge reports, ordinary count totals and repeat rate. In the Fourier setting its wrong probability is **59/72**, verified by summing all name reports. This control is a separately prepared alternative outside the signed span. It shows why checking the correlations matters even with both prices in hand.

## Precision and scope

The 36 ordinary probe means for each comparison use the [same reconstruction](escape.md#how-36-binary-frequencies-suffice) in units of 10⁻¹⁰. Integer leading minors check the tabulated bounds on the rounded banks. An absolute error ε per mean, including rounding, changes each three-column comparison by at most (1+4√2)ε and each six-column comparison by less than 16ε. For example .00001 per direct joint repeat and charge mean preserves the .108 decision. The rare split tests would need tighter control. The simulation supplies no laboratory precision or certified propagation enclosure.

The three bits characterize an internal correlation that observers can recover on successful trials. Even the minimum-price split can carry it. This does not identify three individually persistent quarks, rule out coherent separated preparations, or establish a conserved breakup threshold or rest mass. No change to the law is used.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.octet"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_octet"
~~~

Add `--mounted` to use the local archive.
