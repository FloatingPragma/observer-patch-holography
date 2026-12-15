# Six collective comparisons from two readings per trial

**Observer 290 can recover all six independent rotation-invariant comparisons of a permutation-invariant six-holder preparation.** Start with B and ask the same colour question twice, at release and after one through six visits on fresh copies. With a second receiver and a choice of first contact the longest delay falls to five. A separate group of holders can check each predicted comparison directly.

Even perfect reports from every group of five can miss a distinction that this one observer can resolve in time. This gives a way to test whether the entropy assigned to the whole group is the entropy that responds to the proposed source.

[Raw rates, inverse matrices and controls](return_modes.json) · [Calculation](return_modes.py) · [Tests](test_return_modes.py) · [Independent proof of the shortest delays](return_order.md) · [Earlier five-holder experiment](history_entropy.md) · [One controlled wait](return_action.md) · [Same variation at the survey reference](return_survey.md)

## 2a · What to record

Use Level 4, 288–291–290–481–483–480, numbered 0…5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep equal charges, common colour settings and the fixed exterior. Alternate B on 01,23,45 and A on 12,34. Count continuing local records including waits. Each protocol uses equivalent fresh copies. These are predicted probabilities for supplied preparations and instruments.

Choose one of [31 weighted ray settings](pair_triple.md#local-terminal-measurements). Ask 290 about this ray at release and again after k visits. The first projection acts on this copy. Do not reset the letter or select trials. Write Rₖ for **three times** the frequency of two yes answers. R₀=1 by normalization. The primary protocol starts with B. Multiply the column (1,R₁,…,R₆) by the matrix `decoders.one.moments` in the receipt, treating the stored fractions exactly.

On independent launches check the predictions on disjoint groups. For each group draw its own independent ray using the same weights. Let Yᵢ be the indicator for a yes on that ray. Use

    Xᵢⱼ = 12 YᵢYⱼ − 1
    Yᵢⱼₖ* = 30 YᵢYⱼYₖ − (1 + Xᵢⱼ + Xᵢₖ + Xⱼₖ)/2.

All terms in a triple use its one setting. The seven rows of the inverse give the means of 1, X, Y*, XX, XY*, Y*Y*, XXX. Each product uses disjoint groups **on the same trial**. For example, compare 288 with 291, 290 with 481 and 483 with 480 to check the last row. The mean of a product can differ from the product of the means. These estimators can have either sign.

## 1 · Why the inversion is exact

Averaging the repeated projection needs the third moment of a common ray, including the two appearances at the first measurement. The 31 settings reproduce it. Thus each Rₖ is a linear functional invariant under a common unitary colour rotation since every exchange commutes with it. The [terminal estimators](test_return_modes.py) give a swap and the Hermitian part of a three-cycle by the second and third ray moments respectively.

First use a six-fold product of a one-holder density matrix ρ. Put x=tr(ρ²), y=tr(ρ³). The seven comparison means are

    (1, x, y, x², xy, y², x³).

Every invariant linear reading on these products is a symmetric polynomial of degree six in the three eigenvalues, with trace factors suppressed. This space has dimension seven by the seven partitions of six into at most three parts. The tests verify that the seven monomials above are independent on the normalized diagonal probes

    (600, 510, 420, 411, 330, 321, 222) / 6.

Each string gives three counts. The probes therefore fix the coefficients of every return for all ρ. For example

    R₁ = (5+x)/8
    R₂ = (37+11x−6y)/80
    R₃ = (113+68x−42y+21x²)/320.

The first six nontrivial returns and normalization have full rank. Tensor powers span the permutation-invariant Hermitian inputs by polarization. To see this, scale an identity on all density matrices to the open cone of positive definite matrices. The homogeneous polynomial then vanishes identically, including each mixed coefficient obtained by varying its six factors. Hence all the same **linear** equations hold on permutation-invariant inputs, even if the inputs are correlated. More generally the common rotation average need only meet that condition. A permutation-invariant difference of two launches also suffices for the corresponding differences. There is no inference of symmetry just from observing the returns.

**Independent calculation.** Strip the common (1+i) denominator from each turn. With the launch and receiver slots fixed, call the 243 by 243 amplitude blocks Vₐᵦ, for input letter b and output a. For a ray of support S, summing over phases gives the squared amplitudes of the sum of Vₐₐ over S plus the sum of squared amplitudes of off-diagonal blocks on S, divided by |S|². Multiply by the first yes probability, the five independent input weights and the ray weights. The factor three in R leaves coefficients 3/20 for singleton supports and 1/20 per other support, applied to the unnormalized sums with the probe denominators and factors of two restored. Integer arithmetic suffices. A [second calculation](test_return_order.py) uses monomial coefficients. A held preparation uniform on the 90 words of inventory 222 also passes direct propagation of both projectors for all 31 settings.

## 2a · What can be learned about the whole word?

Require additionally a launch diagonal in the recorded colour basis and invariant under a **common** renaming of the three colours and arbitrary permutations of the six places. The seven sorted counts above then determine all 729 word probabilities. Let H have as columns the sorted-count probabilities of the seven probes after a random common colour renaming. Its determinant is 15625/5509980288. These probes span all such distributions. The matrix `decoders.one.words` gives the seven bin probabilities h in the displayed order. With multiplicities n=(3,36,90,90,60,360,90), the word entropy is

    S = −Σ hⱼ log(hⱼ / nⱼ).

No general entropy reconstruction follows without the stated input class. A coherent product of equal superpositions gives the same fixed-basis word histogram as six uniform independent letters. Their R₁ values are 3/4 and 2/3. Coherent launches can still be tested by the invariant comparisons above.

### A control invisible to all five-holder groups

Choose the probe once per copy with the following weights, draw one random permutation of the colour names for the entire copy and draw the six letters independently conditional on that choice. Divide each row by 1367.

| Preparation | 600 | 510 | 420 | 411 | 330 | 321 | 222 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Plus | 62 | 0 | 555 | 375 | 0 | 0 | 375 |
| Minus | 0 | 372 | 0 | 0 | 245 | 750 | 0 |

For every five-holder word the probability is exactly equal, verified on all 243 choices. Both preparations commute with every exchange. Thus on unprobed copies **at every stop**, even measurements on any five holders leave the preparations indistinguishable. This conclusion applies to separate marginals. Retaining several reports jointly or interrogating a copy before later propagation changes the test.

The B returns agree through five visits. At six, plus exceeds minus by .0000089372. At sixteen the difference is .0001672166. The six-letter entropies are 5.99606487 and 5.99654082 nats. At their midpoint the derivative toward plus, per unit increase of its mixture weight, is −.000477822 nats. A second pair in `controls.A` agrees through six A-first returns. Both first differences and all word probabilities are in the receipt.

### How accurate do the reports need to be?

Absolute error below .00000446 per **scaled** rate suffices for the B six-visit contrast. At sixteen visits .0000836 suffices. Reconstructing all the coefficients demands more precision. The entries below bound the largest sum of absolute inverse coefficients excluding normalization. Multiply by the largest error per scaled rate for the corresponding per-output bound.

| Protocol | Delays starting with the indicated visit | Invariant means | Word bins |
|---|---|---:|---:|
| One observer | B 1,2,3,4,5,6 | 1483 | 10847 |
| Two receivers | A 1,2,3,4 and A 5 ending at 481 and B 5 ending at 290 | 1556 | 11466 |
| Longer observation | B 9,11,13,14,15,16 | 74 | 815 |
| Other origin | A 1,2,3,4,6,7 | 4543 | 89278 |

The longer schedule was selected for conditioning among subsets through sixteen. The checks use its exact inverse. For a first derivative at either fixed control midpoint, multiply the word inverse on the left by the row with entries −log(hⱼ/nⱼ) at that midpoint. Its gain is below 774 for B 1…6 and below 200 for the longer schedule. Two arms each with error ε cost at most 400ε in the latter slope comparison. These are accuracy requirements, with no achieved trial count or estimate of preparation error.

## 2b · Consequence for the source

For these controls the unprobed expectation of every individual exchange generator agrees on the two arms throughout the run. The same holds for any sum of terms read on at most five holders, including the derivative obtained by varying an individual exchange exposure with fixed exterior and charge. Neither that source nor any geometry assembled only from those unprobed marginals can track the entropy of the whole six-letter register. A history with a first measurement can. This narrows the choice of entropy and of observer records to carry into a stationarity proof. It supplies no identification of this register with a physical ball, no proper area and no gravitational coupling.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.return_modes"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return_modes" "$p.test_return_order"
~~~
