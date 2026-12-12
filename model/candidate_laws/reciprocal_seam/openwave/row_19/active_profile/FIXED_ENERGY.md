# Which shared sign predicts a release at fixed energy?

Observers 1689, 685 and 720 multiply their three recorded signs to predict the sign reported by 3508. They compare that prediction with 3508's report. A second group compares the same 200 neutral releases as in the [planar survey](PLANAR.md). Changing the four-sign agreement rate from a quarter to three quarters increases the inward readings at 96 stations and decreases them at 104, counting ordered home and receiver pairs. **The mean motion reverses in two of four distance bands.** Both preparations have the same information cost and the same mean source price on every enrolled seam. In an additional control the initial price is identical even on individual copies.

[Reader](fixed_energy.py) · [Records and prediction matrix](fixed-energy.json) · [Proofs of the entropy minimum and response](FixedEnergy.lean)

## What the source observers can predict

Use the first ten disjoint stars in the existing Level 4 [hash order](star-response.json) as five consecutive pairs. A fair sign $\sigma_i$ selects which star in pair $i$ receives the positive and which receives the negative preparation. The first stocks in the pairs are 5008, 1689, 685, 720 and 3508. The $32$ equally likely words are the independent reference $u$. The other owners have neutral upper single stocks in the source assay. Each complete preparation is balanced. The probe replaces neutral stocks on its disjoint site for the release assay.

Set $s=\sigma_2\sigma_3\sigma_4\sigma_5$. The tilted ensemble has probabilities

$$
p_\theta(\sigma)=u(\sigma)(1+\theta s),\qquad -1<\theta<1.
$$

A frozen decoder predicting $\sigma_5$ by the product of the previous three has error $e=(1-\theta)/2$. Every set of at most three signs still has its original uniform probabilities. The relative entropy in nats is

$$
D=\tfrac{1+\theta}{2}\log(1+\theta)+
  \tfrac{1-\theta}{2}\log(1-\theta).
$$

Both $\theta=\pm1/2$ cost 0.130812036 nats. A decoder free to reverse its convention also has the same optimal error $1/4$ at those two settings. The signed error of the frozen decoder distinguishes them.

Among **all** word distributions with that signed parity mean, $p_\theta$ uniquely minimizes relative entropy to $u$. Its log ratio to $u$ is affine in $s$, so the excess cost of another distribution $p$ with the same mean is $D(p\Vert p_\theta)$, strictly positive unless they coincide. The Lean theorem `binary_tilt` includes competitors with zero probabilities. For any calibrated reading $F$, `reading` gives

$$
\mathbb E_{p_\theta} F=\mathbb E_u F+
(1-2e)\mathbb E_u[sF].
$$

One measured signed agreement thus predicts all the release means **within this prepared minimum-cost family**. With only a ledger constraint preserving the reference mean, the minimum-cost law remains $u$. For small $D$, the magnitude of the parity shift is $\sqrt{2D}+O(D^{3/2})$. Neither its sign nor the choice of the four correlated sources follows from that cost.

## Three levels of energy control

The code checks the release manifest, all 6,789 enrolled seams, all 32 source words, a larger 256-word comparison and every translated receiver. The initial material and electric prices are measured before installing a detector. Each source stock has load one. The static material price of two unequal stocks is $1/2$ per seam and equal stocks cost zero. Electric prices are $q E_e^2$, $q=1/18$, on oriented fluxes in thirds.

1. **Mean seam prices.** Use the minimum-voltage preparation of the [star experiment](../../experiments/star_source/README.md). Restoring the three tips at every positive hub yields a charge affine in the signs. The linear Gauss solve gives a field affine in them too. Each squared flux and each sharp two-stock price has degree at most two. Every degree-four or higher parity tilt therefore preserves all these mean prices and the entire electric two-point function. The replay tests each seam directly. It also verifies that the weak ground work is unchanged. Changes in angular work or acceleration can detect correlations to which this linear susceptibility is blind.
2. **Resolved minimum-voltage histogram.** At five signs the total price ranges from 33.7920 to 37.9221 exchange units. Even the closest two words unrelated by complete sign reversal have a price gap of 0.004036. In the eight-sign comparison that gap is 0.0001903. Holding this resolved histogram fixed on the same finite support therefore fixes all reversal-even readings, including the paired angular release. This is a stronger restriction than fixing the mean.
3. **Equal initial total on every copy.** As a distinct control, keep the stocks and the local probe fields, and add a circulation on each of five remote enrolled hexagons. The total source price is then 38.74012528 on every copy, for both signs of the tilt. The initial mean price of each seam still agrees between the two ensembles. The extra fields are declared preparations. They need not stay remote under the free face step. This control concerns the initial release derivative.

For the last control write $w=(1,\sigma_1,\ldots,\sigma_n)$. Walsh expansion of the static price gives $E=\bar E+w^\mathsf T M w$ with $M$ symmetric with zero diagonal. Write $\lambda$ for its largest eigenvalue. Choose $n$ mutually disjoint unit face circulations clear of all source stocks and the entire probe chart. Each has zero divergence and is orthogonal to the initial voltage gradient. In this basis add amplitudes $Rw$ with $qR^\mathsf T R=\lambda I-M$. At least one eigenvalue of this complement is zero, so $n$ rows suffice for $n+1$ columns. The total becomes $\bar E+(n+1)\lambda$, independent of $w$. Each shifted flux is again affine. The replay checks the Gauss constraint, orthogonality, exclusion and constant price to $10^{-9}$. This construction spends 3.59735770 additional exchange units on average. An independent source model would have to explain the preparation and its field evolution.

## Can one coefficient predict the radial pattern?

These are the five-pair mean inward curvatures in $10^{-6}$ chart units per squared exchange action. The two tilted columns use the **same** calibrated response and differ only by the measured agreement. The ten-owner detector uses the home-selected angular projector, both sign orientations and the uniform-field subtraction in the [release protocol](PLANAR.md#direct-release-in-place-of-a-work-comparison).

| Range | Ordered pairs | Agreement 1/4 | Independent signs | Agreement 3/4 |
|---|---:|---:|---:|---:|
| $[1,2)$ | 16 | −22.719 | −22.289 | −21.859 |
| $[2,4)$ | 30 | −0.867 | 1.716 | 4.299 |
| $[4,8)$ | 94 | 2.742 | 0.953 | −0.836 |
| $[8,16)$ | 60 | 18.866 | 16.246 | 13.627 |

In a family preserving all three-sign marginals, the first available reversal-even contrast has degree four. With four independent signs there is only one. With five there are five such contrasts, indexed by the omitted pair. This is the smallest number of independent binary signs in this class that can vary four band means independently. The measured $5\times4$ matrix of inward-response coefficients has four singular values from $1.46\times10^{-6}$ to $1.13\times10^{-5}$. For simultaneous four-sign means $(1,-1,1,-1,1)/8$ it predicts $(-22.707,2.207,0.0661,16.040)$ in the same units. Averaging the 32 calibrated sharp releases with those word probabilities reproduces all four forecasts. The receipt retains the matrix. This is a check of recombination on known sharp responses.

With eight independent signs on sixteen hubs there are 99 reversal-even contrasts above degree three. All 99 give independent directions on the 200 inward comparisons at a numerical singular-value threshold of $10^{-8}$. The four band means still have rank four. This larger comparison rules out an explanation specific to choosing five signs. The result establishes that the budget and mean prices alone underdetermine the response of this detector. It leaves open which correlations ordinary matter selects, how the same amount affects light, and whether it persists on calibrated clocks.

### Can some choice at least pull every probe inward?

Let $F_{ij}$ be $r_i$ times the inward response coefficient of the $i$th comparison for the $j$th permitted even parity. Every admissible change has the form $Fz$ with $|z_j|\le1$. Project the all-ones vector onto the orthogonal complement of the columns of $F$ and divide by its absolute sum. This gives a vector $w$ with $\sum|w_i|=1$. The computed $\max_j |(w^\mathsf T F)_j|$ is below $10^{-12}$ in both surveys. For $m$ columns and any proposed common value $b$, the triangle inequality gives a direct numerical check

$$
\max_i |(Fz)_i-b|\ \ge\ |b|\left|\sum_i w_i\right|-m\,10^{-12}.
$$

At five signs all weights are positive, the smallest 0.0009405. No choice gives a strictly inward excess above the cancellation tolerance at every post. At eight signs some weights are negative and their sum is 0.885896. Even permitting every parity shift, the worst mismatch is at least 88.58% of the proposed nonzero level less the stated absolute tolerance. This checks a common $r\Delta a$ across **all translated comparisons**. It does not constrain every radial average separately or assume exact circular orbits in an irregular environment.

A feasibility control maximizes the minimum inward change over all admissible mixtures and moves halfway back to the reference. At eight signs all 200 shifts are then inward. The products $r\Delta a$ range from $1.87\times10^{-10}$ to $1.63\times10^{-5}$. This deliberately optimized control establishes sensitivity to a common sign. It makes no prediction of a physical population. The **absolute** readings present a separate test. Among all sharp words and their reversals, 20 comparisons at five signs and five comparisons at eight signs give outward readings for every word. With eight signs even the greatest inward reading from 231 to 450 is $-2.86\times10^{-5}$.
