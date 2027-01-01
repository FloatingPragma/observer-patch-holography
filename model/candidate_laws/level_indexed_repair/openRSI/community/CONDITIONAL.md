# If D has already reported, what does W add?

**2a and 2b · [Two sections at fixed volume](../../experiments/tidal_shape/reply_area/endpoints/README.md) · [Replay on 24 tours](cut_entropy.py)**

If D announces its last door before W announces its own, the uncertainty removed by W's answer is the conditional entropy $H(W\mid D)$. If both reports are counted together it is $H(W,D)$. These are different experimental accounts of the same data. The choice matters even at the same work volume.

On the measured reference, ask for one positive conversion $\eta$ between entropy and section area at U and W. For the conditional reading at W and the ordinary three-door reading at U, this predicts a specific rate of change of **how often D pays W**. The geometry alone leaves that rate free. At either end, no choice of finite Shannon reports with rational probabilities and rational rates can satisfy the two exact equations together under the assumptions below.

## The recorded comparison and the variation

Use the U–B–W–D path, on the 5,400-unit preparations at Level 2 and bounded 202. A and C exchange the endpoint roles according to which touches D. Count last doors once per entrance from P on A's receipt clock. Two complete tours of 55 entrances on each of twelve records give the same comparison. Write $p$ for D's frequency of paying W. At the reference, D pays W or one of two numbered exits with frequencies $(13,21,21)/55$.

Use the [exterior variations and work sections](../../experiments/tidal_shape/reply_area/endpoints/README.md#fixed-volume-derivative). Keep the triple frequency $\Delta=3/55$ fixed. Vary the observable $a=p_{bw}/\Delta$, where $p_{bw}$ is the joint frequency of B and W using their selected exits. Write $c=p_{ub}/\Delta$. The Gram condition is $(3a-1)(3c-1)=56$. At $a=3,\ c=8/3$ it gives $c'=-7/8$, with primes per unit of $a$. The two section areas are $A_U=\sqrt{\Delta a}/8$ and $A_W=\sqrt{\Delta c}/8$. Thus

$$
 A'_U>0,\qquad A'_W/A'_U=-\sqrt{441/512}=-21\sqrt2/32 .
$$

The census supplies the point of evaluation. The rates belong to comparison curves on that support. None is a measured change of preparation in these tours.

## An obstruction for any two rational sets of rates

Suppose each endpoint uses a fixed rational linear combination of Shannon entropies of finite reports. This includes joint and conditional entropy and mutual information. Use a common logarithm base and fixed positive support. Suppose the probabilities and their first derivatives at the reference are rational. More generally, the derivatives may all have one common scale times rational numbers.

There is no common nonzero $\eta$ satisfying

$$
 S'_U+\eta A'_U=0,\qquad S'_W+\eta A'_W=0 .
$$

Indeed use nats and cancel any common scale. For each report $H'=-\sum_i p'_i\ln p_i$ by normalization. Clear the finitely many rational coefficients at both ends with one integer $m$. Then $m S'_U=\ln r_U$ and $m S'_W=\ln r_W$ for positive rational numbers $r_U,r_W$. Both derivatives must be nonzero. Their required ratio gives

$$
 r_W=r_U^{-21\sqrt2/32}.
$$

The [Gelfond–Schneider theorem](https://mathworld.wolfram.com/Gelfond-SchneiderTheorem.html) makes the right side transcendental since $r_U$ is algebraic and neither zero nor one, and the exponent is algebraic irrational. This contradicts rationality. The proof works for any nonzero area derivatives with an algebraic irrational ratio.

For example, this excludes all fixed groupings of a finite list when the underlying weights are rational functions with rational coefficients regular at the rational reference, and the derivative of $a$ in that parameter is nonzero. Differentiation, normalization and division by the derivative of $a$ then preserve rationality. Rational frequencies on one tour alone do **not** imply rational slopes. The result gives no positive lower bound on the mismatch. Separate gains, alternative area calibrations and general real rates remain possible.

## The one rate that would fit this conditional reading

For the three-door entropy of U, $55 H'(U)=-(21/4)\ln(21/13)$. At W the joint slope from [the same tour](../../experiments/tidal_shape/reply_area/endpoints/README.md#what-if-d-shares-its-last-door) is $55 H'(W,D)=6\ln(8/5)$. Given each W outcome, D is uniform on its allowed doors at the reference, so redistributing probabilities among those doors has zero first-order effect on the joint entropy at fixed W frequencies. The two D exits have equal marginal probabilities. Consequently $H'(D)=p'\ln(21/13)$ and

$$
 55H'(W\mid D)=6\ln(8/5)-55p'\ln(21/13).
$$

Since U already fixes a positive gain, the two equations hold **if and only if**

$$
 55p'=6\frac{\ln(8/5)}{\ln(21/13)}-
 \frac{21}{4}\sqrt{441/512}
 \quad\in (1.0078677,1.0078678).
$$

The symmetric exterior variation gives **5**, far from the required value. In that variation the unnormalized count of D paying W is $8+5(a-2)$ and the total is 55. Its conditional entropy at W increases at the reference. Even the correct sign at each endpoint leaves the common magnitude to be established.

## A control that leaves the geometry unchanged

Start with the symmetric factors $(a-2)^X[3(c-2)/2]^Z$ on the exterior patterns. Here $X$ indicates U used its spare outlet and $Z$ indicates W paid D. In class $XZ=00$, increase the factor for D paying W by $t(a-3)$ and decrease the factors for D's two exits by $t(a-3)/2$ each. Each pattern has eight completions with identical monitored counts. The changes cancel in the volume, the entire monitored geometry and both endpoint door marginals. For every finite $t$ the weights remain positive sufficiently close to the reference.

Now $55p'=5+8t$. In particular $t$ near $-0.499016536$ realizes the required derivative when set by the exact formula. This constructs a compatible real variation by choosing the rate. A prediction from the law would require an independently specified operation varying $a$ at fixed volume, together with D's response and a reason for charging W only for information added after D. If D belongs to a different section, the accounting must be reconsidered.

Run `python3 -IBS cut_entropy.py` here. It verifies the marginals, joint entropy coefficients and area ratio using rational arithmetic, checks two finite displacements for each of four choices of $t$ on all 24 tours, and encloses the target rate by a series with a bounded remainder. The transcendence step is a mathematical implication.
