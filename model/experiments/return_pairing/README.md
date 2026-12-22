# Can opposite returns give the spatial weight of a ball?

**Yes in expectation for a diameter, once the two return intervals are calibrated.** For a general chord the same operation gives too much weight. A second comparison can fix the denominator. The count alone has no established response to matter.

This is a calculation on a proposed record reader. All numerical examples here are exact constructed controls. The [Folio experiment](../../candidate_laws/folio/return_clock/README.md) tests the prerequisite of a usable clock on a separate executable law. No candidate receives credit for these controls. The final OPH law remains open.

[Reader](pairing.py) · [Exact tests](test_pairing.py) · [Spatial weight in Lean](../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean) · [Jacobson, equation 10 at time zero](https://arxiv.org/pdf/1505.04753#page=3)

## 1 · What is independent of arrival order?

At each arrival choose uniformly among **all** records so far, including this one and any records already paired. If the choice is free and opposite, join the two records permanently. Use fresh draws. Fix the two final stream sizes $m,n$ independently of the draws. Let $C$ count the pairs.

For the original rule take $d=0$. To test a separate calibration below, allow $d$ permanently unavailable slots in the lottery **before** the first arrival. With $T=m+n+d$,

$$
\Pr(C=k)=\frac{\binom nk\binom{m+d}{m-k}}{\binom{T}m},
\qquad
\mathbb E C=\frac{mn}{T},\qquad
\mathrm{Var}(C)=\frac{mn(m+d)(n+d)}{T^2(T-1)}.
$$

If either stream is empty the count is zero. For $m=n=10$ the mean is 5 and the standard deviation is $5/\sqrt{19}$. An individual pairing need not give the mean. If both counts are available, their ratio formula already gives the exact expectation without random sampling.

**Proof.** Write $P_{m,n}(k)$ for the displayed probability. On the next positive arrival, $n-k$ negative records remain available. Thus

$$
(T+1)P_{m+1,n}(k)=(T+1-n+k)P_{m,n}(k)+(n-k+1)P_{m,n}(k-1).
$$

Substitution gives the stated law. In detail the two numerator terms, after factoring out $\binom nk$, are $(m+d+1+k)\binom{m+d}{m-k}$ and $k\binom{m+d}{m-k+1}$. Their sum is $(m+1)\binom{m+d+1}{m+1-k}$. The formula is symmetric in $m,n$ by expansion in factorials, so this also proves the negative step. Start at zero arrivals. The resulting law is the overlap size of two independent uniform subsets of sizes $m,n$ in $T$ slots. Counting one and two distinct shared slots gives the mean and second factorial moment $m(m-1)n(n-1)/(T(T-1))$, hence the variance.

**Limits.** With `+-+` the first positive is paired with probability $1/2$ and the last with probability $1/6$. Pair identities retain order information. Stopping `+-` on a hit and otherwise adding `+` makes the mean at the two-record endpoint 1 instead of $1/2$. Keep locations separate as well. Pooling two bins of sizes $(1,3)$ and $(3,1)$ gives mean 2 where their separate means sum to $3/2$.

## 2a · What does one clock predict?

Use signal speed one and a static flat ball of radius $R$. At one interior observer a distance $r$ from the centre, assume reciprocal straight signals in opposite directions and remove the measured turnaround delay. Each count is one tick of duration $\Delta$ **on a round trip**. The distances to the two endpoints are then $a=m\Delta/2$ and $b=n\Delta/2$.

On a diameter $a=R-r$, $b=R+r$, so the [ball weight](../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean) is

$$
W=\frac{R^2-r^2}{2R}=\frac{ab}{a+b}=\frac{\Delta}{2}\mathbb E C.
$$

For one-way ticks the coefficient is $\Delta$. The proposed $2\Delta$ requires one record per $2\Delta$ of one-way length, equivalently four round-trip ticks per record. At the centre of a radius 5 ball, unit round-trip ticks give $(10,10)$. The required weight is 2.5. Multiplying the mean by 2 gives 10.

On **any** chord through the observer, the two roots of the line-sphere equation give $ab=R^2-r^2$. But $a+b$ is the chord length, at most $2R$. At $R=5,r=3$, the radial counts $(4,16)$ give $8/5$ while transverse counts $(8,8)$ give 2. Indeed the latter counts also fit the centre of a radius 4 ball. The same two streams can require different weights.

**Correction.** Supply the diameter in these count units, $D=4R/\Delta$. For integral $D$ use $d=D-m-n$ initially unavailable slots in a replay. Then $(\Delta/2)\mathbb E C=(\Delta/2)mn/D=W$ for every chord. Reject $D<m+n$. Appending idle slots after pairing would leave the original count unchanged. For nonintegral calibrations use the ratio directly and report the calibration uncertainty. This extra comparison changes the original protocol.

### Predict two further readings

The same clock can test the ball hypothesis without receiving a radius. Supply three independently calibrated orthogonal bearings. In each pair of raw round-trip readings $(u_i,v_i)$ allow the same unknown additive delay $h$. Set $P_i=u_i v_i$, $S_i=u_i+v_i$. Equal corrected products require

$$
h=\frac{P_i-P_j}{S_i-S_j},\qquad
P=(u_i-h)(v_i-h),\qquad
x_i=\frac{v_i-u_i}{2},\qquad
D^2=4(P+|x|^2).
$$

Use unequal sums to estimate the delay, then check every product. Equal sums with equal products leave the delay undetermined. Require positive corrected times. For a fourth unit bearing $e$, the **only** allowed corrected pair has product $P$ and signed difference $2x\cdot e$. The two predictions are $\sqrt{P+(x\cdot e)^2}\mp x\cdot e$, plus the delay for raw readings.

For example, $(47,179),(25,355),(47,179)$ imply $h=3$, $P=7744$, $x=(66,165,66)$ and $D=418$. The held direction $(-6,7,6)/11$ must give **(35,245)**. Swapping the two readings keeps the product but fails the direction test. Adding one to each keeps the difference but fails the delay test. The tests use exact values. Actual readings need error bounds, particularly where two sums nearly agree.

## 2b · What would establish a common source?

Even perfect agreement on those returns leaves a separate problem. At fixed counts a change in matter that leaves the uniform pairing rule intact cannot change the count distribution. The result also holds for a change that only permutes a fixed arrival order. The entropy of this count then has zero response.

There is a stronger check. At the centre with $m=n$ and $d=0$, the reference probabilities satisfy $p_k=p_{m-k}$. Even a supplied preference $p_k(t)\propto p_k e^{tk}$ for more pairs changes the **mean** at rate $\mathrm{Var}(C)>0$ for $m>0$ but leaves the **entropy** stationary at zero preference. Reversing $t$ reverses the distribution, preserving its entropy. This excludes identifying that count entropy response with a nonzero central source. It leaves readers that retain additional records open.

### A sufficient extra reading to test

Suppose the reader retains the count and one binary outcome per pair in order. Fix the count law throughout. At reference, conditional on $C=c$, require independent bits of probability $0<p<1$. Under a changed preparation let every bit have marginal $p+u$ given $c$, allowing correlations. Write $Q_0,Q$ for the two laws of the full retained word, including its length. With entropy in nats,

$$
H(Q)-H(Q_0)=\mathbb E[C]\,u\log\frac{1-p}{p}-D_{\rm KL}(Q\Vert Q_0).
$$

Indeed the reference surprise of a word with $k$ ones is $-\log p_c-c\log(1-p)+k\log((1-p)/p)$. Its first two terms cancel in the difference of expectations. The last changes by the displayed linear term. Subtracting the relative entropy gives the exact entropy change. Along a differentiable family through the full-support reference, the relative entropy is second order in the perturbation. For independent perturbed bits it is at most $\mathbb E[C]u^2/(p(1-p))$ by $\log x\le x-1$. A fair bit gives zero linear response. Retaining only a total loses the word multiplicities.

This example shows exactly where the spatial factor could enter a classical first variation. Neither the reference nor the response of the bit follows from the lottery. To test a source, two observers must first identify the same region and events, compare calibrated returns and repeat with a separately measured change of energy there. Fix which records they retain and their reference probabilities before varying the source. Relate the change in reference surprise to that measured stress, including normalization and any trace contribution. Then test the same source at a further radius. Matching the spatial coefficient alone establishes neither this [source premise](../../candidate_laws/REQUIREMENTS.md) nor the area response at fixed volume.

~~~sh
python -m pytest -q model/experiments/return_pairing
~~~
