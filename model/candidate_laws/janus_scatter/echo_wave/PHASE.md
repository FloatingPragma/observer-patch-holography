# How many transfers do the replies reveal?

**Janus Scatter · echo experiment · 2a and 2b.** Pooling the homes' replies identifies all ten fixed counts from two wave phases, with no gain calibration. A mixture can give the same phases while avoiding the indicated count entirely. Using the full response and its attenuation bounds the probability of that count from below. Neither comparison detects a silent wait. The final law remains open.

[Phase plan](PHASE_PLAN.md) · [Mixture plan](MIXTURE_PLAN.md) · [Readings](phase.jsonl) · [Checks](test_phase.py) · [Survey and replay](RETURN.md)

## 2a · Which of five counts fits one panel?

Use the [survey's sham arm](RETURN_PLAN.md), where both switches are disconnected and the ordinary [echo rule](README.md) runs. Use all 2,048 openings per size. Each of the 20 or 80 homes contributes its three received opening signs to $x$. Match fresh B verdicts in the neighbours' receipts by author and slot to form $b$. The [driver](phase_panel.py) passes one panel at a time to the [reader](phase.py), in order 3, 0, 4, 2, 1 with the labels hidden. The reader sees neither the turns nor the sharp answers. Zero means reading the opening directions directly.

The survey recovers the exchange $S$ of the two ends of each contact. The analysis checks this chart against the fixed wiring before use. The error bounds below apply to the fixed chart unconditionally. Reporting only on agreement can only reduce the chance of reporting a false result. The bounds need independent releases with the stated probe draws. Panels within a release may depend on each other.

For $m=3n$ slots let $J$ copy each home value to its three slots, divided by $\sqrt3$. Then $J^\top J=I$ and $J^\top SJ=A/3$ for home adjacency $A$. One mean step is $gU$ with $g=3/5$ and $U=S(2JJ^\top-I)$. For any fixed matrix $H$, after $k$ complete steps,

$$
\mathbb E[b^\top Hx]=dg^k\langle H,U^k\rangle_F,\qquad
\mathrm{Var}(b^\top Hx)\le 1.8\|H\|_F^2,\qquad d=1/\sqrt5.
$$

The inner product sums entrywise products. The mean follows from independent fair opening signs. The [echo variance proof](README.md#uncertainty-of-the-readings) gives coefficients $1-d^2,2d^2,3d^2$ times $\|H\|_F^2$ for the terminal, opening and steering contributions before the last bound for contractions.

For a unit home mode $Av=\lambda v$ with $|\lambda|<3$, put $w=Jv$. Then $Uw=Sw$ and $USw=2(\lambda/3)Sw-w$. The plane has rotation angle $\theta_\lambda=\arccos(\lambda/3)$ and is orthogonal to the planes of orthogonal home modes. Write $P_\lambda$ for the projection onto all such planes at $\lambda$. Its rank is twice the home multiplicity.

| Homes | Eigenvalues | Ranks on slots |
| ---: | --- | --- |
| 20 | 1, 0 | 10, 8 |
| 80 | 1, −1 | 12, 12 |

The [phase calculation](phase.py) verifies the proposed home projections by symmetry, idempotence, trace and the eigenvalue equation in rational arithmetic. A rank of $n$ minus the stated multiplicity for $A-\lambda I$ modulo 101 excludes missing modes. On each plane the powers of $3U$ obey the integer recurrence with coefficients $2\lambda,-9$.

For proposal $s$ against $u\ne s$, set $h_\lambda=\cos((s-u)\theta_\lambda)$ and $c_\lambda=\max(0,h_\lambda)$. Use

$$
H=\sum_\lambda(U^s-c_\lambda U^u)P_\lambda,\quad
r=\|H\|_F^2=\sum_\lambda\mathrm{rank}(P_\lambda)(1-c_\lambda^2),\quad
Y=b^\top Hx/r.
$$

The overlap of $H$ with $U^s$ is $r>0$. Its overlap with each $U^uP_\lambda$ is the rank times $h_\lambda-c_\lambda\le0$. Thus $s$ predicts mean $dg^s$, while the rival predicts $\mu\le0$ even with separate nonnegative gains. Require variance at most $v=1.8/r$ for that rival.

Let $f(x)=1+z+z^2/2$ with $z=\max(-1,x)$. It is nondecreasing and bounded above by the unclipped quadratic. Thus $\mathbb E f(.3Y)\le\mathbb E f(.3(Y-\mu))\le1+.045v$. Multiply $f(.3Y)/(1+.045v)$ over releases. Declare $s$ if the product exceeds 4,000 against every rival. Under the true fixed count, each wrong label must beat a product threshold with probability at most $1/4000$ by Markov's inequality. Across ten panels and four wrong labels each, the error probability is at most 1 percent.

## Readings

Each panel gives one correct answer. Exchanging the two halves of the opening list gives no calls. This control reuses releases in pairs and carries no independent sampling bound. The table gives the smallest natural log product for the winning count against any rival, then the separate calibrated mean and probability bound below.

| Homes | Reading | 0 | 1 | 2 | 3 | 4 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | Minimum log product | 262.25 | 150.11 | 87.06 | 49.01 | 16.58 |
| 80 | Minimum log product | 260.16 | 152.93 | 95.22 | 50.34 | 27.86 |
| 20 | Calibrated mean | .45390 | .27080 | .15993 | .09855 | .06046 |
| 80 | Calibrated mean | .44318 | .26569 | .16075 | .09646 | .05953 |
| 20 | Lower probability | .959 | .943 | .886 | .842 | .768 |
| 80 | Lower probability | .966 | .953 | .941 | .909 | .882 |

## 2b · Why the two phases leave an ambiguity

Let $\theta=\arccos(1/3)$. Were $\theta/\pi$ rational, $2\cos\theta$ would be a sum of roots of unity and hence an algebraic integer. A rational algebraic integer must be an integer, excluding $2/3$. Thus $\theta$ has irrational ratio to both $\pi/2$ and $\pi-\theta$. On integer transfers the 80-home modes are conjugate up to parity. They are two components of one response. They provide no independent instrument for time spent waiting.

The [Lean theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) `common_random_time` requires one measure and zero mean deficit $1-\cos(\theta_\lambda(K-t))$ at both frequencies. Each deficit must then vanish almost surely, forcing $K=t$ by the irrational ratio. The five-port specialization uses different frequencies. Here $K$ counts transfers. For an independent random count the mean rotations are $d\,\mathbb E[g^K e^{iK\theta_\lambda}]$. Dividing by $d\,\mathbb E[g^K]$ gives a common measure with weights proportional to $g^k\Pr(K=k)$. The theorem requires exact saturation under that measure. Agreement of directions alone gives no such equality.

On 80 homes let $K=0$ with probability $p=g^8/(1+g^8)$ and eight otherwise. For both angles,

$$
\mathbb E[g^K e^{iK\theta_\lambda}]
=2p\cos(4\theta_\lambda)e^{4i\theta_\lambda}
=2p(17/81)e^{4i\theta_\lambda}.
$$

The mean directions match four transfers with a smaller common gain. Four never occurs. The [stationary part of the wave](REFERENCE.md) provides a third reading that tests this mixture without calibrating the attenuation.

## Bounding mixtures with the calibrated response

At each appointment $t$ assume one count $K\ge0$ shared across homes, drawn independently of all probe and opening draws with the same distribution in independent releases. Conditioned on $K$, require the full echo response above, including the attenuation. Counts beyond the books are mathematical continuations of the rule.

The [calculation](mixture.py) uses the Gram matrix $G_{ij}=\mathrm{tr}(U^{|i-j|})/m$ for powers zero through $L$, with $L=8$ on 20 homes and 12 on 80. Rational elimination gives positive pivots. For $H_t=\sum_j(G^{-1})_{tj}U^j$, the normalized overlaps with these powers are $\delta_{tj}$, and $\|H_t\|_F^2/m=(G^{-1})_{tt}=h$. The calibrated score $Y=b^\top H_t x/m$ has conditional variance at most $v=1.8h/m$. Its conditional mean $\mu_K$ equals $T=dg^t$ at $t$, vanishes at the other counts through $L$ and is at most $E=dg^{L+1}\sqrt h<T$ thereafter by Cauchy–Schwarz.

Test $\Pr(K=t)\le q$ with $Q=E+q(T-E)$, $V=v+q(1-q)(T-E)^2$ and $a=\sqrt{2\log(1000)/(2048V)}$. Since $f'(x)=\max(0,1+x)$ is 1-Lipschitz, the tangent plus half the squared increment bounds $f$ above. Thus

$$
\mathbb E[f(a(Y-Q))\mid K]\le f(a(\mu_K-Q))+a^2v/2.
$$

By monotonicity raise every off-target mean to $E$ and the weight on $T$ to $q$. The resulting two-point mean is $Q$. Using the unclipped quadratic gives an unconditional upper bound $1+a^2 V/2$. Multiply $f(a(Y-Q))/(1+a^2 V/2)$ over releases.

Test $q=0,.001,\ldots,.999$ in order, stopping when the product is at most 1,000. Report the last rejected value or zero. Overstatement requires rejecting the first true null, with probability at most .001. The ten lower bounds therefore share a separate 1 percent error budget. The 80-home fourth transfer excludes the zero-or-eight mixture. On 20 homes up to 23.2 percent of counts at four can differ under the bound. A count chosen from the route falls outside this test. Establishing duration requires an independent reading that changes when the same transfers take longer.

## How much calibration does the probability bound require?

The same ten bounds hold even with an unknown amount of attenuation at each step in the following larger family. Condition on the count and an external choice of gains. Keep the independent fair opening, independent signed permutation blocks across homes and steps and independent terminal errors of mean $d$. Require the local mean at step $j$ to be $g_j R$ at every home, where $R$ is the three-slot reflection and $g_j\ge0$. This constrains the full response. Agreement on just the two measured planes would be insufficient.

The third component of $R(1,1,-1)$ is $5/3$. Every signed permutation of that input has third component of magnitude one. Thus $g_j\le3/5$ and the echo service attains this bound. In the [variance proof](README.md#uncertainty-of-the-readings) replace the remaining mean power by $W_j=V_K\cdots V_{j+1}$ with $V_j=g_jU$ and $W_K=I$. The terms $3(\|H^\top W_j\|_F^2-\|H^\top W_jV_j\|_F^2)$ still telescope.

Set $w=0$ off target and $w=\prod_{j=1}^t(g_j/g)$ at $K=t$. The conditional score mean is at most $wT+(1-w)E$. Since $f$ is nondecreasing and convex, its value at the centered, scaled mean is bounded by

$$
w f(a(T-Q))+(1-w)f(a(E-Q)).
$$

Averaging and testing $\mathbb E w\le q$ gives the same product bound. Thus the reported lower limits also apply to $\mathbb E w\le\Pr(K=t)$ in this family. For instance, on 80 homes at four, outside the event that the count is four and **all four gains exceed .45**, $w\le.75$. The lower limit .882 therefore gives at least $(.882-.75)/.25=.528$ for that event under the same coverage statement. This inference still requires the terminal calibration and the conditional independence above.
