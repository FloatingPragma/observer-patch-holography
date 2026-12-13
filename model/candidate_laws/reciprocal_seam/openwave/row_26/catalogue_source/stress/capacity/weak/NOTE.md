# A single turn is enough to weigh the change

**Ten exchanges at a separated writer replace the large signalling alphabet for a calibrated slope test.** Send just one positive or negative circulation. The two choices cost the same $1/6$ in the field quadratic. A receiver using a decision rule calibrated on the neutral blank recovers the matched work change to within **0.0000075** work units. The local Fisher information also tracks the change. As a proposed area term it fails a different test. Its sum with the entropy bends upwards, excluding saturation of a constant upper bound.

[Replay](read.py) · [Bounds and checks](readings.json) · [Tests](test_weak.py) · [Scalar proofs](Weak.lean) · [Writer](../NOTE.md) · [Matched energy comparison](../../total/NOTE.md)

## What the two observers can compare

Keep the [booked writer](../channel.py) on 77341 and receiver 1360241594 toward 1360241595 from release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The contacts are archived. These are simulated follow-ups on the matched three preparations. The source prices and aperture were known. One turn means the original ten swaps in forward or reverse order, the smallest nonzero choice in this class of complete turns. Both restore the stocks. They add $6/36$ above the stationary field, apart from controller costs. No full cycle of 57 turns is required because this test uses the [unwrapped quadrature](../../blank/NOTE.md).

At one paired count the receiver sees $Z=Y+X$, where $Y$ is its usual absolute reading and $X=\pm d$, $d=1/171$, from equally probable independent signs. The receiver compares the two signs on blank calibration copies to fix $d$ and reads neutral blank variance $s$ independently. For the prediction use $3\le s\le11$. The reader sees neither source voltage nor transfer. On separate copies the sender discloses its sign after the prediction to score the decision.

Use $\epsilon=1/1024$ and the [same mixtures](../../total/NOTE.md). In order of idle and transfer within each voltage, the six receiver shifts $\mu_i$ are $(107,39,102,34,97,29)/204$. For Gaussian density $g$ of variance $s$, write $g_i(y)=g(y-\mu_i)$ and $f=(1-\epsilon)g+\epsilon\sum p_i g_i$. Within each pair $p=(1/4,1/12)+t u$ with $u=(-x_i/2,x_i/2)$ for the corresponding arm direction $x_i$. Keep $\sum x_i=0$, $|t x_i|<1/6$. A dot divides the derivative in $t$ by $\epsilon$. Thus $D=\dot f=\sum u_i g_i$, $\int D=\int yD=0$ and $W=5\int y^2D/4$ is the [field-work slope](../../total/readings.json).

## A rate with no decoder refit

Freeze the probability assigned to sign $X$ at $q(X|Z)=1/(1+\exp(-2XZ/s))$. Its average score $R=\mathbb E\log(2q(X|Z))$ is a communication rate in nats per use when positive. For a random independent competing sign the exponential score averages to one conditional on $Z$. The [threshold argument](../NOTE.md#capacity-from-actual-messages) therefore applies with this score as well. The difference between true mutual information $I$ and $R$ is mean posterior relative entropy. Both rates use the equal input probabilities throughout.

Write $J=\int f(\partial_y\log f)^2$ for Fisher information about a translation and $H=-\int f\log f$. The gain for each slope follows by evaluating its leading term at the blank. The [rational bounds](readings.json) hold throughout the admitted mixture, with the examples at $s=8,t=0$ obtained by quadrature. The principal direction is $(-1,0,1)$ with $W=25/1224$.

| Comparison | Work estimate at $s=8$ | Uniform absolute error |
|---|---:|---:|
| $5s\dot H/2$ | 0.02042434 | 0.000078 |
| $-5s^2\dot J/4$ | 0.02042384 | 0.000063 |
| $-5s^2\dot I/(2d^2)$ | 0.02042375 | 0.000071 |
| $-5s^2\dot R/(2d^2)$ | 0.02042475 | 0.0000075 |

The work error in replacing the entropy result by the frozen rate is thus below 0.000086. The reverse changes all signs. For $(1,-2,1)$ the field slope vanishes and the frozen error is below $10^{-7}$. A held combination $(11,-12,1)/15$ gives $-25/3672$ to within 0.0000025. Errors for any linear combination add with absolute coefficients. The tests include off-reference mixtures and a halved pilot gain. These bounds concern computed distributions. At variance eight the predicted frozen score is about $2.14\times10^{-6}$ nats per use and its principal slope **before** division by the active fraction is about $-4.3\times10^{-12}$. No such empirical resolution is assumed.

## Uniform error proof

Use $N_0=\|D/g\|_{L^2(g)}$, bounded by the [Gaussian series](../../blank/NOTE.md#finite-error-in-replacing-blank-surprisal-by-entropy) at $s=3$. Put $A=\sum p_i g_i/g$, $r=\epsilon/(1-\epsilon)$. Since $0\le\mu_i<1$, completing the square gives $\int g A^2\le e^{1/3}<3/2$, $\int g y^2 A^2\le(11+4)3/2$. The entropy estimate then has error at most $55 N_0 r/(2\sqrt2)$ by $|\log(f/g)|\le r|A-1|$.

For the frozen score use $\log(2q)=XZ/s-\log\cosh(XZ/s)$. Only the second term contributes to the variation. Since $0\le z^2/2-\log\cosh z\le z^4/12$ by integrating $0\le1-\tanh'(z)\le z^2$, the leading term is $-d^2\int y^2D/(2s^2)$. For $U=|y|+2$, $\|U\|_{L^8(g)}\le105^{1/8}\sqrt{s}+2\le4\sqrt{s}$. Cauchy–Schwarz gives work error at most $(5/2)N_0 d^2(256/12)$.

Let $\ell=\log f$ and let $m,v$ be the posterior mean and variance of the shift including the blank. Then $\ell'=-(y-m)/s$, $\ell''=-1/s+v/s^2$ with primes denoting spatial derivatives. Integration by parts gives
$$
 \dot J/2=\int D[-\ell''-(\ell')^2/2].
$$
Relative to the blank the bracket differs by $(ym-v-m^2/2)/s^2$. Both $|m|$ and $v+m^2/2$ are bounded by the posterior active probability, at most $rA$. Using the two bounds on $A$ gives work error at most $(5/2)N_0r(25/4)$.

For the true information slope integrate $D$ against the mean over $X$ of $-B-\log\cosh B$ with $B=(\ell(y+2X)-\ell(y))/2$. This follows by differentiating the two entropies of the translated channel. The kernel divided by $d^2$ differs from $-\ell''-(\ell')^2/2$ in absolute value by at most
$$
 d^2\left[4/(3s^4)+1/(2s^2)+2U/(3s^4)+U^4/(12s^4)\right].
$$
Indeed $|\ell'''|\le1/s^3$ and $|\ell''''|\le4/s^4$ from the third and fourth posterior cumulants of a shift in $[0,1]$. The symmetric linear term uses the fourth derivative. For the square replace $B$ by $X\ell'+d^2\ell''$ with error at most $2d^3/(3s^3)$. Both values have magnitude at most $dU/s$. The fourth power bounds the remaining log cosh error. The bracket has $L^2(g)$ norm at most $24/s^2$. Thus the extra work error beyond Fisher is at most $(5/2)N_0 24 d^2$.

## Does Fisher resolution give an area?

At the blank the gains make $H+sJ/2$ the candidate stationary sum. Its **second** derivative decides a separate question. Set $w=D/f$, $N=\int f w^2$, $L=s\int f(w')^2$. Twice differentiating on a mixture line gives
$$
 \frac{1}{\epsilon^2}\frac{d^2}{dt^2}(H+sJ/2)=-N+L.
$$
Indeed the second variation of $(f')^2/f$ is $2f(w')^2$. Every nonzero direction has $N>0$, since the translated Gaussians have distinct means and their ratios to the blank are linearly independent exponentials.

For a random shift $b$ including the blank write $m_b=\int g_b w$, $a_b=\int g_b w'$, $M=\mathbb E m_b^2$, $B_*=s\mathbb E a_b^2$. A refined Gaussian variance bound gives $N-M\le(L+B_*)/2$. To see this on one Gaussian let $F(\rho)$ be the mean product of $w$ on two draws of correlation $\rho$ with that mean and variance. Differentiating the Gaussian density and integrating by parts gives $F^{(j)}=s^j\mathbb E[w^{(j)}(Y_1)w^{(j)}(Y_2)]$ for $j=1,2,3$. These expectations are nonnegative for $0\le\rho\le1$ by conditioning on the shared Gaussian component. Thus $F'$ is convex and $F(1)-F(0)\le(F'(0)+F'(1))/2$. The mixture is interior, so the likelihood ratios in $w$ and their derivatives are bounded. This also justifies passage to the endpoints.

Since $\int f w=0$, $M$ is bounded by $\mathbb E(m_b-m_0)^2$. Since $f\ge(1-\epsilon)g$, Cauchy–Schwarz gives
$$
 M\le rN(e^{1/3}-1)\le N/2046.
$$
For $a_b$ use integration by parts. The squared $L^2(g)$ distance of $(y-b)g_b/(\sqrt{s}g)$ from $y/\sqrt{s}$ equals $(1+b^2/s)e^{b^2/s}-1\le1$. Hence $s\operatorname{Var}(a_b)\le rN$. Also $s\mathbb E a_b=-\mathbb E[b m_b]$ since $\int yD=0$. Thus $B_*\le N/1023+M/3$. Combining the three inequalities gives
$$
 L-N>0.997 N.
$$

[Lean](Weak.lean) checks this last scalar implication, the gains and addition of errors. The differentiation and Gaussian estimates are the analytic arguments above. An [independent grid test](test_weak.py) checks both curvature terms. Hence this particular Fisher assignment cannot saturate a constant upper bound on any interior segment. This excludes the linear area rule $\eta A=sJ/2+\mathrm{constant}$ on this family if proper volume is fixed. It does not rule out other boundary measures. The frozen score is affine in these mixtures and has no Fisher curvature. Its approximate first-order balance supplies no proof of a stationary proper area.

In the [Einstein theorem](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) independently fixed proper volume and a regional boundary calibration remain hypotheses. The matched aperture controls selected material contributions and one electric work variation. Physical spatial weights, full stress including the apparatus, and the conversion to calibrated three-dimensional volume remain separate.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.capacity.weak
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | diff - "$d/readings.json"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Weak.lean")
~~~
