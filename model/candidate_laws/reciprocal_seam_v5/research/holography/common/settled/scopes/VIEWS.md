# Ten complete surveys inside one calibrated patch

[Visibility plan](PLAN.md) · [Geometry](window.py) · [Bounds](receipt.json) · [Measurement plan](VIEWS_PLAN.md) · [Release schedule](views.py) · [Counts](views.json) · [Tests](test_window.py) · [Lean](Window.lean)

**2a.** Use the [registered Level 202 contacts](README.md#registration) and the [measured filter family](../skyboost/README.md). On bright launches the angular and opposite-clock settings below produce the whole tilted surface in the limit of increasingly accurate bearings. No direction of a moving body was measured. **2b.** This page tests a specified static geometry. The [independent inverse question](OVERLAP.md) leaves the metric coefficients free.

## Which diamonds fit?

Use static radius $a$ as the length unit. A point in the embedding has coordinates $(N\sinh T,u,N\cosh T)$ with $N=\sqrt{1-|u|^2}$. In the central slice of a second frame with normal $(\gamma,w)$, $\gamma^2=1+|w|^2$, a point of spatial coordinate $v$ has reference embedding
$$
 X=(w\cdot v, Mv,\sqrt{1-|v|^2}),\quad M=I+ww^t/(1+\gamma).
$$
A causal diamond of rim radius $R$ has tips $(\pm\gamma R,\pm w R,1)/\sqrt{1-R^2}$. Both are in the open reference patch $X^4>|X^0|$ precisely if $\gamma R<1$. This also suffices for every intermediate event. Along any future causal curve in the hyperboloid, $dX^0\ge|dX^4|$, so $X^0\pm X^4$ are monotone. This additional visibility condition concerns one observer's entire diamond. The underlying OPH tensor theorem does not require this operational arrangement.

At $R=3/4$ only the central one of [the original ten directions](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) passes. Instead take the central direction, six $(5/4,\pm3e_i/4)$ and three $(9/7,4(e_i+e_j)/7)$ for $i<j$. The largest product is $27/28$. Half-durations for the last two groups are $\ln(31)/2,\ln(55)/2$. Recomputing [the certificate](../skyboost/interval.py) from six unsigned admissions per setting gives $\gamma\le1.323024$ and full rank jointly except with probability below $3.82\times10^{-7}$ under that calibration. The measured upper bound on any tip time is 2.775831.

**Error cost.** [Exact rational inversion](window.py) and [Lean](Window.lean) give the sharp worst-case component amplification $41/9$ for these ten ideal directions, versus $17/8$ for the original set. Perturbing the directions requires propagating those errors separately. No estimate valid for every symmetric tensor from any number of visible directions can have a worst-case constant below $25/7$. The residual $\operatorname{diag}(-1,25/7,25/7,25/7)$ has all contractions $-1+(18/7)(\gamma^2-1)$ in $[-1,1)$ throughout the open window. It and its negative can give identical zero reports with unit errors. This is a limitation on data accuracy, independent of dynamics.

## Projecting a simultaneous sphere

For a unit launch bearing $n$, the target at fixed $R$ is
$$
 u=RMn,\qquad T=\operatorname{atanh}\left(Rw\cdot n/\sqrt{1-R^2}\right).
$$
Two separate instruments supply these readings. Launches, selectors, clock normalization and random weights are apparatus. The [XY overlap comparison](OVERLAP.md) additionally tests a clock setting obtained from odd-line counts instead of the displayed target.

* **Angular survey.** On bright inputs mix transmission with weight $R$, dephasing about $\widehat w$ with weight $R(\gamma-1)$, and complete depolarization with weight $1-\gamma R$. The last two channels are a fair choice of identity or the half-turn about $\widehat w$, and a uniform choice of identity or one of the three axial half-turns. The sum acts on the three means as $RM$. All required half-turns permute the signed axes. The native X quarter-turn and [checked Z quarter-turn](../skyboost/filters.py) generate the 24 rotations. Equalize gains by padded helper checks with common survival $1/2$ per padding word. [The transfer calculation](views.py) includes every failed helper and verifies setting-independent survival on the entire rail. On independent copies rotate, transfer AC to DB and read each sign.
* **Clock survey.** Use the stronger original shutter on the same axis with an independent binary choice of orientation. Two axial filters in series give contrast $\beta=40/41$. One original pair filter gives $2\sqrt2/3$. A transverse half-turn reverses the sign at equal gain. Random reversal with mean orientation $R|w|/(\sqrt{1-R^2}\,\beta)$ gives probabilities $h_\pm=h_0(1\pm Rw\cdot n/\sqrt{1-R^2})$. The central shutter uses zero contrast. All blank and preparation losses enter $h_0$. D reads the [record-high clock](../skyflight/README.md) between matched triggers and first arrivals. Half the difference of its mean writes on minus and plus gives $\ln(h_+/h_-)/2=T$.

**An information limit.** With only the already attenuated, unlabelled signal $u_0=Rn$, the spatial target becomes $Mu_0$. On one unknown copy even a heralded map with this conditional mean for all bearings at a fixed $R>0$ is impossible for $\gamma>1$. The unnormalized output and success probability are affine in $u_0$. Summing the two equations at opposite bearings forces the success slope to vanish, since $Mu_0$ varies in all directions. The resulting linear map on means would send a bright axial pole outside the unit ball.

For **any bounded number of independent copies** and an unknown $R$ in an open interval, success $P$ and unnormalized output $S$ are polynomials in the input means by multilinearity, including finite adaptive circuits. $S=P Mu_0$ on an open shell would hold everywhere. On the open cap where $|Mu_0|>1$ positivity would require $P=0$, hence $P$ identically zero. This does not exclude protocols calibrated separately at one known radius, inference from arbitrarily many repetitions, a separate launch flag or the bright preparation used here. The [withheld launch](views.json) at $+Z$ gives about .7031 instead of .9375 and an offset near .7545 instead of 1.2577. The restriction to a brightness interface matters.

## Angular length including the clock reading

On the full slice $v$ write $N'=\sqrt{1-|v|^2}$, $u=Mv$, $T=\operatorname{atanh}(w\cdot v/N')$. Then $N^2=N'^2-(w\cdot v)^2$ and
$$
 \nabla T=\frac{N'w+(w\cdot v)v/N'}{N^2},\qquad
 M^t(I+uu^t/N^2)M-N^2\nabla T\nabla T^t=I+vv^t/N'^2 .
$$
The identity follows by differentiating the embedding or multiplying out $M^2=I+ww^t$. It establishes the induced metric and the volume element for these records on the calibrated metric. Dropping the last term inflates the area element at an equator perpendicular to $w$ by $\gamma$. At a pole the tangential time difference vanishes.

Fit the three columns of the sign map and the three coefficients of $\tanh T$ from six independent pole launches. Differentiate those fitted maps to estimate the area without inserting the predicted $M$. Interpolating between the six launches assumes linear response. At each of ten settings evaluate one pole, two orthogonal equators and two intermediate bearings. The largest absolute error in the inferred area ratio is 0.000567. One equatorial ratio omitting time is 1.28575. These are **50 evaluations of fitted maps**. The test uses six launches per setting and does not observe 50 independent physical points. [Equal-volume derivatives](test_window.py) computed from the full operators also agree at all ten settings.

## Counting errors

The counts use $2^{25}$ completed signs per axis or first arrivals per clock setting. Sampling the missing trials by the negative binomial retains losses. For the record-high clock, let $K$ be ticks and $F$ all misses until one arrival. Given $F=m$, the high records of independent continuous priorities have independent indicators with probabilities $1/j$ at $j=1,\ldots,m$. Hence
$$
 E[z^K t^F]=h\,(1-(1-h)t)^{-z}
 =\exp\!\left(\sum_{j\ge1}\frac{(1-h)^j}{j}(zt^j-1)\right).
$$
For $n$ arrivals the aggregated simulation uses independent Poisson counts of means $n(1-h)^j/j$ for groups of one tick and $j$ misses. Stopping at $\lceil c/[-\log(1-h)]\rceil$ changes the distribution with probability at most $n e^{-c}/c$ by integration of the tail. Here $c=50$ and the higher-count overlap test uses 65. For the ten settings and the withheld control, simultaneous sign-mean errors below .0012 and log-time errors below .005 have failure probability below $10^{-6}$ by [the Bernoulli and Poisson checks](test_window.py). The observed area extrema are descriptive. The [held experiment](HELD.md) carries intervals through the determinant separately.
