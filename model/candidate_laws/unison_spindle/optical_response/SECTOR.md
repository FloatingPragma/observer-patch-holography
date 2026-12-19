# Do both blocks give one magnetic response?

**2a · Their locally normalized responses differ.** The real
parts of the two recorded traces test this without reconstructing
any link. All four L3 and 133 of 176 L2 histories individually
show a difference somewhere from active label 2 onward. The
joint test cannot locate every difference.

[Plan](PLAN.md) · [Measurements](sector.json) · [Reader](sector.py)
· [Tests](test_sector.py) · [Wilson action](../../unison_loom/ACTION.md)

## 1 · Preparation and comparison

Use the [180 settled Spindle histories and hashes](../outside_survey/REPLAY.md).
Homes 0 and 319 at L2 or 0 and 1279 at L3 check their receipts
and compare their unpacked active journals. At each corner count
one copy of the loop report taken before the kick. Use every
corner, including those with no transfer, through the final active
write. The first active write has label 1. One active increment
has the supplied reference calibration $\pi/(6\log 3)$ in
modular units at the originating home. This test uses the
order of those increments. No receipt delay enters.

The two real readings have means $\Re a$ and $\Re b$, the real
traces in blocks of size three and two. This identification
and the noise calibration come from the [instrument](../../unison_loom/law.py).
The analysis uses the unpulsed preparation and the independent
Gaussian errors of variance three in each trace coordinate.
The load choices and stopping flags depend on opening differences.
Conditional on the settings and transaction words, the errors in
the loop reports remain independent. The two laws Spindle and
Loom give the same loop reports on matching bookings. Their
hand answers are outside this test.

## The second variation observers can infer

For one oriented ring, let $W$ denote the unitary loop comparison
in the conditional model and $T$ a nonzero traceless Hermitian
generator preserving the two blocks. Vary the comparison by
$W\exp(iuT)$ in the specified frame. The second derivative at
zero of $1-\Re\operatorname{tr}(W\exp(iuT))/5$, divided by
the kinetic normalization $\operatorname{tr}(T^2)/5$, is

$$
 k(T)=\frac{\operatorname{tr}(H T^2)}{\operatorname{tr}(T^2)},
 \qquad H=(W+W^\dagger)/2 .
$$

This is the local magnetic stiffness with the common ring
weight $6/\deg$ removed. The observer uses the two recorded
numbers to estimate the following quantities.

* Within the doublet, any traceless Hermitian generator squares
  to a multiple of the two-dimensional identity. Thus
  $k_2=\Re b/2$ for every such direction.
* Within the triplet take the three real symmetric generators
  connecting the coordinate pairs. Each square is the sum of
  the two corresponding projectors. Their average normalized
  response is $k_3=\Re a/3$ in any choice of orthonormal basis.
* In the central direction $T=\operatorname{diag}(1/3,1/3,1/3,-1/2,-1/2)$,
  $K=(2k_3+3k_2)/5$. A central displacement $u$ gives
  $a\exp(iu/3),b\exp(-iu/2)$, so the derivative of the
  [central force reading](../../unison_loom/BALANCE.md)
  $(2\Im a-3\Im b)/5$ is exactly $K$.

The last statement is local in angle. A finite change uses
the two exponential factors. Only the original trace reports
are measurements. The [independent numerical check](test_sector.py)
uses the first recorded settings and gains at L2-826093 to
evaluate second differences at label 2 by matrix exponentials.

### Restriction on a scalar stiffness

Suppose $k(T)=k$ for all twelve directions and their linear
combinations. Polarize $\operatorname{tr}((H-kI)T^2)=0$
between the central generator above and an arbitrary traceless
Hermitian matrix in one block. The central generator is a
nonzero scalar on that block. Thus its block of $H$ is
orthogonal to every traceless Hermitian matrix and must be
scalar. Apply this on both blocks, then test one generator in
each block to fix both scalars to $k$. Conversely $H=kI$ gives
exactly the proposed response.

In that case every eigenvalue of $W$ is $e^{i\theta}$ or
$e^{-i\theta}$ with $0\le\theta\le\pi$ and $\cos\theta=k$.
The [link rule](../../unison_loom/connection.py) preserves
determinant one. The difference in multiplicities has absolute
value 1, 3 or 5, and its product with $\theta$ must be a
multiple of $2\pi$. This leaves only

$$
 k\in\{1,\ -1/2,\ (\sqrt5-1)/4,\ -(\sqrt5+1)/4\}.
$$

A weaker necessary condition $\Delta=k_3-k_2=0$ already has
a direct statistical test. Its failure also excludes the
stronger hypothesis. Its success alone would leave the
unmeasured directions open.

## 2a · Observed coefficients

These are means weighted by the number of actual ring reports.
Errors shown are one conditional standard deviation of the
meter average. The two pooled rows beginning at label 2
include the four later windows below. Label 1 uses the initial
port preparation and is a separate diagnostic.

| Level | Labels | Reports | $k_3$ | $k_2$ | $K$ | $\Delta$ |
|---|---|---:|---:|---:|---:|---:|
| L2 | 1 | 28,512 | 0.5389 | 0.2248 | 0.3504 ± 0.0034 | 0.3142 ± 0.0062 |
| L2 | 2 onward | 2,981,286 | 0.4742 | 0.4461 | 0.4573 ± 0.0003 | 0.0281 ± 0.0006 |
| L2 | 2–8 | 199,584 | 0.6958 | 0.5181 | 0.5892 ± 0.0013 | 0.1777 ± 0.0023 |
| L2 | 9–24 | 446,310 | 0.6303 | 0.4650 | 0.5312 ± 0.0009 | 0.1653 ± 0.0016 |
| L2 | 25–64 | 828,306 | 0.5324 | 0.4486 | 0.4821 ± 0.0006 | 0.0839 ± 0.0011 |
| L2 | 65 onward | 1,507,086 | 0.3665 | 0.4296 | 0.4043 ± 0.0005 | −0.0630 ± 0.0008 |
| L3 | 1 | 2,568 | 0.5500 | 0.2385 | 0.3631 ± 0.0112 | 0.3115 ± 0.0205 |
| L3 | 2 onward | 613,110 | 0.3961 | 0.4112 | 0.4052 ± 0.0007 | −0.0152 ± 0.0013 |
| L3 | 2–8 | 17,976 | 0.6917 | 0.5088 | 0.5819 ± 0.0042 | 0.1829 ± 0.0078 |
| L3 | 9–24 | 41,088 | 0.6338 | 0.4635 | 0.5316 ± 0.0028 | 0.1704 ± 0.0051 |
| L3 | 25–64 | 102,720 | 0.5314 | 0.4494 | 0.4822 ± 0.0018 | 0.0820 ± 0.0032 |
| L3 | 65 onward | 451,326 | 0.3318 | 0.3939 | 0.3691 ± 0.0008 | −0.0621 ± 0.0015 |

**The sign change is visible within individual histories.**
At labels 2–8 and 65 onward, three L3 and 26 of the 92 L2
histories reaching the later window resolve a change from
positive to negative mean $\Delta$. On each of these histories
the mean $K$ is positive in both windows. This excludes a single
common scalar times two fixed gains for those two block averages.
Indeed that would force $\Delta/K$ to be constant wherever
the averaged $K$ is nonzero. L3-2804 gives a late difference
of $0.0008\pm0.0059$, inconclusive for a sign change.

A separate test of negative $K$ uses odd labels with both
neighbouring even reports at the same corner. Keep the middle
report if the two neighbouring $K$ estimates sum to less
than zero. Conditional on all noiseless signals and the even
readings the selected odd errors remain independent. From
label 2 onward this gives $0.2868\pm0.0012$ over 233,142 L2
reports and $0.2485\pm0.0024$ over 57,396 L3 reports.
No individual history resolves a negative selected mean.
This filter leaves negative responses on particular rings open.

### Uncertainty and joint test

The ordered mean estimates are $(k_3,k_2,K,\Delta)$. For
$n$ reports their noise covariance is $3MM^\top/n$, with

$$
 M=\begin{pmatrix}
 1/3&0\\0&1/2\\2/15&3/10\\1/3&-1/2
 \end{pmatrix}.
$$

On the actual reports the reader also subtracts
$(1-1/n)\operatorname{diag}(1/3,3/4)$ from the empirical
covariance of the first two quantities with divisor $n$.
From label 2 onward that gives estimated variances and covariance
$(V_3,C_{32},V_2)$ of $(0.0720,0.0278,0.1114)$ at L2 and
$(0.0733,0.0242,0.1178)$ at L3. These describe heterogeneity
within this sample. The conditional noise covariance controls
the tests.

For this exploratory family use a per-tail allowance
$\alpha=0.01/(200\cdot6\cdot16)$, covering the histories and
pools, six windows and up to sixteen comparisons per window.
Use the Gaussian threshold 4.8836 standard errors for each
side of a mean. Put $x=\log(1/\alpha)\approx14.46784$ and
$v=13/12$. With measured differences $D_i$, set
$Q=\sum_i D_i^2/v$. Conditional on the settings this has a
noncentral chi-squared law with $n$ degrees of freedom and
$\lambda=\sum_i\Delta_i^2/v$. Under pointwise equality,
$\lambda=0$. For $Q>n$ a Chernoff bound on the upper tail
is $\exp[-(Q-n-n\log(Q/n))/2]$. Reject if the negative log
of this bound exceeds $x$.

| History from label 2 | Reports | Negative log bound | Lower bound on root mean square $\Delta$ |
|---|---:|---:|---:|
| L3-1804 | 202,230 | 982.71 | 0.3707 |
| L3-2804 | 71,262 | 201.62 | 0.2927 |
| L3-3804 | 165,636 | 646.13 | 0.3441 |
| L3-41004 | 173,982 | 642.59 | 0.3393 |

The last column rounds down. For $0<t<1/2$ the log moment
generating function of $Q-n-\lambda$ is bounded by
$(n+2\lambda)t^2/(1-2t)$, using the Gaussian square integral
and $-\log(1-u)-u\le u^2/(2(1-u))$. Hence except with
probability $e^{-x}$,

$$
 Q\le n+\lambda+2\sqrt{(n+2\lambda)x}+2x .
$$

Invert this increasing function for a lower limit on $\lambda$,
then take $\sqrt{v\lambda/n}$. The [tests](test_sector.py)
check the pooled bounds with the noncentral distribution.

**Blank.** Take the mean of the opening readings on the first
$n_{\rm corners}$ edges at each label. After label 1 subtract
the preceding closing and divide by $\sqrt2$. The signals cancel,
leaving independent errors of variance three at all labels.
The opening differences driving transfer and initialization are
independent of these errors. No blank rejects its corresponding
zero-signal chi-squared test.

## 2b · Limit on a geometric interpretation

These measurements distinguish local second variations of the
specified loop cost. A common physical propagation cone requires
an independently calibrated kinetic term, transported modes,
clock and range. At finite angles the noncentral drift can
mix responses. A medium on a fixed geometry can also give
unequal magnetic readings. This comparison settles neither
a difference of physical speeds nor a shared continuum metric.
The longer histories contribute more to later bins. Their
changing averages have no direct interpretation as cosmic
expansion.

## Reproduction

Use the [three pinned paths](../outside_survey/REPLAY.md).
The first command replaces the derived report. The tests
use the checkout alone.

~~~sh
python -m model.candidate_laws.unison_spindle.optical_response.sector "$DATA" "$RUN" "$L3"
python -m pytest -q model/candidate_laws/unison_spindle/optical_response/test_sector.py
~~~
