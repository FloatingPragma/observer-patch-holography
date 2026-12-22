# A conditional ruler from one delivered history

[Plan](PLAN.md) · [Reader](range_fit.py) · [Third report](third.py)
· [Numerical bounds](range.json) · [Checks](test_echo.py)

The earlier [ensemble ruler](../OPTICAL.md) combines seven starts.
Here observer 13 uses the delivered opening, the first two sets of
contact words and the second and third loop measurements of one start.
All twenty receivers agree on these reports. They are identical across
the echo and clock controls and are counted **once**. The third loop
report uses links driven only by writes 1 and 2. The third offer changes
a hand rotation but does not feed that report.

## Two predictions from the same current

Take the initial links $U_0$ from the calibrated opening contrasts.
For each edge read the lower endpoint's signed load gain $J_k$ using
its actual partner order on write $k+1$. Write $B_k$ for the loop
gradient at $U_k$, $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$,
$p$ for kick times drift and $\theta$ for drift divided by six.
The two predictions are the real and imaginary parts of the two block
traces around each corner at $U_1$ and $U_2$, where

$$
\begin{aligned}
U_1 &= U_0 e^{-pB_0} e^{6\theta J_0Y},\\
U_2 &= U_1 e^{-p(B_0+B_1)} e^{6\theta(J_0+J_1)Y}.
\end{aligned}
$$

These are decoder hypotheses on the same recorded gains. The second
gradient is recomputed at each trial parameter pair. The central factors
commute with both blocks. At the stated law $p=1/9,\theta=1/18$.
The two residual sums in units of the supplied variance three are
55.30 and 54.97 for 48 real components each.

Use $0\le p\le2$ and a full turn in $\theta$. For each fixed alternative
compare the log likelihood of the fixed reference to that alternative
after the second report, then cumulatively after both. A point is
excluded if either log ratio exceeds $\log 100$. A whole parameter cell
is discarded only if a lower bound on one of the two ratios exceeds
this threshold throughout the cell. The two looks use the same
alternative. They are correlated. This is an exploratory likelihood
screen on a selected history. No coverage, odds for a physical model
or unique parameter identification are claimed.

| Reports used | Conservative upper product | Lower $R/P$ under the action identification |
|---|---:|---:|
| Second | 0.460649 | 0.99868 |
| Second and third, sequential | 0.365741 | 1.12079 |

For the second column we round up and for the lower bound we round down.
The [isotropic action identification](../../unison_spindle/SPACING.md)
assigns an area to 20 homes. Equate it to $4\pi R^2$ and measure lengths
in light travel per scale period $P$. Then

$$
(R/P)^2=\frac{3\sqrt3\,20}{16\pi}\frac{2}{9p}.
$$

This step assumes one common action normalization, an isotropic
discretization and the correspondence between field and optical units.
The round mapping of individual patches is a further choice. The
interval is insufficient to infer the distance to any particular source.

## Numerical control between grid points

Use 2,592 product intervals and 1,536 periodic angle intervals. For the
first look the [trace family](../../unison_spindle/spacing.py) provides
pure second derivative bounds. The direct phase sum and the Fourier
profile agree to $10^{-10}$. The third calculation only needs to refine
a possible upper edge. We leave cells below $440/1296$ at their
first-look bounds. We evaluate the third report also in a buffer out
to a first-look floor of $\log 150$ above that product. The largest
included product endpoint is $p_* = 610/1296$. The exclusion threshold
remains $\log 100$ at both looks.

Here is a bound for the third report. Use Frobenius norm for matrices
and Euclidean norm for the four channels of a corner. Let $C$ be the
unsigned corner by edge incidence. All vector squares and absolute
values below are componentwise. For differentiation in $p$ or $\theta$,
respectively, the first link has derivative bounds $a,a^2$, with

$$
 a=\|B_0\|_F \quad\text{or}\quad a=\sqrt{30}\,|J_0|.
$$

For unitary products the first bounds add and the second bounds add
with the pairwise cross terms. Every contribution to $B_1$ is a cyclic
five-factor product or its reversed signed counterpart, weighted by
$6/5$. Projection onto the traceless anti-Hermitian subspace contracts
this norm. Thus $B_1$ has first and second derivative bounds

$$
 b=\tfrac65 C^T C a,\qquad b_2=\tfrac65 C^T(Ca)^2.
$$

Let $g=\|B_0\|_F+(12/5)\sqrt5$ in the product direction and
$g=\sqrt{30}|J_0+J_1|$ in the angle direction. These bound the explicit
first derivative of the second exponent with $B_1$ fixed. Differentiating
a skew-Hermitian exponential under its integral gives derivative bounds
$\|X'\|_F$ and $\|X'\|_F^2+\|X''\|_F$. For the final corner products use

$$
 v=C(a+g+p_* b),\qquad
 w=v^2+C(p_* b_2+2\,\mathbf 1_{p}\, b),
$$

where the indicator selects the product derivative. The block trace map
has norm at most $\sqrt3$, and the channel vector has norm at most
$\sqrt{13}$. For observed four-vectors $y_j$ the log likelihood has
pure second derivative bounded by

$$
 \sum_j\big(3v_j^2+(\|y_j\|+\sqrt{13})\sqrt3\,w_j\big)/3 .
$$

Bilinear interpolation cannot go below the smallest corner. Subtract
$(M_p\Delta p^2+M_\theta\Delta\theta^2)/8$ plus $10^{-5}$ per report
from the corner minimum. The two allowances are 0.001410 and 0.404532.
Subdividing 598 borderline rectangles four ways in angle lowers the
second allowance there to 0.087467. The coarse calculation already
excluded the flat spherical-patch comparison. The refinement also
resolves the much closer projection comparison. These are analytic
interpolation bounds with floating-point evaluations and a numerical
margin. They are not machine-verified interval arithmetic.

## An additional check on the same clock

In the extended zero-pulse control use the recorded first four currents
and the zero-current hold to predict writes 5–64 at the reference.
The 2,880 later real loop readings give $\chi^2=2882.96$ (upper tail
0.481 with the stated noise) versus 3836.13 for a prediction frozen
at the first held mean. This retrospective [control](clock.json)
checks evolving loop predictions even while the load stays fixed.
The same continuation noise is reused in the other clock controls.
No extra weight from those copies enters this comparison or the ruler.
