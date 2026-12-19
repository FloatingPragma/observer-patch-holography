# What a transfer predicts for a separate moving probe

**1 · 2a · 2b. Conditional predictions.** The [Thread law](../law.py)
predicts a preference for a first step toward a signed transfer, averaged
over specified detector errors. The preference has the **same sign**
for a double and a vacancy, and for either transfer direction. The
calculation uses the [appointment rule](../../unison_shuttle/law.py).
It needs no spacetime or gravitational force.

## Preparation and readings

On the L1 ring $0,4,8,12,16$ take the comparison 0–4 first at both
ends on write 1. Set their loads to $(1-s,1+s)$ for $s=-1,0,1$.
Both end as singles. The gain at 0 is $s$. Require this to be the
only possible nonzero gain on the sphere on 1 and no gains on 2.
Hold load $1+q$ at 12, $q=\pm1$, with singles at its three neighbours.
The [plan](PLAN.md) holds the compensating $1-q$ at 79 through
write 3. On write 3 allow fresh independent fair comparisons
at 12. Require each incoming neighbour to remain single until 12's first
transfer or its last comparison. Holding other defects away suffices.

Home 12 uses its outward closing readings on 2, reversing the stored
sign when it is the higher endpoint. The next write records the first
transfer to 8, 16 or 15, or none. Define **inward** by the first two
destinations. Each is one adjacency closer to the pair 0–4. This tests
a first departure, irrespective of later moves. These are local
active labels, separated by $\pi/(6\log 3)$ on each modular reference.
No elapsed time between different homes is assumed.

## Source cost and field response

Start with $E=0$. The [field update](../../unison_loom/connection.py)
uses gain $J$ at the lower home and loop gradient $G$ to set
$E'=E+JY-G/3$, then $U'=U\exp(E'/3)$ on each link. The closing
reading is $\operatorname{Im}\operatorname{tr}_3 E'$ plus detector error.
For each fixed probe preparation match the initial rotations and
closing errors across the three source arms. On 0–4 the closing
$C_1(s)=C_1(0)+s$ exactly in real arithmetic. The first block's
imaginary trace of $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$
is one. The [central kinetic term](../../unison_loom/ACTION.md)
has the following measurable contrast, even with a common additive
detector error,

$$
 \frac{C_1(+1)^2+C_1(-1)^2-2C_1(0)^2}{24}=\frac1{12}.
$$

This cancels the cross term in the energy $C_1^2/12$. It does not
equate a single noisy square to energy or assign rest mass to the pair.

For the identity first rotations let
$u=(12/25)(\sin(1/9)+\sin(1/6))=0.1328538\ldots$,
$v=5u/6$. The update
leaves the single factor $\exp(sY/3)$ on 0–4 after write 1.
On write 2 a ring of length $m$ traversing that factor forward
contributes $-12s(\sin(1/9)+\sin(1/6))/(5m)$ in its direction of travel.
This follows by taking the triplet imaginary trace after subtracting
one fifth of the full trace, with step $1/3$ and weight $6/m$.
Reverse either orientation to reverse the sign. Ring 0 is the pentagon.
The other ring through 0–4 is the hexagon $0,3,2,5,7,4$.
Thus the predicted outward shifts relative to $s=0$ on close 2 are

| Home | Outlets in order | Shift |
|---|---|---|
| 0 | 4, 16, 3 | $s(1-u-v,u,v)$ |
| 4 | 0, 8, 7 | $-s(1-u-v,u,v)$ |
| 12 | 8, 16, 15 | $s(u,-u,0)$ |

Identity is a reference for bounds. Actual preparation uses nonzero
first offer angles $|z_e|<\delta=10^{-6}$. Each initial rotation has
eigenphases in $\{0,\pm z_e\}$, so it is within $\delta$ of identity
in operator norm. For a link error at most
$b$, telescope the unitary factors of each cyclically based ring.
Each product changes by at most $mb$. Two rings of weight $6/m$,
anti-Hermitian projection and trace removal give gradient error at
most $24b$. Thus electric error after 1 is at most $8\delta$.
The link error is at most $\delta+8\delta/3$ by integrating the
difference of unitary exponentials. The next electric error is at
most $8\delta+8(11\delta/3)$. Triplet trace therefore costs at most
**$112\delta$ per arm** on the closing mean, twice that on a difference.

## First move

The scores are $q C_{2,j}-1/2$. In descending score order the
[first-move probabilities](../first_move/README.md) are
$(4,2,1)/8$, with $1/8$ for staying. Each successive fair offer
can pass the deviation if the earlier ones kept it. Uniform enumeration
of all eight independent winner patterns gives these same weights.

Give the three outward closing errors at 12 equal weight across the
six permutations of $(-a,0,a)$, with coordinate tolerances $0.002$.

* For $a=0.03$, quiet readings follow the error ranks. Each outlet
  appears twice at each rank. The inward probability is $7/12$.
  In both active arms $u>2(0.03+0.002+112\delta)$ places 15
  in the middle. The inward probability becomes $5/8$, a gain
  of **$1/24$ for each probe sign and each source sign**.
  The preferred ring outlet is 8 for $qs>0$ and 16 for $qs<0$.
* For $a=0.6$, the minimum spacing exceeds
  $2(u+0.002+112\delta)$. Every rank is unchanged and the predicted
  inward gain is zero. The source cost is identical.

## Fresh Gaussian closing errors

For independent $N(0,3)$ closing errors and identity first rotations
put $x=u/\sqrt6$. Let $\Phi_2$ be the standard bivariate Gaussian CDF.
The differences 8 minus 15 and 15 minus 16 have correlation $-1/2$.
The middle probability for 15 is therefore

$$
 p(x)=\Phi_2(x,x;-1/2)+\Phi_2(-x,-x;-1/2).
$$

The extreme ranks are equiprobable by negating all readings and
exchanging 8 and 16. For either sign of $q$ the inward probability
is $(9+p(x))/16$. With $p(0)=1/3$ and standard normal density and CDF
$\phi,\Phi$, differentiation gives
$p'(x)=2\phi(x)[2\Phi(\sqrt3x)-1]$. Bounding both densities below
by their endpoint values on the integration intervals gives

$$
 \frac{p(x)-p(0)}{16}
 \ge \frac{\sqrt3 x^2 e^{-2x^2}}{16\pi}>0.000100 .
$$

For the finite first-angle band the three-dimensional Gaussian
mean changes by at most $112\delta$ in noise-standardized norm.
Two equal-covariance Gaussians with such separation have total variation
at most $2\Phi(56\delta)-1\le56\delta$ by projection onto their
mean difference. The conditional inward probability ranges from
$3/8$ to $3/4$. Thus the two-arm change in the prediction is at most
$2(3/8)56\delta=42\delta$. The expected inward gain remains
**greater than $0.000058$**, conditional on the specified preparation
before drawing these errors. This is a small expectation. A single
realization can move the other way. The calculation supplies neither
a calibrated distance nor universal free fall.
