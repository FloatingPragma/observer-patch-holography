# How fast did the travelling hand advance?

**2a · 2b.** On the [1,024 guided returns](README.md), the answer
depends on how we calibrate the hand while it waits at B. Uniform
motion at half light speed on each moving write fails the clock test
when the stationary hand has the reference rate. The signs can
accommodate the same moving rate if the hand advances faster at B.
This leaves the distance unresolved.

[Plan](RATES_PLAN.md) · [Calculation](rates.py) · [Bounds](rates.json) ·
[Direct checks](test_rates.py) · [Replay](REPLAY.md)

## What the detector at A constrains

Each sign is the actual final hand reading at A. Use the recorded
appointments and transfers through release, the opening differences,
the calibrated pulse, link and detector operations, and the reference
interval $\pi/(6\log 3)$ per active origin write. Fit one common pair
of **free turn multipliers** across the 128 prepared L1 settlements.

* $s$ acts once on each of the four writes carrying the hand across a
  seam along A, M, B, M, A.
* $h$ acts on each complete stationary write at B, from one to five
  per trip. Keep all other free turns at one, including the waits at M.

These parameters affect the conditional sign calculation only. The
preparation supplies the possible moves. There is no intervening hand
reading during the hold at B.

| Comparison | Outer range of $s$ | Outer range of $h$ | Conditional upper bound on A to B distance |
|---|---|---|---:|
| Both rates free in $[0,2]^2$ | [0.837890625, 1.095703125] | [0.8701171875, 1.2255859375] | 1.09168 |
| Stationary rate fixed | [0.943359375, 1.0576171875] | 1 | 0.66355 |

Each interval encloses a coordinate projection. A point inside the
rectangle can still fail. For example, $s=\sqrt{3}/2$ gives log score
26.523 at $h=1$ and 3.235 at $h=1.15$. The latter is a descriptive
[sensitivity check](REPLAY.md) chosen after inspecting the results.
Deleting the free turn during movement gives 236.949 at $h=1$.
Deleting it during all stationary B writes gives 189.052 at $s=1$.

## How the continuous bounds work

For the observed sign of trial $i$ let $p_i(s,h)$ denote its
conditional probability, taking the complement of the positive
probability for a negative sign. With $\epsilon=10^{-7}$ the score is

$$
L(s,h) = \sum_i \log (p_i(1,1)-\epsilon)
         -\sum_i \log (p_i(s,h)+\epsilon).
$$

Keep every pair with $L\le\log(100)=4.60517\ldots$. Under a given
pair, with fixed settings and independent conditional detector draws,
the unpadded likelihood ratio to that pair has expectation at most
one. The padding acts against exclusion. For a fixed reference and
family, Markov's inequality therefore bounds the chance of excluding
the generating pair by 0.01, assuming the numerical allowances hold.
This is a follow-up on previously inspected signs. The fixed-$h$
comparison is a restriction of the same model on the same evidence.

**Finite amplitude.** Write $W=\pi/6$ and
$R=(3+\sqrt5)/2$. The [free generator](../../unison_spindle/law.py)
has eigenvalues 0 and 1 on the triplet, and $R$ on the doublet.
All intervening measured gates preserve these two blocks. For $m$
complete stationary writes at B, the complex detector amplitude is

$$
A_i(s,h)=
\sum_{a=0}^4\sum_{b=0}^m c_{iab}\exp[-iW(as+bh)]
+d_i\exp[-iWR(4s+mh)].
$$

Starting from the calibrated reset, split the triplet into the
fixed axis and its orthogonal plane at each variable turn. Only the
plane increments the corresponding exponent. The doublet acquires
a common phase. All fixed operations are absorbed into the coefficients
in their actual order. Squaring the absolute amplitude gives the
positive probability. At $(1,1)$ and $(1,0)$ this reproduces the
[previous forecasts](results.json) within $1.34\times10^{-15}$.

**Enclosing a box.** Let $x$ be its centre and $r$ its half-width.
For a displacement $\|\delta\|_\infty\le r$, interpolate from $x$ to
$x+\delta$. Subtract $R/2$ times the identity from the generator at
each variable turn. This changes only the overall phase. Each such
factor now has derivative norm at most $WRr/2$ and second derivative
norm at most its square. By the product rule and unitarity the
amplitude derivatives are bounded by $K_i r$ and $K_i^2 r^2$, with
$K_i=(4+m_i)WR/2$. Differentiating the squared modulus gives a
second derivative bounded by $4K_i^2r^2$. Either sign therefore obeys

$$
p_i(x+\delta)\le p_i(x)+\nabla p_i(x)\cdot\delta+2K_i^2r^2.
$$

Set $q_i=p_i(x)+\epsilon$ and
$a_i=\max(q_i,\min(0.06,2r))$. Concavity gives
$\log z\le\log a_i+(z-a_i)/a_i$ for positive $z$. Summing the
linear terms before bounding them gives this upper bound on the
denominator log likelihood throughout the box

$$
\sum_i\left(\log a_i+\frac{q_i-a_i+2K_i^2r^2}{a_i}\right)
+ r\left\|\sum_i\frac{\nabla p_i(x)}{a_i}\right\|_1 .
$$

Subtract this bound and a further $10^{-7}$ guard from the fixed
numerator log likelihood. Discard boxes whose lower score exceeds
the threshold. A box fully inside the coordinate envelope already
witnessed by retained centres cannot enlarge it. Bisect the other
boxes in each free direction through depth 11, then include the full
remaining boxes. The final half-width is $2^{-11}$. On the line
$h=1$ retaining the unused derivative in the bound is conservative.
No assumption of a single peak enters the enclosure.

The [tests](test_rates.py) compare direct matrix products and
derivatives on the first and last settlement, check the fixed-$h$
scores on all releases and exercise the enclosure on exact synthetic
examples with shifted peaks and aliases. The analytic bound assumes
exact arithmetic. Floating-point checks support the allowance but
leave a formal roundoff proof open.

## How far could that clock have moved?

Suppose A and B are stationary in one flat inertial chart. Use units
with light speed one and assign one unit of chart time to each
moving write. Suppose the same travelling witness accumulates $s$
units of proper time on each such write and moves only during these
four writes. In a unit interval with endpoint displacement $x$ the
inertial path maximizes proper time, so $s\le\sqrt{1-\|x\|^2}$.
This interpretation requires $s\le1$. By the triangle inequality
each two-step leg permits separation at most
$2\sqrt{1-s_{\min}^2}$, in light travel units per reference write.
At uniform speed $v$ the relation $s=\sqrt{1-v^2}$ gives
$s=\sqrt3/2$ at $v=1/2$.
The bound uses no chosen number of spatial dimensions. The first
row of the table allows $h$ as an independent calibration at B.
An ideal proper clock at rest there in this chart would have $h=1$.

Let $d,r,b,u$ denote the local departure from A, arrival at B,
departure from B and return to A. With equal reference units the
[recorded difference](results.json) is

$$
D=(u-d)-(b-r)=(r-d)+(u-b).
$$

The B label difference includes one endpoint increment, so the
number of full stationary turns is $m=b-r-1$. The post-return
release overhead is excluded. The apparatus sets $D$ by two
intermediate waiting draws. The 1,024 trips give 241, 240, 334,
142 and 67 occurrences of $D=2,3,4,5,6$ respectively.

Identifying that difference with twice the light range would
require separation $D/2$. With $h=1$ even the minimum of 1 exceeds
0.66355. With $h$ free the movement bound still excludes $D\ge3$
on 783 trips. The remaining 241 pass this necessary inequality
only. The comparison challenges the simultaneous clock, motion and
light-time assumptions. No measurement here separates travel from
service waits, synchronizes the stations or detects gravity.
The [unguided follow-up](../passage/RATE.md) uses new starts and
varies the electrical calibration instead of a prepared remote hold.
