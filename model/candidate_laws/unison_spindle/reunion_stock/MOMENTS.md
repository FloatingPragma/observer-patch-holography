# Which entropy changes do the field channels miss?

**2b · At write two the measured settings admit a two-sided
change of preparation that leaves both mean and covariance
fixed and changes transaction entropy.** A fixed-volume area
computed only from those moments cannot satisfy stationarity
for this entropy and all these changes. The statement applies
to the preparations, region and calibrated projections below.

[Design](PLAN.md) · [Cut calculation](response.py) ·
[Selected transfers](response.json) · [Interval calculation](interval.py) ·
[Bounds](interval.json) · [Finite implications](Response.lean)

## 1 · A family inside each measured preparation

Use visits on writes 2 and 3 in the [two-visit comparison](MOTION.md).
Work with one sphere at a time. Keep the actual first settings
and earlier transactions. Redact the selected intermediate
locations and their copies from the transaction history.
Condition on everything else in that transaction register.
Fix the outcomes at the second visits. All selected choices
rejoin and leave the same active stop. Represent the remaining
possible entire transactions by $X_i=1$ for a discrepancy
at the lower address and zero at the higher one. The conditional
reference is a product with

$$
 p_i=\frac{4^{g_i}}{1+4^{g_i}},\quad v_i=p_i(1-p_i),\quad
 s_i=\log((1-p_i)/p_i)=-g_i\log4 .
$$

The [completion count](../conditional_entropy/INCIDENCE.md)
saturates the finite stock for this register. At reference the
derivative of entropy along **any** probability change with
marginal derivatives $r_i$ is $s^\top r$. Differentiating the
joint entropy against the product log likelihood proves this
even if the derivative creates correlations. The derivative
of the mean log completion count is its negative. The relevant
quantity is the entropy of transaction records after the
specified redaction. Keeping all analogue data or treating
only some transactions as the inside gives another entropy.

## 2a · Two observable channels

Use the [angular projection](../../unison_loom/relativity.py)
of the paired electric reading after write 2 and the magnetic
loop reading at opening 3. Average the closing and next opening
mean on each edge. Read $(2\,\Im\mathrm{tr}_3-3\,\Im
\mathrm{tr}_2)/5$ on each loop. Use electric vectors $P$ and
oriented corner vectors $V$ in degrees one and two. Both
receivers can form these 8 + 8 numbers from the deliveries.
The supplied normalization, alignment and clock are held
fixed. No field or point of a three-dimensional ball enters
the simulator.

For the electric channel a change of $X_i$ from zero to one
adds $q_i P_{e_i}$ to the conditional mean, since the changed
gain of the lower home is $q_i$. At the same cut the transfer
is central on both blocks of the [link rule](../../unison_loom/connection.py).
The gradient uses the earlier links and the central impulse
commutes with the other terms. Thus the two complex loop
traces at the next opening rotate by
$\exp(i\theta/3),\exp(-i\theta/2)$, respectively, where
$\theta=q_i C_{e_i j}/3$ for edge incidence in the report's
loop frame. Take the difference between these two predictions
for the magnetic channel, then project. Use only choices
touching disjoint rings for this joint test. Their responses
add exactly. Hold all other choices fixed.

Let $D$ have one row $d_i$ per choice, holding these increments.
The conditional readout has the form

$$
 Y=y_0+D^\top X+\epsilon .
$$

The noise is independent Gaussian at the specified precision.
The electric covariance is $1.5P^\top P$, the loop covariance
is $(39/25)V^\top V$ and the cross term is zero. Location
choices use opening **differences** whose errors are independent
of the means. The choice of candidate edges uses opening loads,
appointment order and edge index. The rejoining comparison also
uses the later transactions. Hand answers and the independent
meter errors play no part in that selection.

The [first regular radial wave](../regular_ball/WAVE.md) uses
only the eight projected transfer components for the change of
its two canonical variables at this cut. Earlier data and the
nonlinear correction at opening 2 are fixed. They are functions
of the first settings and earlier transfers. Thus the electric
test also applies to the mean and covariance of that wave on
this cut. Adding the actual following loop probes information
beyond those data.

## Build a variation using only disclosed settings

For each choice read $f_i$ as the sign of the [one-sided
setting](MOTION.md#2a--location-in-the-transaction-record) $z_i$.
The signed contrast and $z_i$ have correlation $1/\sqrt3$.
By angular measure of the two half planes of an isotropic
normal pair,

$$
 \mathbb E(f_i\mid X_i)=c(2X_i-1),\qquad
 c=\frac2\pi\arcsin(1/\sqrt3).
$$

The common electric mean cancels. Conditional on $X$, the
one-sided comparison errors are independent across the selected
edges. Any additional acceptance of a transaction under the
rejoining rule depends on signs at other contacts. These facts
require withholding the first closing separately, the second
opening average on that edge and the later reports that can
disclose the choice. The two-channel meter uses the second
**closing** and third opening.

Set $W_i=(f_i-c(2p_i-1))/(2cv_i)$. Its conditional expectation
is $L_i=(X_i-p_i)/v_i$. For a real vector $r$ and symmetric
array $T$ retain reports according to

$$
 U\le \tfrac12\left[1+t\left(\sum_i r_i W_i+
                       \sum_{i<j}T_{ij}W_iW_j\right)\right].
$$

One can take $U=2\Phi(|l-h|/\sqrt{12})-1$ from a third-write
opening, where $l,h$ are the two reports. That magnitude is
uniform after transformation, independent of the sign and the
opening average. Use an unselected edge. No additional random
source or changed repair is needed. The expression has mean
one half. See the recorded [intervals](interval.json) for a
symmetric admissible radius, found by bounding the two possible
values of each $W_i$ separately. Conditioning on retention
therefore multiplies the probability of word $X$ by exactly
$1+t H(X)$ with

$$
 H=\sum_i r_i L_i+\sum_{i<j}T_{ij}L_iL_j .
$$

This defines subensembles of the specified law. It does not
supply many measured answers at the same settings. Whether
these measurement-defined preparations are the perturbations
of a physical ball is a hypothesis. No variance of the apparatus
is tuned in this construction.

## Keep the first and second moments fixed

The probability change above gives marginal derivatives $r_i$
and off-diagonal covariance derivatives $T_{ij}$. The diagonal
must be $T_{ii}=(1-2p_i)r_i$. Let $Q$ be the orthogonal
projector on the null space of $D^\top$. When $Qs\ne0$ and
every $Q_{ii}>0$, choose

$$
 r=Qs/\|Qs\|_1,\qquad
 B_{ii}=(1-2p_i)r_i/Q_{ii},\qquad T=(BQ+QB)/2
$$

with $B$ diagonal. This gives the required diagonal and

$$
 D^\top r=0,\qquad D^\top T D=0,\qquad
 s^\top r=\|Qs\|_2^2/\|Qs\|_1>0 .
$$

[Lean](Response.lean) checks the matrix cancellation and the
[stationarity residual](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L105).
Because the word weights are affine in $t$, both raw moments
are constant throughout the allowed interval. The mean and
covariance are thus constant **exactly**, including the noise.
Only changing individual odds is needed to hide the response
from the mean. The pair changes are used for the covariance.

| History | Inputs used | Choices | Entropy slope in nats | Admissible half-width at least |
|---|---|---:|---:|---:|
| L2-826093 | 8 electric | 14 | 0.55908 | 0.03111 |
| L3-1804 | 8 electric and 8 loop | 25 | 0.65044 | 0.01263 |
| L3-2804 | 8 electric and 8 loop | 35 | 1.11559 | 0.00851 |
| L3-3804 | 8 electric and 8 loop | 27 | 1.03531 | 0.01284 |
| L3-41004 | 8 electric and 8 loop | 35 | 1.09263 | 0.01002 |

The normalization is $\sum_i|r_i|=1$. The table gives local
slopes. Finite endpoint differences include higher orders. The
included L2 example was selected for its large simultaneous
set. Its 12 disjoint choices do not furnish this construction
for 16 measured components. Adding degree three to **both**
channels gives 30 components. L3-2804 and L3-41004 still
supply positive slopes of 0.75710 and 0.69372. The other two
histories have too few choices for that check.

**Checks.** [The first reader](response.py) computes the responses
from actual opening differences and transactions. It verifies a
simultaneous reversal in the conditional means by direct matrix
products. [The second](interval.py) uses a separate cyclic product,
analytic projectors and interval matrix exponentials. With the
[finite projection](calibration.json) held fixed it encloses the
determinant of $D^\top D$ above zero and all $Q_{ii}$ above zero.
[Full enclosures](interval.json) include a separate experiment
labelled `paired` in which the recorded noisy complex traces are
rotated back to their zero-choice frame, held fixed there and
then transformed forward. Rotationally invariant errors allow
that conditional experiment. Its slopes differ from the ones
using conditional means. The main table uses the latter.

## What follows for gravity

Take the transaction entropy above as the changing bulk entropy
of the proposed ball. If its volume and area depend only on
those first two moments and other fixed data, the whole path
preserves both. This includes the mean of any fixed quadratic
area or volume of those fields. The balance residual is the
full entropy slope in the table at every constant area price.
Consequently the [fixed-volume theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360)
cannot close with this identification of the inside, boundary
and preparation family. Physical volume was never measured by
equating two numbers of writes. A response in other channels,
a broader regional entropy, an interior driven by additional
data, or an independently justified restriction on the admitted
changes could give different readings.
