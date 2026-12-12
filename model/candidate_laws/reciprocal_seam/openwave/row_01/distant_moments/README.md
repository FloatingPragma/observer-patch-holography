# What can one distant pair infer without sorting the openings?

On fresh copies of the small sphere, **observers 52 and 56 need just
two appointments to distinguish halves, quarters and wholes** for
independent, identical, fair two-way splits. They can drop those
distribution assumptions by using 16 appointments. Each copy is read
once. Nobody has to book a delivery, reverse a repair, select a product
or look up the charge of a weak stock to decode the result.

[Design and pilot](DESIGN.md) · [Readings](receipt.json) ·
[Replay](read.py) · [Controls](test_read.py) · [Lean implications](Moments.lean)

## Record and clock

Use the complete Level 1 preparation at seed 2026120113, release
20261203-electric-seams-v1. Its manifest SHA-256 is
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The [pinned archive](../../../runs/README.md) fixes the 105 enrolled
contacts and the ordinary openings at 1–3, 10–11 and 25–66.
All three former vacancies received a zero transfer in the **one
archived shot**. It supplies neither frequencies nor distant samples.

The receipt computes a follow-up on the same loads. Keep all 64
products of the four fine terms at each contact. The other primary
contacts leave the links alone. Use the [registered field chart and
round convention](../../../SPEC.md#declared-construction) after the
primary comparisons. Observers 52 and 56 count their own comparisons
from that handover and read their shared seam with opposite signs.
Use the orientation from 52 to 56. The test prescribes the handover
and c3 schedule. A service rank measures order only. No absolute
neutrality is needed for changes from the opening reference.

On separate copies at count $n$ the local reading is

$$Y_n=B_n+r_n\cdot X.$$

$X$ contains the three currents on the contacts listed above, in
ascending-address orientation. Any common nonzero meter gain can be
absorbed into $X$. $B_n$ is the matched background including the detector.
Its first four moments must be known for that count, with the background
independent of the impulses. A stationary background permits a single
early appointment. The receipt uses zero initial field change and a
deliberately asymmetric detector offset with equally weighted values
$-1,2,2$. This is a finite check of subtraction, no estimate of actual
meter noise. The step is linear. Its impulse matrix starts at
$P_{-1}=P_0=I$ and satisfies

$$P_{n+1}=2P_n-P_{n-1}-CA^{-1}C^T P_n/9.$$

$C$ is seam by face incidence and $A$ the diagonal matrix of face
areas. $r_n$ is the receiver row on the three columns. Forward
propagation and the symmetric reverse calculation agree through 64.
The joint law of the impulses must be the same across the copies.

## Two appointments under the fixed split hypothesis

Counts 0 through 2 have no signal. At 3 the gains are exactly
$(0,a,b)=(0,1/2673,209/247860)$. Two arrivals overlap. Subtract the
count-2 mean and variance from the count-3 mean and variance to get
$m$ and $V$. For independent copies of the same fair pair $u,v$,

$$m=(a+b)(u+v)/2,\qquad V=(a^2+b^2)(u-v)^2/4.$$

Thus for a nonzero parent the dimensionless number
$R=V(a+b)^2/[m^2(a^2+b^2)]$ is the squared difference of the shares
in parent units. $R=1$ implies $uv=0$ even for signed real responses
([first_arrival](Moments.lean)). The first contact has zero gain here.
Transferring this answer to it needs the common-law assumption. For
independent, identical draws with arbitrary distributions, the difference
of cumulants of order $k$ divided by $a^k+b^k$ gives the single-source
cumulant. The [test](test_read.py) checks all four orders.

| Two product shares | $R$ | Fourth-order residual per source in the receipt's units |
| --- | ---: | ---: |
| Registered zero and whole | 1 | 0 |
| Quarter and three quarters | 1/4 | 729/256 |
| Two halves | 0 | 81/16 |

## Sixteen appointments without independent sources

Use counts 2 through 17. For each $n>2$ recover the moments of
$S_n=r_n\cdot X$ from the observed raw moments, starting with $s_0=1$,

$$s_k=E[Y_n^k]-\sum_{j=0}^{k-1}{k\choose j}s_j E[B_n^{k-j}].$$

For degree $k$ this is a homogeneous polynomial in three gains, whose
coefficients are the mixed moments multiplied by their multinomial
factors. The first 3, 6, 10 and 15 rows starting at count 3 give square
systems in degrees 1 to 4. In increasing lexicographic exponent order,
the determinants modulo 101 are 33, 41, 40 and 4. Every denominator is
invertible there. Independent reverse propagation gave the same residues.
The exact rational solve recovers **all 34 moments** and checks every
unused row. Fifteen nonblank directions are minimal for an unrestricted
linear reconstruction of the 15 fourth-degree coefficients. A narrower
question can use fewer directions.

Each source gives moments $(M_1,M_2,M_3,M_4)=(3/2,9/2,27/2,81/2)$.
Put $d=2M_1$. Then

$$T=M_4-2dM_3+d^2 M_2=E[X_i^2(X_i-d)^2]=0.$$

Every positive-weight term has current 0 or $d$ by positivity
([endpoints](Moments.lean)). Identifying $d$ with the parent current
requires additive balance, one nonzero parent and symmetry of complementary
reports. The [ordinary write](../../../electric.py) gives both orders
equal weight. Current here is the negative of the charge entering the
former vacancy. Thus the parent has charge $-d$. The [pair implication](Moments.lean)
gives the other report. In the fixed single-stock dictionary subsequent
ordinary repairs of singles are quiet and full exchanges carry the
stock intact. The [cut test](../CHARGE_SECTOR.md) follows those isolated
products after separation. Without a parent comparison or that symmetry,
$d$ is only a level in receiver units.

Tying the three endpoint choices together changes the first-arrival
ratio to about 1.74 and leaves $T$ zero. A mixture with weights
$1/8,6/8,1/8$ on $-3/2,3/2,9/2$ matches the first three marginal
moments and gives $T=243/16$. The three mixed draws share one outcome.
They match even the joint moments through order three of the tied
endpoint control.

## Sensitivity and controls

Early inversion can amplify errors in corrected fourth moments by
over $2\times 10^{21}$. Choosing rows by column-pivoted QR on the
transposed geometric matrices alone over counts 3 through 64 reduces
the worst pure multipliers to at most 69, 1,411, 75,157 and 4,346,517.
Exact rational row sums bound those gains. The receipt lists the
alternative counts for each degree.

If each **background-corrected** moment is within $10^{-9}$ of the
prediction on those later settings, multiply these bounds by $10^{-9}$
to get $e_1,\ldots,e_4$. Expanding about the prediction gives

$$|T|\le e_4+6e_3+9e_2+4e_1(27/2+e_3)+4e_1(3+e_1)(9/2+e_2)<0.005.$$

A share between a quarter and three quarters contributes at least
$9(3-2e_1)^4/256$ to the integrand. Its probability is below 0.0018
under that budget. Only the exact statement excludes every such term.
Calibration, sampling and subtraction errors must fit inside the budget.
The [check](test_read.py) gives no finite sample guarantee.

A blank with the right mean and wrong variance fails the spare rows.
Another control keeps the entire blank distribution while correlating
it with the source. At first arrival give each contributing current
an independent random offset $Z=\pm3/8$. Replacing $X$ by $X+2Z$ and
background $r_3\cdot Z$ by its negative keeps every reading identical
and moves both currents off the endpoints. Independence matters.

## What generates the answer?

The decoder takes the chart and the receiver moments only. The
**producer** uses the [assigned electric shifts](../../../electric.py#L30-L59)
on the registered material terms. All three tested splits give different
receiver data under the same geometry. The launch, receiver, count
convention and geometry are inherited. The pilot determined the
arrivals. The later geometry-only QR setting addresses inversion error.
The test leaves the independent origin of the coupling open.

From the research root, omit the archive flag without the release drive.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/distant_moments
m=model.candidate_laws.reciprocal_seam.openwave.row_01.distant_moments
.venv/bin/python -B -W error -m "$m.read" --archive | diff - "$p/receipt.json"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true "$p"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$p/Moments.lean")
~~~
