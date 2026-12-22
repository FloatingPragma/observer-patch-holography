# Does polarization steer the traveller or select a later probe?

**Changing the upper polarization at 13 leaves every route of its
sign unchanged in probability up to cancellation.** Among records
where a separate sign at 0 then moves, the fraction via 4 changes
from .336339 to .330371 on the vacancy preparation. Requiring an
accepted hold gives the same change. The receiving hand at 4 can
explain the whole difference.

[Calculation](directions.py) · [Earlier one-direction test](../POLARIZATION.md)
· [Contact survey](../flight/COMPASS.md) · [Bearing calibration](../../geometry/ball.py)

## 1 · A null before the meeting

On any fixed earlier history, follow an upper hand of the source
sign through every contact. Both replies at each price act by
scalars on the upper doublet. The turns and links preserve it.
After a transfer the sharp meter reads the single left behind.
With product inputs no other participant acquires the polarization
before the sign's first strict meeting. Thus changing the input
within the upper doublet cannot change even the full distribution of
earlier records, including the meeting address, setting and approvals.
This follows branch by branch and survives summing over unobserved
waits, changes of price and arbitrary other questions. The
[triplet control](TRANSIT.md) lacks the scalar-filter property.

## 2b · A marked route and two separate signs

Use the twelve lists of participants on paid faces in the
[archived survey](../flight/compass.json) to recover the contacts.
Take all six shortest lists from 13 to 0, each five contacts long.
Here shortest counts contacts. The last link carries a **different**
sign in the reverse direction.

On blank L0 open signs $s$ at 13 and 0, with $-s$ at 1, 4 and 6.
Repeat with all signs reversed. There are five signed homes with
net excess $-s$. Use nine reserve halves at 13, six at 1, 4 and 6,
seven elsewhere. The 139 reserve halves plus five unit load costs
give 149 halves. All hands start on upper ray 4 except for the
supplied upper input at 13. This is a separate preparation from
the archived survey.

* Follow the sign from 13 on three approved moves, each writing a
  fresh edge. It arrives with six halves. On the fourth contact it
  cancels against the opposite sign at $j=1,4,6$. Keep both settings
  and sum all meter outcomes. The two new singles have seven halves.
* Require the first question at 0 to be the next at $j$. Score
  an approved move 0→$j$ or, separately, an approved hold there.
  Both settings clear the floor. Retain refusals in the denominator.

Every required question is next on all its participants' lists from
opening through their last required event. Consecutive questions
share the home that orders them. The launch consumes 13's first
tick. The three intermediate homes each receive and depart or
cancel on successive ticks. At $j$ the probe follows the meeting
on the next **question**, including a possible wait.

For each specified path and settings the five address factors are
13 divided by 590, 505, 420, 335 and 250 respectively. These count
lottery slots touching any home still needed. Other questions
cannot change a pending contact. With $d_r=\exp[(\gamma-r/2)/16]$
the product of all required approval probabilities through the
meeting is $P=d_9 d_8 d_7^4 d_6^2=.623608192$. Each direction
has two paths and two strict settings. Thus before scoring the
final approvals their shares are exactly one third.

## 2a · Directional admission after cancellation

For each path and setting let $q$ be the probability of tag 4 at
$j$. The upper turns carry the input of 13 to this analyser. The
strict sign gives a common phase. Every preceding meter on a
retired single can be summed out. The upper work probabilities
are $(2,2,11)/15$ independently of orientation. Tags 0 and 3
each have weight $(1-q)/2$ and leave equal populations on ground
and upper. The code replays all three resulting tags and both
probe settings. For the mean $\bar q_j$ over the four equally
weighted cases, each setting gives joint approval probability

$$
 A_j=d_7\left[\frac{d_7+g}{2}+
                   \frac{d_7-g}{2}\bar q_j\right],\qquad g=e^{-7/32}.
$$

Per opening the probability of a selected move via $j$ is
$4P A_j$ times the product of the five address factors. For
$x=(e_3+(3+4i)e_4/5)/\sqrt2$ these probabilities lie between
$7.52$ and $7.74$ times $10^{-8}$. Flip the relative sign to
get $x'$. These are native probabilities with no sampling claim.

| Source and input | $A_1$ | $A_4$ | $A_6$ | Share via 4 among moves |
|---|---:|---:|---:|---:|
| Vacancy, $x$ | .851659 | .863313 | .851820 | .336339 |
| Vacancy, $x'$ | .871976 | .860322 | .871815 | .330371 |
| Double, $x$ | .875780 | .865242 | .872243 | .331096 |
| Double, $x'$ | .847855 | .858393 | .851392 | .335619 |

For input $a e_3+b e_4$ write
$v=(|a|^2-|b|^2,2\Re(\bar a b),2\Im(\bar a b))$. Fit $A=o+Mv$
from the two basis inputs and equal superpositions with multipliers
1 and $i$. The average basis response gives $o$. Subtract it from
the first basis and the two superposition responses to obtain the
columns. The calculation predicts both rows $v=\pm(0,.6,.8)$ for
each sign. The minimum singular values are .006180 and .000305.
Absolute rates identify all three components. Fractions normalized
over moves have only two independent entries. The selection can
therefore suggest a source preference absent on the earlier paths.

## Can the three projections be identified with spatial bearings?

The [spectral prescription](../../geometry/ball.py) on the recovered
map gives unit vectors $n_j$ with $n_0\cdot n_j=\sqrt5/3$ and
$n_j\cdot n_k=1/3$ for distinct neighbours of 0. This uses no
polarization data. Test $M_j=\eta_j n_j^T O$ for any common
orthogonal frame $O$, allowing reflection, separate signed gains
$\eta_j$ and separate constant backgrounds. Then all absolute
cosines between normalized rows must agree. The same condition
holds for **any** equiangular triple, including the
[local tangent alternative](../frames/CHART.md).

| Source | 1 with 4 | 1 with 6 | 4 with 6 |
|---|---:|---:|---:|
| Vacancy | .791804 | .907524 | .917573 |
| Double | .917763 | .993244 | .957326 |

The spreads exceed .07. For fixed calibration inputs an absolute
error $\epsilon$ per approval rate moves each response row by
at most $2\sqrt3\epsilon$. Each row norm exceeds .027, so the
cosine spread changes by at most $16\sqrt3\epsilon/.027$, less
than .011 at $\epsilon=10^{-5}$. This is a sensitivity calculation.

The angular test assumes a common polarization metric. Allowing
a general linear map $C$ fits all three rows by solving $N C=M$
for the matrix $N$ of bearings. Route-dependent rotations also
remain possible, and the native turns give precisely such an
account. A measurement efficiency varying with the input can
alter the comparison. These records establish neither a spatial
spin axis nor an angular momentum unit for OW-06.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.directions
~~~
