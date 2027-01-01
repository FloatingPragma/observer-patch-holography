# What 18 can tell from its own book

**2a and 2b · Same [work survey](README.md).** Observer 18 can
predict all six squared ranges, including the three between
other observers, without opening their books. The laboratory
identifies the buyer, the matched cuts on independent copies,
the dose and the end of each purchase. There is no assumption
about how fast the contacts run.

## Four local words suffice

Write $I_i$ for the number of issues by neighbour $i$ during a
purchase and $A_i$ for the receipts at 18 from that neighbour.
Compare two purchases from the same cut. The shorter list of
issues at $i$ is a prefix of the longer in **door order**. Each
three consecutive issues include one to 18. Counting the final
zero, one or two issues gives

$$ |\Delta I_i-3\Delta A_i|\le 2 . $$

The difference can have either sign. This bound needs the same
initial door, one working contact from each neighbour to 18 and
matched issues and receipts. Replace each neighbour's issue
count by three times its deliveries to 18. Retain 18's own exact
issue count. In the [four-count formula](RADIAL.md) each endpoint
appears as a difference. Thus the predicted squared ranges, in
units of $1/(3q)$, have the following errors at any dose $q$.

| From 18's book at 5,760 | Prediction | Other books confirm | Guaranteed error at most |
|---|---:|---:|---:|
| 18 to 7 | 11914 | 11913 | 2 |
| 18 to 35 | 11442 | 11441 | 2 |
| 18 to 9 | 11912 | 11913 | 2 |
| 7 to 35 | 17517 | 17516 | 4 |
| 7 to 9 | 18933 | 18931 | 4 |
| 35 to 9 | 17514 | 17513 | 4 |

The intervals already separate the two angles to 9. All three
preparations give this same table. The bound holds on all 126
comparisons across 21 surveys, including the three [later receipts](TRANSFER.md)
and the routed controls. The largest discrepancies for the
two classes are two and four counts. This check reuses the
archive. Only the earlier [radial forecast](RESERVE.md) was
reserved before the larger dose.

## Which component comes from the local purchase?

For each neighbour form $3A_i-I_{18}$ from the local book and
subtract the same quantity on the blank continuation. Divide
by $3q$. The sum over the three neighbours equals **minus the
fraction of the purchase admitted at 18**, whenever 18 ends with
the same holdings as on the blank. Every receipt enters once.
This is exact even for incomplete turns. For example, here are
the three numerators at 5,760.

| Buyer | Via 7 | Via 35 | Via 9 | Sum |
|---|---:|---:|---:|---:|
| 7 | 5925 | −2424 | −3501 | 0 |
| 35 | −3070 | 6098 | −3028 | 0 |
| 9 | −3542 | −2423 | 5965 | 0 |
| 18 | −5989 | −5344 | −5947 | −17280 |

The first two rows are independent. So **the remote responses
span exactly a plane** on this reader. The third independent
component of the full survey measures a local purchase.
This statement concerns the response to injections. The full
local book can distinguish other features of the history.

In the [limiting work geometry](PATCH.md) the three vectors
$u_i$ from 18 to its neighbours have Gram matrix $M$ with row
sums one. Their mean $g$ has squared length $1/3$ and
$g\cdot u_i=1/3$. The limiting response to a donor $s$ is the
vector of pairings with $u_i$ of the donor vector in the same
work geometry. Indeed use $u_i=L^{-1/2}(e_i-e_{18})$ and
donor vector $L^{-1/2} e_s$. Thus replacing each $u_i$ by
$u_i-tg$ leaves the remote responses unchanged for every $t$.
The purchase at 18 distinguishes the choices. Calling them
equivalent requires restricting the available comparisons.

## The direction survives, the size changes

With $0\le t\le1$, the limiting Gram matrix changes by
subtracting $(2t-t^2)/3$ from every entry. Let $a,b,c$ be
the resulting squared lengths in order 7, 35, 9, and put
$k=(1-t)^2$. Each row sums to $k$. The difference of the cosines
to 9, in order 7 minus 35, is

$$
 \frac{(\sqrt a-\sqrt b)
 \big[c-k-(\sqrt a+\sqrt b)^2\big]}{2\sqrt{abc}} .
$$

The [contact bounds](PATCH.md) give $r_7>0.679$, $0.656<r_{35}<0.671$
and $0.678<r_9<0.711$ before subtraction. Hence $a>b$ and
$(\sqrt a+\sqrt b)^2>c$ throughout. Direction 35 stays closer to 9.
The [finite check](local.py) verifies the sign separately on
the measured 5,760 matrices, whose row sums can differ slightly.
It encloses the quadratic entries of the transformed Gram matrix
on 128 intervals covering the entire range of $t$. It compares
signed squared cosines after cancelling the common positive
reference norm.

| Angle to 9 at 5,760 | Full work axes | Mean removed |
|---|---:|---:|
| From 7 | 78.144° | 122.573° |
| From 35 | 75.513° | 118.709° |

## A second test with a purported collision

For $t<1$ the three axes remain independent. At $t=1$ they sum
to zero. This removes the [original spatial obstruction](README.md#a-test-of-the-particle-interpretation)
to balancing one incoming and two outgoing momenta. It still
leaves a sharp restriction on a proposed common energy calibration.

Let $l_i$ be the centred lengths. At incident momentum magnitude
$p>0$ along the negative of axis $i$ and with a target at rest,
spatial balance fixes the two outgoing magnitudes to
$p l_j/l_i$ and $p l_k/l_i$. The two outgoing directions are
independent and the three unnormalized vectors sum to zero.
For the remaining indices $j,k$ the centroid identity gives

$$ 9l_i^2=2D_{ij}+2D_{ik}-D_{jk}. $$

Using only the local bounds above, $9l_i^2$ in the same counting
units is within 20 of 55386, 51129 and 55377 respectively.
For incidence along 35 **both** products exceed $1.040p$.
For incidence along 7 **both** are below $1.001p$. A common
incident energy with fixed initial masses gives the same $p$.
Each product's relativistic energy increases with its momentum
magnitude. The same two product masses, even permuted, therefore
cannot conserve energy on both arms. This conclusion needs no
mass values. It leaves variable incident energies, other recoil,
different bearings and additional products open. No collision
has been identified in the paired target experiment.

Run **python3 -IBS local.py** to score the predictions against
the initial, reserved and later records.
