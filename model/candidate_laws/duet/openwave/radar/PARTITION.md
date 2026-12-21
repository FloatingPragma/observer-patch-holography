# Can two local clocks weigh the signs separately?

**For an even edge price the clocks fix two work units for a pair.
Three assignments to the signs survive even if every home agrees on
every change of its local energy.** This count uses even total
edge costs, nonnegative half-unit shares, zero on blank and the
additive inventory below.

[Clock experiment](partition.py) · [Finite implications](Offset.lean) ·
[Earlier additive theorem](../ADDITIVE_WORK.md) ·
[Work on a cut](../CUT_CURRENT.md) · [Sharp clock](SHARP.md)

## 2a · Read the bill without the reserve totals

Use the complete L0 sphere. Start all hands on the upper ray
$e_4$, reserves at 19, edges blank, with one double and one
vacancy. Each detector reads the probability of a ready answer
on its **next local question** on matched copies. Include partner
waits. Take one copy before and one after the approved operation.
For a clock that stays in the upper doublet the probability depends
only on its reserve. A separate approved half transfer gives
$\beta=2\log(r_{\rm before}/r_{\rm after})$ at its recipient.
The sender gives the same magnitude. The cost for actors $H$ is

$$
d=\beta^{-1}\sum_{i\in H}\log(r_{i,\rm after}/r_{i,\rm before}).
$$

The [ready law](../../candidate.py) supplies the common exponential
response. The receiver's calibration gives .0625. The decoder
uses no reserve change or work-meter answer to compute $d$.
It knows which sign moved, which contacts were approved and the
orientation of each traversal.

* On each of 12 faces circulate a double twice, leaving the
  vacancy outside. Orient the faces consistently so every edge
  occurs in both directions. Take the moving setting with both
  ready. Require phase tag 4 on each new single. The work answer
  is immaterial on an upper hand. Sum the two endpoint log changes.
  The costs are 1 on first passage and 3 on second passage.
* On fresh copies place a pair directly across a blank edge and
  cancel at setting 0 with both ready. Keep tag 4 on both singles.
  Include one case per vacancy home, using the first incident edge
  in the registered order. Each home receives half a unit. The
  measured net credit is one unit.
* Withhold the reversed signs on the circuits, the other 40
  directed meetings and both face releases after each circuit
  experiment. On both face questions use payee 0 in the local
  ordering and all five ready. Their credits are 15 and then 5.

These positive branches are calculated conditional probabilities.
All 140 calibration bills predict **208 further bills** in the
additive family. Here “further” refers to equations excluded from
the solve. Some reuse prefixes and the law is already known.
The earlier [additive result](../ADDITIVE_WORK.md) used the
native budgets. The new test uses clocks, then asks for agreement
on each home separately.

**Resolution.** The smallest calibrated or tested ready probability
for these bills exceeds .19226. If each has absolute error at most
$10^{-5}$, a log has error at most
$L=-\log(1-10^{-5}/.19226)$. Each bill uses at most ten logs,
$|\Delta\beta|\le4L$ and $|d|\le15$. Its error is bounded by
$70L/(\beta-4L)<.059$, sufficient to distinguish half units.
The replay checks roundoff below $10^{-11}$ against the predicted
integer bills. No finite draws at this precision are claimed.

## 1 · What all these bills determine

Write $q_i=\mathrm{load}_i-1$. On edge $ij$, $i<j$, count the
gain $z$ at $i$. A positive traversal from $i$ to $j$ decrements
$z$. Give each home two independent prices $M_i(\pm1)$ and each
edge four $V_{ij}(\pm1),V_{ij}(\pm2)$, all zero on blank.
Use one unit of reserve as numeraire. Each bill is the difference
of the sums of these quantities. There are 160 unknowns. The
clock equations have exact integer rank 140. All solutions are

$$
M_i(q)=q^2+c_i q,\qquad V_{ij}(z)=z^2+(c_j-c_i)z.
$$

For example, writing the first positive price as $1+c_i$,
a first move from $i$ to $j$ gives $V_{ij}(-1)=1+c_i-c_j$.
A second gives $V_{ij}(-2)=4+2(c_i-c_j)$. The reversed traversal
fixes the other values. Subtract the strict bill from the moving
bill on the same blank edge to get $M_j(+1)+M_j(-1)=2$.
This sum refers to the **same home**. For a double at $i$ and
vacancy at $j$ the pair price is $2+c_i-c_j$ and the new edge
cost is $1+c_i-c_j$. An even price removes the difference of offsets.
The checker exhibits a particular solution, 20 independent
null vectors and the exact rank with integer elimination.
Changing only the +1 price on the first edge breaks six withheld
bills.

## 2b · Even identical local inventory changes leave a choice

Split each edge between its two endpoints. Compare alternatives
with the usual half of $z^2$ assigned to each end. Impose the
**stronger** condition that every local inventory change agrees
with this reference. This is a control on identification. It
does not assume the observers have already measured that inventory.
Let $D_{ie}$ be +1 at the first endpoint and −1 at the second.
The share at home $i$ must be

$$
V_{i,e}(z)=z^2/2-c_iD_{ie}z.
$$

Indeed each of the first two passages fixes the increment at
each end separately. The checker splits the columns into 40
home and 240 endpoint values. The constraints on changes have
rank 260 and the 20 shifts above span their full nullspace.

On **any** history a charged traversal changes $q_i$ by exactly
the change of $(Dz)_i$. A face release adds a circulation.
All other operations preserve both quantities. Thus the change
of convention adds the constant $c_i(q_i-(Dz)_i)$ to the
inventory at $i$. This equals $c_i q_{i,\rm opening}$ for a
blank start. It cancels in every difference at that home and
on every cut, including after cancellation. See
[compensated_change](Offset.lean). The same argument extends
the displayed assignments to arbitrary integer writings.

Nonnegative half-unit prices force $2c_i$ integral and
$|c_i|\le1/2$ from the two unit writings. These conditions suffice
since $z^2\ge|z|$ on integers. So there are exactly
$3^{20}=3,486,784,401$ assignments in this class. Requiring even
total edge prices forces $c_i=c_j$ on each edge. Connectivity
leaves three.

| Common offset | Double | Vacancy | First endpoint share at $z=+1$ | Second share |
| ---: | ---: | ---: | ---: | ---: |
| −½ | ½ | 1½ | 1 | 0 |
| 0 | 1 | 1 | ½ | ½ |
| +½ | 1½ | ½ | 0 | 1 |

## What could distinguish them?

Duet specifies the middle row. The alternatives relabel an
inventory while preserving the actual law, reserves and clocks.
They need no extra transfer. As a sensitivity check, after each
of the 60 meetings actually transfer one half from the former
vacancy home to the other home. Both clocks now change. They
show credits of 1 and 0 instead of two halves at the same total.

If the edge allocation is independently fixed, changing only
the local price by $cq$ changes the outward flux required for
balance by $c(q_{\rm before}-q_{\rm after})$. One independent
flux measurement on a nonzero crossing would then determine $c$
([fixed_flux](Offset.lean)). If both the price and the endpoint
assignment are free, the compensation above also preserves
changes on that crossing. A comparison of the **opening**
energy of one signed preparation with a calibrated reference
would discriminate the three common splits. The existing data
give no such absolute comparison. A clock beat, a total payment
and a source of gravity calibrated to inertial mass remain
separate claims.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.partition
cd Lean
lake env lean ../model/candidate_laws/duet/openwave/radar/Offset.lean
~~~
