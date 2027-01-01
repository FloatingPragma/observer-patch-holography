# Can motion explain the overtakes?

**2b · Level-indexed repair v0.1 · Complete Level 4, seed 962053.**
Observer 146 sends payment nine to 781, then payment ten to 151.
The first payment back from 151 after delivery arrives in intake
ten at 146. The one from 781 arrives in intake eleven. The second
launch won. Later 781 wins in the same way. On **35 separate pairs**
the winner alternates. The [reserved test](PLAN.md) required 18.
The final law remains open.

Merge the issues to 151 and 781 in their order at 146. Take adjacent
issues to different partners. At each partner take its first payment
back after the corresponding delivery. Compare the receiving intakes
at 146. Accept a later launch winning only across different intakes.
After accepting a pair require the next pair to begin after both
receipts and have the opposite winner. Here are the first five from
the [reader](read.py). Tickets count from one on each contact.

| First issue | Next issue | Return of first | Return of next |
|---|---|---:|---:|
| 781 #9 | 151 #10 | 11 | 10 |
| 151 #34 | 781 #34 | 43 | 42 |
| 781 #36 | 151 #37 | 47 | 46 |
| 151 #63 | 781 #63 | 88 | 87 |
| 781 #65 | 151 #66 | 92 | 91 |

## A bound that does not require simultaneous launches

Give the events at 146 any increasing dates. Suppose the first reply
from each partner has date $F(t)$ or $G(t)$ for a launch at $t$.
Require both maps to be continuous and nondecreasing on the interval.
If the second issue goes to G and wins, then at the first launch $s$
and the second launch $t$,

$$
 G(s)\le G(t)<F(s).
$$

This also holds for a shared launch date within one issue block.
Exchanging the winner exchanges the sign. Thus $F-G$ must change
sign **at least 34 times**. The test only uses the orders. It allows
arbitrary waiting times in the books until the proposed maps assign
a return date.

Suppose the graphs lie on polynomial curves in launch and return
date of total degrees $d,e$. There can be at most $de$ such changes.
To see this even for shared components, shift G vertically by a
sufficiently small constant to preserve the strict signs at all
35 starts. Drop any vertical line factors, which cannot support a
continuous graph except at isolated points. The remaining curves
share no factor for a generic shift. Indeed at a generic launch each
has finitely many return roots, so only finitely many shifts could
align a whole component.

Eliminate the return coordinate by the resultant. For return degrees
$p,q$ the determinant uses $q$ coefficients of the first polynomial
and $p$ of the second in each term. Their return indices sum to $pq$
by the column shifts in the determinant. Thus its degree in launch
is at most $qd+pe-pq\le de$. It is nonzero and vanishes at every
crossing. In particular two curves each of degree at most five are
impossible. The same cap allows at most 25 changes even if the clocks
have unknown origins and units.

## A physical example of the excluded account

Consider an observer at rest in a flat ranging description. Allow
each partner a straight path $r+vx$ in any dimension, a constant
turnaround $h$ in this account, and a signal speed $c>|v|$. Allow
different constants and fixed electronic offsets for each partner.
Write $s$ for adjusted emission, $x$ for interception and $y$ for
adjusted reception. The two legs give

$$
 c^2(x-s)^2=|r+vx|^2,\qquad
 c^2(y-x-h)^2=|r+v(x+h)|^2.
$$

Use the causal roots. The distance function divided by c changes
more slowly than x, so both echo maps are increasing and continuous.
Eliminating $x$ gives degree at most four by the same determinant
bound. The resultant is nonzero because fixed $s$ gives at most two
interceptions and each gives at most two values of $y$. Fixed shifts
preserve the degree. Hence this account permits at most **16**
switches. Dropping one pair can remove at most two switches.
To get down to 16 one must discard at least nine pairs.

As a separate check, with prompt reflection and common offsets a
tie fixes the reflection date halfway between launch and return.
The squared ranges divided by the respective squared speeds must
agree there. Their difference is quadratic in that date and so
permits at most two crossings unless the returns agree throughout.

This excludes treating every first payment back as such a ranging
signal. Variable waits, changes of motion or different propagation
laws remain possible. An uncertainty that could reverse the recorded
ordering would need its own bound. No acceleration or curvature is
inferred. The [separate counters](README.md) require prompt answers
and deliberately leave many intervals uncovered.
