# Can a longer record come from the collectors alone?

Yes. Keep the same spendable stock at every address on
the complete Level 3 sphere. Keep both observers and
every contact in their two groups. Let only home 139
collect. The two readers now count about five times as
many receipts, **by different factors**. With this choice
of collectors the guaranteed number of receipts at
*every* worker grows with the size of the sphere.

This is a control on [level-indexed repair v0.1](../../../SPEC.md).
The supplied opening changes. The final law remains open.

[Plan](ONE_PLAN.md) · [Calculation and replay](one.py) ·
[Original books](one.json.gz) · [Ordinary comparison](CAPACITY.md)

## 2a · What the two groups measured

Use lane zero at homes 0 and 138. Match the payloads
of each incoming sequence with the outgoing sequence
at its payer. Read from opening to settlement. The two
groups share no register. Each register that worked
before keeps its four units. At homes 396, 653, 910
and 1167 turn both collectors into workers. Each gets
only the one unit that must stay there. This adds
eight parked units and zero spendable units. Keep the
same five sources, directions and priority rule.

| Home | Ordinary, seeds 87491 and 87492 | One collector, same seeds | Predicted with one collector |
| --- | ---: | ---: | ---: |
| 0 | 1653, 1653 | 8859, 8858 | 8802–8913 |
| 138 | 777, 779 | 3832, 3831 | 3810–3853 |

Both priority orders give these counts. Reversing the
independent work order reproduces the full history
digest and selected books in each case. At Level 2 the
ordinary roster already has only home 139 collecting.
Both preparations then coincide.

The [bounds](CAPACITY.md#how-the-two-narrow-intervals-follow)
use $3\sum_u e_up_u$ in place of $9\sum_u p_u$ for
nonuniform spendable stocks $e_u$. Subtract $e_x$
from issues at reader $x$. A consequence of the
registered intervals is

$$
\frac{R_0}{R_{138}}
\le\frac{1712}{751}
<\frac{8802}{3853}
\le\frac{R'_0}{R'_{138}},
$$

where primes denote the single collector. This holds
even if all opening directions change. Multiplying
both totals by one common factor cannot transfer
the ordinary counts to this control. Each count covers
a local book. The two endpoints have no independent
synchronisation as a shared physical interval.

### Can a group tell early which opening it received?

In a further comparison after the runs, take the
first 671 words at **each of the seven registers**
in the two groups. For each fixed seed and priority
these seven sequences agree byte for byte between
the two openings. This covers at least 334 receipts
per register. At register 276 with seed 87491 and
reversed priority, word 672 distinguishes the two.

All five source marks are already present on every
word after position 104 in both sets of books. Even
the complete sequence of changes of the five marks,
discarding repetitions, is identical for each reader.
Thus pooling these early books or tracking changes
in marks alone cannot determine which of the two
disjoint final count ranges will apply. A reader
given the roster separately has extra information.
These local prefixes imply no simultaneous cut.
[Comparison of the saved words](../../../test_clock_capacity.py)

## 1 · A lower bound for every working register

Take the complete sphere of $H=20\cdot4^\ell$ homes,
$\ell\ge3$. Start with $D$ collecting homes from
the ordinary roster, including 139. Restore all but
139 exactly as above. Make no further grants.
In the original opening each block of 64 consecutive
descendants three subdivisions down has at most
one collector, since the candidate addresses differ
by multiples of 257. Exemptions only remove candidates.

For every working register the receipt count is at least

$$
\left\lceil\frac{H-3D+2}{8}\right\rceil-15.
$$

On Level 3 this is 144. Counting across all 2,558
working books during replay gives minima of 3,792 at
register 274 and 3,794 at register 275 for the two seeds.
The minima are a check across the run. Neither reader
needs access to other groups to report its own total.

Since $D\le\lceil H/257\rceil$, the guaranteed minimum
already exceeds 22,650 at Level 7 and grows without
bound along the family. For placement one this
exceeds the [ordinary ceiling](CAPACITY.md) throughout
Levels 7 to 202. This is a finite implication at each
level. The single-collector experiment ran on Level 3.

### Repair and settlement

Every worker can reach the collector. Infinite service
somewhere on a finite sphere would propagate along
a path to the collector by cycling through the three
sides, spending infinitely many units. Thus service
settles, leaving one unit at each worker.

Write $p_x$ for the smaller of the two issue counts
at home $x$ and put zero at the collector. Each
neighbouring worker sends at least $(p_y-2)/3$ to
each receiving lane across the common side. The
collector sends zero, which also satisfies this
inequality. With $L=3I-A$ on homes, where $A$ sums
the three neighbours, this gives

$$
(Lp)_x\ge 3e_x-6.
$$

The right side is 3 on original workers and $-6$
on restored homes. Summing over workers cancels
internal contacts and leaves the sum of $p$ on the
three neighbours of 139. This sum is at least
$3(H-D)-6(D-1)=3(H-3D+2)$.

### Removing the local deficits

Add a function $0\le c\le12$ with $Lc\ge6$ at
restored homes and $Lc\ge-3$ at other workers.
The [integer check](one.py) constructs it on a block
of 64 homes for each possible position of a restored
home. With none restored, any column works.
For contact segments numbered from either end of
an eight-segment side, the nearer end gives index
0 through 3. Use ceilings 12, 7, 5 and 4 respectively.

The check requires that each boundary value respect
each incident ceiling. It checks $Lc$ with the
corresponding ceiling in place of each outside
neighbour. As on the [larger blocks](capacity.py),
matching segments share a ceiling. Joining blocks can
only improve the inequality. Finally lower $c$ to zero
at the sole remaining collector, which can only help
its neighbours. Thus $q=p+c$ satisfies $Lq\ge0$ on
workers and vanishes at the collector.

### Comparing the three neighbours

The minimum $m$ of $q$ over workers occurs at some
neighbour $a$ of 139. An interior minimum propagates
to all neighbours until it reaches such a home.
Let $r,s$ be the other neighbours of $a$. Then

$$
(q_r-m)+(q_s-m)\le m.
$$

Follow the rings around the two ends of the side
between $a$ and 139, avoiding 139. These paths start
through $r$ and $s$ and end at the other two neighbours
of 139. Each ring has five or six triangles, so each
path has three or four steps. Only the endpoints
of each path share a side with 139.

Along either path write $g_i=q_i-m$, $g_0=0$ and
$d_i=g_i-g_{i-1}$. Each interior home has a third
neighbour with value at least $m$. Hence
$g_{i+1}\le3g_i-g_{i-1}$, or componentwise

$$
(g_{i+1},d_{i+1})\le(2g_i+d_i,g_i+d_i).
$$

The latter map has nonnegative entries. Starting at
$(g_1,g_1)$ the bounds on the first component are
$g_1,3g_1,8g_1,21g_1$. The sum of $q$ over the three
neighbours of 139 is therefore at most $3m+21m$.
It is at least their sum of $p$. This gives
$24m\ge3(H-3D+2)$. Subtract at most 12 for the
correction and at most three for opening surplus
to obtain the stated receipt bound in either lane.

## What this changes for particle searches

A larger set of cooperating registers can have a
longer record. Even a single register can acquire
many more readings by changing where payments end.
This gives a control for a proposed collective mode.
Check which independent detectors still predict the
same response after an apparatus change. The extra
entries alone establish neither a calibrated clock
nor a persistent particle.

Run `python one.py --read` here for the two groups.
Run `python one.py` with the native kernel for the complete
experiment, including the minimum over working books.
The SHA-256 of the uncompressed record is
`67f9a68545ee863f9a36b0ca2c1bc98d776a08c86f3a0af467c06a16c9f30f13`.
