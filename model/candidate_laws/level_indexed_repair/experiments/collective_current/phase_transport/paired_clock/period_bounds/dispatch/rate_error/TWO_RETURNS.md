# Two frequencies still leave a choice of distance

**2a and 2b · Bounded Level 202.** P hears two rhythms, H records
their returns. Can we use one rhythm as a clock, predict the other
and tell how far a signal travels in a beat? For steady periods,
seven recorded X intervals give limits of 2 − 1/7 and 2 + 1/7
on the frequency of Y relative to X. Even with the two periods fixed
exactly, the direct travel time can take **any fraction strictly
between zero and one half** of the interval between P contacts at H.

Use both placements and the free, F and Y releases of the
[two-return experiment](../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/README.md).
The marks and job purchases are independent readings on copies with
the same underlying payments. H gets 144 new reports from X or Y in
contacts 25–88. All take three P contacts at H, but H counts five
receipts 43 times, six 90 times and seven 11 times.

## How much faster is Y?

Take the actual leaf receipts that H learns about, in order. Assume
only that each leaf's reported receipts repeat at a constant interval
on a common additive scale. Allow different origins in every release.
Leave every other duration free and positive. The sharp range for a
period ratio R shared across the six releases is

    13/7 < R = period at X / period at Y < 15/7.

For example, put the two extra units at Y on the second placement.
Numbers count local operations from one. The arrows below include
paths through other observers. Y41 and Y131 enclose seven X intervals,
which in turn enclose thirteen Y intervals.

    Y41 → X21 → Y47 … Y125 → X63 → Y131

The enclosing Y span covers fifteen intervals. These strict
inclusions give both bounds without assigning travel times. Even
if individual intervals vary, the seven X intervals together take
longer than the enclosed thirteen and less than the enclosing fifteen.
A common nominal period with all intervals within 30% of it fails.
The observed contact ratio of two fits. The order by itself allows
other ratios.

For sufficiency, set the dates of the selected marks to iR at X
and o+j at Y, starting at index zero at each. Every X to Y path
gives a lower bound iR−j on o. Every reverse path gives an upper
bound. Compare every lower bound with every upper bound. The
[checker](two_returns.py) obtains the interval above by intersecting
the six answers. A finite acyclic order permits insertion of all
remaining events between their dated predecessors and successors.

## Can P and H measure the flight from those periods?

Give both observers the same repeated clock with period T. At each
site the three issues have phases 0, u, v. The three possible receipt
codes 3, 4, 5 have phases r, s, t in that order. All six phases are
strictly increasing below T. Missing receipts skip their positions.
A gap depends on both neighbouring codes. Origins are free.

Test a single reciprocal flight d with immediate recording on the
1,056 direct P and H payments through turn 88. Require every other
delivery to take **at least d**. This allows the same flight with
unrestricted waiting elsewhere. Also give the reported X and Y
receipts exact periods 8T and 4T. These are assumptions about
durations. The books give the contact counts.

Two direct legs and two positive local turnarounds fit into T.
Thus 0 < d/T < 1/2. On the first placement, P issues at u and
records H at s. H records P at s and replies at its next phase zero.
On the second, P issues at v and records H at t. Cancelling origins,

    2d = 2s − u − T = t + s − v − T.

The following timing assignments prove that no smaller interval
follows. Keep P's origin at zero. Shift H by u+d−s or v+d−s,
respectively. Give a reported leaf receipt reaching H at contact k
the date (k−3)T+s. All other readers can have unequal local gaps.

| T | Phases in code order | d | H launch to P, time at P, P back to H |
|---:|---|---:|---|
| 100 | 0, 4, 8, 45, 53, 57 | 1 | 1, 251, 1 |
| 20 | 0, 2, 4, 12, 14, 16 | 3 | 3, 48, 3 |
| 2 | 0, 0, 0, 1, 1, 1 | 0 | lower limit only |
| 2 | 0, 0, 0, 2, 2, 2 | 1 | upper limit only |

The checker constructs every other date in payment order, giving
each local gap at least one subdivision in the strict examples and
allowing ties at the limits. It verifies every edge through settlement.
Divide each assignment by its T. Interpolate either limit with a
strict example. Every interior mixture preserves the equalities and
has positive local gaps. The limits themselves are inadmissible.

**One local test.** At H on the first placement, compare the interval
from issue 1 to receipt 4 with that from receipt 4 to the next issue
0. Half their difference gives d under this clock and immediate
reciprocal delivery. Measuring both on an independent local reference
could distinguish the table entries. Counting repeated contacts
does not measure this difference.

### A uniform clock fails the common flight test

Uniform phases would set d = T/12. At P 662994 in all three releases,
P3 pays S1 and S2 pays P4. P18 pays S7 and S8 pays P19. Both P
spans run from code 2 to code 3 and would take T/6. Two deliveries
of at least d use up that entire interval, leaving no positive time
at S. A shorter flight to S could escape this test. The common
minimum matters.

## Where the clock stops working

A single six-phase rule for every observer fails. At the first
placement in all three releases, P1 pays F1 and F12 pays P15.
Advancing a cycle on every code wrap puts less than three periods
between P1 and P15 and more than three between F1 and F12. The
shorter interval would have to contain the longer one.

Even an arbitrary common rule using the completed code and up to
46 preceding codes fails on the free release there. The paths
X46 → Y99 and Y120 → X63 put Y100 through Y117 strictly inside
X46 through X63. But X1–63 and Y55–117 have identical codes. Such
a rule would give the two inner sets of 17 gaps identical lengths.
Peer information, longer memory or different rates remain possible.

A [second experiment](crossed/README.md) tests even separate clocks
using the entire operation lists. The order reverses between two
releases even though the leaves keep identical lists.

## Where did the sixth receipt cost time?

On the first free placement, P is 662994 and H is 662999. Follow
the next payment on H–P–S–X–S–P–H and check the leaf mark and
the first new report at H. This identifies a path through the books.
It need not be the only path carrying the news.

| H contact | H mark | H launch | P receipt | P reply | H return |
|---:|---:|---:|---:|---:|---:|
| 31 | 136 | 137 | 143 | 156 | 150 |
| 39 | 177 | 178 | 184 | 197 | 192 |

The P words agree, including 137 earlier codes. Any stationary
duration rule using that much history gives equal P spans. At H
the second span **after launch** adds one receipt of code 5 to
the histogram, with eight issues in each. Under a positive price
per completed code at H the two direct delays together must grow
by the price of 5. With fixed flights the increase goes into waiting.

Relax that price assumption. Two other clocks give the following
four durations in arbitrary units, in the order of the columns above.

| H contact | Count receipts | Use the partner receipt as a reference |
|---:|---|---|
| 31 | 1, 33, 127, 24 | 1, 33, 127, 24 |
| 39 | 1, 33, 127, 25 | 2, 33, 127, 24 |

Both give totals 185 and 186. The extra unit can fall before H
launches or before H records the return. The ratio of the H gaps
177–178 and 136–137 is two or one. Either comparison needs a
reference independent of the code counts.

For the count clock use 60b + n + k, with b the number of intakes
started, n receipts so far and k the issue position 1–3, zero during
intake. Subtract 30 at H. For the other use 62b plus the position
relative to the partner receipt in that intake, zero at the partner,
or 1+k on issues. Subtract 35 at H. P starts by issuing with b = 0.
These are constructed dates. They pass because at every P or H
entry through turn 88 the latest known operation on the other book
is exactly the last direct issue received, or zero before the first.
The checker follows all paths to test that property.

Run `python3 -IBS two_returns.py` here. This replays the original
settlements, marks and bills first. No clock in the comparison
converts grants to energy or establishes a physical duration.

A [stronger test](EQUAL.md) requires **every** payment through
settlement to take exactly d. This preserves the whole open interval
for d/T, but forces the second issue gap to exceed the first.
