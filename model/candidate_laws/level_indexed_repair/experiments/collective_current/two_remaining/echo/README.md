# Can observer 0 keep the same dates for two neighbours?

**Level-indexed repair v0.1 · OPH-09 · 1, 2a and 2b.** The final law remains open.

Observer 3 learns about payments at 0. Observer 0 learns about payments
at 3. Suppose both assign dates to their own receipts so that each learns
the other's news with a fixed delay. **Every causal pair of such reports
admits those dates.** Even perfect agreement on that test says little
about a clock.

Ask 0 to keep its dates when talking to 5 as well. On one complete Level 0
sphere the reports require the return from 3 to take longer than the
return from 5. Later reports require the opposite. Changing the length of
every gap on all three books cannot resolve the conflict. The same records
give a useful prediction in credits, without any assigned dates.

[Plan](PLAN.md) · [Proofs](PROOF.md) · [Exact check](verify.py) · [Native replay](acquire.py)

**[Two endpoint clocks on opening 1486](INTERVALS.md).** A separate
comparison uses archived Level 202 records. Fixed delivery fits the
marks of 19 and 40, but forces a longest gap over 18 times the shortest
on at least one book per purchase. Allowing waits changes the bound.

## What the readers compare

**1 · Payments.** Use the [ordinary service](../../../../SPEC.md) without
further funding. A receipt advances the recipient's credit by one. A
payment carries the latest credits known to its sender, including news
relayed by others. A mark of zero means no receipt of the named reader
is known. Reversing the traversal of independent work preserves every
signed book here. Reversing incoming priority changes the experiment.

**2a · Local readings.** Enrol 0 and one neighbour at a time. Read the
foreign mark on every receipt. Call the centre A and a partner B.
At receipt $j$ of B, let $p$ be its mark for A. Let $q$ be the first
receipt at A whose mark for B reaches $j$. For a missing return write
$q=m+1$ where $m$ is A's final credit. The data are exact counts.

**2b · Comparisons.** Match replicas by station address and the entire
signed book, including door or incoming slot, order and mask. The two
monitors operate on separate copies. The comparison asks whether a
single assignment to the same book at A explains both sets of marks.
It allows each partner its own dates, origin and two positive directional
delays. The model announces every receipt immediately and reads the
latest delivered credit at each local receipt. It includes a message
arriving exactly then. Ordinary service can wait for a payment and can
carry a report along several paths. The test concerns this particular
model of delivery.

## Four reports that decide the comparison

Level 0, placement 1, seed 6504, four units per working station, reversed
priority. Each row says how much the neighbour knew and when 0 learned
of that receipt.

| Neighbour | Receipt $j$ | Mark $p$ for 0 | Return $q$ at 0 |
|---|---:|---:|---:|
| 3 | 5 | 0 | 6 |
| 5 | 6 | 3 | 5 |
| 5 | 55 | 54 | 61 |
| 3 | 58 | 57 | 59 |

Write $x_i$ for the dates at 0 and $r_B$ for the sum of delays with B.
The first row means that credit 1 missed the outward comparison and the
reply missed credit 5. The second row gives a completed exchange from
credit 3 through credit 5. Hence

$$r_3 > x_5-x_1 > x_5-x_3 \ge r_5.$$

The other rows give $r_5 > x_{60}-x_{55} > x_{59}-x_{57} \ge r_3$.
Even if the delays vary, the sum of their four ranges must exceed five
times the smallest date gap at 0. [Details](PROOF.md)

## Which dates transfer?

Across 36 openings at Levels 0 to 2, the 108 single comparisons fit all
228,486 marks. Each opening also gives three ways to choose two partners.

| Level | Two partners excluded by opposite inequalities | Two partners with explicit dates | All three with explicit dates, out of 12 |
|---|---:|---:|---:|
| 0 | 27 | 9 | 1 |
| 1 | 35 | 1 | 0 |
| 2 | 36 | 0 | 0 |

Only Level 0, seed 6503, ordinary priority admits all three. Every other
opening has an excluded pair of partners. The [saved fits](fits.json)
give the gaps at 0 followed by the return lengths in partner order.
Each row starts with level, seed, reversed priority and zero-based
positions in the sorted list of neighbours. The verifier inserts each
partner's dates and reads the marks back in both directions. The choices
overlap and share books. These counts describe the openings tested.

Repeat after keeping the final receipt of each intake at both ends.
An intake is a run of receipts between issues, including the end of a
book. Opposite inequalities exclude 86 of 108 comparisons. Keeping
every second, fourth or eighth receipt instead excludes 89, 22 or 0
respectively. These are sufficient exclusions. At every eighth receipt
the verifier also constructs dates for all three partners in every
opening. A coarser clock can hide the conflict.

## What survives without dates?

With four units at 0 and at least one at every working station, write
$s=0,1,2$ for B's place in the incoming order at 0. The cyclic doors
give a [deadline](PROOF.md) for a return,

$$p < q \le p+8+s.$$

If no return arrives, $m\le p+5$. On 24 further openings with stocks
1, 2, 4 or 7 away from 0, all 63,500 completed returns and 42 missing
returns obey these bounds. At Level 2, seed 6603, reversed priority,
all three limits are attained.

| B | $s$ | $j$ | $p$ | $q$ |
|---|---:|---:|---:|---:|
| 65 | 0 | 915 | 932 | 940 |
| 33 | 1 | 948 | 927 | 936 |
| 7 | 2 | 709 | 703 | 713 |

Keep every ninth receipt at 0, starting at **any** of the nine phases.
Keep every receipt at the partners. Translate each mark into the number
of retained credits it covers. The deadline guarantees a simultaneous
fit with unit gaps at 0 and half a unit per round trip. All 540 phase
choices across the 60 openings pass. Every eighth receipt fails to
guarantee even a freely chosen fixed return with unit gaps at 0.
There are 17 failures among 480 choices. At Level 1, seed 6505, reversed
priority, start at credit 4. Partner 7 reports $(p,q)=(46,49)$ at
receipt 377 and $(1,2)$ at receipt 9 in the reduced comparison. The first
requires a return longer than one unit and the second at most one.

The choice of reader matters. Keeping every eighth receipt **only at
the partners** leaves opposite inequalities in 90 of 180 comparisons.

## What can a third reader check?

On 24 separate openings choose distinct neighbours B and C. Hide which
B receipts lie in the payment past of each C receipt. Use only their
respective marks $p$ and $c$ for 0 and B's incoming rank $s$ there.

* If $c<p$, the B receipt lies outside that past.
* If $c\ge p+8+s$, it lies inside.
* Keep all other cases undecided.

The signed paths confirm all 201,374,794 outside and 200,440,811 inside
predictions. They leave 1,205,411 comparisons in the undecided band.
These pairs share long prefixes. **None** of the 126,968 C receipts
has its exact latest B credit fixed by the band alone. At first contact
the predicted range $p\le c\le p+12+s$ holds for 126,830 arrivals.
Another 138 B receipts never reach the corresponding C.

**Follow-up on those records.** A can send a credit mark only after
the whole intake. The [sharper bound](PROOF.md) therefore uses
$c\ge p+8$ for inclusion, independent of the slot. This resolves
128,006 more comparisons and leaves 1,077,405 undecided. No exact
latest credit follows from the narrower band either. The first arrival
has $c\le p+12$, with equality five times.

Taking every $p\le c$ as a hit overstates the latest credit 119,699
times. Adding what 0 knew at credit $c$ gives a stronger lower bound.
It falls short 5,301 times. News can reach C by another path.

This forecasts comparisons between readers using order and the actual
payment rule. [Earlier rate tests](../NEARBY.md) concern specified counts.
Here the unrestricted dates test transfer across partners. Neither
calibrates modular flow, propagation speed or elapsed proper time.
Changing the disclosure rule or using an independent physical clock
would change the question.

## Replay

From this directory with Python 3.11 or later run `python -IBS verify.py`
for the integer checks. Run `python -IB acquire.py` on Linux with NumPy
and a C compiler to settle all 84 openings again. The [plan](PLAN.md)
gives the source revision, stocks, seeds and controls.

[Reports](reports.json.gz) contains addresses, ordered neighbours, ranks,
signed books for the four readers, successive differences of the two
mark columns per partner and, on the last block, six more columns in
ordered partner pairs. The [reader](reports.py) checks the SHA-256 of
the uncompressed JSON. Each bank digest covers the working stations
in index order, with four bytes of index, eight of byte count, both
little endian, then the signed bytes.

The native check compares the books of every worker on each replica.
It matches issues and receipts by directed contact and ordinal, checks
masks, then propagates marks from the books alone. It also checks
selected third-reader answers by following payment prefixes backwards.
The six answer columns are calculations on the collected books. No
individual reader is credited with holding the entire bank.
