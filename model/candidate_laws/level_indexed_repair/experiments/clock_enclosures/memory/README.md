# How much of a book does a clock need?

**2b · Level-indexed repair v0.1, bounded Level 202.** A proposed clock
can respect every recorded payment in 324 releases and fail on the
next preparation. In one return Z counts **20** units around **269**
at N. Even changing all the entries in the clock table cannot save
this class of six-entry clocks on the enlarged sample if the enclosing
paths maximize proper time.

The minimum here concerns a specific local rule. A seven-entry rule
can fit the enlarged sample. No unit has a physical calibration.
The final law remains open.

## What the readers compare

Use the [free releases](../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/free_release/README.md)
and the [frozen plan](PLAN.md). W, N, P, Z, D and Q are respectively
32670721, 33358336, 33363969, 33358343, 32670726 and 32676864.
Codes 0 through 2 record an issue, 3 through 5 a receipt. Each reader
can use its own signed codes. It ignores remote credit marks.
For the comparison, pool the books and match directed payments by
sender, recipient and ordinal. All recorded intermediaries can carry
a path. No one reader needs to have seen the whole path.

At operation i reader x looks up a positive cost using x and the
last k codes ending at i, or all i codes if i is smaller. One table
applies across preparations. A conversion factor per reader can be
absorbed in its costs. From receipt a to receipt b sum the entries
after a through b. This assigns durations only between receipts.
An intervening issue can occur anywhere in its recorded order.

Suppose two receipts at x enclose two at y. This means local steps
and payments lead from the first x receipt to the first y receipt
and from the second y receipt to the second x receipt. Assume the
steps are causal and the outer path maximizes elapsed time. Then

    duration at y ≤ duration at x.

The detour spends at least the inner duration between the same
two outer events. With positive local handling the inequality is
strict. The exclusions below use even the weak inequality.
[Why the path matters](../DURATION.md)

## Two new exterior settings

With blank books, give N, W, P and Z stocks 2, 18, 3 and 3. Use
all 81 starting offsets relative to doors 2, 0, 2 and 2, separately
at common exterior hands 0, 1 and 2. Add the reversed stocks
18, 2, 3 and 3 at hand 0. Freeze [the six-entry table](prices.json)
on these 324 openings before acquiring the reversed stocks at hands
1 and 2. All other stocks start empty. The two collar widths and
opposite work orders agree on the new books.

| Exterior hand | Unpriced entries / entries | Covered returns / all returns | Violations | Releases with a violation |
| --- | ---: | ---: | ---: | ---: |
| 1 | 752 / 13,632 | 532,509 / 1,441,242 | 3,339 | 78 / 81 |
| 2 | 1,119 / 14,532 | 672,329 / 2,025,377 | 23,465 | 81 / 81 |

Count each ordered pair of spans once, however many paths connect
them. Both spans must have a price for every entry they use.
No release has complete coverage. Three remain undecided.
These comparisons share receipts and do not count as independent
statistical trials.

At hand 1 and offsets 0002 the one-based operation numbers give

    Z31 < Z32 → N50 < N54 < N55 → Z33.

The arrows are the sixth payment from Z to N and the twelfth
from N to Z. Z advances from receipt 15 to 16. N advances from
17 to 19. Z adds 10 and 10. N adds 10, 208, 10 and 41.
Even allowing a longer detour would require its duration to be
at least 269/20 times Z's proposed interval for this table.

## The exact minimum within this class

| Books | Shorter rule excluded | Minimum k | Priced inputs | Dated receipts |
| --- | ---: | ---: | ---: | ---: |
| Calibration | [165 comparisons](five.txt) | 6 | 1,407 | 22,609 |
| All releases | [60 comparisons](six.txt) | 7 | 2,285 | 35,071 |

**Lower bound.** Each text row lists the exterior group, offsets,
x, a, b, y, c, d and a positive integer weight. Groups x1 and x2
are the new reversed releases. For each row subtract the x cost
from a to b from the y cost from c to d. Multiply by the weight
and sum. The result must be nonpositive. After collecting equal
reader and suffix pairs every coefficient is nonnegative, with
78 strictly positive coefficients for k = 5 and 150 for k = 6.
That contradicts positivity. Even nonnegative costs would have
to give zero to a whole receipt gap in group 0, offsets 0000,
P13 to P15 or D8 to D10 respectively. A shorter rule could
ignore the extra codes, so the exclusions apply to it too.

**Construction.** For the calibration table and the [seven-entry
refit](seven.json), give each receipt its cumulative cost t.
In each release allow a separate origin o per reader. For every
receipt j at y and latest receipt i of another reader x known to
precede j require

    o(y) ≥ o(x) + t(x,i) − t(y,j) + 1.

Earlier receipts follow by local order. Propagate these lower
bounds from zero and check every inequality. Thus all timed
receipts increase strictly along recorded paths. The other
operations can be inserted in order between these dates because
the graph is finite and acyclic. Every enclosure then works,
including detours that visit several timed readers. This is a
sufficient order construction. It imposes no measured common
origin, velocity or metric.

Linear programming located the tables and the weighted sums.
[The checker](read.py) uses integer arithmetic on the recorded
books and needs no solver. The seven-entry refit uses the new
outcomes. Its success gives no prediction on a new preparation.
Other clocks could use delivered marks, price a whole intake or
vary with motion. The bounds leave those alternatives open.

## Replay

Run `python -IBS read.py` here. With native dependencies run
`python -IB acquire.py` to repeat all 162 new releases on both
mounts. Run the same command in the free-release directory for
the 324 original releases. SHA-256 of the decompressed archives

* Original `c2c18b679432a93c77c32a531cfa94b1e4772f07f8589edec50eaf5e985f5e78`
* New `e2ec1e59c5c4aa40901aa795b2ec136451e470ab13658d5d58b166c690150ef6`
