# Can three exit counts calibrate the three-position hand?

**The observed weights and the hand advances both agree with the
numbers in the paper. A joint test separates them.** On a whole
Level 1 sphere of level-indexed repair v0.1, the three accepted exits
occur in proportions 9, 3 and 1 even when the initial hand position
is known. The paper's Fourier position gives three equal probabilities
on the energy measurement. Fixed gains at the exits cannot explain
all six rotations. The final law remains open.

[Measurement plan](PLAN.md) · [Triggered turns](TURN_PLAN.md) ·
[How much of a clock reference can carry a known phase?](BOUND.md)
· [The supplied clock](../../../DETAILS.md#07--clocks-and-accessible-histories)

## 2a · Read the reference and the hand separately

Use the [six-station calibration](../../particle_identification/joint/exit_charge/cyclic/levels/README.md).
The two rows give a ring register and its exterior catcher at
each position.

| Position | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Ring | 0 | 7 | 2 | 13 | 14 | 9 |
| Catcher | 17 | 4 | 41 | 48 | 11 | 24 |

First use one resident at every ring station except 7. Start the
other working stations empty. Give 0 one unit for the exit test Z
or give 13 one for the hand test X. Each single release travels to
clearance. On a matched copy, reverse the tests. Supply each of
the 729 initial ring settings once. The measurement of X is 13's
first payee. Use each of its three registered starting positions
equally often, and verify the actual paid issue before sorting.
The experimenter sets the initial position independently of which
test comes first.

The first three accepted Z exits, in order away from the vacancy,
are 17, 24 and 11. The [earlier Level 202 records](../../particle_identification/charge/buried_target/README.md)
suggested the test. On Level 1, all three choices at 13 give
the same pattern.

| First payee on X first | 17 on Z first | 24 | 11 | Other or vacancy | All |
|---|---:|---:|---:|---:|---:|
| 2 | 81 | 27 | 9 | 126 | 243 |
| 14 | 81 | 27 | 9 | 126 | 243 |
| 48 | 81 | 27 | 9 | 126 | 243 |
| Total | 243 | 81 | 27 | 378 | 729 |

The mechanism is explicit. To reach the next exit, the payment must
first take the one onward door at the current station. A turn back
at an interior station retraces the preceding contacts to the
vacancy. Each traversed station's next door now points back along
the route. The three accepted exits thus fix one, two or three of
the six independent starting doors and leave 13 untouched. On each
accepted Z first the first payee at 13 on the subsequent X agrees
with X first on its copy. Conditioning on those exits and reversing
their order gives (1, 3, 9)/13. This conditional frequency depends
on how the openings were enrolled.

When X comes first, its own first payment to 2, 14 or 48 predicts
the next payee on each return to 13 by the cyclic order. There
are 567 launches without a return to 13, 135 with one and 27 with
two. Return selection matters. Only one initial position gives two
returns.

## 2b · Compare all six placements and both orders

Rotate the vacancy, launch, hand and accepted exits around the
physical ring. For a fixed sharp Fourier position, each energy
index has probability 1/3. Allow a positive gain for each launch
and one positive efficiency at each physical catcher. The ratio
of the first accepted count to the second would be the ratio of
the two efficiencies. Multiplying the six ratios must give one.
Within each registered position the measured product is **729**.
This excludes that common detector calibration for the finite
menu. An efficiency depending on both source and catcher, a
different phase preparation or a change of apparatus evades it.
The count comparison assumes exact frequencies for this menu.

| Which test came first | Exterior endpoints of Z from the launch backwards | Vacancy |
|---|---|---:|
| Z | 243, 81, 27, 9, 3, 0 | 366 |
| X | 258, 83, 33, 17, 3, 14 | 321 |

These are endpoints of the single added surplus, including any
further payments after it reaches a previously occupied catcher.
The table holds on each rotation. Across all 4,374 comparisons,
reversing the tests changes **612** Z endpoints and **162** first
X payees. Every directed contact has the same total payments in
both orders on each copy pair. The two ordered readings distinguish
histories which those totals leave tied.

## 2a · Advance the hand without selecting returns

The [new opening](TURN_PLAN.md) separately tests the hand at each
of the same six stations. For example, 13 pays 2 as its calibration.
Its next payee on a fresh grant would be 14. Have any one of its
three neighbours deliver a receipt before that grant. The predicted
payee becomes 48. With two deliveries it becomes 2. Three restore 14.
The readout spends a grant. The prediction uses the preceding
recorded payee and the intervening arrivals.

| Neighbours funded | Trials | Correct next payee |
|---:|---:|---:|
| 0 | 36 | 36 |
| 1 | 108 | 108 |
| 2 | 324 | 324 |
| 3 | 252 | 252 |

Both intake priorities and every enrolled delivery order are
included. Each neighbour pays away through two doors before paying
the hand. Up to five issues at the hand, counting calibration and
readout, can put at most two units into any neighbour. With three
additional grants a neighbour pays the hand exactly once. Without
those grants it pays at most twice, both times away. The exterior
stations can each receive at most twice. Their first issues lead
to distinct empty stations. This also proves the bound by stopping
at the first hypothetical violation. No outward payment can return
before that violation. All **12,672** payments match at both ends.

### Which part of the clock is missing?

Suppose a reference is assembled by mixing the calibrated phases.
Knowing the previous payee predicts the baseline position exactly.
In any finite quantum description that preserves this preparation
and measurement, the modular flow of that mixture leaves the
positions unchanged. Neighbour payments do move them. The
[reference bound](BOUND.md) gives a sharper requirement for the
paper's three-sector rotation. Even with extra hidden levels,
at most 3/13 of its reference can be supplied by preparations
with a certain phase. The missing comparison is a reference
preparation distinguishable from mixtures of the marked phases,
with the same hand measurement and a measured advance on that
reference. An independent comparison must still relate the
interval to proper time. No energy or mass unit follows here.

## 1 · Replay

Use Python 3.10 or later. Each archive uses the whole Level 1 sphere
at placement 1 and seed 1477, with the specified holdings, hand
settings and zero source masks. Each admission runs to settlement.
The [two orders](acquire.py) and [independent arrivals](turns.py)
keep every affected local book in each stage. The [reader](read.py)
follows an issue to its receipt and checks the next issue on every
single-surplus path. The multiple-grant comparison matches directed
contact counts in each stage. The [arithmetic checks](bound.py)
cover rank sorting, the Fourier control and finite error thresholds.

From this directory run

```sh
python3 -IBS read.py
python3 -IBS turns.py
python3 -IBS bound.py
python3 -IB acquire.py
python3 -IB acquire.py --reverse
python3 -IB turns.py --native
```

The last three commands need NumPy and the native C compiler.
They compare the ordinary or reversed service traversal against
the archived bytes after decompression. No scheduler index is a
clock reading.
