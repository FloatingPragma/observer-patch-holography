# Which responses could measure work?

**Matched probes can distinguish two reversible inputs. They cannot by
themselves assign those inputs distinct fixed momentum changes under
the energy test below.** These Level 202 comparisons use prepared
support and matched copies under level-indexed repair v0.1. The
[continuing test](README.md) removes the copies for single launches.
The physical momentum calibration remains open.

## 1 · What the grants change

Use the [earlier calibration](../README.md) of 320 recurrent responses.
A probe is one grant to a ring station. Its first exit and the new
response are known from the paid shots. In the calibrated coordinates
modulo 40 and 8, the six translations are (1,0), (39,1), (36,3),
(29,0), (11,5), (4,7). A full turn pays each neighbour and one
catcher. Three additions at a station thus give the same response
change as one at each neighbour. Keep the first coordinate modulo five
fixed. This is the earlier alternating signed residue, distinct from
the two entry groups of the continuing test.

Using position strings for grants, A = 0013 and B = 0114 give
(30,1) and (10,7), opposite translations of order eight. Rotating
the positions gives five more such pairs. Enumeration of nonnegative
batches of equal size gives 0, 0, 0, 0, 18 distinct sign-preserving
changes with a distinct inverse available at the same cost for sizes
zero through four. A and C = 1124 already span all 64 changes within
one residue. A third independent order-eight coordinate would require
512 responses within it. These are counts of detector responses, with
no implication for spatial dimension.
[Plan](PLAN.md) · [Enumeration](translations.py)

## 2a · Why the catchers matter

Use one resident on each ring station, vacant catchers and ordinary
clearance between batches. After each sequence, try two successive
probes at each station on six matched continuations. The [first
comparison](read.py) assumed isolation. When the inward door is third,
44 of 320 AB tests and 44 BA tests disagree with the isolated probe
prediction. A catcher can pay back even during a probe.

Let Y(q,g) count exits from response q for a vector of grants g,
stopping each surplus on leaving the ring. If the inward door is
the d-th issue, a vacant catcher receiving n units returns
max(0, floor((n+2−d)/3)) to its neighbour. Call this componentwise
function R. Verify that no other station pays into a catcher on
these runs. The cumulative outward counts x then obey

    x = Y(q, g + R(x)).

Start with zero returns, process all outstanding grants, enqueue the
newly funded returns and repeat. Every round is legal. The
[fixed firing counts](../../../../../../RULE.md) permit this order.
Every partial result is bounded by any solution, by monotonicity of
each fixed issue list. Settlement gives the least solution. A larger
solution could count a closed chain that supplies its own first payment.
The argument concerns totals. Local words need their actual order.

The [reader](feedback.py) predicts both initial settings on all
7,680 comparisons. If we check just the isolated balance with the
observed returns, 92 post-launch readings each allow two responses.
The [two-probe check](resolve.py) separates all 320 in each of 729
settings. A catcher can first pay back on hit one, on hit two or later.
A single surplus making that payment must leave the catcher before
it can return. Its next visit there stops that flight. A second grant
can add at most one more visit there before stopping, short of the
three further hits required for a second refund.

For the [held comparison](FEEDBACK_PLAN.md), place the inward door
second and rotate the launch by one through five positions. The
[forecast](challenge.py) was committed before acquiring the
[second series](second.json.gz). All 3,840 sets of six preparation
counts and twelve six-catcher probe reports agree, including 887
preparations with a return. Given the matched blank and the menu,
the even catchers uniquely predict the odd reports in 3,713 cases
and leave 127 ties. Reversing the panels gives 3,726 and 114.
No observed report is excluded.

## 2a · Two energy tests

At uniform enrollment a translation permutes the 320 responses. Its
marginal distribution loses the input. Compare against a matched
blank instead. Across the 3,840 probe slots, one A changes 3,124
first exits and two As change 2,656. For any fixed nonnegative
slot weights, the triangle inequality and reindexing bound the
two-step cost by twice the single cost. This excludes a proportional
kinetic-work reading for equal nonzero additive momentum steps from
rest under the [positive-mass dispersion hypothesis](../../../inertial_work/README.md).

The [second test](TURN_PLAN.md) allows an arbitrary common energy
reader on the post-launch probe counts. Let S(W) denote squared
energy after word W. Assume one unchanged mass, a common initial
momentum and fixed additive impulses a, b, x, y, u in momentum times
speed units for A, B, X = 0033, Y = 1144 and U = 0011. Expanding
the squared norms gives

    S(AA) − S(XU) + S(BB) − S(YU) + S(XX) + S(YY) − 2S(AB) + S(UU) − S(XY)
      = 2|a−b|² + |x−u|² + |y−u|² + |x−y|².

The [paid counts](turns.json.gz) tie AA with XU and BB with YU on
all 320 openings, AB with XX and YY on 234, and UU with XY on 99.
All four ties hold together on 81, covering every residue. On any
such opening the common reader forces a = b. With uniform error ε in
squared energy it instead forces |a−b|² ≤ 5ε. The [coefficient
check](turns.py) also tests the half-turn and three-batch alternatives.
Adding preparation exit counts leaves **zero** openings with all four
ties together. The obstruction is specific to the stated reader and
dispersion assumptions.

## 2b · Recovering six unreported clocks

Read the response before and after the batch using the matched blank
and the probe dictionary. At each station the two calibrated doors
give the final partial turn. Subtract its radial payment, if present,
from the catcher's receipts to get the full turns. This determines
each directed issue count. Sum the incoming payments for the clock
and subtract that sum from issues to recover external funding. The
[blind reader](inverse.py) scores both ends of each predicted transfer
against the inner books only after reconstruction.
[Protocol](INVERSE_PLAN.md)

| Recorded comparison | Cases including blanks | Interior credits |
|---|---:|---:|
| [First and third door](books.json.gz) | 7,680 | 143,878 |
| [Second door](second.json.gz) | 3,840 | 58,393 |
| [Energy comparisons](turns.json.gz) | 7,040 | 129,718 |

The totals include shared prefixes, 1,280 blanks and replicated
preparations. They count checks, with no independence assumption.
Equal totals can hide different orders. The [clock test](CLOCKS.md)
uses the order separately.

## Replay

Run each reader from this folder with `python -IBS`, in order
`translations.py`, `read.py`, `feedback.py`, `resolve.py`,
`challenge.py`, `turns.py`, `inverse.py`.
For native reacquisition with NumPy and a C compiler, run
[`python -IB acquire.py`](acquire.py) once without flags, once with
`--holdout` and once with `--turns`. Each checks the compact journals
against the stored series and compares collar widths five and eight.
