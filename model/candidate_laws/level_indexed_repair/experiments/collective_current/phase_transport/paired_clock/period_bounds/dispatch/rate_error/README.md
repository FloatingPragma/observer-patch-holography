# Which clock comparison survived a longer run?

**2b · Which entries get dates matters.** Two proposed step ratios
passed through receipt 96 on bounded Level 202. With every receipt
dated in native order, 75 to 74 failed at the original tolerance on
longer books. At intake closes it passes through 159 on both books.
The records establish order. Which gaps have a physical price is open.

## The new reading

X and Y name the readers at local addresses (−5,−3) and (−4,−2).
Y records the latest X credit it has heard about. The other 83
readers retain their own books. The two columns of predictions below
use the [frozen comparison](PLAN.md), with no adjustment after credit
84. A cap of n means that we constrain the first n receipts of each
reader. No clocks have to start together.

| Opening, native priority | Y’s receipt | Upper limit on X under 75:74 | X mark recorded by Y | Equal mean steps fit all 85 books? |
|---|---:|---:|---:|---|
| 19 | 96 | 95 | 95 | Yes |
| 25 | 96 | 96 | 95 | Yes |
| 25 | 99 | 99 | **100** | Yes |
| 19 | 102 | 101 | **102** | Yes |

Both original limits held at **all 16** withheld positions 89–96.
In 15 cases the mark equals the one twelve receipts earlier plus
twelve. The equal-step control passed all eight panels too. We then reserved
a [longer comparison](PLAN.md#additional-test-after-the-96-credit-comparison).
With every offset still allowed, the original vector first fails
at cap 99 on mask 25 and cap 101 on mask 19. The latter failure
comes a credit before Y’s mark breaks its bound. Reader (−5,−4)
has its receipt 101 before X100, while X9 precedes that reader’s
receipt 8. Both have the same proposed step. Those two comparisons
alone require deviations above half a step. Equal steps with a
limit just above one half still work at cap **159** on both masks.
The [longer replay](extension.py) compares both widths.

## How much unevenness do the records force?

Compare dates for receipt k at observer u of the form

    oᵤ + k gᵤ + eᵤ(k),    gᵤ > 0,    |eᵤ(k)| ≤ J gᵤ.

The step g is a proposed duration scale. J bounds the deviation of
a **date** from a straight line in that observer’s own steps. An
interval can deviate by twice as much. Every issue and receipt
must respect local order and each issue must strictly precede its
matched receipt. Issues have no other price. Origins may change
between preparations. The comparisons concern the retained orders and
reports. They place no constraints on unobserved histories outside
these 85 books.

The numbers are **strict lower limits** on J. Every larger value is
possible. Each row allows a new fit, before the transfer test below.

| Priority and mask | 30 receipts, either step rule | 84, equal steps | 84, individual steps |
|---|---:|---:|---:|
| Decreasing, all four | 1/2 | 1/2 | 1/2 |
| Native 19 | 1/3 | 1/2 | 139/286 |
| Native 22 | 1/3 | 1/2 | 137/286 |
| Native 25 | 1/3 | 1/3 | 1/3 |
| Native 28 | 1/3 | 1/2 | 67/143 |

### What changes when the steps have to transfer?

Use one step per address across the four native-priority openings.
Minimize the largest J. Write x and y for the X and Y steps.
A comparison Xᵢ before Yⱼ requires

    oY − oX > ix − jy − J(x+y).

An opposite comparison in the same opening cancels the origins.
At 84 receipts use X74 before Y74 and Y79 before X77 on mask 19.
On mask 25 use X75 before Y74 and Y4 before X4. Together they give

    2J(x+y) > max(−3x+5y, 71x−70y).

Dividing by x+y gives a decreasing line and an increasing line in
x/(x+y). They meet at **x:y = 75:74**, forcing J above **145/298**.
That infimum is sharp. Choose step 75 at X and (−5,−4), 74 elsewhere.
The [checker](check.py) verifies all 85 books on each opening, even
through 96 receipts. For decreasing priority the same steps work
with J just above 1/2. The individual fits in the table use equal
steps or 72 and 71 at the same two groups of addresses.

At the native optimum the opposing offsets squeeze to 3/2 and 153/2
in the two preparations, respectively. These give the [predicted
limits](PLAN.md) at Y. This tests the limit of the best fits. The
same exclusions hold sufficiently close to the limit because the
excluded integer marks violate the limiting inequalities strictly.

**Why the longer run changes the result.** On mask 19 alone X102 now
precedes Y102. Combine this with Y79 before X77, keeping the earlier
comparison at X74 as well. The bound becomes

    2J(x+y) > max(−3x+5y, 25x−23y).

The best possible limit is now **1/2**, and approaching it requires
**x/y → 1**. The common equal-step construction attains this limit
through 159 receipts. Larger tolerances still admit unequal steps.
Equality follows only in this limit. At J = 5/7, used in the
[delay test](DELAY.md), 75 to 74 also fits all the receipt orders
through 159 when issues have no minimum price.

### If observers date only the end of each intake

Keep every precedence and the original receipt counts. Apply the
error bound only to a receipt immediately followed by a recorded
issue. On masks 19 and 25 through 159 the sharp lower limit for
75 to 74 is then **70/149**, below the original 145/298. The
intervening operations still have to occur in order.

The [replay](closes.py) keeps each dated receipt and its latest
dated predecessor at each other observer. Earlier predecessors give
weaker inequalities. The resulting bounds on offsets have a solution
at 70/149 with ties and none with strict order. Every increase in J
loosens each bound. On integer weights adding 1/86 per edge detects
a zero cycle, since a simple cycle visits at most 85 readers. This
is a retrospective comparison. Identifying a close uses the next entry.

## How to check the limits

The [reader](records.py) matches directed payments by ordinal and
checks the recorded marks separately. It tracks the latest receipt
at each reader that must precede each other receipt. For fixed steps
and J the inequalities above give lower bounds on offset differences.
The checker constructs offsets at the limiting value with weak
inequalities. To see sufficiency, assign each event the largest lower
endpoint among its constrained predecessors and itself. The bounds
put it below every required upper endpoint. Increasing J gives slack
to make every ordering strict by a small perturbation along the finite
order. Undated initial and final issues can be placed on the same order.

For the individual lower limits, the checker sums inequalities along
a cycle. In the two- and three-reader cases it mixes the earliest and
latest tight pair on each directed link so each reader’s mean outgoing
index exceeds its incoming index by twice the reported limit. This
cancels every origin and proves the bound for arbitrary positive steps.
For the three exceptional native rows it uses one X-to-Y comparison
and two opposite comparisons. The latter are 72 Y credits and 71 X
credits apart. Their weights equalize the two index differences.

## Reproduce

Use Python 3.11 or later. Run `python3 -IBS check.py`,
`python3 -IBS extension.py`, `python3 -IBS closes.py` and `python3 -IBS mario.py`. For native
acquisition with NumPy and a C11 compiler, run `python3 -IB acquire.py`,
then `python3 -IB later.py` and `python3 -IB extend.py`. Each verifies
its archive after decompression. The acquisition limits 116, 132 and
216 only select how much of each journal to retain. Every preparation
continues to rest. Widths 54 and 58 with opposite sender enumeration
gave identical local books and registered marks at each cut.

[Which payer sets the rate?](../inlet_clock/README.md) ·
[Joint clock and energy test](ENERGY.md)

## When individual operations take time

[Two more openings](DELAY.md) test a lower bound on the delay before
Q records a payment arriving alone. With equal operation and delivery
floors of one seventh of a mean step, the best date tolerance is five
sevenths. A faster clock admits zero waiting at the same tolerance.
[The joint sign at X and Y](REFLECTION.md) also tests whether a
positive decay measured every fourteen receipts could supply a clock.

On a separate [two-frequency experiment](TWO_RETURNS.md), the order
restricts the ratio if both periods are constant. Even
with both periods fixed, the direct travel time can take any value
between zero and half a contact interval, excluding the endpoints.
