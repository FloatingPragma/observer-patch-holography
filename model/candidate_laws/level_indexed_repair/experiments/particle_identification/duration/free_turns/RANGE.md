# Does the price of a return give its travel time?

**On one loop the answer is no at both prices tested** if the speed is common and each station takes a fixed time to respond. At least one leg of that loop would need to change by 1.50% at six grants or 1.36% at twelve. The other loop passes this particular comparison at twelve. Allowing handling to vary with the intake changes which observations decide the question.

This tests level-indexed repair v0.1 on the bounded Level 202 patch, seed 1477. The final law remains open. The [plan](RANGE_PLAN.md) specifies the two loops, bids, timing alternatives and decision before acquisition.

## 2a · What the stations paid

Recreate the [original single release](SOURCE.md) from the 97-grant opening. Buy one grant at 27 alone. All 32 transfers match through settlement at 207. Keep this settled account as the common starting point for the following purchases. The laboratory supplies the copies. Each station reports its own signed entries on each copy.

* Loop A runs 12 → 5 → 0 → 3 → 10 → 25 → 12.
* Loop B runs 27 → 44 → 69 → 96 → 71 → 46 → 27.

Buy n grants at each of the twelve stations separately. Count the issues by j after i buys, including issues to the collector. Call this count U(i,j). Use the work ruler in the plan. For each successive leg i to j the numerator below gives the squared length after division by 3n.

    N = U(i,i) + U(j,j) − U(i,j) − U(j,i)
    L = √(N / (3n))

The last two columns give the absolute difference between the sums of alternate lengths and that difference divided by the total length. The difference is in units of the work ruler. The percentage is the smallest maximum proportional adjustment to the six legs that can remove this one difference.

| Loop | Grants | Six numerators in order | Difference | Adjustment |
| --- | ---: | --- | ---: | ---: |
| A | 6 | 13, 11, 12, 13, 12, 11 | 0.06952124 | 1.41992% |
| B | 6 | 12, 10, 12, 13, 12, 11 | 0.07256120 | 1.50342% |
| A | 12 | 23, 23, 24, 23, 23, 24 | 0 exactly | 0% |
| B | 12 | 24, 24, 26, 24, 25, 23 | 0.06736808 | 1.36595% |

For proportional changes bounded by ε, the difference can shrink by at most ε times the total length. Shrinking the larger sum and increasing the smaller by that same fraction attains the bound. The checker rounds each square root down to a trillionth with integer arithmetic. The signed difference has less than three trillionths of rounding error. The exact zero follows by matching the two lists up to permutation. These are deterministic comparisons on these books. The adjustments say nothing about sampling errors on other preparations.

## 2b · When must the sums agree?

Use the 23 stations of the [contact clock](PAYER.md). Match each payment in both books by contact and ordinal, separately in each release. For each incoming payment from p at u, compare it with each immediate issue from u to v. Include the first intake. Every station used here issues at least once and its issues equal its receipts plus its purchase. Since a payment leaves a resident and the opening was settled, the station started with one resident too.

Test the following condition with finite positive speed c. The fixed offset φ allows a different dating convention on each directed contact.

    date(out) − date(in) = handling + L(u,v)/c + φ(u,v) − φ(p,u)

First give each u one handling time. Then allow it to depend on the complete ordered intake, the size of the outgoing burst and the slot within that burst. In this second test a given issue uses the same handling for each member of its intake. Neither model assigns a separate cost to the chosen exit. The [wider return model](PAYER.md) allows both exit and individual payer to matter.

For two paths between the same payments the offsets telescope and the elapsed times agree. The checker collects every independent cycle equation from these comparisons. It eliminates handling times over the rationals and tests whether the alternating sum of the six travel times must vanish. Each row uses only the releases named there. Equality of parameters within a row is an assumption. No payment dates are shared between releases.

| Releases used for timing | Fixed handling forces equality on | Intake, width and slot force equality on |
| --- | --- | --- |
| Twelve purchases of 6 | B | Neither loop |
| Twelve purchases of 12 | A and B | Neither loop |
| Separate purchases of 97 at 5 and 46 | A and B | A and B |

**B fails using the price records themselves** with fixed handling. Even with the richer handling model, B fails if the work lengths at either bid also describe travel in the two 97-grant releases with one speed there. The latter conclusion requires transfer across bids. The six-grant difference on A alone cannot exclude fixed handling from those price records by this test. Each equality is necessary where shown. Passing one equality leaves other comparisons to test.

**How much freedom remains?** A further check after the planned test counts all independent linear equations left on travel times after eliminating handling. With fixed handling the counts at 6, 12 and 97 grants are 1, 3 and 3. With handling by intake, width and slot they are 0, 0 and 3. In particular, at each price separately the richer model can accommodate **any positive lengths** in the immediate passage equations. This is stronger than failing to force either equality.

To see why, put all handling columns first in elimination. With zero remaining travel equations, back substitution gives real handling times for any lengths and speed. Every recorded circuit has the same number of forward and backward passages, as the reader verifies. Adding a common constant to every handling time therefore preserves every equation. A sufficiently large constant makes all handling times positive. With zero offsets the resulting positive delays integrate to payment dates along the trees. This construction uses the tested equations alone. It leaves comparisons between distinct bursts beyond those equations open.

### A short proof for B

Here is a retrospective check independent of the elimination. Name the six successive legs a through f and write V for twice a leg's travel time plus the handling times at its two ends. On a path with fixed endpoints the difference between twice its elapsed time and the sum of its V values depends only on the endpoints and contact offsets. The checker lists three pairs of paths per bid in `short_proof`. Each pair begins and ends at the very same payments. For example, when 27 buys six, start with the first payment from 12 to 27. Go out and back via 44 or via 46. Both comparisons finish at the third payment from 27 to 44. Hence Va = Vf.

| Grants | Buyer | Difference of path sums |
| ---: | ---: | --- |
| 6 | 27 | 2Va − 2Vf |
| 6 | 27 | Va + Vf + Ve − Vb − Vc − Vd |
| 6 | 69 | 2Vc − 2Va |
| 12 | 27 | 2Ve − 2Vf |
| 12 | 27 | Va + Vb + Vc − Vf − Ve − Vd |
| 12 | 27 | 2Vf − 2Vb |

Each expression vanishes. At either bid the three rows add to Va − Vb + Vc − Vd + Ve − Vf. Each station occurs once with each sign, so handling cancels. Multiplication by c/2 gives exactly the signed length difference tested above. The timing paths need the six loop stations plus 12 at the smaller bid and only the six at the larger bid.

### A tie that breaks when the bid doubles

A retrospective comparison removes the need to transfer **lengths** to the 97-grant purchases. It asks instead if the **handling** repeats across bids when the entire local sequence of signed contacts through the issue repeats. Allow it to depend on the individual payer, exit, intake, burst width and slot too. The laboratory changes the funded amount. The assumption excludes a separate response to that amount at otherwise identical contacts.

When 69 buys, start with the first payment from 44 to 69. End at the second payment from 44 to 69. The books give two paths between these payments. Each step below names the next payee and the ordinal on that directed contact.

    Via 96     96#2 → 69#1 → 44#3 → 69#2
    Via 27     44#2 → 27#1 → 44#1 → 69#2

Each path has one leg in each direction between 44 and 69. The other round trip goes over 69–96 on the first path and 27–44 on the second. Contact offsets cancel inside each comparison. Across bids the signed prefixes through the four issues match byte for byte, with lengths 6, 4, 12, 8 on the first path and 7, 4, 2, 8 on the second. The local response arguments match too. Subtract the two path equations at each bid. The handling difference is therefore the same on both occasions, in a common unit.

At six grants the two round trips have equal work lengths, both with numerator 12 per leg. Any common travel rule within this bid gives equal trip times. Hence the handling difference vanishes. At twelve grants the numerators are **26 and 24**. Any strictly increasing travel time as a function of work length now contradicts the same path equality. The function can change between bids. No linear relation or numerical speed is required. A second pair of paths when 27 buys gives the same contradiction on 46–71 against 27–44, from 12 against 12 to **25 against 24**. The [checker](range_check.py) gives both pairs in full.

**Control.** The purchase entry itself distinguishes six from twelve. A response to the grant amount can break this argument. For instance, in the first comparison an extra delay on the buyer's issue to 44 at local entry seven could compensate for the longer trip via 96 at twelve grants. This would restore this one equality. The records do not establish such a delay. The argument tests a joint interpretation of the two prices and timing paths, with no claim that a finite work distance must be a physical range.

### What can still fit at a single bid?

Allow handling to depend on the exit. Choose a constant D larger than every proposed travel time. Setting handling to D − L(u,v)/c and all offsets to zero leaves every delay equal to D. Equal delays solve the recorded cycle equations. Even conditioning just on the individual incoming contact permits the same cancellation with handling D − L(p,u)/c and offset φ(u,v) = −L(u,v)/c. These examples exhibit ambiguity in the equations. They do not measure those handling times. Distinguishing transit from processing still needs an independent timing comparison.

The [complete Level 0 comparison](../../../collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/arms/CIRCUITS.md) has its own dose range. Here the two finite bids on one bounded patch leave other rulers, other bids and the complete Level 202 sphere open. No proper time, inertia or particle identity follows.

## Reproduce

Run `python -IBS range_check.py` on the [books](range_pulses.json.gz). For a fresh acquisition run `python -IB range_pulses.py` in the native environment. The two service orders agree across all 26 releases. All five common purchases at each bid match the earlier archive including their opening cuts.

SHA-256 of the books is `aac2af329ea6427a07186d5a8d5053e20b9096693204add1808e1288d5c552f5`.
