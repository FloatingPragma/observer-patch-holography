# What two repeated transfers already exclude

**2a and 2b · OW-03 and OW-27.** In two separate releases the same payment goes through twice. If its duration repeats within each release and period ratios carry, a pair of free three-level clocks cannot both give their local sectors with certainty. Seven levels in total suffice across all 520 releases under one fixed table of positive transfer times.

[Exact check](reciprocal_sectors.py) · [Signed books and packets](RELAY_PAIR.md) · [Stronger timing comparison](FIVE_RINGS.md)

## Two observations

Use the [520 single grants](COMMON_RATES.md) on bounded Level 202, opening 1477, placement zero and stock one after clearing 8,192 each at 732 and 2124 jointly. Write X for 5873 and Y for 6118. Count receipts in each book, including those before the single grant. A grant itself adds no receipt.

| Release | Transfer | Sender credits at the two inputs | Receiver credits on arrival |
|---|---|---|---|
| 4941 | X to Y | 99 and 102 from 5632 | 70 and 71 |
| 5636 | Y to X | 70 and 73 from 5877 | 99 and 101 |

On each row the two inputs to the sender agree in their signed entry and all 14 fields of the incoming packet. The same holds for the two corresponding deliveries at the receiver. The check works separately with either priority. Absolute counts and intervening history can distinguish these occasions.

Assume the two transfers on each row take equal time from the sender's receipt through handling to the receiver's receipt, expressed in common units on that trial. This makes the elapsed intervals at sender and receiver equal. Only the **ratio of the two free periods** in these units has to carry across the two releases. The transfer times can differ between rows.

## Why six levels fail

The recorded sector is local credit modulo three. Test fixed autonomous clocks, one per observer, with a fixed detector per clock. On each fresh copy stop at one chosen receipt and require the sector with certainty. No intervening readouts, kicks or extra inputs. Both see three distinct outcomes on each row. Thus each needs at least three dimensions. At three the certain sectors occupy orthogonal rays, even for a general measurement and mixed input. By the [three-ray argument](MISSED_TURNS.md#from-certain-sector-readings-to-integer-constraints), elapsed intervals are integral in local thirds of the shortest ray period. The integer is divisible by three exactly when the sectors agree.

Let the intervals in those thirds be (a,b) on 4941 and (c,d) on 5636, always in X,Y order. For periods P and Q the two equations aP = bQ and cP = dQ require ad = bc. Both a and d are divisible by three. Neither b nor c is. Indeed the first row and the return to Y's first sector in the second force a sharp X on the last stop to show the first sector again. Credit 101 differs from 99 by two.

With a bound M on all four positive integers the double ratio ad/(bc) misses one by at least 1/M². This is a precision requirement for the timing comparison, conditional on sharp sectors. Unbounded winding removes this estimate.

## A seven-level control

Take a unitary shift by one basis position per time unit on cycles of size three at X and four at Y. Start each at position zero on the first new receipt. Add these position labels modulo three to that station's first sector.

* X reads 0, 1, 2.
* Y reads 0, 1, 2, 2.

Give a transfer out of X duration 4. From Y to 5873 or 6369 use 9, and to 5877 use 6. Everywhere else use 12. This includes waits. For X each receipt gap advances one place modulo three. For Y only its own departure contributes modulo four. The three doors give increments 1, 1, 2. When Y launches it has used the first door already, giving 1, 2, 1. Either way the labels return the required sectors. The [reader](reciprocal_sectors.py) checks all 125 new receipts at X and 89 at Y. The single paths have no competing payers.

Adding a common positive multiple of 12 to every step preserves all sampled answers while the relative differences between prices tend to zero. This table violates equal round trips at Y. The [echo experiment](FIVE_RINGS.md) tests the additional timing hypothesis needed there. A counter advanced by receipt remains another explanation throughout.
