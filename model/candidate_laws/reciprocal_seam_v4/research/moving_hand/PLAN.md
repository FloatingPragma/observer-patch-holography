# Can motion and the controller use one exchange price?

L and R take the opposite accepted outputs of the [compensated
source](../fixed_flight/README.md) at drop 18, one arm per run.
Retain the source flags, the other arm and all detector failures.
Use one excess in an empty apparatus. The exposure starts after
loading. Each holder counts its own continuing records, including
waits. Compare the release, side, setting, stop and terminal record
on matched copies. A control position is a port, never a clock tick.

## Construction

Give each of the 16 A,B pairs two seats per bearing in each bank.
Each seat has 32 addresses and a cyclic hand with 20 positions.
Every edge of the enlarged guide gets the same positive exchange
price as a neutral v4 dimer. Hold every edge on for the exposure.
The two edges of a binary mixer carry unit signs, with the opposite
sign on the 11 entry. Alternate mixers and single outgoing links.
The latter apply the following operations on the records.

* Mix address bits 0 through 4 in order. At the fifth exit route
  the first five addresses through the bank sign, the next five
  through one complete angular matching each, then five through
  the internal bridge and five through the onward bridge. Use
  the signs of the [fixed guide](../fixed_flight/READING.md).
  The remaining twelve addresses split evenly between signs.
* Undo the bit order. At the tenth exit give address zero phase i
  and all other addresses phase −i. The reverse link conjugates
  the phase. Other single links preserve the seat and address.

The coherent routes and compensated electric writes are supplied.
This is a distinct, continuously active graph. Test it against
the scheduled exchange on an isolated equal-price contact. Do
not assume agreement on overlapping contacts.

## Prediction and exclusions

Calibrate the exchange with one neutral contact. Use the largest
and second largest sum-port frequencies P and Q at release.
Set r = 1 − √(Q/P). Predict the work above a zero-turn bypass at
wave index k, without a charged clock or a work reading, by

    x = (5/32) √(r² + 4 sin²(π k/16))
    θ = asin(x)
    E = g (1 + √2 − √(3 + 2√2 cos(θ/10))).

Test the minimum over the whole one-charge graph, including
unobserved addresses. A cheaper mode defeats identification of
the measured line as the minimum. Report all ties. Compare the
gap with two independent records, the odd counts on the two
kinds of links and interference with a parked copy. Include the
common work of the hand. A shared shift that the bypass cannot
detect must stay explicit.

Start at hand and address zero in A. Use four coherent averages
over delays 0 through 1023 against the bypass. Keep the reject
branch at every stage. For k = 0 read the phase at count 65536.
Reserve waves 2, 5 and 8 at count 1024 and all sixteen A returns
after a localized release at counts 8192 and 16384. For the latter
use the original hand, address and input channel as the detector.
Test both charges. Bound the total probability of count error
by .01 over the simulation. Use independent random streams from
seeds 1627 for calibration and 1637 for tests.

Reverse the sign of one lane of each bridge. The rest test should
miss this change while the travelling tests should detect it.
Remove the quarter turn separately and look for a cheaper mode.
Neither control changes the seat counts or the wiring. Check the
finite branch calculation against direct propagation on the graph.
The tests concern a simulation in phase units. They supply no
conversion to laboratory mass.
