# What does it cost to tell the two returns apart?

**2a and 2b · [Apparatus and openings](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/README.md) · [Local decisions](control.py) · [Independent replay](check.py)**

P and H can turn all four return signals without a separate diagnostic purchase. On the eight registered openings the minimum total supplement per turn is **six units on X and Y, eight on Z**. One buyer can convey the missing order by making one necessary payment early or by waiting. The [previous controller](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/local.py) spent 32 units. Both controllers turn the same individual replies at the same contacts. Their intermediate records and costs differ.

Swapping the two arms at P on Z− tests what the buyers know about the preparation. H sees exactly the same early book and makes the wrong prediction about **both** arms. Remove the assumption about their order and let P signal too. Then the minimum worst cost on the four Z− orderings is **ten on the first turn, eight on each later turn**. Here the first turn has two simultaneous funding decisions per buyer, at the fixed contacts below. The mean first cost with equal weights is at least nine and is attained.

**How late can the first unit arrive?** [A second policy](GAP.md) permits independent delivery through contact 85. P checks only one new difference of delivered dates.

**What if the start is hidden?** On a separate one-unit preparation [three adaptive sign readings](READERS.md) recover an entire branch word. One earlier payment at D fixes its position in a cycle.

**Can the order be read without a new payment from the laboratory?** On a separate opening, [a partial purchase](PASSIVE.md) makes one carried date depend on the branch. Adding or removing one unit at the buyer erases the distinction.

## Which comparison counts?

P is 0. H is 33 on Level 2 and 3 on the bounded Level 202 aperture. P pays H and arms A,B once per purchase. H pays P and arms C,D. Each arm has a near station and an outer station. A buyer counts the replies of an arm between successive triples of its own issues. The first block starts at purchase one. In each block compare the **43 individual answers at purchases 16 through 58**, then read the eight [four-sign samples](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/CALIBRATION.md) on those same answers. At matched purchases 96 later, A must give the old C answer, C the old B, B the old D, and D the old A. Repeat four times without clearing the books.

The buyers start with 1,024 surplus each, the arms with four each in the registered splits. The laboratory can add nonnegative whole units at either station of a buyer's own arms after contacts 64 and 96 of each block. Each decision is simultaneous in the sense that neither buyer can see the other's decision at that contact. Funding uses the original laboratory cuts. No observer uses a service counter as elapsed time. Only the extra units count in the cost. There is no other message or change of preparation during a turn.

## Which information reaches each buyer?

An arm's replies repeat a word of length eight. Measured from purchase 16 the two zero-offset words are `01010010` and `01001010` for the two door orientations. The openings use even shifts. If $r_j$ is the partner date on direct receipt $j$, then $r_{j+1}-r_j-1$ is the partner's sum of arm replies at purchase $j$. The [seven-sum calculation](../ARMS.md) identifies the unordered pair of words. P and H use sums starting at 16 and then 80. All inputs to their decisions are available on direct receipts 64 and **87**, including when the other local receipts from that visit are withheld. Only the first block needs to resolve an order. Each buyer can predict the partner's next ordered pair from its own previous pair.

A grant of $m$ near and $n$ outside advances an arm by $m+3n$ modulo eight. The [door balance](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/COUNTS.md) explains the weights. To check that the detector is past the transient, `dynamics` in the replay advances the two surplus counts and next doors in service order. At P the outer station pays before the near one. At H the near one pays first and answers the preceding purchase. For each orientation, role, recurrent position and split of at most ten units, the predicted word repeats twice starting at 16 and the arm returns to the predicted position by 32. The opening splits are checked separately. This suffices by composition at 64 and 96. No cheaper split can imitate another shift for 43 purchases because the period is eight.

| Required advance | Cheapest near, outer | Units |
|---|---|---|
| 0 | 0, 0 | 0 |
| 2 | 2, 0 | 2 |
| 4 | 1, 1 | 2 |
| 6 | 0, 2 | 2 |

An even shift needs an even number of units, and these are the only splits of cost at most two giving each residue. X and Y change three arms. Z changes four.

## When H knows the enrollment rule

On [these eight openings](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/CALIBRATION.md) the pair at P is either equal, ordered with B two places ahead of A, or opposite. In the opposite case exactly A replies at purchase 17 on both orientations. H can therefore order P's two words from the first seven sums. This uses a promise about the list of preparations. It needs no opening label.

P waits. If C's word precedes D's lexicographically, H pays one unit from its cheapest required correction at contact 64. Otherwise H waits too. P tests the two predicted sums against the new sums. A one-unit shift on one arm changes the sum. Seven positions suffice because every rotated word has three replies in eight, so equality at seven positions would imply equality at the eighth. When the two words coincide the order is immaterial. At 96 both pay the balance. Every arm attains the corresponding minimum in the table.

The swapped Z− control uses this controller unchanged for one request. P still turns its own two signals correctly. H interchanges its two targets and misses all eight four-sign samples. In particular this failure is invisible to a check of the unordered pair.

## When either order is possible

Consider Z− with A,B at offsets 0 and 4 in either order, and C,D at 2 and 6 in either order. At each buyer both arms must move by either 2 or 6. Which move is needed reverses with the other buyer's order. The four early books realize the crossed ambiguity. For each fixed own order the opposite two possibilities have identical entries and delivered dates through receipt 64. With no additions at the opposite buyer this order stays hidden. Interchanging its equal-geometry arms interchanges the replies, preserves their sum and hence preserves every direct date. The only route back through one's own arms carries previously delivered dates.

Each buyer must therefore spend something at 64 in at least one of its two orders. Otherwise the other cannot decide correctly at 96. On a funded arm even the first unit must be near for a minimum-price 2 and outer for a minimum-price 6. At least one of the two possible partner orders forces an excess of at least two. This applies separately to each buyer, so total cost summed over the four orders is at least $4\cdot8+2+2=36$. Even costs force a worst case of at least ten. The argument permits either buyer to use its entire available early book.

Here is a rule attaining both bounds. Each buyer signals one order with one early unit on the first arm, and the other by waiting. For opposite disjoint pairs the smaller word first is the paying order. Choose the unit needed if the partner also pays. When both pay or neither pays, the cost is eight. When only one pays, that buyer must correct the wrong first unit and the cost is ten. Once the pair has been identified, each later turn costs eight.

For general pairs, prefer a first word with a common one-unit payment for either target. Break ties by preferring an absent word in the opposite pair, then by lexical order. Equal words require no signal. If a common payment exists, use it. Otherwise use the first payment for the case when both signal, using a near unit for a zero target shift. The [enumeration](check.py) checks the decoder and a maximum of ten over **all 256 ordered even offsets** in each orientation. This last extension is an arm calculation. The native trials use the ten openings below.

## Evidence and limits

The [registered controller](enrolled.json.gz) and [unrestricted order controller](books.json.gz) each have 80 settlements. Each crosses two placements, two orientations, two intake priorities and ten preparations. Reversing traversal within a service gives identical records. Each controller matches all 2,048 four-sign samples on the eight openings. On the two swapped controls the unrestricted controller matches all 512 samples. The registered controller fails all 128 first-turn samples and is stopped after that request. The replay reconstructs the ten books and both streams of delivered dates through settlement, then checks the decisions on truncated local records.

Run here with assertions enabled. The first command uses the standard library. The other two regenerate the archives with the native service and NumPy.

```sh
python3 -IBS check.py
python3 -IB collect.py
python3 -IB collect.py --enrolled
```

The result fixes a cost for a specified controlled operation. A [classical memory model](../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/CALIBRATION.md) still fits. The funding mechanism, contacts, drive and choice of readings remain supplied. These purchases do not calibrate a physical second, a quantum phase or a freely evolving matter clock.
