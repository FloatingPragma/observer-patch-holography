# Does erasing a payment give the same readings as omitting it?

**2a and 2b · OPH-15 and OW-26.** Give one grant each to 0, 7 and 33 in that order. Compare the first and last payments with a second run in which 7 never receives the grant. On the balanced 54 openings, the joint distribution of work counts is unchanged. Yet 0's grant ends at 33 and 33's grant ends at 7 in **three trials with the middle grant and six without it**.

[Native books](omission.json.gz) · [Exact reader](omission.py) · [Signed area and work calibration](PATHS.md) · [Restoring surveys](LOCAL.md)

## An observer test

Use the [same Level 2 mounting](PATHS.md#which-readings-are-shared), seed 2026, reversed priority, after the known warm-up. Each buyer gets a single cleared grant. Record the path of issuing homes ending in a numbered payment to the collector. Each home keeps entries in local order and counts incoming receipts on its own clock. For each trial the laboratory supplies the ordered buyer list. The reader matches directed tickets on the four signed books, consuming the next local grant of each buyer in the given order. It opens the laboratory cuts only afterwards to verify this reading and the preparation.

The openings are the 54 recurrent next-door tuples in order 0, 7, 33, 65. They are determined by the previous issues in the four books. Each of 71 native banks visits them once each for its own test, using known connecting grants between trials. Balance here means equal weight on these 54 starts. There is no sampling error in this finite census.

Use every nonempty order of distinct buyers, 64 in all. Compare deleting any nonempty subset of entries from the reported result with physically skipping those grants. Keep the inherited order and the same preparation weights. Checking one deletion at a time on all lists suffices by iteration. This is the comparison in [PC-11460](https://openrsi.foundation/openrsi-physics/data/records/PC-011460.json) and [Qian's partial solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/6746). Here the instrument is a particular payment procedure. The choice of which data a buyer reports matters.

* For the **work** of each grant, its number of issues, all 568 comparisons including empty retained lists agree at balance. The joint distributions even agree after permuting buyers back into label order.
* For the **terminal home** the discrepancy above is visible without door numbers. Each buyer alone has the same law in either arm. Indeed any fixed prefix permutes the 54 openings. Thus three different buyers are the shortest test of deletion at balance for these path readings.
* For the **signed turns** defining the area, the retained pair $(+1,-1)$ occurs once with the middle grant and never without it. At opening 2210 the first path is $0,65,0,33$. The middle path $7,0,7$ changes the last path from $33,0,7,0,65$ to $33,0,65$. The earlier [entropy law](PATHS.md) concerns measurable changes. Removing the middle intervention changes which area is measured.

These were predictions before acquisition. The classification below uses the same records retrospectively.

## Exactly which extra readings can accompany work?

Consider a fixed deterministic report by each buyer about its own path, always retaining work. It may use the buyer label and the numbered path, independently of position in the order or any other measurement. The following are the finest such reports at balance. Any passing report is obtained by merging bins within the indicated lists.

| Comparison required | Extra data when buyer is 0 | Extra data when buyer is a leaf | Total bins across buyers |
|---|---|---|---:|
| Deletion in all orders | First leaf for work 4, 6 or 8 | For work 5, whether payment returns to the buyer | 25 |
| Deletion and agreement after aligning different orders | First leaf for work 6 or 8 | None | 20 |

For necessity, consider a single bin of one buyer at one fixed work. Collapse the other buyers' reports to work alone. For each retained list including that buyer, at each assignment of the other works, take the vector of count differences by path under deletion. The bin indicator must have zero dot product with each vector. For the second test also compare each order with the sorted one. A work class has at most six paths. Enumerating its binary indicators gives exactly the unions of bins displayed above. For sufficiency the reader then checks the indicated refinements **together** on all lists.

This difference already matters to two buyers. With the 25 bins, work 2 at 0 together with work 5 returning to 7 occurs twice in order 0,7 and once in order 7,0. Among the 24 four-buyer orders there are eight distinct distributions after aligning labels. Deletion alone leaves this order effect possible. With the 20 bins, all orders are projections of one joint law.

## Can changing the preparation hide the difference?

Write $w_s$ for the initial weight of opening $s$, independent of order. For each deletion and each retained tuple of outcomes put a row in a matrix. Its entry at $s$ is the indicator of that tuple after erasing the entry minus its indicator after omitting the intervention. A common preparation passes exactly when its weights are nonnegative, sum to one and lie in the kernel. The reader uses exact rational elimination.

* For work alone the rank is 35. For the 25-bin comparison it is 38. Balance passes both.
* For **signed turns** the rank is 45. The following nine distributions form a basis for the kernel. They have disjoint supports, so every probability distribution in the kernel is a convex mixture of them.

| Weighting within row | Next doors of 0, 7, 33, 65 | Leaf with both signs |
|---|---|---|
| Equal | 0000, 1010, 2100, 2102 | 65 |
| Equal | 0012, 0022, 1021, 2121 | 33 |
| Equal | 0202, 1111, 1211, 2201 | 7 |
| Any single one of the six | 0002, 0102, 1011, 1012, 2101, 2111 | None |

The reader checks all nine already pass for the **entire list of issuing homes** with only the collector door number dropped. This implies they pass for signed turns, proving the basis assertion and equivalence for this deletion test. In each four-opening group 0 gives one positive turn once. The listed leaf gives one positive and one negative once each. All other single-buyer sweeps vanish. In particular a sweep of two turns or more at 0 excludes the whole family. Balance gives such a sweep on 6 of 54 starts.

Adding just one bit to the turns, whether the first or second collector outlet was used at the terminal home, gives rank **54**. Reporting the terminal home and its outlet also gives rank 54. In either case no choice of common preparation can make these single-grant instruments pass. Choosing the weights separately for each order would change the question.

There is a [sharp prediction](SUPPORTED.md) for the extra bit. If signed turns pass all deletions, a prior grant at 0 increases the second-outlet frequency by at least 1/6 for some leaf buyer. Mixing the three four-opening groups equally gives exactly 1/6 for each leaf. The [separate reader](supported.py) checks this using the same banks.

[Three middle deletions](VARIATION.md) guarantee a difference of at least 1/17 in total variation on one of the three tests of turns with the outlet bit, for every common preparation even if the turns themselves fail deletion.

## What works for every opening?

With the bare grant, any path report passing deletion at **every** opening is constant for each buyer. For a buyer $j$, prepending any other buyer $i$ must leave the report unchanged at every opening. The three other grants generate all 54 openings from 0000, as checked by traversal. Iterate the equality for these individual maps. This uses only pair comparisons, even though the algebraic argument may compose a map repeatedly.

Now implement each reading by **one grant followed by a fixed list of further grants**. Report the first path. For all four choices use exactly the following six grants, moving one occurrence of the selected buyer to the front and keeping the rest sorted.

$$
 0,\ 0,\ 0,\ 7,\ 33,\ 65 .
$$

The reader checks the following counts in every one of the 216 trials. Each home completes full turns of its three doors. Together with clearance, this restores every later path response. The four first paths distinguish all 54 openings, since each buyer's first issue gives its own next door.

| Per slot | 0 | 7 | 33 | 65 |
|---|---:|---:|---:|---:|
| Issues | 6 | 3 | 3 | 3 |
| Receipt ticks | 3 | 2 | 2 | 2 |

**Minimality in this class.** The grant maps commute and are permutations on the measured openings. For each buyer there is a possible numbered path occurring at just one opening. To preserve even one other buyer's full path at every opening, an inserted fixed list must fix that singleton opening. Commutation and transitivity then force it to fix them all.

Consequently each home completes an integer number of turns. In any nonempty restoration each home turns at least once, since a turn at any home sends a unit to every working neighbor. Write $a$ for the turns at 0 and $b_i$ at each leaf. Conservation gives grant counts $3a-\sum_i b_i$ at 0 and $3b_i-a$ at each leaf. Thus the total is $2\sum_i b_i\ge6$. At equality all $b_i=1$, and $a$ is 1, 2 or 3. Matching all receipt costs across buyer choices fixes $a$, since each leaf receives $a$ ticks. Only $a=2$ lets all four buyers start. The [211 shortest restorations](LOCAL.md) comprise 90 orders with $a=1$, 120 with $a=2$ and one with $a=3$.

**Timed control.** In three more banks use slots starting with 0,7,33. Compare with 0,0,33 with the middle slot unreported, and with 0,33 omitting it. All 54 pairs of retained paths agree in all three arms. The first two arms also match the receipt advances at slot boundaries. Actual omission saves one slot of ticks. Local funding records still distinguish a replacement from an omission. Thus the complete clocks and books contain more information than the reported paths.

This identifies a shortest common implementation and a control on the reference aperture. The apparatus supplies the intervention list. The comparisons establish neither quantum instruments nor a physical elapsed-time scale. In particular order dependence with the 25 bins occurs on an ordinary finite preparation mixture.

Run `python3 -IBS omission.py` here or `python3 -IB omission.py --acquire` in the reference environment to repeat all 71 banks.
