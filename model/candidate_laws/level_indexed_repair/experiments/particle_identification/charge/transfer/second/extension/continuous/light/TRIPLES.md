# Which detector predictions survive changing the guide?

**Every guide that passes all three catch tests sends the next pulse to the same three named detectors, one per sign.** There are 18 such assignments of the ready doors. On four of them the negative detector receives its first payment from a different neighbour. [Finite enumeration](triples.py) · [Original catches](../README.md) · [Pulse preparation](PLAN.md)

## 2a and 2b · One opening for three preparations

After filling 32674310, retain the 28 occupied catch stations of the [original price panel](../books.json.gz). Vary all 28 initial doors. Keep Y = 32674307 vacant and aimed at 32674310. On separate copies of each opening allow one grant at any of the 28 stations. Require each sign to be attainable on that same opening, with all changes measured against the corresponding blank. At every catch payment the whole changed ternary inventory must lie within four working contacts of the new recipient. Y must receive its first payment from 32674310 on transfer 15. No pulse readings enter this selection.

Now let one unit arrive at Y from 32676868 on either prepared approach, leaving the 28 caught stations untouched until Y pays. Exactly one of the three detectors receives any new payment during this continuation. Its first such receipt is its own credit 1. The table counts matched transfers from Y, including Y's first issue. It uses no elapsed time.

| Catch sign | Detector | Transfers to first receipt | Final vacancy | Transfers to vacancy |
|---|---:|---|---:|---|
| + | 32674328 | 5 | 32674328 | 5 |
| − | 33360900 | 7 on 14 openings, 11 on four | 33363992 | 19 on 16 openings, 21 on two |
| 0 | 33360898 | 7 | 33360898 | 7 |

Observer 33360900 receives from 33360903 on the shorter approach and from 33363971 on the longer one. These are finite predictions, counting distinct settings with no probability assigned.

## 1 · Why the search is exhaustive

One surplus forces the next payer. Branch on three doors only on a station's first issue. Later issues advance cyclically. A contact into a vacancy stops the catch. The combined source and rail roster has only one contact with the 28 workers, 32676864 to 32676871. Entering there would lead through 32676868 to Y. On the other mounting, the two unused doors start at zero, sending first through 32676866 to 32676889 and then along the selected rail to 32676868. Neither excursion has the required last payer. After the pulse reaches Y, the checker verifies separately that every continuation stays off both approaches.

There are 10 positive, three negative and 62 neutral admissible paths. Equating the initial doors on their overlaps leaves ten compatible triples, all from the original donors. Six triples fix every door. Four leave only 33363981 unused, with all three choices possible. This yields $6+4\times3=18$ distinct openings.

Requiring all three preparations matters. Fill the vacancy at 32674310 by buying the next payment at 32674309. Its door advances from 1 to 2 without changing its local inventory. The negative and neutral catches are unchanged, but both pulses now reach 33360898 in five payments. The positive catch no longer qualifies. The observations constrain this family of prepared guides. A response to the signed inventory alone would still have to distinguish the two surviving signs.

Run `python3 -IBS triples.py` for the archive-based enumeration.
