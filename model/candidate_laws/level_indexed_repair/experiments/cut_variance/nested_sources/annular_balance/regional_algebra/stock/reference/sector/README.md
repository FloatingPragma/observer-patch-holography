# A reference selected by three actual payers

Observer 12's incoming payments selected one of three source preparations at bounded Level 202 opening 1525. Each gave donor 3 and exactly one of 9, 4 and 6 one unit apiece. In 63 successive receipts each option occurred 21 times. At the inner cut, the interior could distinguish the grant at 9 from the other two choices. Observer 4 could distinguish all three. Moving one exposure between those classes therefore has a different consequence from moving it between the two histories in the same class.

## What the observers could check

The earlier incoming tickets at 12 came in order from 27, 25 and 5. The laboratory supplied the switch wiring. On a reporting copy, 12 announced its option to 27 with one, two or three full paid turns. A payment by 44 closed the symbol. Only the actual receipts recorded at 27 drove the subsequent source grants on a clean copy. After ordinary clearance, every working home had its original one-unit reserve. Net issued work in the added journals independently identified the grants. The [plan](PLAN.md) fixed the window, switches and controls before acquisition.

After each source settlement we operated the same [exterior detector](../../exterior/README.md) on that bank. Observer 4 used the two paid marks from 13 to frame its reading.

| Optional funded home | Original setting | Additional reading at 4 between marks | Marker credits at 4 | Identical inner records among all sixteen settings |
|---|---|---|---|---|
| 9 | 1/3 | No intervening payment | 1899, 1900 | Only 1/3 |
| 4 | 2/3 | 4 pays 13 | 1899, 1900 | 2/3 and 4/3 |
| 6 | 4/3 | 4 receives from 1 | 1899, 1901 | 2/3 and 4/3 |

The first two have identical marker credits. Which payment occurred matters. At cuts 4 and 5 each of these three settings has an interior book unique among all sixteen. The [earlier paid width counter](../counter/README.md) gives a second instrument on matched original banks through which observer 0 can distinguish the single from the pair.

Starting 12's selector one credit later or cycling the wiring reproduced the 21/21/21 counts, with all 63 trials independently mounted in each control. Credit 64 of the primary drive raised the first count to 22. Holding the message from 12 still let 44 pay 27. All 63 resulting empty symbols released no grants. Observer 4 still received its closing records on those controls. The intended sector membership is certified by 27's selector record and by the source admissions.

## Four physical transfers

On a paired copy of the 63-event series, 12 changed its announcement at the first eligible receipt, before any grants. The 62 unaffected primary trials are shared controls. The four changed exposures each have their own reporting, funding and exterior journals. The table gives numbers of physically realized settings for the individual comparison arms.

| Receipt intervention | Grant at 9 | Grant at 4 | Grant at 6 |
|---|---:|---:|---:|
| Primary | 21 | 21 | 21 |
| 9 to 4 | 20 | 22 | 21 |
| 4 to 9 | 22 | 20 | 21 |
| 4 to 6 | 21 | 20 | 22 |
| 6 to 4 | 21 | 22 | 20 |

Let a unit of probability move from grant 9 to grant 4. For Shannon entropy, the derivative for a transfer from a class with initial mass p to a different class with mass q is ln(p/q). At cut 3 the two masses are 1/3 and 2/3. At cuts 4 and 5 both individual books have mass 1/3. The derivatives for these comparisons are:

| Quantity | 9 to 4 | 4 to 6 |
|---|---:|---:|
| Entropy of the cut-3 interior record | −ln 2 | 0 |
| Remaining entropy of the exterior answer given that interior | +ln 2 | 0 |
| Mean log number of compatible exterior answers at cut 3 | +ln 2 | 0 |
| Entropy of the interior record at cut 4 or 5 | 0 | 0 |

These are exact tangents at the measured reference. Taking the two actual opposite exposures at steps of 1/63 to estimate the first derivative gives **−0.69343087** instead of −ln 2 ≈ −0.69314718. The conditional exterior entropy changes by the opposite centred difference. The mean log count changes linearly over these steps. An unequal mixture within the pair has smaller conditional entropy than log 2. At cuts 4 and 5 the two perturbed entropies agree with each other to give a zero centred difference; each is slightly below the entropy at equal weights. Swapping the pair leaves the inner distribution exactly fixed.

For the 64-event endpoint the inner tangent for 9 to 4 becomes ln(22/42), and the cut-4 and cut-5 tangents become ln(22/21). Their difference is still ln 2 because the two settings within the pair retain equal exposure. This is a finite clock-window effect. There is no assumption of independent random draws.

## Why the rest of the reference can stay open

Give this three-choice sector any positive total probability ρ and its observed equal conditional weights. Assign the remaining mass arbitrarily among the thirteen other original histories. None of those histories shares any of the three sector's measured interior classes at any tested cut. On a transfer holding outside weights fixed, the inner ratio is therefore (ρ/3)/(2ρ/3) = 1/2, and the outer ratio is 1. These derivatives are per unit of **total** probability moved. Withdrawing or adding mass to the sector, unequal conditional probabilities, or admitting new histories that overlap its records would require a new calculation.

This is a finite reference for the entropy comparison from a named clock. The experiment supplies copies, message apparatus, switches and the chosen local clock interval. The implication to physical geometry still needs its independently calibrated area and matched-volume premises. [Finite sector identities](Sector.lean) · [Independent echo comparison on these source books](ranging.py)

## Replay

Run `python3 -ISB read.py` to compare the 257 native trials, every local funding balance, 4's paid answers and the entropy differences. Run `python3 -IB acquire.py` to regenerate the full paid words, including new exterior surveys on the same banks. The [books](books.json.gz) contain all four changed trials and every held or accepted original. The [readings](readings.json.gz) include prior payer identities, observer credits and each finite contrast.
