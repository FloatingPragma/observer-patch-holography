# What do the same contacts cost in the long experiment?

**The earlier work prices do not transfer.** In the [512-interval apparatus](TRANSFER.md), repeat the purchases on either side of the timing experiment. The resulting price floors fall inside the uncertainty from the phases of the first and last reports. The timing records therefore leave the optical comparison open even with equal reporting delays.

Level-indexed repair v0.1, bounded Level 202. The final law remains open. [Plan](REPRICE.md) · [Native runs](reprice_runs.py) · [Receipt checks and bounds](reprice.py)

## 2a · Six purchases per setting

Make three copies just before funding the pilot and three more after settlement. On each copy grant 96 units at one of F (62737), R (62742) or B (62832). Leave the controllers off during the purchase. Let d(u,v) count the extra issues by v when u buys. The receiver verifies each payment. For the contact between F and v use

$$q_v = d(F,F)+d(v,v)-d(F,v)-d(v,F).$$

The squared work length is $q_v/288$. Check both guide settings. All timing books must agree exactly with their original records before interpreting the new comparisons.

| Preparation | Before, R and B | After, R and B | Any purchase hits an artificial edge? |
| --- | --- | --- | --- |
| Original collar 2 | 190, 189 | 191, 191 | Yes |
| Original collar 3 | 190, 192 | 190, 191 | Yes |
| Empty surroundings, collars 12 and 13 | 190, 192 | 191, 191 | No |
| Extra residents through 24 contacts | 192, 192 | 191, 192 | No |
| Extra residents through 30 contacts | 191, 192 | 191, 191 | No |

The first attempt at extending the mesh also put one unit at each added station. Those two runs change the opening and appear separately in the last two rows. Only the empty extensions preserve the original background while containing all purchase traffic. On those extensions every recorded purchase agrees across collars, opposite enumerations and guide choices. The [earlier striped opening](../FOUR.md) gave 193 and 192. None of the new purchases reproduces that pair.

## 2b · Does the optical comparison still fail?

Keep the earlier optical price g and test the same proposed lower bound $2g(\sqrt{q_R/288}+\sqrt{q_B/288})$ in guide periods. This is a sensitivity test. The purchases are separate exposures on either side of the timing experiment.

* Before the run the floor lies between 2.000011 and 2.000012.
* After the run the floor lies between 2.000018 and 2.000019.
* The earlier prices give a floor above 2.00785. The long count permits up to 2.001953125 with equal reporting delays, or 2.0078125 with three periods of relative drift.

The new floors are still above **exactly** two. Neither exceeds the first upper limit. The earlier conditional inequality stands, but these measurements give a concrete reason to withhold its application to the long experiment. A calibration throughout the timing run, stable report delays and an independent physical clock comparison are still needed.

Run `python -IBS reprice.py`. With native dependencies run `python -IB reprice_runs.py` and `python -IB reprice_runs.py --empty`.

| Archive | SHA-256 |
| --- | --- |
| [Original collars and extra residents](work.json.xz) | `e69b932c46a93ac95ccd24f3040335e5b22b73a6f1d8051af2b20ad2c07f1c8a` |
| [Empty extensions](empty.json.xz) | `a157704cac141ab8e7ef19c0633d628d1d56c802b963bb4af87a21e3c4ed7da6` |
