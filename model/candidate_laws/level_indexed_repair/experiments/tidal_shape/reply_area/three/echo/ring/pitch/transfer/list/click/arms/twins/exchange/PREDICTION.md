# One chart for eight observers

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.**
Can one local field model in a stationary 3D laboratory predict the entire record when the pulses are uneven? This is the prediction before collecting the 256 trials. Run `python3 -IBS uneven.py`. It reads the [apparatus](../../plan.py) and the [proposed dynamics](fit.py). It has no input journal.

## What is fixed

Use [the same opening](SIX.md). Put 8, 21, 38, 23, 10, 3 around a regular hexagon of side one, 19 a unit above 8 and 40 a unit below 23. Each link carries one directed mode each way. The unused doors lead to separate outputs. There is no propagation between unconnected positions. Assume the laboratories are at rest in this chart, with a light speed of one. This puts all live links at one flight unit. The arrangement and units are hypotheses. There are no surveyed transverse lengths in this test.

Each laboratory counts arrivals. Each occupied outgoing mode carries a unit and the two latest sponsor counts known locally. The receiver keeps the later of each count and advances its own if registered. It orders simultaneous arrivals by the installed priority. Give the receiver one unit to respond. After any emission it must also wait four units from that emission before sending again. At the earliest eligible opportunity it sends available units in door order, keeping one, up to three in a batch. A backlog can keep it active without new arrivals. Grants triggered by a receipt join at the end of that intake.

The two sponsors set the origin and relative start for this experiment. Give 19 its 600 at zero, 40 its 600 at two. Stop just before 800, after 200 turns each. Supply the opening unit four units before zero at 10 directly or through 3. Dates are coordinates for comparing local records. No clock is read from the kernel.

## What will be checked

For shifts 3 and 11 give each worker one unit at receipt 30 plus three times the shift, doubling the threshold at 8 and 23. The second command redistributes the two units at 10 and 3 to 3 on the direct opening or 10 on the other opening. The two commands, both openings and both priorities are tested.

At 8 and 23 buy three more units each, one per indicated receipt threshold. Start from 114 and 117 respectively plus six times the shift. Add the offsets in the table. At 23 also add zero or one independently at each purchase. At 19 start from receipt 42 plus twice the shift and stop separate copies at the three offsets. On each copy let 19 send alone up to its first refusal.

| Sequence | 8 | 23 | Stops at 19 |
|---|---|---|---|
| Uneven | 0, 11, 46 | 0, 11, 46 | 0, 4, 16 |
| Staggered | 0, 31, 51 | 0, 33, 48 | 0, 12, 18 |

The [forecast](uneven.py) commits to every signed local entry at all eight sites, all reports at 19 and 40, each purchase position and amount, and all 768 stopped words with refusal. One discrepancy fails this exact test. The SHA-256 of the predicted array is `307deed66d536fddea3b29d353b1bbd895a66dc9e754700d49049acf56d3728b`. The altered chart triples transit times with all other constants fixed. The choice of fit used earlier trials on the same opening. A pass on this test would establish consistency for these readings. Physical stress, curvature, quantum interference and a conversion to seconds remain separate questions.
