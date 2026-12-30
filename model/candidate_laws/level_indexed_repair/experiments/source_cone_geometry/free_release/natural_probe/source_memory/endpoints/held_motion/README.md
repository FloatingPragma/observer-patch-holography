# Does a measured source turn a released probe inward?

Two observers can record opposite changes around the same newly occupied home. On the complete Level 2 sphere, one ordinary work unit settles at home 276. Launcher 440 then sends its probe to a nearer neighbour. Launcher 258 sends its probe to a farther neighbour. Both source callers give this pair of results. An independent survey of the doors predicts both flights, including every later transfer.

| Level 2 launcher | Starting depth from 276 | First receiving depth, empty → occupied | Closest depth before first return, empty → occupied |
| --- | ---: | ---: | ---: |
| 440 | 2 | 3 → 1 | 2 → 1 |
| 258 | 4 | 3 → 5 | 3 → 4 |

Depth counts the fewest steps between homes on the surveyed contact chart. It supplies a reproducible ordering for this test. A physical ruler and a calibration of this excitation as a freely falling massive tracer remain open.

**What the observer clock records.** On Level 2, caller 26 supplies one, two or three units. The first stays at 276 and the extras escape. Launcher 78 starts at depth six. It releases at its own credit count 2111 and next receives its probe at 2112 in all three preparations. Its fellow observers' signed transfers resolve what happened in between.

| Units supplied by 26 | Units retained at 276 | Closest depth before first return to 78 | Transfers up to that return |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 4 | 756 |
| 2 | 1 | 6 | 8 |
| 3 | 1 | 6 | 8 |

With two units from caller 268 the same holding and escape door are measured. From the same count 2111, launch 78 now reaches the collector after 1,714 transfers. It receives no return. A count at 78 advances once per incoming receipt. The clock brackets identify local events. The intermediate transfers count a path, and a conversion to physical elapsed time would require separate evidence.

**Matched source and destination.** On Level 1 the same one-unit interval, from caller 66 to home 139, follows either 623 or 147 paid transfers. The second preparation includes an earlier clearing flight from 56, which changes the opening directions. Launcher 51, at depth four, first goes to depth five after the long formation and reaches the collector without a return. After the short formation it goes to depth three and returns in two transfers. Launcher 11, at depth six, goes first to depths five and seven respectively. Launcher 153 follows the identical full path in both preparations. The source endpoints and retained amount alone cannot predict all these readings.

**How to reproduce the comparison.** The [plan](PLAN.md) selects six launchers per level before examining motion, two each at depths two, four and six. Each of the 16 source preparations is replayed with its original stock, door memory and local records. A disposable copy of each finished preparation receives a single grant at the held launcher and settles freely. Six more launches test the alternative Level 1 history. The direction surveys and harmonic calibration run on separate copies. The [reader](read.py) recovers each source reading from the surveys, reconstructs all 102 flights from the signed [books](books.json.gz), and checks them against the independent door readings. A missing launch depth in its output means the first transfer reached the collector. A missing closest depth means the launcher never received its probe back.

```sh
python3 -IB acquire.py
python3 -IBS read.py
```

The result distinguishes a response to the source's repair history from a universal inward turn determined by its retained amount. OW-26 still needs a measured source that implies the relative free-fall readings of calibrated observers. [Independent source assay](../README.md) · [Source-memory theorem and journals](../../README.md)

A [live range survey on these very flights](live_ruler/README.md) locates the retained source at launch and at the first two landings. A held sixth station tests the round three-dimensional interpretation of five stations.
