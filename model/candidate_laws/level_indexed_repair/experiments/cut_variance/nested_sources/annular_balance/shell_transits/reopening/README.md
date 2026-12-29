# Does the donor difference survive holding the return at 34?

**Yes, for 57's descending-order ticket interval.** On bounded Level 202 opening 1502, 57's issue to 34 and the later 34→57 payment were separated by two versus one receipt ticks after the earlier donor was changed from 0 to 3. Holding 34 until observer 36 delivered a separate payment changed those readings to three versus two. The difference remained one tick in both bystander backgrounds.

We restored each of the [eight original inner-layer survey prefixes](../README.md) and stopped after the admission to 34 whose next ordinary door would pay 57. Observer 34 had credit 1923 and one unit available above its resident reserve. Three matched continuations used the same deposit. In one, 34 went first. In another, 36 made a funded full three-door turn first, then 34 reopened. A third ended with the deposit still held at 34. Paying 36 caused exactly one additional receipt at 57 and none at 34. The two completed branches gave the same total new work to 57 and paid the same two tickets in opposite order.

| Caller order | Unit held at 34 entered from | Earlier donor | Original issue at 57 | 34's return, immediate | 34's return after the marker |
|---|---:|---:|---:|---:|---:|
| Descending | 19 | 0 | 1915 | 1917 | 1918 |
| Descending | 19 | 3 | 1916 | 1917 | 1918 |
| Ascending | 57 | 0 | 1915 | 1916 | 1917 |
| Ascending | 57 | 3 | 1916 | 1917 | 1918 |

All dates in the table are on 57's own receipt clock. The issue is 57→34 ordinal 640 and the return is 34→57 ordinal 642, both with payload 31. In the descending-order absorbing control 57 still recorded credit 1917, this time from 36→57 ordinal 641, while 34→57 ordinal 642 was absent. A receipt date alone therefore cannot identify the arrival. Reopening delivered the held unit from 19. In ascending order the unit originally issued by 57 really returned to 57; its interval remained the same across donors under both service choices.

Holding the deposit does not reroute it. At this cut 34's next payable door leads to 57. A permanently absorbing 34 retains the unit throughout the observed window, while 36 provides a physically distinct arrival. These comparisons test service and observer-clock timing. They do not calibrate a force or flight length.

Run `python3 -IB check.py` with NumPy to check all 24 continuations. [Plan](PLAN.md) · [Paid records at the intervention](records.json)
