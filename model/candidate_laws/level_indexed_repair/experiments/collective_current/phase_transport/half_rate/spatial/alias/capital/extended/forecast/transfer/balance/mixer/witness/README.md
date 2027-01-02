# The sender keeps the same readings across the split

**2a and 2b · OW-03, OW-30.** Change the right launch, with both grants in place. The receiver D gains an intake in one preparation. At the sender W, **all nine issue dates agree on every clock determined by W's own signed history**. No assumption of equal tick lengths enters that comparison.

[Replay](read.py) · [Mixer preparations and receiver](../README.md) · [Blank calibration](../../../tempo/README.md) · [Three-contact test](../../../../../../../../../../../../../openRSI/thermal/shells/THREE.md)

## Read W first

Pair the two right signs with level, scan, left and middle choices, cut and delay fixed. There are 240 pairs on bounded Level 202 and 144 on complete Level 5, including repeat scans. W is 65255 or 1623. V is its neighbour 65250 or 1620. Neither receives a grant.

* At W, V and their three other neighbours excluding D, the two copies agree byte for byte on each station's own launch tickets, starting data, cut history and full recorded continuation. This includes payloads. It does not include histories other parties could communicate later.
* At W and V every six entries from the cut, through 54, include one payment each way with every neighbour. W's last entry in block $j$ issues to D. Its dates by entries, credits and intakes are $6j,3j,2j$. Even counting only transactions with W's **other two neighbours** gives $4j$. V's payment numbered $j$ reaches W at intake $2j$.
* The control can distinguish histories. In the 320 simultaneous trials, removing the left grant changes W's first 54 entries every time. Removing just the right grant changes them 64 times, all on Level 5.

## What a calibrated comparison adds

Take $h=5-a+d$ from the [split rule](../DELAY_PLAN.md), with $a$ middle launches and $d$ additional primary payments. At $h-1,h,h+1$ W receives from V alone and then pays D alone. Time those **three intakes at W** using other transfers. Exclude D and the right grant station from the trial graph. Use the full blank for each mounting, with $q$ half the first intake gap of its left reader.

Assume the [current payer set comparison](../../TIMING.md) transfers, including at the left grant station. Match directed ordinals and payloads. A certified passage from the intake preceding an issue to the destination intake costs $q$ after offset correction. A certified pair of destinations of one burst costs zero in date difference and uses two payments. Reverse steps subtract. Offsets cancel on return to W.

Both gaps equal **$4q$ in all 768 trials**. The same holds for departure gaps if W waits the same time after these three V-only receipts. The shortest paths in this graph use the following numbers of payments.

| Mounting | Before $h$ | After $h$ |
|---|---|---|
| 202 | 240 × 10 and 240 × 18 | 240 × 6 and 240 × 10 |
| 5 | 288 × 6 | 288 × 6 |

All 816 gaps with a six-payment path admit $W\leftarrow V\to Y\to B\to Y\to V\to W$, with Y at 65273 or 1643 and B the left grant recipient. The first two legs cancel. W sends only to D after the starting intake, so no exterior path can start with a positive passage. Four net forward steps therefore need at least six payments.

**History control.** Withhold B's issues too. Only 188 of 1,536 gaps retain a path, all on Level 5. Also require every single passage's sender history through its burst to match the unmodified continuation, keeping shared departures. Zero paths remain. This limits the certificate. It leaves history-dependent durations open.

## Now compare D

For the same three tickets, D's entry gaps are $(6,g)$ in one copy and $(g,6)$ in the other. Here $g=8$ on Level 202 and $7$ on Level 5. The endpoint entry numbers coincide. D's intake gaps are respectively $(1,2)$ and $(2,2)$.

Write $r$ for the fraction of W's three-date span preceding the middle issue. Every increasing clock based on W's local history gives the same $r$ in both copies. Constant delay with even a separate positive affine clock conversion per copy would require **both** $r=6/(6+g)$ and $r=g/(6+g)$ on D's entry clock. For variable delays the middle residuals are $6-(6+g)r$ and $g-(6+g)r$. At least one delay range must be at least $(g-6)/2$, one entry or half an entry respectively. Even a common increasing regraduation of D's entry numbers leaves the middle fractions unequal.

Thus an intake split can leave a lasting count difference. These finite records establish no permanent frequency change, and the residual can reflect the choice of clock or handling. Run `python3 -IBS read.py` here.
