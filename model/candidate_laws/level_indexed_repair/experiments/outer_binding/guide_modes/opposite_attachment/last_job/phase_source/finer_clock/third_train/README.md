# Timing 195 against a separately funded source

On the same two [short releases](../README.md), 240 counted arrivals from a third station, 293. It could place **every one of 26 successive marks at 195** between two consecutive arrivals in its own book. The 25 intervening periods spanned **31 or 32** arrival bins each. Across the two preparations, the second science return differed by three bins on 195’s clock. Relative to the first return on each preparation, it differs by **94 bins** on this third instrument. [Forecast published before acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/84919b7020015790306997229aa9c0b42aecdd47/model/candidate_laws/level_indexed_repair/experiments/outer_binding/guide_modes/opposite_attachment/last_job/phase_source/finer_clock/third_train/PLAN.md)

## What 240 counts

Before any clock marks, 293 receives 7,379 grants in a single deposit. A supplied shutter permits 47 ordinary issues at 293 for each group of science service. Its own rotating doors send 2,460 of the payments to 240. Call each such receipt **X**. Receipt of X releases two grants from a separate escrow at 240. Using those two grants and the incoming deposit, 240 makes three payments. One reaches 195. Collectors take the deposits after recording them. Each full relay turn restores 240’s door. The motor at 293 receives its entire operating budget at the opening.

Both earlier pilots retain their own funding. Each old mark costs three grants, at 195 every second permission and at 240 every fourth. The first science payment from 195 opens a separate one-grant reference escrow at 240. Observer 240 pays its first reply and launches the reference. The second science return arrives at 195 from 242 and the reference from 152. After each of these three arrivals 195 buys a six-grant notice that can be identified separately from its clock marks. The laboratory installs all three permission programmes on the same service sequence. The two older pilots can continue while the new source waits behind its shutter.

For each mark at 195, 240 records the last X whose relay has already arrived at 195. It also records the payment **from that mark** before the next X. For a science or reference arrival, the return notice supplies the upper comparison instead. These are signed transfers in both observers’ books. A bracket therefore concerns the event at 195 itself, even when 240 receives its report later. All readings below use only the ordered receipts and locally dated purchases. Service permissions do not enter the clock reader.

| 195’s short release | Third-clock bins to second science return | Third-clock bins to reference | Bin gaps of the 25 successive periods at 195 |
| --- | ---: | ---: | --- |
| 356 | 674 | 768 | 17 of 31, 8 of 32 |
| 358 | 580 | 768 | 17 of 31, 8 of 32 |

The count starts in the X bin of the first science return on each release. Each 195 period in this window contains at least 30 complete X periods and fits inside 33. This is measured relative stability with respect to a second source of paid signals recorded at 240.

## What the controls distinguish

Withhold 293’s operating budget and its relay stays dark. The two original pilots, all three returns, every other signed ticket and every older grant date match the earlier archive directly. With 293 operating, remove only its jobs and the receipt-triggered relay turns. The same complete earlier books and grant dates reappear byte for byte on all four instrumented releases.

Holding the motor’s nineteenth post-release group until the twenty-first keeps its total work and all those earlier readings. Two successive periods at 195 now span **16 and 47** X bins in place of 31 and 32. Both settings still give the same endpoint counts (674 or 580 against 768). The interior records detect a change that counting only the returns misses. Dark, steady and delayed trials on both preparations reproduce when the within-lane science service order is reversed.

## Which duration statements follow

Date the events in a chronology that respects their causal order and assigns times to 240’s X receipts. Suppose the largest complete X period is at most **B** times the smallest over every X interval bounding the observation window in that trial. In this chronology, the longest of the 25 periods at 195 divided by the shortest is below **33B/30**. Uniform X intervals would therefore give the [earlier 195 stability bound](../DRIFT.md) of 1.10 when the two calculations use this same chronology. The X receipts themselves give an operational clock at 240. Transferring the bound to a proper-time standard at 195 needs a measured relation between that standard and 240’s dating.

The third clock also brackets the three returns directly in this chronology, including all signal travel and handling. Let S run from first to second science return, and R from first science return to reference. Applying the [finite bin bound](../drift.py) to the new counts gives

$$
(S/R)_{356}>\frac{673}{673+95B},\qquad
(S/R)_{358}<\frac{581B}{581B+187}.
$$

The two bounds give a positive guaranteed margin when $B^2<125851/55195$, or $B<1.510005\ldots$. At $B=1$ the difference exceeds $23/192$. Even $B=1.5$ gives a difference greater than $6649/3452827$. This statement needs no assumption of uniform periods at 195 or of equal tick units across trials. The directly observed inequality **674/768 > 580/768** is already a comparison in third-clock bin counts.

There is a concrete remaining ambiguity in elapsed time. On each release give the three returns the midpoints of their observed X bins. On 356 double all durations after the second science return. On 358 double those before it. The reader verifies that the complete order of every send and receipt admits those three bin midpoints. Each subsequent stretch preserves that order. Each X period then has length between 1 and 2 in its trial. The corresponding physical fractions **337/431 and 290/337** reverse order. 293 stays at its station. Its signal travels through 240 to 195. The records time arrivals at 195 and do not supply the proper age, velocity or travelled distance of any moving product. The third source has a supplied shutter and shares the opportunity programme with the older pilots; its funding is independent, while any common change of pace can be invisible. Establishing a material frequency or a gravitational rate requires the appropriate moving or local clock on that same flight. For the gravity group’s [nested echo](../DRIFT.md#checking-the-same-calibration-on-a-nested-echo), the equivalent test would put an independently funded arrival train through that echo’s own receiving observer.

[A shared five-payment passage in the gravity and particle experiments](TRANSFER.md) · [Native acquisition](acquire.py) · [Signed records and dated grants](books.json.gz) · [Independent reader and exact inequalities](read.py)

```sh
python3 -IBS read.py
python3 -IB acquire.py
```
