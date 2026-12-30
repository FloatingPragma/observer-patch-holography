# Can two payments carry a signal through a single inlet?

**Yes. On Level 202 register 3752559 has exactly the same four entries in both runs. Twelve later observers can each tell the runs apart.** Only two unmarked payments cross the boundary, both from 3752556 to 3752559. The inlet has no local record of the difference in separation. The two paths it pays turn that difference into a receipt order that later detectors can read.

A [second capture probes the first](PAGES.md). Two late readers recover the date of the same original page even when all new payment bytes agree.

This is level-indexed repair v0.1. The final law remains open. The [earlier single-payment flight](../turns/controller_crossover/joined_flight/README.md) lost the source distinction after a junction. Here the source and guide are new. The transmitted bit identifies a choice between two preparations. It establishes no spin, electric charge or rest energy.

[Plan](INLET_PLAN.md) · [Layout](inlet.py) · [Native releases](inlet_acquire.py) · [Books](inlet.json.gz) · [Independent replay](inlet_read.py)

## 2a · What the receivers read

Give workers 3752569 and 3752491 one extra each on the prepared Level 202 guide. The two openings differ only in their first payment directions. No grants follow. The inlet receives from the same gate twice. With ascending priority its book on both settings is **05 02 05 00**. Each 05 is a receipt from the gate. The inlet pays first through door 2 and later through door 0.

At 3752742 a second receipt before the first issue gives RR. A receipt then an issue gives RI. The detector discards the payer and side. The other eleven detectors make the same comparison on their own first two entries.

| Long and short paths | Setting A | Setting B | Total payments per run |
| --- | --- | --- | ---: |
| 30 and 11 | All RR | All RI | 341 |
| 32 and 9 | All RI | All RR | 341 |
| 30 and 9 | All RI | All RI | 339 |

The lengths count payments from the inlet to the entry corners of the first receiving ring. The physical guide is fixed between A and B. On each guide the entire set of source books is independent of the guide choice at fixed preparation and priority.

## 2b · Who agrees

| Level | Gate | Inlet | First detector | Last detector | Detectors |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 268 | 307 | 244 | 244 | 1 |
| 3 | 26 | 21 | 290 | 2256 | 6 |
| 4 | 9368 | 9357 | 10066 | 912 | 12 |
| 5 | 36484 | 36487 | 40182 | 19750 | 12 |
| 202 | 3752556 | 3752559 | 3752742 | 4178742 | 12 |

At Level 202 the ten intervening detectors in order are 4138230, 4138774, 4138806, 4137382, 4137198, 4178230, 4178262, 4178086, 4179574 and 4178710. Each predicts the report of the next. All receiving workers, including the detectors, get identical counts by payer and payee across settings. For each of the first two guides only the detector books differ on the receiving side. In the last guide only the first detector's book differs. It still records a different first payer.

Removing either surplus makes **every** receiving book identical across the two settings. More generally, suppose the receiving side is initially quiescent, has no external clock marks or other inputs, and the same single unmarked payment crosses in both runs through the same contact. No receiving book can distinguish them. Its arrival fixes the next service lane. All preceding idle visits leave the registers and books unchanged. The two continuations therefore agree by induction. Two crossings are minimal under these conditions. A running local clock or a second external input would change the question.

## 1 · How the separation is made

The gate points first to the inlet. It then pays the two adjacent workers in turn before paying the inlet again. Each worker can visit zero, one or two of its outward neighbours before first paying the gate. A visit costs two payments out and back. In setting A each worker makes one visit. In B one makes two and the other none.

The gate's two payments back into the source each fund one complete turn of a worker. Thus the workers issue ten times in all, the two initial visits plus two first payments to the gate and six more issues. Each of the four outward neighbours pays back once. The two already visited make an additional full turn each, giving ten issues in total. The four leaves they visit pay back once each. Along with four issues at the gate this gives 28. The [layout](inlet.py) fixes the direction at the one leaf shared by two branches. Only one of those branches visits it in these preparations.

Both surpluses start in the same lane. Until the first crossing, each contributes one payment per active service half, even when they reach the same worker together. The limit of three issues per visit never binds. After the first crossing just one remains in the source. If the first crossing is on the fourth active half in A or the second in B, the separation is respectively $28-2(4)=20$ or $28-2(2)=24$ halves.

The first inlet issue takes the longer path. Its route inside the next ring costs one more payment than the other route. Thus the first two arrivals at the detector coincide exactly when the separation equals the path difference plus one. The later rings use equal nine-payment links, which preserve the result by the [pair calculation](README.md). These service counts explain the records. They give no conversion of the local books to proper time.

## Reproduction

Run `python -IBS inlet_read.py` here. It replays every payment, counts both directions across the entire boundary of the fourteen source registers and checks the inlet's receipts against its payer list. Run `python -IB inlet_acquire.py` with NumPy and a C11 compiler to repeat the native releases. Archive SHA-256 is `9add1be80b5ed21dc43384af7ac7392b7f3be5e06e2ed48f5c920329b5ed04ec`.

All 180 trials match, including both receipt priorities. These exact deterministic comparisons are conditional on the prepared apparatus. Levels 2 through 5 use the complete spheres. The Level 202 [collar check](README.md) repeats each trial at both widths. All recorded payments remain inside the mounting.
