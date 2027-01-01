# One more comparison changes what six observers can predict

**2a and 2b · Bounded Level 202, seed 1486.** Six observers can have the same complete payment histories and both sponsors the same reports during a passive experiment. Give five grants on a matched repetition and the far sponsor can record **four or eight** starts of runs of returns. In the menu below, one bit from a different comparison resolves every such ambiguity. This tests which records can be identified for a particular prediction.

[Preparation](README.md) · [Passive panel](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/README.md) · [Change the openings](others.py) · [Register 38 and 3](register.py) · [Check the comparisons](calibrate.py)

## The experiment

Retain all $2\times81\times2=324$ settings of the passive panel. In each, test both receipt priorities and both placements of the unit, giving 1,296 releases per operation. The observer pool depends on the known pair. The pool knows which sponsor started and the receipt priorities. Neither the four variable doors nor the placement is supplied to the predictor.

| Pair | Six observers | Worker given the grant | Far sponsor |
|---|---|---:|---:|
| 21, 38 | 19, 8, 21, 38, 23, 40 | 38 | 40 |
| 10, 3 | 19, 8, 23, 10, 3, 40 | 3 | 19 |

* In a passive repetition the six observers compare their signed issues and receipts. The sponsors also compare the partner counts carried to them at each receipt.
* In the intervention give the worker five grants just after the first intake bringing its count to at least 48. On the far sponsor's own turns 141–156 read $R$ and $U$ as [defined here](README.md#what-the-observers-do). Turns are groups of three issued payments. Use the return on turn 140 as predecessor.
* On another matching repetition register **38 and 3** as the two readers. At the worker's own receipt $i$ read $M_i$, the latest count from its partner that has reached it. This uses the [ordinary transmission rule](../../SPEC.md#observer-notebooks-and-agreement). The reader checks the signed histories, trigger and purchase stay equal under the change of registration and reconstructs the marks independently by directed payment order. The two registrations are separate trials.

The original and reversed service traversals return equal readings throughout. The four variable doors are varied independently within this apparatus. A trial uses supplied openings, operations and starting order. Enumeration gives no probability for them.

## What the price leaves unresolved

The [two prices](WINDOWS.md) suffice on the ten selected openings. Test all other settings using [three worker thresholds](others.json.gz) 46, 47, 48 to price the current and preceding distinct intake at 48. The previous copy has exactly the required prefix up to its purchase. The table counts 1,256 cases.

| Grants saved on the two jobs | Four starts | Eight starts |
|---|---:|---:|
| 1 then 1 | 324 | 532 |
| 1 then 2 | 184 | 216 |

In each case $R=8$. The earlier rule $U=4\max(B_-,B)$ errs on 716. The counts were predicted by the service rule before measuring these additional jobs. They establish the importance of the opening restriction. Even the best deterministic prediction from these two prices alone must miss at least $324+184=508$ of the 1,256 cases.

## A pair indistinguishable throughout the passive drive

Group by the known pair, starting sponsor, priority, six whole passive books and both complete sponsor report lists through the 160-turn experiment. This gives 1,252 groups. In four, two preparations have different $U$. The following table gives the four conflicts, with each line holding for **either priority**. Write starting doors in order 19, 8, 21, 38, 23, 10, 3, 40. In each case the second member of the pair holds the unit.

| Pair | First sponsor | Doors giving four starts | Doors giving eight starts |
|---|---:|---|---|
| 21, 38 | 19 | 01021101 | 01021221 |
| 10, 3 | 40 | 01001121 | 01121121 |

Within each conflict both jobs save one then two. Even the worker's complete signed book after intervention agrees. The relay first differs at intake 68, the sponsor's return bit at turn 71. The worker's first three partner marks are **0, 2, 2** versus **0, 3, 3**. Its first mark leaves all four conflicts. Its second tells the cases apart well before receipt 48.

### Change the intervention

Keep the two columns of doors fixed. In the [new acquisitions](register.json.gz) use one, two, three, four and six instead of five. The passive and five-grant trials supply the other columns. Each pair agrees under reflection and priority change.

| Extra grants | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Starts when $M_2=2$ | 8 | 8 | 4 | 8 | 8 | 4 | 8 |
| Starts when $M_2=3$ | 8 | 4 | 8 | 8 | 4 | 8 | 8 |

The sign reverses between one and five. At six the relay words differ while the sponsor return bits and both report lists agree. These observations test seven specified operations. They give no periodicity theorem in the grant amount.

## A sharp limit for equal prefix lengths

Use only the first $k$ entries of each of the six signed books and the first $k$ partner counts at each sponsor. Read these from the passive experiment. They also agree with the corresponding prefixes of the driven histories. Add one mark or bit at the worker from the second registration.

| Prefix length $k$ | Additional information | Groups | Groups with both values of $U$ |
|---|---|---:|---:|
| All | None | 1,252 | 4 |
| 19 | $M_2\ge3$ | 1,256 | 2 |
| 20 | $M_2\ge3$ | 1,258 | 0 |
| 20 | Exact $M_2$ | 1,294 | 0 |
| 20 | Exact $M_3$ | 1,296 | 0 |

Thus one additional bit suffices and some additional information is necessary for the stated passive comparison. For this bit and equal prefix lengths, **20 is minimal**. Truncating further cannot distinguish histories that already agree at 19. The precise third mark goes further. With 20 entries it recovers the complete opening and placement within the menu.

**How to make the prediction without a fitted frequency.** Use the [finite service calculation](recurrence.py) on each allowed opening until the worker reaches the threshold. Record only the six prefixes, two sponsor lists through 20 and the third mark from the second registration. All signatures are distinct. Find the signature matching the measured entries, then continue the [payment rule](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/split.py) from that preparation with the specified grant. The [checker](calibrate.py) verifies the unique match, every original book, the complete return counts and the extra tests above. If only the bit is used, continue each preparation still possible and retain every predicted value. They all agree on $U$ at five. The binary cutoff and the shortest prefixes were assessed on this menu. The predictions of the four pairs and reversed sign at one were made from the counting rule before the new registration.

**What could arrive before intervention?** Follow each of the eight last entries of the size-20 prefixes through signed issues, matching the ordinal at the receiving end. Count an entry as reachable at the worker once an ordered path from it reaches that worker. The first worker receipt with paths from all eight is 30, 31, 32, 33 or 34 in respectively 208, 512, 346, 200 and 30 cases. These paths may use all eight workers. Restrict every path to the six observers in the pool and the counts become 162, 558, 196, 268 and 112. Receipt 34 still suffices. The calculation tests reachability. Only the registered marks are actually carried as counts. The pooled prediction uses matched records and does not require the worker to have received their contents.

This is an operational distinction between agreement for a passive comparison and agreement after intervention. A classical payment rule accounts for it. The result supplies neither a quantum probability rule nor a calibrated duration, energy or metric.
