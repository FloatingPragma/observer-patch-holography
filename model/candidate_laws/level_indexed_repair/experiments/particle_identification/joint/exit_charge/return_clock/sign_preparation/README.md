# Can opposite launch signs arrive together at one observer's field test?

**At station 33358336 the positive and negative launches give exactly the same two receipts and the same two payments. Both times this station receives +⅓ of signed work.** For the negative launch the missing −⅔ remains at an earlier payer. On the reflected guide both launches give −⅓ at station 32674305. Thus changing the source while using one common guide can change the sign recorded at launch without reversing the signed response at the field encounter. [Matched releases and dark controls](books.json.gz) · [Original return calibration](../METER.md)

## What the laboratories read

Use the same six working stations and six initially empty catchers on Level 202 as the [priced returns](../README.md). A single unit funds each scientific flight. The prepared guide points its far tip towards the start of the near return. The two different sources and their dark control share **all** starting doors and the fixed eighteen-task detector within each guide setting. At each cut separate copies test three priced tasks at each of the twelve stations. Every price used in the signed inventory is backed by a paid issue and receipt.

| Observing station | Source on its own side | Source on the far side | What remains on the far side after the common passage |
| --- | --- | --- | --- |
| 33358336, then catcher 33358343 | +⅓ launched at 32670721 | −⅓ launched at 33360896 | −⅔ at 32676864 on the far-source trial |
| 32674305, then catcher 32674310 | −⅓ launched at 33360896 | +⅓ launched at 32670721 | +⅔ at 33363969 on the far-source trial |

On either launch in the first row, 33358336 receives from 32670721 on credit 1, pays 33363969, receives back from it on credit 2 and pays 33358343. Its entire compact science record is `05 00 03 01`. In the second row the corresponding station records `03 00 04 01`. In each guide, the four shared tickets have the same payer, door, ordinal and recipient under the two launches. The first payer issues on its own credit 0 with the near source and on credit 1 when the work has already reached it from the far side. The middle observer, the turnaround and the catcher have the same full compact records in the two runs. Each catcher receives one unit, then can spend it on an independent priced copy.

## A measurement of the number of boundary crossings

Let P be the sum of the calibrated local signed inventories on ring indices 0, 1, 2 and their own catchers. Let N be the corresponding sum on the other half. Subtract the common dark opening. The paid source calibration gives gain +⅓ on the first three interior sites and −⅓ on the other three. On each payment to a receiver its local increment is its gain; the payer loses the same amount. This also applies when a catcher has unit gain. [Paid task calibration and transfer identity](../../README.md)

A crossing from the negative half to the positive adds +⅓ to P. A crossing back pays a recipient of gain −⅓, so it **also adds +⅓** to P. Every payment within one half, including its final catch, leaves that half's total unchanged. If k crossings have occurred, the two changes since launch are therefore

$$P-P_{\rm launch}=k/3,\qquad N-N_{\rm launch}=-k/3.$$

The full negative source reading cannot be carried solely in the positive half, where the sum starts at zero and only increases. The reflected statement holds for a positive source. Once the traveller crosses, following its source label alone can assign the wrong sign to the task it delivers. At either middle station all three possible payees have exactly the station's own gain, including its exterior catcher. Its ready-door contribution is consequently constant at all three settings. Any extra holding relative to its one-resident dark standard reads the same signed third there, even after a different route. An unvisited local reference, or a specially chosen clock zero, is unnecessary for this statement. [Finite crossing implication](SignedPassage.lean)

The terminal work panels can recover k without reading the itinerary. In a further experiment observer 32670721 makes the same first payment on both launches and catcher 33363974 gets the same single receipt and +1 at capture. One starting door differs. The panels give (P,N) equal to **(⅓,0)** on the short route and **(1,−⅔)** on the longer one. They therefore predict **zero and two** crossings. The independently decoded tickets confirm both, including the return across the *same* boundary on the longer route. The two readings use different original guide calibrations for the changed door, each with its own dark trial. A bound strictly below 1/6 on the error of the total change in P suffices to distinguish adjacent integer crossing counts on this normalized meter. [Additional native books](crossings.json.gz)

The [earlier all-door archive](../../../../charge/buried_target/README.md) contains 4,374 ordinary single launches covering every one of the 729 starting door arrangements at each of six sources. In its 12,000 actual payments, either middle receiver was reached **330 times from opposite-sign sources** and 941 times from its own side. Of these arrivals the entire initial sign was localized at the receiver zero and 729 times, respectively. The numbers of releases with 0, 1, 2, 3 or 4 crossings were 2,700, 950, 620, 64 and 40.

**Observer measurements and shared causal order (2a, 2b).** The two distinct source signs, one common site, an unchanged exterior meter and the same paid work are compatible with identical signed responses at the encountered site. A comparison of opposite electric charges at the same field needs independent sign preparations whose difference survives locally there. These results apply to the positive extra holding on this particular six-source instrument. Signed differences against a separately funded moving reference, other detectors and effective particle identifications require their own evidence. OW-01, OW-12 and OW-20 retain their previous grades.

Run `python3 -IBS read.py` to verify both controls and the full census from the native records. In the native law environment, `python3 -IB acquire.py` reacquires both guides and the crossing comparison on physical collars three and six.
