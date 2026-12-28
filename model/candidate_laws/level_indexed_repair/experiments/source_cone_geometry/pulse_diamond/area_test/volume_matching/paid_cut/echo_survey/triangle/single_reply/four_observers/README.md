# Four observers compare their view of one region

**Repeated calls.** The [twelve channels together](trains/README.md) give 188 complete exchanges on each placement. Even after subtracting the respondent’s wait, [twelve of those calls](trains/TIMING.md) rule out a fixed duration per direction on any strictly increasing local clocks. Five measurements of the relay waits separate the first grant’s two locations on three calibrated openings. The fourth opening leaves opposite locations tied.

At observer 564, a single question gets three answers. The marks from observers 312, 444 and 724 first arrive together on entry 3982, credit 1990. The other callers sometimes receive answers several credits apart. All four can distinguish whose reply they received. Every directed enquiry returns on each source placement. [Verified dates and reply words](records.json)

| Caller | Credits from issue to first reply from 312 | From 444 | From 564 | From 724 |
|---|---:|---:|---:|---:|
| 312 | — | 2 | 2 | 5 |
| 444 | 4 | — | 4 | 5 |
| 564 | 3 | 3 | — | 3 |
| 724 | 5 | 5 | 2 | — |

**What volume would the observers infer?** Suppose each caller can turn its elapsed local ticks into reciprocal Euclidean distances with an independently calibrated increasing clock conversion, stable across its enquiries. The identical return payments then force four short sides of one length s and two longer sides of one length L. The observations admit a plane at L/s = √(2+√3) and a tetrahedron at L/s = √2. A single independent comparison of the durations spanning credits 2048–2052 and 2052–2053 at 444 can exclude the planar fit under this model. Constant duration per credit on all the installed hands gives inconsistent reciprocal ratios. A range calibration adequate for an actual volume measurement is open. [Geometry, clock test and numerical bounds](SHAPE.md)

**How faithfully do these payments carry travel times?** Four tagged launches in one history give an order of arrivals incompatible with any fixed symmetric transfer times, even with independent launch dates. A second experiment starts two three-leg itineraries on one payment of 312. A fixed directed table inferred from the launches gives the wrong sign for their duration difference. Three equally spaced launches from 564 reach 444 on one payment and reach 724 on three. These are controls on the clocks and signals offered as a ruler for the same sources. [Broadcast](broadcast/README.md) · [Loops and launch spacing](loops/README.md)

**2a and 2b · Preparation.** Both 10 and 11 use bounded Level 202 opening 1501. The probe funding and the three-home continuation schedule are those of the [original triangle](../../README.md). Observer 564 joins on (491,2,652), at its entry 3976 and credit 1987. No extra funding goes to 564. Six directed trials involving 564, four trials with one request and three separately marked replies, and a blank run on each placement. The three earlier triangle pairs provide the other six single-peer directions. All low action bits match and the independent reader checks every combined word against the single trials. The two placements give the same echo table. The 3D volume assigned to the four sites would also need a correspondence to the region in the [entropy test](../../../../../../regional_algebra/volume_control/matched_survey/README.md).

Run `python3 -I -B acquire.py` with NumPy and a C compiler for the [native trials](acquire.py). Run `python3 -I -S -B read_four.py` for the [independent check](read_four.py) on the [stored books](signals.json.gz). [Protocol](PLAN.md)
