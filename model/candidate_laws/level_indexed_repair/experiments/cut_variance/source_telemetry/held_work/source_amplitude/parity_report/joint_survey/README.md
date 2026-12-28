# The same history carries a source report and a boundary survey

On bounded Level 202 opening 1501, observers 15 and 30 exchanged their two funding counts and confirmed their parity. In the same continued history, the boundary observers sent seven inward payments through the five-home region. Every payment returned to a recorded exit. Reversing the order of the two experiments preserved every route, length and reported count on all sixteen source placements. The dates of the two experiments on each observer’s clock changed. [Native histories in both orders](books.json.gz) · [Independent replay and dated readings](readings.json)

## A source difference at matched survey volume

| Source placement | Pair received by 15 and 30 | Total parity | Inward doors tested | In-region payments | Credit at 30 on the exit from 15, survey first | Same exit, report first |
|---|---:|---|---:|---:|---:|---:|
| 0 | 2, 2 | even | 7 | 15 | 1809 | 1816 |
| 9 | 1, 1 | even | 7 | 15 | 1809 | 1814 |
| 1 | 2, 1 | odd | 7 | 15 | 1809 | 1816 |
| 8 | 1, 2 | odd | 7 | 15 | 1809 | 1816 |

**2a and 2b.** These four placements came from the [matched route comparison](../../matched_regions/README.md). For each of the seven entrance doors, the exit and the number of intervening interior payments agree on all four. Only fifteen interior issues are needed to survey the whole region. The full vector of sender and receiver credits **relative to their respective survey starts** distinguishes \(\{0,1\}\) from \(\{8,9\}\). Each pair contains one even and one odd placement.

Give each even placement probability \((1+t)/4\) and each odd placement \((1-t)/4\). The distribution of this timed route vector stays fixed. The seed, mounts, grant budget and readout programme stay fixed. The reported source controls the number of turns actually paid. Both source counts have fixed marginals and the pair entropy has derivative \(-\ln(3)/2\) at \(t=1/2\). This realizes a varying agreed entropy alongside a fixed distribution of these operational geometry readings. On this four-arm menu the two counts can have nonzero covariance. The separate zero-covariance statement uses the [full sixteen-arm family](../../README.md).

**Which clock interval changed?** Observer 30 can identify the first receipt from 15 after its own three-unit survey grant. It occurs exactly one credit after that grant on every row and under both orders. If 30 compares its *absolute receipt credit*, the mean changes at \(-1/2\) credit per unit \(t\) with the report first, and stays constant with the survey first. In placement 0, the count-first path starts with ticket (1, door 1, ordinal 642), issued on 1's credit 1926. It exits on ticket (15, door 2, ordinal 624) at 30's credit 1816. Running the survey first gives 1920 at the same entrance and 1809 at the exit, now on ordinal 620. The difference records the earlier work in each home’s journal. There is no subtraction of times belonging to different observers.

Across **all sixteen placements**, the complete registered payment words and local funding cuts of 15 and 30 distinguish twelve and nine classes respectively, in either order. Their finest exactly shared result has nine classes, precisely the nine count pairs. The [paid-register entropy test](../README.md) thus survives inclusion of these survey payments in the observers’ histories. The complete route panel is reconstructed by matching the survey witnesses’ tickets. Observer 30 directly reads its own exit from 15. The seven-path census combines records from more stations.

## Why the instruments can be run in either order here

Four one-unit local admissions mark the earlier source prefixes at homes 0, 2, 4 and 6. From its own issue and receipt prefix each can later read how many source grants arrived there. The readout continues the bank with its earlier holdings, door positions, ticket counters and labels. Funding marks and the service programme are supplied to the apparatus. The programme carries no source-switch value.

The count report admits 303 units. It pays only whole three-door turns. The survey admits eighteen units, three to each of its six external senders. It also completes a whole turn at every one of the five interior homes. Within each local survey word, a receipt precedes its paired issue and the excess relative to the retained interior stock alternates between zero and one. Each incoming survey payment can therefore be followed to the next issue without consuming the previously retained inventory. Units are fungible. The pairing identifies a conserved path in these records without assigning a microscopic identity to money. Both procedures restore each participating door position, and both orders leave exactly the same holding at every home. All **325** additional units are accounted for. The separate portions of the native tapes match their respective single-instrument archives byte for byte, including all five original label bits. [Source instrument](../acquire_reports.py) · [Survey instrument](../../boundary_survey/acquire.py)

The entrance count and fifteen paid interior steps are finite operational readings. The matching settles a volume or area premise for a physical ball only with a further calibrated implication from these readings to proper volume or proper area. The recorded time-order control matters for any candidate conversion that uses absolute dates.

Run the native acquisition with NumPy and a C compiler. The independent reader uses the Python standard library.

```sh
python3 -I -B joint_native.py
python3 -I -S -B read_joint.py
```
