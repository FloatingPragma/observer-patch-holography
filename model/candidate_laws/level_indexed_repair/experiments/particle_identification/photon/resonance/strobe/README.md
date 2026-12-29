# Which pulse dates can a later observer recover?

**After a drive has stopped, observer 1606 can recover its four pulse dates by scanning the same preparation.** Its own incoming words and its relay's two reported dates are the same on two regular trains. A dated page from observer 160, delivered on 1606's first receipt, distinguishes them. A third, irregular train tests the reconstruction. The reference clock is a stream of actual payments from 167. The placement of the two marks and the pulse permissions are supplied apparatus. [Plan](PLAN.md) · [Native records](books.json.gz)

### Two clocks and one stored report (2a, 2b)

The original unmarked 1940 flight fills 160 on its first credit via 417. Then 167 makes forty payments to 160. After selected pilot payments, 417 also pays 160. Each sender turns through three doors per pulse. At 160 every available surplus is spent immediately on the next door. Both regular drives finish on credit 45 with 44 issues, one resident, the same ready door and the same final receipt from 417. Independent permissions hold the other stations. This is a new experiment on the [earlier optical mounting](../README.md).

On each copy arm the detector just after pilot slot $t$, including any science payment in that slot. Two paid transfers from 162 and 422 deliver different labels to 167 and 417. The first subsequent pilot conveys one to 160 and the first subsequent science pulse conveys the other. Under the [ordinary first-pair rule](../../../../../SPEC.md), 160 records its own date when both have arrived. Relay 1601 receives the page, then sends it to 1606 after both trains stop. A return payment and its acknowledgment complete the comparison on credit 2 of 1606. The two regular trains give the same three compact words at 1606 and the same relay dates (15,16) on every armed copy.

| Pilot slots of the four science payments | Date after arming at 4 | At 7 | At 14 | Distinct dates in a scan of slots 0–39 |
|---|---:|---:|---:|---|
| 6, 12, 18, 40 | 8 | 15 | 22 | 8, 15, 22, 45 |
| 13, 26, 39, 40 | 15 | 15 | 29 | 15, 29, 43, 45 |
| 8, 12, 19, 40 (held) | 10 | 10 | 23 | 10, 15, 23, 45 |

If the next science pulse is number $j$ at slot $n_j$, the first capture, the pilot receipts and the science receipts give the date $1+n_j+j$. As the arming slot increases, the distinct dates increase strictly. Subtracting one and the rank of each distinct date recovers all the slots. This requires repeatable preparations, at most one science payment per pilot slot and complete delivery of the page. One run reports a single date. For equally likely regular trains and an independent uniformly random hidden arming slot, guessing the more frequent train for the delivered date succeeds on 73 of 80 cases. The common date 15 and the final date 45 admit either train.

Removing either tag or omitting the later drive suppresses the pair report. A single local payment at 417 in place of the original optical flight preserves the later reading on the checked settings. With all marks removed, the regular drives leave different journals but matching native variables for subsequent service. The scan measures the timing of a series of pulses. The carrier frequency and energy of one quantum, the relative duration of the ticks and frequency-dependent transfer of work to the target remain open.

Run `python3 -IBS read.py` to check [the bilateral books and reconstruction](read.py). Run `python3 -IB acquire.py` in the simulator environment to [reacquire](acquire.py) all 138 exposures on both physical Level 202 collars of radii 15 and 16.
