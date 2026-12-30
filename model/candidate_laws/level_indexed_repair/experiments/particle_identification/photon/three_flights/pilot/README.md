# One receipt clock measures four relative flight delays

Observer 160 can date four Level 202 optical arrivals against successive payments from one separately funded motor. The source, clock, reference guide, closing path and catcher stay fixed. The fast flight sets the zero of **relative arrival delay**. Each interval is the gap between consecutive receipts at 1943 from 1936, which cycles through its three neighbours. The measurement has one-receipt resolution on these preparations. [Clock plan](CLOCK_PLAN.md) · [Clock records](clock.json.gz)

| Optical preparation at 1940 | Paid contacts on science path | Motor receipt at 1943 giving coincidence | Delay relative to fastest |
|---|---:|---:|---:|
| Sector 2, positive sense | 16 | 1 | 0 intervals |
| Sector 2, negative sense | 18 | 2 | 1 interval |
| Sector 4, negative sense | 22 | 4 | 3 intervals |
| Sector 4, positive sense | 24 | 5 | 4 intervals |

## What the observers compare (2a, 2b)

1940 issues toward the closer, the science path and the reference at the same opening. At 1943 a supplied shutter admits one ordinary payment to the same 16-contact reference path when its own book reaches the selected motor receipt. The other two neighbours paid by the motor hold their receipts. All science and closing workers serve freely. Every setting uses the same native service schedule. The apparatus holds surplus at three specified homes. Clearance refers to the released work under those service permissions. The funding at 1943 can come from more than one payer.

160 reads its science payment from 417 and the reference from 1601 up to its first receipt from 167 on a separate 30-contact path. Repeat with just the payer priority at 160 reversed. At coincidence both receipts precede 160's first payout and their order reverses. At every earlier or later reference setting both copies agree on which came first. The independent reader checks every paid path, both ends of every transfer and all six settings. Keeping the science source fixed and adding downstream detours produced delays of 0, 1, 2, 3 and 4 motor intervals. Each setting agreed with every placement of the same number of passive turns in the [independent reference](../comparator/README.md).

The 144 mounted cases reproduced at both physical collar widths. In all 18 underfunded cases 1943 received two motor payments with the shutter set to three. Only science arrived before closure. In all 18, 160 *later* paid 1601 and heard back from it. An unrestricted search for a receipt from 1601 would have counted a false reference. Blocking the science path at 2035 gave only the reference in all 18 cases.

## Check without a shutter

In the [unmounted test](PLAN.md) the vacant receiver at 1943 spends immediately or returns its first payment to 1936 and launches on its second motor receipt. The [initial mount](books.json.gz) sent motor work onto the reference ahead of the intended marker. [Moving the side turns](guard.json.gz) still allowed 1577 to pay 1582 first on all 72 delayed two-turn trials. Turning only the motor's initial door to face 1943 removed that spill from the reference prefix on all 144 nominal trials. With no shutter or parked payees, the shift between the first and second observed motor receipts matched one passive return at every tested delay, in both catcher priorities. [Corrected ordinary records](aligned.json.gz)

The actual number of receipts matters. In the aligned one-turn late control the return from 1943 finances a fourth motor issue and releases the reference. At three turns 1943 can release twice, and the late setting again contaminates the reference prefix. These controls bound the ordinary calibration to its checked two-turn funding. The shuttered comparison dates the full set of delays on one clock.

## Units and domain

The zeros and intervals compare like releases in a prepared guide. They do not assign an absolute travel time to the fastest path. A positive common rescaling of all durations preserves every counted interval, order reversal and control in this test. Thus these records alone cannot fix seconds per motor period or select a Planck-time conversion. A clock shared with a gravity experiment requires matched events on both clocks and an independent check of their rate on that preparation. A speed also requires independent ranges at the corresponding endpoints. The fixed-source detour control shows why an arrival delay alone cannot identify the photon.

Run `python3 -IBS read.py` for the record checks. In the law environment run `python -IB clock.py` and `python -IB acquire.py` for the mounted and aligned acquisitions. With `--original` and `--guard` the latter reproduces the earlier mountings. [Receipt reader](read.py) · [Clock acquisition](clock.py) · [Ordinary acquisition](acquire.py)
