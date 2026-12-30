# Three travelling crests with a held date at the far receiver

**At 62737, the three crests arrived on receipt counts (5, 7, 9). Moving only the third part of the source changed them to (5, 7, 11).** Observer 64157 measured the corresponding change in the last gap from two receipts to four. Adding that gap to the *second* crest's outgoing count at 62737 predicted the third crest on outgoing count **8 or 10**, respectively. Both predictions held in each outer window on the immediate launch. A later launch exposed a limit of the prepared traffic. [Measurement plan](PLAN.md) · [Paid records](books.json.gz) · [Receipt scorer](read.py)

### The source and its two local clocks (2a, 2b)

Spend existing work on three paths of two contacts each. The two spacings use finite source regions extending seven and eleven contacts about station 65180. Each commissioning payment appears at both ends. The three paths earn their different arrival dates from their positions. Once released, the whole opening settles by ordinary service with no further funding or switching. Reversing the order of all three paths preserves the full enrolled science books. Deleting only the third path reproduces the earlier [two-crest experiment](../README.md) through settlement.

A receiver calls an intake a crest when all three neighbours pay before its next issue. A trough contains only its named clock payer. Both events must close with an actual issue. At 62737 the incoming date counts payments from 63112. The outgoing date counts its own jobs to 62742 through the closing issue. Each counter is checked against the other end of that contact, including the payload. The first two intake/issue dates on the immediate train are (5,4) and (7,6). The near and middle stations detect each positive crest two ticks earlier than the next station on the enrolled clocks. These tick differences refer to the measured correspondence between clocks.

| Last gap at 64157 | Initial launch wait | Radius of prepared traffic | Predicted third outgoing date at 62737 | Far reading at the corresponding intake |
| ---: | ---: | ---: | ---: | --- |
| 2 | 0 | 44 | 8 | Crest at intake 9, trough at 10 |
| 2 | 1 | 44 | 9 | Crest at 10, trough at 11 |
| 4 | 0 | 44 | 10 | Crest at 11, trough at 12 |
| 4 | 1 | 44 | 11 | **Trough at 12, no third crest** |
| 4 | 1 | 52 and 60 | 11 | **Crest at 12, trough at 13** |

Each row repeated on two outer windows. The waiting source used its first receipt from 65183. Across all 60 runs, the blank, the last path alone, the first two paths, the joint train and its reversed preparation were scored on the first fourteen closed intakes. The blank gave zero throughout. At all three radii the unshifted source paths and the two near readings explain which far date to reserve on the delayed unequal train. The wider follow-up was selected after the radius-44 miss. [Extended preparations](wider.json.gz)

### A clock whose book stayed the same when the train passed

Observer **62725** counts receipts from **63106**. On the immediate equal-gap run we selected this contact by proximity to the middle receiver, requiring a blank-matched book and a causal bound for every far crest. We kept the same contact for all held settings. Both parties' entire recorded books on this contact's panel match the corresponding blank. Using only consecutive local words and matching paid issues to receipts, each near crest confirmation precedes its middle confirmation, which precedes its far confirmation wherever it occurs.

On 62725's clock the three immediate equal-gap far crests occur respectively between receipts **3 and 6**, **5 and 8**, and **7 and 10**. Moving the third source path shifts only the third interval, to **9 through 12**. The delayed third crest restored on the wider opening lies between receipts **10 and 13**. These are causal brackets, and the two immediate third-crest brackets overlap. The exact far dates in the table come from the far observer's own records. The common traffic supplies these clocks. [Causal books](clocks.json.gz) · [Witness selection and bounds](clock.py)

### What distinguishes the signal from three conserved projectiles?

At radius 44 on the immediate unequal train, the last path alone gives **zero** at the far receiver throughout the fourteen intakes. Adding it to the first two paths produces the third crest and trough. On the delayed radius-52 follow-up, the last path alone gives a **trough** at intake 12, the first two give **zero**, and all three give a **crest**. At radius 60 the last path on its own gives the positive crest there. The total number of paid jobs to settlement is identical across all five arms of each fixed mounting. Arrival, waveform and recoverable work can therefore depend on how the launched changes travel through the existing traffic. Counting these crests does not count three photons or measure three packet energies.

The result establishes three resolved propagating changes under ordinary repair, with a variable final spacing and a directly checked far date. The source sets the spacing. An intrinsic frequency, a phase or polarization read at fixed work, and energy and momentum of the same excitation are still open. Run `python3 -IBS read.py` for the full replay or `python3 -IB acquire.py` in the law's NumPy environment for the native acquisitions. [Source and acquisition](acquire.py)

[Purchase the third crest’s outgoing payment](buyer/README.md). At both final spacings a neighbouring buyer can pay a specified return for one fewer grant. Selectively withholding the payout removes that saving.

[A reflector acknowledges the second and third crests](echo/README.md). Changing its wait by one local payment shifts one return by a pilot tick and the other by four local entries within a tick.
