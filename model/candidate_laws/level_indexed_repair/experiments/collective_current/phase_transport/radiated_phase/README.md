# A local collision sends a signed pulse to three observers

At 65180 two pairs of early payments meet. Either pair alone leaves three distant instruments at their baseline. Together they send a **+1, −1** reading past 64157, 62751 and 62737, in that order along the calculated route. The last observer was held out. Waiting for one payment from 65183 before preparing the source shifts the two readings at all three stations by one tick of each station’s own clock. All subsequent work is ordinary unrestricted settlement. [Plan](PLAN.md) · [Native books](wider.json.gz) · [Independent reader](read.py)

## What each observer measures

Each observer counts payments from its named clock neighbour. After a local issue closes that intake, it counts how many of its **other two** neighbours paid in the same intake and subtracts one. A positive result requires three distinct payers. A negative result requires the clock payer alone. Each payment has a matching issue in the neighbour's own book. No payload marks occur in the scored words.

| Observer | Clock payer | First launch, ticks with +1 then −1 | Launch after the source clock |
| --- | --- | --- | --- |
| 64157 | 64132 | 2, 3 | 3, 4 |
| 62751 | 62748 | 4, 5 | 5, 6 |
| 62737 | 63112 | 6, 7 | 7, 8 |

The paths 65158 → 65157 → 65180 and 64140 → 65171 → 65180 spend existing stock. All five homes are within two physical contacts of 65180. Preparing neither path or either path alone gives zero at all three receivers through their ninth tick in the wide runs. Reversing the order of both preparations preserves their entire remote books. The clock payers are part of the traffic and can themselves record the passing pulse. Their event counts supply the dates in the table. Independent durations for those ticks remain unmeasured.

**Why the pulse travels (1, 2a).** On the repeating four-stripe opening, either single change follows the same four-step closed path. When both changes coincide the ordinary cyclic issue rule sends one through the next door and one through its successor. One stays on the closed path. After four transfers the escaping change begins an eight-transfer word that repeats three chart coordinates further to the right. That displacement preserves the background, and each later repetition moves clear of the resident path. Thus this particular interference event emits exactly one travelling change on the repeating interior. The local companion receipts give its two signs. This finite count explains the effect using ordinary payments. A coherent quantum phase would need an additional measurement. [Source paths and bearings](layout.py) · [Contact recurrence](../routes.py)

## A train with a second, held spacing

A separate control pays two ordinary paths at release. Alone each can send a pulse. Choosing their initial locations gives a two-pulse train within a bounded source region. Its two spacings use source regions of radius four and seven contacts about 65180. The paths and every payment are in the books. The delay at the held detector follows from the finite route before its book is opened.

| Positive peaks by local tick | 64157 | 62751 | 62737 |
| --- | --- | --- | --- |
| Two-tick spacing | 1, 3 | 3, 5 | 5, 7 |
| Four-tick spacing | 1, 5 | 3, 7 | 5, 9 |

A −1 follows each peak on the next tick. Waiting one source tick adds one to every entry in both rows, with the negative lobes also shifting by one. The waveforms were recovered in both outer windows. [Two-tick records](train.json.gz) · [Four-tick records](long_train.json.gz)

One control departed from the uniform-traffic prediction. At the held 62737 on ticks 10 and 11 of the delayed four-tick run, the blank and nearer pulse alone each read $(0,0)$. The farther pulse alone read $(-1,0)$ from payer groups 2 and 02. Both together read $(+1,-1)$ from 012 and 2. Subtracting both single responses and restoring the blank gives $(+2,-1)$. This is a failure of linear addition for this receiver's clocked measurement on the finite opening.

**What the two spacings tell us about dispersion (2a, 2b).** Each lobe advances one station interval per two observer ticks at either imposed spacing. Suppose adjacent stations choose the same length $d$ and convert each local tick to one duration $T$. A repeating envelope with gap $g$ ticks would then have period $gT$ and wavelength $gd/2$. For $g=2,4$ the frequencies and inverse wavelengths both differ by a factor of two. If these envelope numbers are fitted to $\omega^2=c^2k^2+\mu^2$, the only fit is $c=d/(2T)$ and $\mu^2=0$. The observed trains contain two pulses each. Their spacing is set during preparation. Neither a material eigenfrequency, its rest energy nor independent common physical units follow from this fit. OW-03 and OW-30 gain a localized source and a held transport measurement.

Two receivers also tested whether the dated flank payments require a second travelling signal. A one-counter reading predicts every original observation window. The full archives locate its first later mistakes on the receiving clocks. [Two flank receivers, held dates and late controls](flank_response/README.md)

## Preparation extent and reproduction

The initial Level 202 preparation extended 25 contacts around the source. The first two stations detected the pulse, and **62737 stayed at its blank reading**. Increasing only the striped region to 44 contacts restored the preselected pulse there. Actual physical collector holes remain in place. At radius 15 only the nearest station resolved the pulse, on both Level 202 and the complete Level 5 sphere. The controls compare joint and blank in each preparation. Background readings at the unreached stations can themselves vary. [Original and shortened openings](books.json.gz) · [Physical extension](wider.py)

At radius 44 the two outer windows extend 47 and 51 contacts. They agree byte for byte on the 90 paired detector prefixes through their respective ninth or eleventh paid tick and its closing issue. These are repeated checks of prepared traffic. Prevalence on ordinary openings and extension to later records remain open.

Run `python3 -IBS read.py` here for the archive and finite checks. To repeat the 110 native exposures to settlement, run `python3 -B acquire.py` and repeat with `--wide`, `--train` and `--long`. Each command checks its complete acquired bytes against the corresponding archive.

The [finite support proof](support/README.md) now establishes the held pulse on every complete Level 202 sphere with the enrolled local opening. On those same receiver records, [a single clock brackets the two outer crests](chronology/README.md). The receivers also [buy work at the crest and hold one payment at the middle station](capture_work/README.md), then [price the distance between their stations](work_ruler/README.md).

On [ordinary traffic with four units per working register](ordinary/README.md), a single receiver can imitate a crest and trough. None of 13,988 complete comparisons in one bounded region gave the predicted three-receiver sequence.

At 62737 the pulse temporarily changes which neighbour receives the next payment. Over the full passage every contact carries the same number of payments as the blank. At the crest, 62832 can spend the third incoming payment on a return job to 62737. [Redemption and directional withdrawal](payable_work/README.md) [Directional payments, six exterior observers and single-source controls](paired_traffic/README.md)

[Two independent work probes](paired_probe/README.md) exchange which buyer can afford a job on the pulse. A source-free local substitution also reproduces both probes’ complete records.

At its receiving flank the actual crest drives the [independently calibrated static ring response](loop_response/README.md), including a held change of absorber.
