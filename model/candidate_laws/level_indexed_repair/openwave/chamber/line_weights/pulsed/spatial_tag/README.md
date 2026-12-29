# Can Ada tag a prepared band before opening the energy record?

**Two spatial readings identified all four enrolled bands on 16 new single-drive settings.** Ada and Bea each made the assignment from the first two words of their own notebook. An independent energy reading followed. The setting names were unsealed after both comparisons. A deliberately synthesized two-frequency drive then produced **exactly the same two words** as the single higher-band drive. A third spatial tap and the later energy reading both distinguished them. [Held exposures](books.json.gz) · [Acquisition and controls](acquire.py) · [Exact prefix reader](read.py)

## 2a · The enrolment and test

Use the [common chamber preparation](../README.md). The first tap measures the s amplitude at radial bin 8 against itself. The second compares the s amplitude at bin 320 to that same reference, taking the real part of their complex cross product. The ratio cancels an unknown common positive gain. Calibrate with the original four exposures and set thresholds halfway between their measured central ratios. Allow one converter count in either direction on both new words. An unresolved reference or an interval crossing a threshold gives no assignment. The classifier assumes one of the four enrolled drives. [Test registered before the shifted exposures](PLAN.md)

| Enrolled drive | Allowed far/reference ratio on the original calibration |
| --- | ---: |
| Red | 1.5163 to 1.5191 |
| Next higher | −2.6395 to −2.6331 |
| Fifth level | −2.7930 to −2.7818 |
| Sixth level | −2.5633 to −2.5463 |

At each of the four settings, shift the drive by ±¼ or ±½ damping width. Change the common tap gain for each trial, spanning 0.55 to 1.60. The reader truncates the actual journal at completion of word two, decodes those taps, and assigns the band. It then opens the gradient and radial-population words three and four. Every energy interval overlaps just one enrolled band's interval, and its assignment agrees with the earlier tag in all 16 cases. The two labs and two sphere levels reproduce the same settings. These are sixteen distinct challenges. [Original and shifted settings](drive-key.json)

The dark preparation gave no tag. Raising the far tap gain alone by 10% made the sixth-level output read like the fifth. Its independent energy still identified the sixth. This control makes a shared tap calibration an experimentally relevant premise.

## What two words leave ambiguous

If the alternatives are restricted to incoherent mixtures of the four enrolled, normalized outputs, the **four** calibration words bound the fraction contributed by the indicated band. A repeat of the red calibration requires over 99.9997% red. The corresponding bounds for the next-higher, fifth and sixth outputs are 99.6898%, 93.9572% and 99.9990%. The calculation allows one count on each word and an unknown common positive tap gain. It verifies a feasible extremal mixture for each bound in this uncertainty model. [Exact four-component comparison](mixture_bounds.py)

Averaging the analog readings of one normalized fifth-level output and three normalized sixth-level outputs, with a common tap gain of 2.4, gives **1,165 and −3,072**. The two-tap rule assigns the next-higher band. The observed excitation energy lies between **0.10721 and 0.11203** chamber units. The calibrated next-higher range is **0.09172–0.09585**. Four separately normalized outputs were averaged before digitization. [Mixture books](mixture.json.gz)

A single coherent two-frequency drive presents a stricter test. Combine the normalized fifth and sixth outputs with a complex amplitude chosen so their bin-320 to bin-8 s-amplitude ratio matches the higher single drive. One common gain matches the bin-8 magnitude. This construction used the commissioning result to make a difficult control. The two recorded words are **1,163 and −3,066 on both preparations**. The energy is **0.10788–0.11248** for the two-tone output. At the independently withheld bin 160 its tap gives **2,497**, versus **2,610** for the single drive. Thus even an exactly identical prefix at this meter leaves two physically distinct mounted preparations. [Two-tone books](two-tone.json.gz)

For OW-31 the calibrated spatial tag and the later spatial-energy estimate agree on included single-drive packets without using the drive name. Either the additional aperture or the independent energy rejects this particular two-tone alternative. Search for an event-by-event tag at an absorbing detector still requires a physical coupling between an incident excitation and that detector. The chamber's radial meters report coherent output amplitudes.

Run `python3 -IBS read.py`, `python3 -IBS cards.py --check` and, with the candidate's native dependencies, `python -IB acquire.py`.
