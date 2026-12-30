# Which clock and which third carry across these instruments?

## A clock for one directed link

**Count one hub issue as one unit and one receipt from that hub as three.** This fits the N→Z link on the four-worker optical detector and the four-motor gravity records when the fork counts its pilot. There is an exact reason for the agreement. Every third issue of the payer sends to that receiver. The clocks can share this cadence without identifying how much time the receiver spends between pilot marks.

[Prediction](PAYER_PLAN.md) · [Paid drives](payers.json.gz) · [Native acquisition](modes.py) · [Reader](payers.py) · [Test of a common weight at both ends](CLOCK.md)

**2b.** Keep N and Z fixed, change who receives the external grants and repeat each drive twice from the aligned opening. The first three rows determine the rate in the class of affine local issue and receipt counters. P was held for a check.

| Grant site | Grants per cycle | N issues | N receipts | Z issues | Z receipts |
|---|---:|---:|---:|---:|---:|
| Z | 18 | 9 | 9 | 21 | 3 |
| W | 18 | 9 | 9 | 3 | 3 |
| N | 6 | 9 | 3 | 3 | 3 |
| P | 18 | 9 | 9 | 3 | 3 |

The active doors return and the same events can repeat with passive buyers. Any fixed rate mismatch between the two counters grows under repetition. For bounded drift, comparing the first two rows forces zero weight on Z's issues. Rows two and three force zero weight on N's receipts. The remaining counts fix the 1 to 3 scale up to a common multiplier. In particular the forward cadence survives the P check. The reverse contact on Z drive still has a lag spread of **two hub issues**. In this clock Z can make several payments on one date. If every entry must advance time strictly, no counter in the tested class works across the drives.

For the [gravity fork](../../../../../../source_cone_geometry/free_release/source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/README.md) use each motor's actual issues on all doors and the observer's receipts on the designated pilot contact. All 19 marks keep the same offset at both widths, near and far, on either guide and source holding. Counting *all* receipts introduces an exact slip of three issue units because the observer also receives the science ticket. The pilot test reuses a matched message at the endpoints. It licenses a comparison of periods on this directed channel. It supplies no independent time of flight, clock inside a pilot gap or ruler.

## One observer can resolve eighteenth parts

**1 and 2a.** Under the Z drive, Z alone can recover a finer reading than the earlier ternary comparisons. From the known inquiry start, take its first **21 new entries**. Only two or three of these are incoming payments. They identify the first component $\alpha$ of the [measured pair](../SECTORS.md) modulo 18, on all 81 calibrated starts. There are 42 such local words. With twenty entries some words still mix different thirds. On the recurring subset alone the corresponding minimum is twenty. These are entry counts, so Z needs its intervening issues even though its link clock ignores them.

Choose one Z input as one step. The unique additive reading in eighteenths available to Z under this drive and normalization is $13\alpha\bmod 18$. Indeed, $Z=(7,0)$, so a homomorphism assigning Z one must give the first generator 13. The second generator has order three and can map to 0, 6 or 12. A single W and a single P give identical complete Z books through two periods, which repeat. Their second components differ by two and the first components agree. Only coefficient zero survives. The [reader](phase.py) calibrates with the 81 paid starts on one mounting and applies that code directly to the three original routes on both.

| N's exit | Intact | Withdrawn at W | Difference in eighteenths |
|---|---:|---:|---:|
| W | 3 | 8 | 13 |
| P | 11 | 16 | 13 |
| Z | 1 | 6 | 13 |

There is also a direct criterion for choosing among the [three ternary calibrations](../README.md#three-readings-of-the-same-standards). Demand that the reading be the reduction of an additive count modulo nine on the **same** four-input apparatus, with Z one. Every such count has the form $4\alpha+j\beta$ with $j=0,3,6$. All reduce to $\alpha$ modulo three. This selects the normalized inverse-command reading on the singletons. The other two signed work scores still apply to their own price measurements. No additive count modulo 27 can give Z one, since 18 Z inputs restore its class.

The W contribution thus reads 13 modulo 18, 4 modulo nine and 1 modulo three. These are reductions of a measured count. They do not equate these fractions of a physical turn. Z's complete local word can change shape. The [independent chamber](../../../../../charge/ordinary_source/phase_subdivision/chamber/README.md) resolves both signs of a supplied third turn. A phase transfer to that chamber at fixed loading and appointment, or an electric interpretation, still requires evidence.

Run `python3 -IBS payers.py` and `python3 -IBS phase.py`. The former uses [the new payer series](payers.json.gz) and the original gravity tickets. The latter uses [the two-clock series](books.json.gz) and [extra starts](transient.json.gz). Run `python3 -IB modes.py` for the native payer replay.
