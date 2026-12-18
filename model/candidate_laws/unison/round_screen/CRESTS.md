# Moving the relay changes when its reply reaches home 0

The [single-receiver test](spectra/identification/RANGING.md) uses a separate calibration to identify the return in each live record without the disabled history. The raw crest and matched subtraction below retain their original definitions.

**2a · Propagation and 2b · Matched returns.** One strong dipole launch per settlement gives five distinct travel times as the answering home changes. At the four held placements, the earlier angular calibration misses the average one-way marker by **1.23 writes RMS**. A fixed delay taken from home 15 misses by **11.29 writes RMS**. The relay responds to its own live record. Home 0 can identify the return crest here by comparing with a separate settlement that disables the reply. Its raw first crest fails that test.

[Program](crests.py) · [Both endpoint rate histories, drives, timings and commitments](crests.json) · [Tests](test_crests.py) · [Earlier single-placement ambiguity](WIDTH.md)

## Preparation and clocks

Seven complete 1,280-home Arc settlements use seed 4804, retaining its known load history and all 195 active writes. Each includes the usual clock impulse at opening 1. The silent control has no differential pulse. The disabled control adds a differential pulse but no relay answer. Each remaining preparation enables exactly one relay. The simulations deliberately share their random inputs, enabling subtraction with matching background. They are seven different records on one allocation path. No independent sampling uncertainty is inferred from their count.

Home 0 sends on corners 166 and 163 with opposite impulses of magnitude 2¹⁸ at opening 78, after write 77. This is stronger than the [earlier radar probe](RADAR_PLAN.md). The five stations were chosen by placement before the run. Reflection across the same plane exchanges the two corners of each dipole. The table lists the positive corner first. At the relay subtract the second measured rate from the first. The first positive peak of at least 128, above its predecessor and at least as high as its successor, is recognized on the next write. At the following opening the relay issues opposite impulses of magnitude 2²⁰. Each active path's two stations verify the same delivered commitment.

To isolate the return, subtract home 0's differential rate in the disabled preparation from its differential rate with the relay. Use the same peak rule at 512. Both legs use the [three-sample parabola](TRANSIT.md#who-sees-the-marker) around the first qualifying crest. A marker at write j with fitted offset δ has age j−1/2+δ minus the number of completed writes at the relevant launch. Pass agreement aligns the counts. The interpolated ages are a timing convention for the mid-pass rate. A crest is known only after the following sample. Nothing in the online relay uses the paired control, angles or speed.

| Home | Relay pair | Angle, rad | Out peak write | Reply after | Back peak write | Out age | Processing | Back age | Total elapsed |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 415, 408 | 0.233 | 81 | 82 | 86 | 3.985 | 1.015 | 3.984 | 8.984 |
| 62 | 589, 588 | 0.508 | 85 | 86 | 94 | 7.895 | 1.105 | 7.893 | 16.893 |
| 52 | 357, 356 | 0.790 | 90 | 91 | 104 | 12.074 | 1.926 | 12.070 | 26.070 |
| 432 | 359, 358 | 1.051 | 94 | 95 | 112 | 16.263 | 1.737 | 16.184 | 34.184 |
| 445 | 633, 632 | 1.333 | 98 | 99 | 120 | 20.750 | 1.250 | 20.639 | 42.639 |

Processing is the measured gap from the outgoing crest to the reply opening. Total elapsed includes that gap. The comparison below uses the average of the two travel ages. The two legs differ by at most 0.112 writes. Halving or doubling either peak threshold in the recorded series leaves all ten peak writes unchanged. No relay passes threshold on the silent control.

**False returns.** The raw sender immediately picks up its own pulse at write 78. Even with the actual reply opening given as a gate, its first subsequent qualifying raw crest is at 83, 89, 94, 100 and 100 respectively. The disabled record gives precisely those same five results. These earlier crests fail to identify an answer. All five returns in the table require the matched difference. No autonomous return detector has been established by this experiment.

## Placement and width

Use the angular separation between normalized dipole midpoints on the [supplied round chart](geometry.py). The transmitting pair itself spans 0.1403 radians and the relay pairs span 0.1565–0.1648. Home 15 alone gives a fixed one-way latency of 3.9843 writes or a through-origin slope of 17.1036 writes per radian. On the other four placements the angular rule has RMS error 1.595 versus 11.288 for the fixed latency. No placement gets a separate delay fit.

The earlier [single-corner calibration](transit.json), 16.7281 writes per radian, improves the held RMS to 1.232. The respective observed-minus-predicted errors are −0.600, −1.141, −1.356 and −1.603 writes. At the same calibration using the positive-to-positive endpoint separation gives 1.181 RMS. Using opposite signs gives 1.422. The difference between these endpoint conventions matters. A crest of the differential combination need not occur at a point-source front. These observations discriminate a placement-independent timer. They leave a systematic error in the angular prediction and supply no independent proper time or curvature.

## Why the matched responses agree

A further control compares the entire outgoing and returning traces. Subtract silent from disabled at the relay, divide by 2¹⁸ and align to the sending kick. Subtract disabled from active at the sender, divide by 2²⁰ and align to the answering kick. Over 522 common lags across the five placements the largest absolute discrepancy is below 5.6 × 10⁻¹⁶. Reversing the sign of one trace gives a maximum discrepancy of at least 0.073 on every pair.

Under the [linear instrument](FIELD.md#the-two-instruments) with identical allocations and noises, the rate difference at lag r after a single kick has matrix Pᵣ. With K the symmetric weighted difference Gram matrix including the pin,

    P₀ = I,    P₁ = I − h²K,    Pᵣ₊₁ = (2I − h²K)Pᵣ − Pᵣ₋₁.

Indeed the difference in position advances by h times the rate difference, and the two half kicks between rate readings sum to minus hK times the intervening position difference. Each Pᵣ is symmetric. For signed dipole vectors a,b this proves bᵀPᵣa = aᵀPᵣb. The agreement checks exact linear reciprocity with common random inputs. It gives no such numerical precision for independent noisy trials.

From the repository root run `python3 -B -m model.candidate_laws.unison.round_screen.crests` to repeat all seven settlements and check the receipt. Add `--write` to regenerate it. The small tests replay the archived rate columns directly.
