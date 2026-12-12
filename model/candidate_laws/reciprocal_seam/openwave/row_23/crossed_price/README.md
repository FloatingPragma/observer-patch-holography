# Can the same visitor change what it pays on its next crossing?

**[Does the radius set the change in price?](../incident_response/README.md)** A charged visitor crosses a pair that responds to incoming waves. The radius stays fixed. Spacing the returns four records apart instead of one moves the half point from 1.061 to 0.585 in units of inverse radius. One calibrated strength predicts all 104 contrasts. At one frequency a single quantum also gives a price ratio below the limit for a random classical wave with the same measured powers. The half point follows the clock setting.

**Yes, on a charged birth with two active returns.** One colour visits the same two ends for 128 records in total. Shift how many of those records come before the first return. Its next crossing costs **0.006944** in one schedule and **0.131915** in another. Leave a private charge mark between the returns. Both now cost **0.069444**. No outcome has been discarded.

[Plan](DESIGN.md) · [First readings](records.json) · [Direct payment plan](PRICE_PLAN.md) · [Direct readings](direct.json) · [Results](comparison.json) · [Calculation and assumptions](PROOF.md) · [Lean identities](Price.lean)

## What the holders recognize

On the complete Level 4 sphere there are eight strict birth bridges. Just one has an additional access on both sides, **3665–3676**, service 22. Use its strict column on a balanced fresh preparation, retaining both locations and both private coins. The target stays at its original contact. The independently recorded position frequencies are half and half. Its rms radius R is half an enrolled bond. The charge at 3676 changes in half the records on copies read just before and just after a c1 return.

The archive supplies the service and the chart. These experiments are simulated follow-ups. The three colours, the vacancy used by the probe, the two c1 returns with calibrated phase choices and the long record program are supplied. Use release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.

The same charged colour moves from 3670 to 3667 and back in each window. The enrolled path crosses the birth. A single record across it changes the relative phase of the two charge positions by δ = 1/18 radian, calibrated before reading the prices. Each window lasts 128 continuing records of the holders. The first visit lasts 64+u records, the second 64−u. The two histories that switch sides in opposite orders see a phase difference of 2uδ. Write q for the difference of their phase gradients per bond, so qR = uδ. This compares resolutions on one bond by varying a dwell imbalance. It does not measure the momentum of a freely incident particle.

**Wait convention.** No fresh primary service starts during either wait or the delayed control. An echo can return a double next to a vacancy. That blank is held for the prescribed c1 sequence. A new ordinary strict service there would change the history.

## Two measurements of the change

First change the two visits independently by one record either way. Compare how much the first visit changes the effect of the second on the next crossing price. Average over two fixed common phases. The [charge histories alone](PROOF.md#the-switching-histories) predict this mixed response G with its sign and size.

Then leave the visit lengths unperturbed. Average actual crossing prices over four equally probable common phases, comparing with a separate copy where a permanent record of charge is left between the two returns. Both groups of trials include the blank and both charge locations. Each result below is an electrical payment across the birth bridge, in units of the change of squared electric thirds divided by 18. Access and controller work are outside this meter.

| u | qR | G | Next price | With mark |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0.062500 | 0.006944 | 0.069444 |
| 9 | 0.5000 | 0.033769 | 0.035676 | 0.069444 |
| 10 | 0.5556 | 0.027729 | 0.041715 | 0.069444 |
| 14 | 0.7778 | 0.000953 | 0.068492 | 0.069444 |
| 15 | 0.8333 | −0.005983 | 0.075427 | 0.069444 |
| 28 | 1.5556 | −0.062471 | 0.131915 | 0.069444 |
| 57 | 3.1667 | 0.062421 | 0.007023 | 0.069444 |

The measured rule is **G = marked price − next price = cos(2qR)/16**. Its first half point is qR = π/6, between u = 9 and 10. Changing the action to 27 gives 1/27 radian, placing half between 14 and 15. The difference reverses under an extra half turn on the second return. Shortening the windows to 96 records at fixed u, moving visits within the windows or waiting another 17 records after both contacts preserves the tested differences. Without the intermediate return the response is flat across u. With neither return it is zero.

## Does a different incident wavelength change the price?

An [independent spatial test](INCIDENT.md) changes the incident wave while holding the timing fixed. The very same colour crosses a second link where the wave changes its payment. The bridge has no response to that wave. The mixed effect of the two visits still agrees even when the meter includes all three links. This separates a measured history dependence of the price from a dependence on incoming spatial frequency.

## What this establishes for OW-23

The [criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) scores the [reading](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690). This comparison establishes an induced price with an onset predicted from an unstaged birth and its recorded changes of address. The same initial location lottery cannot reproduce it. The [earlier power](../released_radius/README.md) is nonnegative. Here the change can be negative, and obeys the exact relation 16G = 2 cos²(qR) − 1. The mixed response and the direct payment are two checks of one interference term.

**Keep the existing Partial assessment and filing hold.** The registered electric square has constant crossed work on sharp addresses. A supplied c1 operation permits the switch. A single bond sets both the position width and the dwell-based ruler. This leaves independent physical momentum, a scale selected by a freely responding charge and identification of the lightest charged excitation open. The result does not establish vacuum running.

## Replay

From the research checkout with NumPy and NetworkX, run both acquisitions. Add `--archive-only` to each for just the pinned chart. The reader uses the Python standard library.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.crossed_price
d=model/candidate_laws/reciprocal_seam/openwave/row_23/crossed_price
python3 -B -m "$m.acquire"
python3 -B -m "$m.acquire" --direct
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_price"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Price.lean")
~~~

| SHA-256 | Receipt |
| --- | --- |
| `dcb6fe4892614b3c638e79a0021ed8aa77e4494ffdbbcf34ba4b3aea19762b3c` | records.json |
| `5e16b03dbd8983ee012397797151c0db7e11cb5402d34d7fbdc3fe2716f9bb1b` | direct.json |
| `c3057657606abd94b28c9478dad59f8808bac63341737aeee3e608e9ac6be1ff` | comparison.json |
