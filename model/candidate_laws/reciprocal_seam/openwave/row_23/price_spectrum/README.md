# Can a change of coupling hide in one of the travelling signals?

**[Can one visit calibrate the phase?](../pulse_scale/README.md)** Observers 52 and 56 exchange two charges for one record and then exchange them back. At 919 records, 1 and 3 compare the turn of their interference pattern with and without that visit. They subtract the offset at the first record. The reverse comparison supplies a price at record 918. The ratio gives a step per action of 0.018518518519 within 3.6 billionths under the stated tolerances. The comparison needs a visible signal and matched inputs. It keeps the one-quantum bound above 97.23% at release without using a bridge phase or assuming a known ground. The strength still shows no intrinsic onset.

**A remote observer can separate all 26 frequencies of this sphere.** Two kinds of charge report the same strength at every one. Keep the same charges and randomly read one record early or late, and the apparent strength drops from 0.934 to 0.533 across the band. Even the agreement of three sources and two probes can survive a timing error.

[Design](DESIGN.md) · [Observer records](records.json) · [Line results](comparison.json) · [Proof and limits](PROOF.md) · [Scalar lemmas in Lean](Address.lean)

## What the observers do

Three pairs open a double beside a vacancy. They keep both possible locations of the charged product and both coin outcomes. Far away, 52 and 56 arrange one exchange after an agreed wait. They compare its cost when one opening sends the charge across and when it leaves the charge on the first side. They average over **all** locations of the other two births. No one acts on a pair in flight.

| Source | Visitor at 56 | Readings at 52–56 |
| --- | --- | --- |
| 1–3 | Colour, +1 third | Recover strength and phase separately at each frequency from local prices alone |
| 10–11, 25–66 | Same colour | Change the source and keep the predicted gains |
| All three | Lower, −3 thirds | Change the charge and balancing stocks and keep those gains |

The complete Level 1 archive of release `20261203-electric-seams-v1`, seed 2026120113, authenticates the contacts and chart. Manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The prices are **simulated follow-ups**. The [charge-release experiment](../../row_04/charge_release/README.md) identifies this distant contact. Here the three charge locations stay readable. There is no launch selection or inverse operation.

On fresh balanced copies the neutral upper at 52 exchanges with 56. The reader pays the local electric cost of that final exchange, excluding preparation and timing. Other copies measure the change of the conserved quadratic and the electric reading directly. Compare each observer's own continuing record counts from formation under [c3 and c6](../../../SPEC.md#declared-construction). The chart, clock correspondence, action unit and supplied ground are inputs.

## What changes

| Frequency, radians per record | On time | One early or late |
| ---: | ---: | ---: |
| 0.366007 | 1.000000 | 0.933764 |
| 0.769771 | 1.000000 | 0.718070 |
| 0.798521 | 1.000000 | 0.697767 |
| 1.008749 | 1.000000 | 0.532920 |

These are relative gain amplitudes. The first price series has 53 independent waits. It predicts 14 additional waits through record 1,103 for all sources, charges and instruments within 1.3 × 10⁻¹¹ in normalized signal. Across all calibrated lines the largest complex discrepancy from unit gain is below 2.9 × 10⁻⁹. The timing control reproduces cos φ within 2.8 × 10⁻⁹. Its **squared** response passes half between lines 9 and 10, as predicted from timing alone.

The two endpoints constrain a [class of screening curves](PROOF.md#how-much-of-a-change-could-be-hidden). Even with a free constant baseline, a sum of same-sign terms in that class can hide less than 1.1 × 10⁻⁶ total strength with half scales **inside this band**, under specified calculation tolerances. This bound assumes the free frequencies, weights and timing. No finite-shot accuracy is claimed.

The source locations themselves show **no bright gap**. The charge stays on the same side in all four branches of a released birth. One booked exchange changes the side in all four. In a stationary positive spectrum the one-record displacement test then excludes all visible nonzero frequencies of the released location. A signal emitted when the pair opens need not be a freely responding charge.

## Implication for the row

The [criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) scores the change of coupling and its onset, [allowing another mechanism](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690). The [free bridge](../free_scale/README.md) had no propagating modes. Here every travelling line is visible. One calibrated interaction suffices on both price instruments.

The [row's theorem chain](../../solutions/row_23.md#the-premises) still needs a source of a change on the physical interaction. Identify a freely changing charged record with a nonzero bright frequency on the same clock, then test the predicted turnover of a second charge's price with independently logged appointments. The [active birth](../birth_line/README.md) supplies its own exchange drive. A different collective observable, a new pole or a response beyond the sampled band remains possible. This result supplies no grade increase or submission.

## Replay

From the RER root with NumPy, SciPy, SymPy, mpmath, NetworkX, Node and the adjacent Collider checkout. The default acquisition checks the mounted release. Pass `--archive-only` for the sealed local inputs. The reader and tests use the committed records and an independent chart rebuilt from the RER archive.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.price_spectrum
d=model/candidate_laws/reciprocal_seam/openwave/row_23/price_spectrum
python3 -B -m "$m.acquire"
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_spectrum"
openssl dgst -sha256 "$d/records.json" "$d/comparison.json"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Address.lean")
~~~

| Receipt | SHA-256 |
| --- | --- |
| records.json | `2793829c75ecd0820c890a5cfc40a6f33b79c1c81065deef7eb9cc6fa4aecff0` |
| comparison.json | `b88dd451f6fea4402e210fc57a48837c54610dee80943f5bb99d2ea903fe59da` |
