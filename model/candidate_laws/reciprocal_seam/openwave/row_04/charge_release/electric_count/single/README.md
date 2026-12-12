# Can the listeners guess a sign on one copy?

**Yes. At waits 150 and 1,024 they beat the best guess based on the sign bias alone in every direction.** A reference owner chooses any two-outcome qubit axis. The 26 pairs keep the same electric readings whatever the choice. They pool one signed number each and guess which sign the reference owner recorded. The owner tells them the axis, withholds the sign and compares after they commit their answer.

These are simulated probabilities on fresh copies of the [four-wait experiment](../README.md), Level 1 of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Only 0.07337% of prepared triples pass both source checks. Score every such release. The settings below use the observers' continuing record counts from release, with the same [clock and phase conventions](../../../../../SPEC.md#declared-construction). A decision takes one copy. Verifying its success probability takes repeated trials.

| Trial | X | Y | Z | Minimum predicted over all axes | Lower bound from prior count |
| --- | ---: | ---: | ---: | ---: | ---: |
| At release | 74.81% | 58.43% | 74.65% | 58.17% | 41.35% |
| After 150 | 74.22% | 73.97% | 74.80% | 73.75% | 57.62% |
| After 1,024 | 73.74% | 74.33% | 74.73% | 73.16% | 57.41% |
| Without phase correction, 150 | 69.72% | 69.50% | 69.85% | 69.26% | — |
| Position copied, 150 | 50.09% | 50.00% | 50.22% | 49.99% | — |

X, Y and Z are rounded. Both bounds are rounded down. The marked control stays below **50.26%** on every axis. A guess using just the reference bias can reach at most **53.13%** on the corrected preparation. The original count gives an inconclusive bound at release. The growth of the worst-direction prediction reflects the rotation of the accessible electric quadratures. There is no growth in the number of quanta.

[Plan and pilot](DESIGN.md) · [Sign probabilities and error limits](guesses.json) · [Calculation](predict.py) · [Proof](PROOF.md) · [Controls](test_read.py)

The minimum prediction uses the specified source including the field ground. The final column needs the earlier bound on the travelling match and a calibrated quadrature instrument. It allows arbitrary contamination consistent with that bound. Both assume identical trials, a trusted choice of reference axis, precise linear combinations of the 26 readings and no disclosure of the answer. A detector whose decisions differ from the ideal comparisons on at most 2% of successes at each requested axis and appointment still beats the bias at both later appointments. These records alone do not establish such hardware accuracy.

## What the sign does and does not carry

The pairs can compute a guess for any axis from the same four real sums. Only one actual reference sign is available for comparison per copy. A shared classical direction could also support above-chance guesses. The [separate electric count](../PROOF.md) carries the entanglement evidence. No moving net charge follows. This is a distributed receiver. No individual pair has been shown to recover a qubit.

The same count implies a stronger **conditional prediction for added apparatus**. After a successful launch, an independent qubit could be compared with the retained reference in a Bell measurement. Each of the four outcomes would occur with probability above 16.8%. In the corresponding known basis the joint match of the travelling modes with that input and any untouched partner would be at least **94.4686%** for each outcome and **97.2343%** on average. All outcomes count. Without the classical answer the radiation has exactly the same marginal for every input. No joint Bell measurement, physical correction or coherent collection was carried out in the single-copy experiment. [Derivation and limits](PROOF.md#what-a-supplied-bell-comparison-would-do)

## Replay

Run these commands from the research root, using the same environment as the [array replay](../README.md#replay).

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.charge_release.electric_count.single
python3 -B -m "$m.predict"
python3 -B -m unittest "$m.test_read"
~~~

Add `--offline` to the prediction to use the deposited geometry. The tests also integrate the four measured coordinates directly using 65,536 quadrature points. Those points check the calculation. They are not measurements from a physical apparatus.
