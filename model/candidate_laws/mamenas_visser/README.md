# Mamenas-Visser law

**Piotr Mamenas and Maarten Visser discovered the Mamenas-Visser law.** A port on the 12-port cell can retain a public yes-or-no sector record while a phase inside that sector turns. In the combined clock, observers compare Interval Echo’s count of accepted repairs with an independent measurement of that phase at reunion. RER registers Mamenas-Visser as an experimental candidate. Interval Echo is the active candidate. [Specification](SPEC.md) · [Executable law](candidate.py) · [Candidate register](../CANDIDATE.md)

## How two observers read the clock

Interval Echo publishes one bit at each opportunity. An accepted repair turns the Mamenas-Visser hand through a calibrated angle. A zero leaves it in place. At reunion, one observer can read the accumulated tick count and another can measure the phase using two detector settings. At the tested contrast, each accepted tick adds **0.44829643 radians**. Two simulated journeys gave 11 and 15 elapsed ticks. The measured in-phase click rates were **60.72% and 95.22%**, against predictions of 60.86% and 95.21%. The experiment supplies the trigger and the phase calibration. [Clock experiment](../../experiments/mamenas_visser/README.md#interval-echo-clock-comparison) · [Recorded tick histories](../../experiments/mamenas_visser/clock_records.json)

What the two laws share is the accepted event history. At each tick the phase samples a continuous rotation within one sector. Distinct rotations can give identical readings at all whole ticks and different readings halfway between them. A separate experiment relates the two hands to modular flow for a calibrated reference. The same clock also times a scalar-field experiment and a one-particle Dirac field on a chart with supplied spatial transfers. [Field and modular-clock measurements](../../experiments/mamenas_visser/CLOCK_FIELD.md)

## OpenWave Row 4 · Stable pairs

The local Row 4 comparison covers all **66 two-defect placements**. The terminal sector readings recover the two original ports after any finite number of native seam operations. All 30 neighboring pairs stay neighbors, and all 36 separated pairs keep their separation. Adjacent defects lower the measured squared mismatch by $4/3$ relative to two isolated defects. This establishes free persistence and a contact effect on one cell. A binding-energy inference also needs a calibrated relation between mismatch and energy. [Row 4 report](openwave/row_04/README.md) · [Design and controls](openwave/row_04/DESIGN.md) · [Complete results](openwave/row_04/results.json)

## What a seam or defect detector records

Observers first compare independently prepared endpoint stocks and publish their contrast. That number fixes the strength of the next seam operation. On seam $(0,1)$ the measured contrast predicted a click probability of $0.34024\pm0.00924$. A separate simulated detector recorded 67,509 clicks in 200,000 trials. Reversing the seam changes the predicted click rate from 0.33789 to 0.66091. Opposite sharp sector labels survive service at both ends. [Seam experiment and records](../../experiments/mamenas_visser/README.md) · [Evaluation](EVALUATION.json)

There are 96 distinct shapes of sharp sector records up to rotations of the cell. Two observers given anonymous preparations can also agree on a stationary defect's internal polarization. Keeping either outcome of a linear-axis measurement of a circular launch gives a linear polarization. Pooling the outcomes gives a mixed reading. [Protected defect catalogue](../../experiments/mamenas_visser_defect_catalogue/README.md) · [Observer histories and particle comparisons](../../experiments/mamenas_visser_defect_catalogue/particle_search/README.md)

## Replay

Run from the RER root. The package name is `mamenas_visser`. The saved records and evaluation retain the identifier `n4_register`, and either name selects the same law.

```sh
python -m model run --law mamenas_visser
python -m model evaluate --law mamenas_visser --criterion OW-04
python -m model.experiments.mamenas_visser.clock_bridge
python -m model.candidate_laws.mamenas_visser.openwave.row_04 --check
```
