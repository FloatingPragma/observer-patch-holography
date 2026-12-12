# Can the incident wavelength change a charge's next payment?

**[Can a third charge link disjoint crossings?](../mediated_price/README.md)** Left alone, the third charge adds zero to the interaction price. At a radius of two bonds, mixing its two alternatives at record 19 gives a joint probe score of 2.932817 against a limit of 1 for mixtures of independent preparations. Recording the initial location removes the effect. The half response arrives after seven records for one exchange direction and four for the combined comparison. Changing the charge radius from 1.5 to 2 bonds leaves those times unchanged. The operation and the choice of readings set the scale.

**Yes. A second clock setting reveals why.** A single quantum alters what a colour pays to cross an illuminated birth. With one record between contacts, half the normalized change occurs near the inverse charge radius. Allow four records and the crossing moves by a factor of 1.81. The radius stays fixed. A single independently calibrated phase gain predicts the prices at all 26 spatial scales.

There is also a positive result about the incoming signal. **An ordinary random wave added to the ground cannot reproduce one of the prices while matching the electric powers** on the tested mode. The result requires a calibrated source, coherent returns and the specified line isolation.

[Design](DESIGN.md) · [Prices](prices.json) · [Independent electric powers](moments.json) · [Results](comparison.json) · [Proof and scope](PROOF.md)

## What is held fixed?

The [bridge experiment](../crossed_price/INCIDENT.md) identified a target which cannot feel an incoming circulation. Choose instead the strict birth at 1–3, service 36 on the complete Level 1 sphere. Both charge positions occur with probability 1/2, giving rms radius R = 0.5 enrolled bond. The same target is illuminated on **all 26 lines** of its face chart. The incoming scale k is the rms spatial variation measured from signed seam increments and their circulation around the enrolled faces. One more clock record independently checks each line.

* Use the original strict column, keeping both locations and both private coins. Let the charge evolve for N records of each holder, apply its c1 return and repeat once. Match the record counts of 1 and 3. No fresh primary service is booked during either wait, even when the intermediate return has created a double and a vacancy.
* A positive colour moves from 0 to 18 via 3 and 1. Measure the net change of electric square on all three links divided by 18. Negative prices mean the field loses energy. A matched charge record made between returns changes this payment. Subtract the unmarked mean from the marked mean, with every blank and both charge outcomes included. Two relative phases resolve the signed response. This meter covers the last transposition. It excludes the controller and preparation.
* Repeat on each incoming mode with the timing, probe and source fixed. Compare the price contrast with its ground reference. On separate copies measure the corresponding loss with only one window. Divide the two-window loss by the single-window loss. This removes the individual line's illumination and the single-window bandwidth. It leaves the difference between two intervals, which can change with frequency even at fixed coupling.

Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups on the archived service and enrolment. The balanced exterior, incoming preparations, continuing records, [c1–c6](../../../SPEC.md#declared-construction), phase masks and terminal probe are supplied.

## Two different apparent scales

The ratio is 2−2cos(Nφ), where φ is the independently measured phase advance of that incident line. Use the maximum over the full registered band 0 ≤ k ≤ 3 as the unit for each bank. The continuous half point is a prediction between discrete measured lines.

| N | Maximum | Last measured fraction below half | First above half | Predicted k at half | kR |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0.490779 at 2.101668 | 0.563860 at 2.252719 | 2.121320 | 1.060660 |
| 4 | 4 | 0.446716 at 1.091901 | 0.504491 at 1.177148 | 1.170542 | 0.585271 |

The same spatial scale 1.759940 gives 34.4% and 86.2%. Correct for the measured electric power in the difference of the two windows as well. Over the 104 price contrasts, the inferred phase gain ranges from 0.0555555553 to 0.0555555601 radians per electric third. The [separate visitor calibration](../pulse_scale/README.md) predicts 0.055555555557. Increasing just the highest line's induced loss by 5% fails the calibration. In a follow-up, mixing each quantum preparation with the ground to equalize difference power leaves less than 10⁻¹¹ spread in each bank's real price contrast.

## Does a random wave of equal power work?

Choose the fourth line, k = 1.759940, with N = 4. This example was selected after inspecting the prices. It gave the largest separation from the classical bound. On independent copies read the excess electric second moment at 1–3 at zero, one and two records. It is 1.06761979 on each reading for both the quantum and the random control. These three readings constrain the second moment of the phase difference for **any** classical mixture of coherent displacements on this mode, even asymmetric mixtures. The [calculation](PROOF.md#which-classical-waves-are-excluded) gives the following comparison.

| Incident preparation | Unmarked payment | Marked payment | Real part of complex price ratio to ground |
| --- | ---: | ---: | ---: |
| Ground | −0.040773442 | 0.014331896 | 1 |
| One quantum | −0.037634063 | 0.014331896 | **0.943029507** |
| Four random phases, same powers | −0.037671668 | 0.014331896 | 0.943711924 |
| Any such classical mixture | | | ≥ 0.943568396 |

The ratio uses both price quadratures. The first two numerical columns give only the in-phase payments. A classical control can match all three powers and miss the price. The reading distinguishes incident preparations under trusted operation. There is no inference that the archive carried a quantum or that this identifies a particle species.

## Assessment and replay

Keep **OW-23 Partial, expected 🚧**. The [published criterion](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) permits a [different route to the reading](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690). A calibrated incident scale now alters a full crossing price. The two-interval power predicts the change. The observed width does not force the crossing. A coupling onset selected by a freely responding charged source remains open.

From the research checkout use NumPy, SciPy, Node and the adjacent Collider checkout. The first two commands also accept `--archive-only` for the sealed local chart alone. The comparison uses only Python's standard library.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.incident_response
d=model/candidate_laws/reciprocal_seam/openwave/row_23/incident_response
python3 -B -m "$m.acquire"
python3 -B -m "$m.variance"
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_response"
~~~
