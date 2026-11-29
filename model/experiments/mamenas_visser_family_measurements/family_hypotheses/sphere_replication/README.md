# Does the twelve-word recurrence travel beyond the discovery address?

Two simulated observers confirmed a distinctive local recurrence on **25 of 960 level-12 ports** and **17 of 960 level-13 ports**. Both material sectors contain confirmed examples. The discovery used level-13 cell 0, port 3. This test froze its twelve-word comparison and replayed new addresses drawn without looking at their sectors, booking histories or polarizations. [Frozen address and detector rule](PROTOCOL.md) · [Extracted source words](bookings.json) · [Complete receiver counts](results.json)

Each level supplies four held cells from every one of its 20 geodesic root faces. Every port enters the denominator. For each source the two stations used the near/far study's fixed three ordinary tags and their Fourier-conjugate basis. A detector compares a uniform input tag against the terminal tag in the same basis. Each station prepared fresh banks of 2²¹ trials. The result counts a distinctive recurrence when both bases return with probability above 99% at twelve words, and at least one basis is below 95% at each of one, eleven and thirteen words. Both observers must clear all thresholds with simultaneous 99% coverage. The selectors use the measured correct and incorrect tags. [Discovery instrument and measure-and-prepare bound](../neutrinos/README.md)

| Local observer record | Level 12 | Level 13 |
| --- | ---: | ---: |
| Ports in the sample | 960 | 960 |
| High return in both bases at 12 words, including idle material | 55 | 55 |
| High return with resolved departures at all three other exposures | 25 | 17 |
| Inconclusive at the distinctive-return thresholds | 3 | 3 |
| Root faces with at least one distinctive return | 16 of 20 | 11 of 20 |
| Ports with two-basis score above the classical ceiling of 4/3 | 275 | 267 |
| Ports with no fired services | 22 | 32 |

Every distinctive return had active bookings, distributed across 23 sampled cells at level 12 and 14 at level 13. Idle ports returned both inputs perfectly at every exposure and therefore failed the departure test. Of the 542 ports clearing the weaker local coherence witness, 488 had active service. A port can carry phase information without passing the particular twelve-word recurrence test. Addresses outside this stratified sample have no measured prevalence estimate in the table. The reported 99% bound covers counting uncertainty at the tested addresses.

The two measured fidelities also close the premise of a finite quantitative implication. For the same trace-preserving channel on two complementary bases, its process fidelity to identity satisfies `Fprocess ≥ FZ + FX − 1`. The lowest individual station bound among the confirmed sources is **98.13% at level 12** and **98.22% at level 13**, rounded down. These numbers bound how well the local word preserves the encoded quantum process, including a reference entangled with the input. Each word is fixed across the tag choices and both stations retain every trial. [Hofmann, equation 15](https://arxiv.org/pdf/quant-ph/0409083) · [Detector counts and inferred bounds](results.json)

The source contains the two original sweeps from each stored sphere cell. Repeating those words and preparing complementary polarizations are experimental interventions. The conclusion is a recurrent, order-specific local polarization memory at multiple addresses. A travelling signal with independently identified charged daughters would be needed to infer a neutrino flavour. The same data supply neither a propagation time nor a neutrino mass. [Native archive reader](../../../mamenas_visser_formation/reader.py) · [Original near and far receiver tests](../neutrinos/README.md)

Reproduce from the RER root. Supplying the formation archive also checks every selected byte against the mounted run.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_hypotheses.sphere_replication --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_hypotheses.sphere_replication --check --archive "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129"
```

