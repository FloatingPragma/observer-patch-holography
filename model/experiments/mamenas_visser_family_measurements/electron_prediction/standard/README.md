# A Z standard on the four rest-excitation clocks

Two simulated observers measured **194.385 [194.199, 194.571] GeV per rest-chart angular-frequency unit** on a shared-ring apparatus at refinement 64. The physical input was the 2026 PDG Z mass, **91.1879 ± 0.0020 GeV**. Its separate one-standard-deviation contribution to the scale is 0.00426 GeV per unit. The calibrated result assumes the neutral branch of the supplied gauge field is the physical Z. [PDG gauge-boson table, p. 2](https://pdg.lbl.gov/2026/tables/rpp2026-sum-gauge-higgs-bosons.pdf) · [Raw counts](results.json)

| Level-13 cell 0 port | Rest angular frequency | Independently measured signed beat against Z | Conditional rest energy in GeV, 99% counting interval |
| --- | ---: | ---: | ---: |
| 1 | 0.76981 | +0.30072 [0.30026, 0.30118] | 149.639 [149.411, 149.867] |
| 2 | 0.45650 | −0.01267 [−0.01311, −0.01222] | 88.737 [88.575, 88.900] |
| 4 | 0.31998 | −0.14909 [−0.14952, −0.14865] | 62.200 [62.053, 62.347] |
| 10 | 0.47528 | +0.00617 [0.00575, 0.00659] | 92.387 [92.209, 92.566] |

The source uses the original positive-circular projection of each archived stock and its own axial host. The code uses the original address, transcript, native service word and measured booking. A six-key whitelist excludes archived energy calibrations and particle labels. The gauge coefficients come from two measured first-cell seam rates at separately booked squared mismatch 0.641708. The gauge experiment assigns them to two electroweak couplings and sets the breaking parameter to one. Coherent positive-frequency preparation, spatial guides and the joint phase comparator are apparatus inputs. A source, standard and two distinct clock histories have all been specified. The physical identities of the sources remain open. [Rest preparations](../../rest_mass/README.md) · [Gauge-field and coupling premises](../../gauge_bosons/mass/PROTOCOL.md)

## How observers align the time standards

The supplied rest guide has circumference 32 and signal speed 1. The supplied gauge guide has circumference 16 and continuum speed 1/2. We assign the same circumference and signal speed in physical units. This equates the two chart-time units. The authors of the separate source experiments used different service conventions. The rest guide advances by one site per accepted bit with chart duration 1/N. The earlier gauge experiment advanced an entire gauge-time unit per bit. Here the common-ruler arm applies the same gauge Hamiltonian for 1/N per accepted bit. All materials hold on a zero. The two independent archived clocks reached the 96-bit appointment at opportunities 215 and 183. [Rest guide and archive](../../rest_mass/__main__.py) · [Gauge Hamiltonian](../../gauge_bosons/mass/__main__.py)

To read the relative clock rate, send the same positive winding around each guide. The periodic forward difference changes the gauge frequency by sinc(k/128) relative to exact translation. The two independent winding comparisons at N=64 gave relative rates **1.00004 [0.99561, 1.00448]** and **1.00003 [0.99787, 1.00219]** after the finite correction. X and Y phase counts resolved the unique signed branch at training stops 1, 2, 4, 8, 16, 32 and 64. Stop 96 independently checked the resulting prediction. Both labs also repeated the common-ruler measurement on the original unrefined word, using stops 1, 2 and 3. There the scale was 194.380 [194.283, 194.476] GeV and port 1 read 155.218 [155.099, 155.336] GeV. The two port-1 values resolve the material discretization effect. [Detector and phase decoder](__main__.py)

The joint detector interchanges the material and standard arms of a controlled path comparator. Its signed quadratures measure the material excitation relative to its host against the positive neutral-field branch. This provides separate counts from the two one-arm frequency readings. All 24 two-reader port/setting comparisons agreed with the forecast from separate arms. The neutral reference frequency on the common refined clock was **0.469110 [0.468661, 0.469560]**. Energy is the ratio of the two measured rest frequencies times the physical Z input. Detector intervals condition on the installed rates, bookings and enrollment. The finite 99% event covers the 2,408 new quadrature banks together. The PDG scale error and the choice of physical source are separate. [Counts for every stop](results.json)

## What the clocks fix

| Refined apparatus | Held second winding, relative clock rate | Neutral gap in rest-chart units | Port 1 with Z anchor, GeV |
| --- | ---: | ---: | ---: |
| Common ruler | 1.00003 | 0.46911 | 149.639 |
| Original gauge gate per accepted bit | 63.99763 | 30.02313 | 2.33811 |
| Double gauge cadence | 2.00038 | 0.93824 | 74.81899 |
| Common cadence, double breaking | 1.00013 | 0.93819 | 74.82266 |
| Common cadence, zero breaking | 1.00014 | [−0.000509, 0.000341] | No positive reference resolved |

A shared accepted tick alone permits different field cadences. The winding experiments resolve those cadences. Even after the two material null clocks agree, changing only the supplied breaking multiplier changes the physical conversion. A native determination would require measuring the breaking normalization relative to these same sources and a neutral-current signature on the same pole. A separately established electron identity would also be required for interpreting a port energy as the electron rest energy. The finite common-scale quotient removes an overall unit, while preserving independent relative parameters. [Finite scale theorem](../../../../../Lean/Screen/ElectroweakPoleScaleQuotient.lean) · [Neutral-current signatures](../../../../../Lean/Screen/NeutralCurrentDictionary.lean)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.electron_prediction.standard --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/electron_prediction/standard/test_standard.py
~~~
