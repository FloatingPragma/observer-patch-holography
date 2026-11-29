# What supplies the energy of an upward charged transition?

The two simulated observers can distinguish a cold decay from an upward transition powered by the measuring apparatus. In the level-13 preparation, the lowest charged tag ended on a heavier tag with a resolved neutral pair in **4.535% and 4.505%** of launches after a rectangular pulse of duration 192. The work pointer registered energy leaving its battery on those same events. A smooth pulse of the same duration and integrated squared interaction strength reduced the rates to **0.437% and 0.446%**. A cold energy-conserving interaction gave **zero** such events, while each of its three downward channels fired in **17.95–20.29%** of the corresponding launches. [Frozen protocol](PROTOCOL.md) · [Detector histories and clock readings](results.json)

| Level 13, duration 192 | Observer A | Observer B |
| --- | ---: | ---: |
| Lowest tag emits a resolved pair into a heavier tag, rectangular grid bath | 47,550 / 1,048,576 | 47,240 / 1,048,576 |
| Signed battery pointer on those events | +0.2972 [0.2709, 0.3235] | +0.2962 [0.2698, 0.3226] |
| Signed inert pointer, same pulse and daughter distributions | −0.0017 [−0.0280, 0.0246] | +0.0132 [−0.0132, 0.0396] |
| Lowest tag emits upward, smooth grid bath | 4,578 / 1,048,576 | 4,676 / 1,048,576 |
| Lowest tag emits upward, switched bath with three additional beat modes | 49,555 / 1,048,576 | 49,704 / 1,048,576 |
| Lowest tag emits upward, cold conserving vertex on that same enlarged bath | 0 / 1,048,576 | 0 / 1,048,576 |
| Middle tag emits to light tag, cold conserving vertex | 20.286% | 20.248% |
| Light tag absorbs a prepared neutral pair and reaches the middle tag | 20.228% | 20.193% |

Brackets are simultaneous 99% counting intervals on a dimensionless signed mean. A separate work pilot calibrates its expectation as sin(1.5 W), where W is energy supplied to the charged and neutral systems in chart units. Each counted upward emission from a cold input has a charged-energy increase of at least 0.04018 and a positive neutral energy of at least 1/64. A finite time window can allow an off-resonant transition in the switched instrument. The independent battery detector resolves the sign of the energy transfer on this cohort. An inert pointer reproduces the daughter distribution while its signed mean is compatible with zero. The smooth pulse leaves positive work on the less frequent surviving upward events. The held level-12 source gives 4.514% / 4.536% rectangular and 0.444% / 0.436% smooth at the same exposure. [Complete two-station counts](results.json)

## The finite implication

Write the input and terminal readings as charged energies Eᵢ and Eⱼ, neutral energies q and q′, and battery energies B and B′. A vertex commuting with the measured total bare energy has zero amplitude between unequal total-energy readings. On a cold bath with a passive reference, an event from the lowest tag into a heavier tag would require Eᵢ = Eⱼ + q′ with Eⱼ > Eᵢ and q′ ≥ 0. The amplitude vanishes for every duration. Degenerate refusal flags and diagonal matched-address service preserve this implication. Both observers found zero in each conserving cold bank. At 1,048,576 launches this gives a simultaneous 99% binomial upper bound of **1.50 × 10⁻⁵** per input. The exact zero follows from the conserving construction, its measured energy ordering and its cold preparation. It applies to the specified higher-tag channels. [Lean proof](ColdDaughter.lean) · [Native matched-port identity](../../electron_prediction/cyclic_service/MatchedPort.lean)

The original 256-mode finite grid has no line at any charged-tag difference. Its nearest nominal mismatch is 0.0004694 at level 13. Each observer's one-unit neutral clock left one of 768 frequency comparisons unresolved. A separate eight-unit Ramsey exposure of the whole menu distinguished every grid line from every charged beat, with minimum measured separation 0.0004081 and 0.0004015 for the two level-13 readers. All three deliberately matched positive controls overlapped their charged beats. These common measurements discharge the finite nonresonance premise for the original grid within the simultaneous accuracy of the two instruments. An exactly conserving projection on that grid suppresses *all* one-pair channels. [Neutral clock comparison](PILOT_PROTOCOL.md) · [Short and long readings](results.json)

To test whether the meter can see an allowed decay, three neutral modes are supplied at the exact same-clock differences of the three charged tags. The conserving arm and its switched control each use every one of the 259 positive frequencies and identical matrix elements before the conserving projection. The figure for each downward channel is 5.26–5.50% at time 96 and 17.95–20.29% at time 192 on level 13. A prepared resonant neutral pair can also supply the energy increase in the charged tag. Both observers' work intervals on all three such absorption channels include zero. [Vertex and terminal instruments](detector.py)

For the switched comparison, a sharp battery of energy 2 accompanies each preparation. The product basis for the fixed-energy sector pairs each charged/neutral output s with a battery level 2 + Eᵢ + q − Eₛ. Applying the switched vertex on this sector gives the measured balance B − B′ = Eⱼ − Eᵢ + q′ − q. The tensor-product regression directly projects the material channels and the battery quadrature after repeated applications. Tracing out the battery in the terminal address and mode read reproduces the switched source's complete daughter marginals within 5 × 10⁻¹². The refusal instrument records its first failure in an energy-degenerate time flag, and the terminal populations include every retained and refused branch. The battery is one explicit realization of the driven apparatus. The unmetered sphere archive contains no such battery record. [Joint instrument checks](test_charged_heat.py)

## Particle interpretation

The sphere population fixes the selector for three native seam returns observed through an additional coherent address comparison. Directly applying the same native turn to all tags collapses all three measured lines onto one frequency and both observers refuse the hierarchy. The charge and spatial spin attachments, the charged tag-changing vertex and its neutral pairs are laboratory constructions in this experiment. The records distinguish the electron-like lowest role, the middle role and the upper role on the conserving apparatus. Identifying an electron, muon or tau in a free sphere requires the same independently measured charge, spin, neutral/current daughters and energy accounting on its own propagating excitations. These records supply neither a physical lifetime nor an additional mass calibration. [Charged preparation, recoil and reference measurements](../../electron_prediction/cyclic_service/README.md) · [Finite charged-current dictionary](../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

Run from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_hypotheses.charged_leptons --check
.venv/bin/python -B -m pytest -q model/experiments/mamenas_visser_family_measurements/family_hypotheses/charged_leptons
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/family_hypotheses/charged_leptons/ColdDaughter.lean)
~~~

