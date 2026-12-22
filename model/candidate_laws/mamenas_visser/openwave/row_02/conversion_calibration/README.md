# OW-02 conversion phase and reference-energy comparison

On matched copies of each of the four unfiltered level-13, cell-0 returns, subtracting the two-material fringe advance from the optical comparison cancels their shared pointer drift. At port 1 the recovered uniform 3/8 bias is 0.37941 ± 0.05805 and 0.37730 ± 0.05807 radians per radar period at the two simulated stations. Their canonical controls read 0.00146 ± 0.05808 and 0.00132 ± 0.05805. The separate immediate conversion counts resolve the energy gained by the supplied optical reference. The controller has no energy reading in this instrument.

## How the comparison works

Take the signed X and Y readings at zero and 64 words. The complete original-start bins include rejected orbital projections. On the common sphere stock both fringes have the same orbital factor. In the supplied implementation their phases advance by the following amounts over one radar period, up to the common orbital contribution:

- Pair reader: −(left material rate − right material rate) + shared pointer advance.
- Optical reader: −(left material rate − oscillator rate) + shared pointer advance.

Adding the measured oscillator rate to the pair advance and subtracting the optical advance yields the right material rate modulo a whole turn. The sign of the orbital return cancels even at port 1. Each station uses its own oscillator counts. At every port the intervals contain the prescribed right-hand rate across all five interventions, including a rephased pointer. These are matched-preparation ensemble comparisons. The two destructive readings use separate trials. [Source, instruments and interventions](../rest_reference/README.md)

An additional phase advance specific to the optical conversion would subtract directly from the recovered rate. Increasing both material rates and that optical-only advance by the same amount leaves both fringe records invariant. This ambiguity survives a perfect oscillator measurement. The positive result establishes rejection of a *shared* pointer drift on the supplied apparatus. The converter's separate preparation-to-analysis phase still needs an independent standard using the same conversion pulses.

## What the energy records establish

At zero dwell the immediate control counts the blank material with one optical quantum on the original denominator. Multiplying that frequency of occurrence by the independently measured oscillator spacing gives the mean reference gain per launch in chart units with ℏ = 1. At port 1 the intervals are [0.24169, 0.25908] and [0.24232, 0.25972]. They concern the conversion pulse on separate copies of the same stock. The native comparison on these inputs has exactly zero probability for that output by marked-number conservation. [Native contact and supplied converter](../rest_reference/instrument.py)

Even granting an ideal closed balance, let E be the energy lost by the material on a successful conversion, ν the energy gained by the reference, and W the energy supplied by the controller. Then E + W = ν. Every observed reference gain admits the assignments (E + δ, W − δ) for any δ. The pulse in this instrument acts directly on material and optical levels. Its recorded outputs contain no controller register with independently calibrated before and after energies. Computing W by subtracting an assumed E would reproduce that assumption.

An independent test requires a converter with an explicit work store. Calibrate its levels against the optical standard on known loads, then record its initial and final levels alongside reference occupation and material outcome, including failed conversions and any other work ports. To resolve conversion-specific phase drift, run a transition of independently known phase through the same preparation and analysis pulses at the same delays. These are open apparatus premises. The comparison gives no absolute mass assignment.

## Replay and precision

From the RER root run:

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_02.conversion_calibration.compare
~~~

The replay reads the two archived simulated stations on ports 1, 2, 4 and 10. It reports each interval and verifies every programmed phase lies inside it. The uncompressed count bank SHA256 is 3be66d6cde6fa4a9c52f3d368554b079cde9a0e5fd5faf7c8a58b95283eb44e3. Each bounded quadrature uses the original simultaneous Hoeffding radius, and each conversion proportion uses half that radius. The original budget of 8,192 coordinates covers the additional eight conversion proportions alongside the 5,912 original means at 99% conditional counting coverage. Phase errors add across the two settings, both readers and the oscillator. Absolute units, converter calibration and sampling-period aliasing are separate from counting uncertainty. [Original decoder](../rest_reference/headline.py)

## A work store that both observers can read

The [simulated work store](work_store.py) extends the zero-dwell supplied converter on the original four occupied orbitals and their paired clear orbitals. Each station prepares a definite store level and reads the final material sector, optical occupation and store level together. Refused conversions remain in the denominator. Each station also reads both quadratures of each adjacent store transition and of the optical reference over one chart period, with a known initial phase and the principal frequency window. In a separate known-load run, one incident optical quantum charges the store from level zero to level two, or remains in the optical channel with the store at zero. [Complete counts and calibration intervals](work_store_counts.json)

At port 1 the two stations saw 131,048 and 131,135 conversions in 262,144 starts each on the one-rung setting. Every converted event added one optical quantum and lowered the store from 1 to 0. Every other event preserved its initial readings. The inferred store loss per conversion was 0.2390–0.2608 and 0.2395–0.2613 chart energy units (ℏ = 1). The optical gain minus the store loss was 0.2267–0.2704 and 0.2286–0.2723, with endpoints rounded outwards for these differences. The signed quadratures across both stations have simultaneous 99% counting coverage under the supplied phase protocol. This per-conversion balance uses the measured level differences and the joint outcomes.

Changing the converter to lower the store by two levels gave the same optical quantum on the same source preparation. The nominal optical gain minus store loss then vanished. Starting with the store empty or disabling the pulse gave zero conversions. The two pulse designs prescribe different store couplings. The observations establish work delivered by this store. Assigning the residual to material requires an independently established total-energy balance including the switching drive. The zero-dwell energy read also leaves converter-specific phase drift open. These experiments use matched simulated copies of archived stocks and an added instrument.

Replay from RER with:

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_02.conversion_calibration.work_store
~~~

The [switching-meter experiment](SWITCH_WORK.md) compares both energy supplies on each converted or refused trial.
