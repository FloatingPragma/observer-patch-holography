# Row 12 · Fractional electric response on the colour code

Mamenas–Visser measured a fractional impulse and independently read a five-port holonomy. Interval Echo tested fractional polarization on a prepared winding guide. For Reciprocal Seam v3 we asked whether observers could recover a fractional electric response from their own returned detector readings and whether the measured response requires a local signed seam increment. The OpenWave row asks for fractional electric charge carried by the partial winding of a quark string. [Mamenas–Visser experiment](../../../mamenas_visser/openwave/row_12/README.md) · [Interval Echo experiment](../../../interval_echo/openwave/row_12_charge/README.md) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#simplest-test-per-criterion)

## Measurement and unit

Use the previously registered electric probe, twelve signed port commands, four diagonal detector settings and the chart-corrected physical return arm on a prepared five-level code with a held reference. For one setting, each original observer records one binary outcome. Group the outcomes by detector setting, port in the source observer's chart and command sign. Subtract the observed minus-command positive frequency from the plus-command frequency at each port. Sum these measured contrasts with the registered electric weights. Those weights and the mapping between chart settings are instrument calibrations. The estimator uses the observer clicks and their denominators. It does not use a simulated wavefunction or the tabulated outcome probabilities. [Meter calibration](../../experiments/neutral_current/q_projection.py) · [Returned-detector record format](../../coupled/row_schema.json)

Number the three colour code levels 0, 1, 2 and the upper and lower weak levels 3, 4. Each detector setting compares adjacent levels. Write the four measured contrasts as D₀₁, D₁₂, D₂₃, D₃₄. With the upper weak level as zero, the directly measured fractional ratio is D₂₃/D₃₄. The others are (D₁₂ + D₂₃)/D₃₄ and (D₀₁ + D₁₂ + D₂₃)/D₃₄. The common meter gain cancels. The unit and zero correspond to the previously tested lower and upper code branches. [Independent weak charge calibration](../row_01/README.md)

| Measured charge relative to the weak calibration | Complete Level 13 | Level 202 certified endpoints | Level 202, locally quiet contours at both endpoints |
|---|---|---|---|
| Colour level 0 | +0.363 [0.309, 0.419] | +0.379 [−0.088, 0.905] | +0.435 [−0.197, 1.200] |
| Colour level 1 | +0.353 [0.308, 0.398] | +0.488 [0.107, 0.947] | +0.535 [0.022, 1.211] |
| Colour level 2 | +0.333 [0.301, 0.366] | +0.464 [0.190, 0.810] | +0.504 [0.138, 1.023] |
| Signed bookings | 5,754,762 | 57,460 | 37,368 |

All three Level 13 intervals contain +1/3 and exclude 0, +1/2 and +1. The Level 202 direct comparison detects a nonzero response and allows both +1/3 and +1/2. The twelve compared quantities have joint 95% coverage under independent registered detector draws conditional on their assignments. For a proposed ratio r, invert a weighted Hoeffding test on the numerator minus r times the weak unit. The settings in those two estimates are disjoint. Within a carrier, ratios share the measured unit and some numerators. The simultaneous bound allows this dependence. The comparisons test the indicated alternatives at finite precision. [Signed counts, intervals and digests](results.json)

## Surface control

Of 57,460 Level 202 appointments with both participants in the certified core, 57,384 had all three face walks at each participant inside the core. The two participants jointly border some of the same faces. Each step checked reciprocal slots and agreement of both endpoint receipts. In 37,368 appointments every assessed edge was free of signed strict increments. Selecting these appointments before reading the charge outcomes still gave a nonzero colour-to-upper response on the direct detector. This prepared code probe can register an electric difference in the absence of the nearby signed repair marks that entered the defect census. Consequently even an accurate +1/3 on the prepared code cannot identify a quark winding by itself.

A test of the full row would have a physically formed string segment with identified endpoints. Observers would vary a contour enclosing one endpoint, measure its partial winding and read the electric response of that same transported excitation with the independently calibrated probe. This experiment supplies a numerical fractional-charge target and a locally quiet control for such a test. **Row 12 remains open.**

## Reproduction

Use Python 3.11 or later, NumPy and SymPy in the RER checkout. The Level 13 directory contains the original manifest, tables.json and detector-counts.npz. An exhaustive v3 material identity receipt binds these data to the Level 13 v3 observer preparations. The Level 202 directory contains rows.u8, core-mask.u8, neighbors.u32 and reverse.u8 from the radius-3,000 release. [Level 13 manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/manifest.json) · [Level 13 material identity](../../v3/runs/level13-material-identity.json) · [Level 202 inputs](https://floatingpragma.ai/experiments/lss202-data.html#reciprocal-seam-v3)

~~~sh
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_12/relative_charge.py /path/to/level13 /path/to/level202-r3000/material --verify
~~~
