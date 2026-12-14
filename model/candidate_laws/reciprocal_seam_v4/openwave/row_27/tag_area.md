# Does the tag arrival measure area?

**A binary report at 16 changes the inferred transmission between 12 and 0.** Conditioning on that report still leaves the receiver sensitive to how the signal was sent. Without the report, increasing the source raises the contrast after two visits and lowers it after six. The first arrival alone has the sign one would want for an inverse-area rule.

[Calculation](tag_area.py) · [Joint rates](tag_area.json) · [Independent integer checks](test_tag_area.py) · [Pulse protocol](../consensus/volume_response.md)

## Hold the detector fixed

Use the two [clock trials](patch_clock.md) on the Level 1 primary wiring, release `20261203-electric-seams-v1`, seed 2026120113. The receipt records the manifest hash. These are simulated follow-ups. A visits 16–12, B visits 0–16, then repeat. Each observer counts continuing records including waits. The starting source is the [modular reference](../row_26/patch_charge.md) or its branch weights shifted by .04(−2,1,1). Their unperturbed conserved readings Q equal the odd frequency p of B. Their clocks give the same rate.

On fresh copies, 12 replaces its colour by one calibrated tag X or an independent uniform colour. The remaining pair at 0,16 is uniform within the even and odd channels with weights 1−p,p. At a chosen count 0 asks whether its colour matches X. Keep every trial. Divide the difference in match frequencies between tag and blank by the sent difference 2/3. This gives contrast C. The replacement is supplied. The entropy claim concerns the preparations before replacement.

## Test one intermediate report

On a second set of copies 16 records a binary tag match m just after A. This leaves the one-site marginal at each holder unchanged on these trials. After B the conditional probability of a match at 0 is

| Sender | P(m=yes) | Given yes | Given no |
|---|---:|---:|---:|
| Tag | 2/3 | (11−p)/16 | (1+p)/8 |
| Blank | 1/3 | (17−3p)/24 | (7+3p)/48 |

Indeed before B, the joint frequency of a match at 0 and a yes at 16 is half of (1−p)/6 + P(X at 12)/3, with the last probability taken at launch. Partial exchange averages the two contributions since the prepared sender is diagonal in this test. Recording m removes coherence between its two answers. The B hit rate given m then averages the indicator of yes with the conditional match rate already at 0.

In **both** bins the tag-minus-blank difference is (3p−1)/48, about −.006841 at the reference. Thus m alone cannot serve as the complete input of a source-independent second transmission. At p=1/3 (independent uniform colours) this check passes. Combining both bins with their actual weights gives +1/6, or C = 1/4 regardless of p. This is the product of two separately tested half transmissions into uniform neighbours. An unread mark has the same effect.

## Leave the path coherent

| Preparation | C after AB | After ABAB | After ABABAB |
|---|---:|---:|---:|
| Reference | .208954 | .802238 | .606344 |
| Increased Q | .223954 | .805988 | .596032 |
| Formula | (1+3p)/8 | (25+3p)/32 | (85−33p)/128 |

The dependence is affine since the initial pair is a mixture. The test evaluates both endpoints p=0,1 with integer swap products. With absolute error .0001 per joint or marginal probability, the conditional contrasts have error at most .0004/(1/3−.0001) < .00121. The changes in coherent C have error at most .0006.

The [area-deficit theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1060-L1078) requires a smaller boundary for an entropy surplus above the errors at matched proper volume and positive common calibration. The initial entropy slope here is positive. An area proportional to 1/C would have the expected initial sign at count two, zero response with a mark, and the opposite sign at six. Later arrivals can include interference from repeated passages. This rules out a single delay- and recording-independent inverse-contrast calibration. It leaves an independently calibrated first-arrival survey open. These records establish neither a solid angle nor equal proper volume, and the tagged comparison does not discharge [G1 or G4](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L292).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.tag_area"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_tag_area"
~~~
