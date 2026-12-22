# Predict the original marked partner's later clock reading

On the 1,498 original mixed appointments at the two passive central links, keep the originally marked partner in the transfer. Use the retained matched-charge comparison to predict which of its three clock lines a terminal reader will find. Supply a clear reference with positive, zero, or negative reference phase. This reverses the roles of probe and unknown from the earlier three-tag decoder, which enrolled one known marked clock line. [Original partner stocks and appointments](../partner_clock_tags/README.md) · [Three-tag decoder](../partner_repeat_decoder/README.md)

## Keep the original partner and calibrate the prediction

Reconstruct each marked partner's original local offer and verify the tagged charge directions against the dipole receipt. Use the same seam's eight-negative reference setting, with separately clocked clear and marked sectors. Enrol all three transfer directions from the archived calendar. Measure the marked line frequencies on separate copies of its original offers. Freeze 512 rounds from the previous decoder. The repeated comparator uses two retained SWAP signs and a commissioned one-sided phase turn on one port, followed by both endpoint charge reads. The next round follows the same two outputs. The clear reference and the repeated comparison are supplied. The marked material is the originally offered stock. The archive supplies both sectors, the contact words and its prior local transport.

Keep both final charge orders, the total of unlike sign pairs and a separate terminal marked-line measurement on that same return. Predict the terminal line from the sign count and independent phase and population calibrations. The stationary clear reference tests whether an unoriented probe can read the signed clock line. The equal-charge recorded position remains in each arm. These are simulated repeat banks from the finite laws on authenticated observer preparations.

## Compare the prediction with the independent read

The independent clear and marked phase estimates are near 0.88044 and 0.33630 radians per reference turn, with simultaneous radii below 0.00166 radians. In the 512-round comparison, the positive and negative clear references both predict the later marked line with a simultaneous 99% accuracy lower bound above **99.82%** on the exchanged charge events in both banks and all three directions. The observed charge transfer agrees with the exact one-half probability in every arm. The stationary reference resolves the rotating pair from the axial line. Its complete sign and charge law is identical for the two opposite marked lines. Their equal weights on the original offers limit the exact aggregate accuracy to 65.81–66.42% across the three directions, apart from rounding. [Prediction, terminal clock reads and both charge orders](receipt.json)

For clear and marked phase lines $a,b$, the unlike-sign probability is $[1-\cos(a-b)]/2$. The returned orbital labels survive either charge order. That verified single-round statement gives the likelihood of every count in the 512-round history. Each accepted word acts diagonally on the three co-moving marked lines. The terminal clock reads orthogonal outputs, so the joint likelihood with that terminal label depends only on its original population. The same sign and charge records therefore fit a coherent original offer and an incoherent mixture of its spectral lines. Reversing both clock phases also preserves their comparison law. The independently signed clear reference fixes which of the two partner signs the predictor reports. [Finite diagonal and reversal implications](SignedPartner.lean) · [Retained exchange amplitude](../partner_repeat_decoder/RepeatedPartner.lean)

This supplies an operational clock tag on the transported original marked material, with an independent terminal check and a matched finite charge. It leaves the partner's physical species and the native flavour-changing interaction open. [Finite charged-current selection](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

From the research root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.charged_partner_retrodiction
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lean_lepton_evidence/charged_partner_retrodiction/SignedPartner.lean)
```
