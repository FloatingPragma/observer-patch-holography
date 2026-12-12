# Can one contact recognize the whole opening?

**Yes, on a calibrated comparison of the address and one line.** At 26 Level 202 openings the two holders can use every trial. They compare where the charge ended up with the voltage there. On fresh copies they ask whether exchanging the two charges and updating the link leaves an odd sign. The joint readings require coherence even with a private exterior record. There is no successful-return filter.

The way the exchange assigns part of the field to the moving charge matters. We checked two conventions and a test that survives changing convention. With no other local writes, **two consecutive appointments suffice**. No fixed unitary change of the line coordinates conditional on the address makes both appointments separable. The simulated signs and voltages resolve this at all 26 contacts. The two addresses are fixed. Free displacement of a material object remains open.

[Design and selection](DESIGN.md) · [Counts](result.json) · [Replay](measure.py) · [Proof](PROOF.md) · [Integer bounds](vacuum.py) · [Independent checks](test_whole.py) · [Scalar identities](Whole.lean)

## What can the two holders agree on?

Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [archive](../confined_birth/README.md) gives 26 strict contacts including 14 transfers and 12 zeros. The mounted check covers 292 links. All coherent trials here are **simulated follow-ups**. An archived address already read cannot provide them.

* Prepare each opening coherently on fresh copies with the [original blank line, matched steady reference and sharp neighbouring writes](../local_current/README.md#what-to-compare). Keep both collar outcomes. Match the two holders' continuing record counts from release under [c2 through c6](../../../SPEC.md#declared-construction). No booking acts during flight. At count n use three banks with the same input, covering all 41 local patterns.
* In one bank choose an additional 0, 5, …, 50 comparisons with the [eleven stated probabilities](vacuum.py). Read the final charge address and opposite signed voltages on the common contact. Align the signs. Subtract the voltage predicted for that address and divide by blank noise. For residual x award a point with probability exp(−x²/2). A missing or invalid address earns zero. The blanks, timing and action during those extra comparisons must be calibrated on the same line.
* At n itself compare the [full exchange](../../row_23/phase_response/README.md#which-records-can-the-holders-compare) with doing nothing. Score odd as +1, even as −1. For the last bank turn the moved alternative by −i at readout. The two means give a complex sign. The two-appointment test needs only the ordinary real sign and the voltage bank at each appointment. A leaked address contributes zero mean, implemented by a fair sign. The sector test at release requires the two-address preparation exactly.

At holders 1365652459 and 1365652457 the archived change was −3 thirds. In the simulated no-other-write preparation at count 3, 94,903,865 of 134,217,728 trials scored a voltage point. The two sign banks counted 129,306,173 and 55,132,644 positives. The inferred joint overlap probability is at least .9892. The same instrument includes every zero-write site.

## What survived?

| Conclusion from fresh copies | Result |
|---|---:|
| Least joint overlap probability with the predicted address and line | 98.80% |
| Separable explanations excluded by this overlap alone, exchange convention | 295 of 410 |
| Excluded by the stronger joint inequality, exchange convention | 369 of 369 after release |
| Excluded with the transverse field assigned to the line, including release | 410 of 410 |
| Adjacent pairs of counts 0 through 6 excluding a common separable description under any fixed branch unitary on this line, other writes zero | 156 of 156 |

These limits are simultaneous at 99% under the stated errors. The stronger inequality and adjacent-pair comparison came after the counting design. They use the same simultaneous intervals and no new samples. They were independently checked against the raw counts. At release the line in the exchange convention is exactly separable. The other convention already includes the conditional pulse. An arbitrary time-dependent choice, mixing other lines into this one or retaining only one address changes the question.

A permanent early location copy removes the signs. Stopping the line for the first three counts gives at most .69701 predicted voltage score against .707106 or more for the ordinary opening. Flipping the phase on occupations two and higher in just the moved output leaves the number distribution intact. The first sign then fails **3,733 to 294,028** times per bank against zero ordinarily. The [formation implication](PROOF.md#what-an-exact-sign-at-formation-can-establish) explains which hidden changes this tests. It bears also on OW23.

The result uses the supplied blank, sharp background, reference, charge support, matched clocks and terminal instruments. It concerns a coherent compound signal. [Exactly one quantum after a return](../terminal_line/README.md) needs a different preparation. Neither result establishes free matter travel or the identity of a massive species. OW04 retains the earlier radiative assessment.

## Replay

From the repository root use the project environment.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.whole_opening.measure
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_04/whole_opening
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/whole_opening/Whole.lean
```

Add `--mounted` to the first command for the archive comparison. The counts are independent aggregate binomial simulations. No individual experimental events have been imputed to the archive.
