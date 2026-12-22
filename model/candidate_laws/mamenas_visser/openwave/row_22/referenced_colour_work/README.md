# Read cubic phase with both local work records

The two conjugate ports of a balanced three-address comparator agree on the original transported pair after the station matches independently calibrated local transitions. The agreement holds for each joint terminal matter and work reading. An installed scalar centre phase moves the port counts while preserving both work laws. A matched phase on a routing tag gives the same complete reading, including both debits. [Protocol](DESIGN.md) · [Observer counts](records.json)

## Prepare, clock and compare

Use the archived sweep-48 level-202 pair and the same placements identified by two and three keyed half-return offers. The held tapes start from the recorded move appointment at sweep 54. In a supplied coherent comparison, the moved line receives zero, one or two repetitions of its posted hold rotation at the selected wait. The home line receives the same booked hold in every arm. The repetitions replay the same recorded operation and have their own comparison addresses. They add no visits to the archive. Keep both terminal matter rungs, both sharp battery debits and one of the three recombination ports on each accepted start. [Original source and keyed arrivals](../ranged_extraction/README.md) · [Separate battery replays](../resolved_work_history/README.md)

The separate debit and terminal rung determine the incoming rung at each end. On independent sharp input preparations the stations read both quadratures of every allowed moved-end transition against a bypass. This calibrates the posted transition's phase in each resolved readout bin. The stations counter-rotate this known phase when recombining the three addresses and retain the raw comparison before that correction. Both clock batteries use the same adjacent-rung period, measured separately. No transition phase is fitted to the transported pair.

For the controls, apply the installed scalar \(\omega^kI\) or \(\omega^{-k}I\) on the moved matter in address \(k\), where \(\omega=e^{2\pi i/3}\). On a fresh pair with the same battery and matter instruments, leave the transported matter alone and put the same phase on the routing reference. A separate calibration prepares the same booked turn on all three addresses and directs every accepted result to the corresponding conjugate port.

## Read the joined records

Two independent simulated stations draw counts from the finite detector laws on the archived pair, retaining every commissioning stop and every accepted bin. Each accepted bank has about 9.07 million starts at two offers and 7.94 million at three. The signed comparison is the fraction at port \(+1\) minus the fraction at port \(-1\). The table shows the ranges of station estimates before counting uncertainty.

| Keyed offers | Wait in sweeps | Unmatched signed reading | Matched native signed reading | Installed positive scalar |
| ---: | ---: | ---: | ---: | ---: |
| 2 or 3 | 0 | 0 | 0 | 1 |
| 2 | 128 | 0.1081 to 0.1088 | −0.00015 to −0.00010 | 0.5475 to 0.5477 |
| 2 | 512 | 0.1009 to 0.1015 | −0.00040 to 0.00001 | 0.6307 to 0.6313 |
| 3 | 128 | 0.2500 to 0.2502 | 0.00001 to 0.00004 | 0.5214 to 0.5222 |
| 3 | 512 | 0.2638 to 0.2641 | −0.00040 to 0.00002 | 0.5480 to 0.5483 |

The simultaneous 99% counting half-width is at most 0.002033 for each signed comparison. The independent quadrature calibrations allow at most an additional 0.0368 change from imperfect matching, using the recorded calibration rectangles and the norm of the signed readout. The calibrated instrument therefore resolves the unmatched offsets and the installed phases. The native matched counts agree with the conjugate-port equality in every joined bin. The installed conjugate reverses the response, and each scalar arm is indistinguishable from its matched routing-tag control in the complete joint histogram. [Records-only decoder](verify.py)

## What follows from the finite comparison

At a sharp joined readout, the two work identities fix one permissible input limb of the pair. On that limb, the preparation coefficient and the home transition contribute a common complex factor to all three addresses. Matching the moved-end phases leaves three real weights. The conjugate Fourier coefficients give equal squared moduli against those weights, hence equal port probabilities. Multiplying the addressed material or the auxiliary routing reference by the same scalar multiplies the same amplitude in every joined bin. The two controls therefore have identical complete detector laws. Local energy conservation accounts exactly for the terminal matter change using the two sharp debit records. [Checked finite implications](ReferencedCentre.lean) · [Archive and detector replay](__main__.py)

**OW-22 remains Partial.** The measured premise is compatibility of the supplied cubic comparator with both local work records, together with a scoped ambiguity in attaching its signed port to the transported material. A source-specific colour claim requires a native operation that changes the authenticated transported material's centre reading while a matched routing reference stays fixed. The work comparison still requires a separately recorded native common load and independently calibrated physical separations.

From the RER root, run the archive replay, counts-only check and finite proof.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.referenced_colour_work
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.referenced_colour_work.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/referenced_colour_work/ReferencedCentre.lean)
~~~
