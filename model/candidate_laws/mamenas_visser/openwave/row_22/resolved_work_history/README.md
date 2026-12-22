# Separate work reads on the transported pair

Changing the relative phase of the transported pair at fixed posted drive changes the joint counts of the common battery and terminal matter. Two sharp, separately prepared batteries give the same complete work and matter laws under either phase. An observer can recover the phase by undoing both drives with the work unread. Copying the two work words before undoing the drives reduces the recovered phase by an amount predicted by independently calibrated work histograms.

The source is the original upper pair enrolled at sweep 48 on the level-202 archive. The two placements were distinguished by two and three keyed half-return offers. We replayed the same posted tape in each preparation arm. Drive turns, admission and placement remain fixed while the moved line receives the forward or reverse orientation of a calibrated diagonal order-three plate. Both orientations leave the endpoint preparation populations and total input energy unchanged. Each station clocks each plate rung against a bypass and clocks each work battery in the same matter-rung unit. A blank arm and a calibrated scalar-centre plate give a control. The counts are independent seeded samples of the finite detector laws on the archived preparations. [Comparison design](DESIGN.md) · [Prior fixed-tape work](../held_drive_work/README.md) · [Source and keyed placements](../ranged_extraction/README.md)

## What the stations recorded

Each start ends in a commissioning stop or admission to the requested read. The two stations enroll about 9.07 million near runs and 7.94 million far runs per setting. The table encloses the two stations' separately computed sampled intervals, rounding outward within the physical interval from zero to one. Common-battery total variation uses the joint matter and battery histogram. Echo visibility uses the difference in the conditional signed quadrature between the two phase orientations, divided by \(\sqrt3\). Quoted counting bounds use a simultaneous 99% family of up to 65,536 comparisons.

| Keyed offers | Wait, sweeps | Common battery total variation | Copied-work echo visibility | Visibility from separate branch calibrations |
| --- | ---: | ---: | ---: | ---: |
| 2 | 0 | [0, 0.0022] | [0.9975, 1] | [0.9980, 1] |
| 2 | 128 | [0.4900, 0.5074] | [0.1607, 0.1713] | [0.1603, 0.1791] |
| 2 | 512 | [0.0392, 0.0565] | [0, 0.0037] | [0.00004, 0.0044] |
| 3 | 0 | [0, 0.0026] | [0.9976, 1] | [0.9979, 1] |
| 3 | 128 | [0.0913, 0.1097] | [0.1552, 0.1662] | [0.1552, 0.1733] |
| 3 | 512 | [0.0973, 0.1163] | [0, 0.0041] | [0.00002, 0.0051] |

The complete separate-battery histograms meet the null bounds under both phase orientations and the copied-preparation comparison. In every individual nonzero bin the final matter rung minus the matching local debit gives the initial matter rung. Under the blank and scalar-centre plates both meter architectures give the same laws. The unread-drive echo gives unit visibility under the exact detector law and agrees with the counts at each wait. Copying the separate work leaves about 18–19% of the admitted runs with both batteries ready after 128 sweeps and 41–46% after 512 sweeps. The counts keep the other outcomes. The two architectures give the same mean total debit across all plate settings at a given placement and wait. [Detector counts](records.json) · [Independent count decoder](verify.py)

## What finite closure follows

The battery checks enforce a sharp energy balance at each end. At fixed terminal matter rung and debit, two different initial rungs cannot contribute to the same bin. The observed pair's two limbs start on different rungs at each end. Their relative phase therefore drops out of every resolved separate-work bin. The common meter fixes the sum of the two debits, so both limbs can contribute to a common bin. Their amplitudes can interfere there without changing the mean debit. This closes the local work-read premise for the commissioned drives on this preparation.

For the return experiment, write \(p_w\) and \(q_w\) for the probabilities of a joint work word \(w\) measured on the two sharp input limbs. Selecting \(w\) and undoing the independent drives has ready-channel amplitudes \(p_w\) and \(q_w\), because the drive and its adjoint contribute the same squared modulus to the return. The other input limb cannot reach the same ready sector on that arm because the separate energy totals differ. Copies of different work words belong to distinct recorded bins, so the recovered coherence sums \(p_wq_w\) and the ready probability sums \((p_w^2+q_w^2)/2\). Their ratio gives the predicted visibility. The finite overlap identity expresses the lost fraction as \(\sum_w(p_w-q_w)^2/\sum_w(p_w^2+q_w^2)\). Disjoint work words at a supplied single-end rung swap give zero. [Finite debit and overlap identities](WorkHistory.lean) · [Energy-block and echo replay](__main__.py)

**OW-22 remains Partial.** This comparison establishes which work records erase or preserve the pair phase while replaying posted local turns. The two plate orientations are noncentral interventions. A native scalar-colour identifier on the transported ends, a source of genuinely shared work at fixed local battery records, and an independent physical distance remain required for the string-tension inference. The shared-drive test would compare calibrated work under a material intervention at fixed tape, with both local debits and the candidate common load retained as distinct observer records.

From the RER root, run the replay, the counts-only check and the finite identities.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.resolved_work_history
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.resolved_work_history.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/resolved_work_history/WorkHistory.lean)
~~~
