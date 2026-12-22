# A work-store record on the cyclic recoil

On both My Passport releases, a supplied refocused store receives the measured photon loss on the same reflected events. The moving material clock retains its earlier gain and the local material rung record stays fixed. The independent photon and store records balance within their counting bounds. Adding the scheduled material phase gain as another energy deposit leaves a resolved residual on that measured ledger. [Frozen design](DESIGN.md) · [Joint counts](records.json.gz) · [Independent decoder](verify.py)

The acquisition retains the level-12 and level-13 extended-cycle preparations, both launch phases, all 46 earlier histories, and the same cap of 16 on each native booking. The held optical windings come from the previous bright scans. All original misses, timeouts, forward outcomes and material bands remain in the denominator. The metered grating uses a supplied 8,192-level store initially at level 4096. A reflection changes its separately readable level to 4878 or 5878. The labels in the joint terminal count identify the photon arm, input and output rung, and store levels. The measured optical unit is the single winding of the 5,120-rod loop. [Prior winding and phase records](../extended_cyclic_recoil/README.md) · [Measurement code](measure.py)

| Compared records, both illumination directions | Winding magnitude one | Winding magnitude two |
| --- | ---: | ---: |
| Store gain per reflected event, in ladder steps | 782 | 1,782 |
| Independently clocked store gain | [0.95962, 0.95970] | [2.18680, 2.18688] |
| Photon-plus-store change | [−0.000540, 0.000588] | [−0.000554, 0.000556] |
| Separate material phase gain | [0.95801, 0.95932] | [2.18548, 2.18680] |
| Residual after adding that phase gain to the ledger | [0.95750, 0.95986] | [2.18497, 2.18731] |

Intervals enclose the simultaneous 99% bounds across donors, stations, launch phases and illumination directions. Clock readings use common padded-period units. The accumulated store steps are direct joint detector labels. The timing reference is a supplied operation. Independently timing the store without refocusing suppresses the moving upper-line reflections by a factor greater than **2,955** at either held impulse. The zero-impulse and parked controls keep their bright lines and record zero store work. Cutting the grating gives zero reflected events. The bare and refocused instruments give the same exact optical and material count law, with measured per-history original-start probability differences bounded above by 0.001884 per bin. [Exact amplitudes and physical store levels](program.py) · [Count bounds](verify.py)

## Local rung, gateway frame and clock reference

The native coin keeps the local rung label. Independent stopped coin banks agree to 0.00632 in any rung probability conditional on the admitted upper line. Separate gateway stops use the first nontrivial minus turn on each archived route. The raw turn raises the axial probability by at least 0.03867 in the well-enrolled positive-illumination cohorts. The subsequent inverse restores the corresponding conditional distributions within their counting intervals. The negative-illumination frame cohorts can be very small because the fixed gateway rail is nearly dark for that direction. At the larger negative impulse, one native stop has zero admissions and supplies no conditional frame reading. The original-start counts retain that stop. These measured work comparisons concern the marked rung and the audited pair, with the separate grating store accounting for the photon transfer. [Fixed frame audit and original denominators](measure.py)

The supplied grating pairs $(a,k)$ with $(b,k+a-b)$, both inside the calibrated store range. Each pair conserves the integer photon-plus-store word. While the store is refocused, all amplitudes ending in a given optical arm have the same terminal level. The grating and compensated free step intertwine the original two-arm program with that extended record, so the finite sequence preserves the original terminal probabilities. Letting the physical store phase run changes the relative phase at each pulse and removes the earlier resonance. The store refocusing pulse leaves its level populations unchanged. Its power supply, as well as clear stock, filter preparation and bath work, is outside the measured ports. [Checked work, cancellation and intertwining identities](DriveWork.lean)

This measured implementation shows that the optical loss, signed winding, and scheduled material phase can coexist with a separate store receiving the loss. The phase gain therefore does not identify the missing isolated material energy from those observations alone. The next comparison needs an independently calibrated receiver for the moving-versus-standing energy after the grating is off, with the relevant controller work ports held or measured. **OW-02 remains Partial.** [Finite physical mass-shell premise](../charged_recoil/ChargedRecoil.lean)

Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.cyclic_drive_work.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.cyclic_drive_work.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/cyclic_drive_work/DriveWork.lean)
~~~
