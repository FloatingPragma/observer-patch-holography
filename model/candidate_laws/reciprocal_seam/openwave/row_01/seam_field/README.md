# Charged matter and a readable seam field on one cell

**Archived one-cell test.** The detector on seam 7–10 distinguishes the two complementary charge placements after the same strict write. Neither endpoint touches the tagged stock or the compensator during the trial. The contrast vanishes in the control with curl evolution disabled. In the material-only comparison, the two placements leave exactly the same retained collar. [Design and controls](DESIGN.md) · [All receiver counts and cuts](result.json) · [Current Level 202 comparison](../closed_cut/NATIVE_READOUT.md)

## Source, update and detector

On the executable's icosahedral cell, the double–vacancy write on ports 0 and 1 has two complementary weak outcomes. They differ by a transfer of one negative electric unit from 0 to 1 according to the existing port calibration. Both heralds have probability one half. The original collar amplitudes for the two heralds differ by a common sign. All matrix entries for the retained collar agree, so a detector on that register cannot distinguish the heralds, including one that reads coherent phases within the collar.

The comparison supplies a persistent electric seam variable, a face variable, the current-to-seam coupling and a local Ramsey reader. A prepared compensating positive charge at port 5 balances the initial double. Its common initial field has one calibrated link from 5 to 0. This is a supplied reference, not an observed positron. The source uses the calibrated before/after charge on the operated contact, never a final target label entered as a detector setting. A local current \(J\) changes the electric variable by \(-J\) on that link at the event. Between events use \(b'=b-hC^\mathsf{T}E\) and \(E'=E+hCb'\), with \(h=1/3\). The finite proof checks preservation of the budget \(DE=\rho\) given the same local current in both updates and \(DC=0\). The replay checks these premises at every step with rational arithmetic and matches a separate block-matrix calculation. [Budget proof](SeamField.lean) · [Existing sourced-field theorem](../../../../../../Lean/Screen/SeamChargeContinuity.lean)

Each receiver uses only its local field for the signed quadrature readings. Field references \(-1,0,+1\) are on a separate calibration bank. Fit the offset and gain at the outer two settings and check the central setting. The shot and calibration errors propagate jointly to the listed intervals. Time labels are simulation steps, not proper times.

## What the observers see

At step 3 the held seam's signed field difference is **\(-0.01232\pm0.00514\)** in model field units, with exact prediction \(-1/81\). Disabling the curl gives **\(-0.00067\pm0.00511\)**. The source kick and positions are identical to the active comparison. The held seam was chosen from incidence before evaluating amplitudes. It shares neither birth endpoint, the later release port, nor the compensator.

The boundary receivers sum their signed readings on the cuts of the specified port regions. The inner cut encloses port 1. The outer encloses ports 1 and 8. Its deformation adds an empty port. None includes either port 0 or port 5. At step 8 an addressed swap moves the charge from 1 to 8. It is a controlled transfer, not autonomous motion.

| Cut | Before addressed transfer | After transfer | Simultaneous 99% absolute bound |
| --- | ---: | ---: | ---: |
| Inner | \(-0.99973\) | \(+0.00004\) | 0.03829 |
| Outer | \(-1.00124\) | \(-0.99967\) | 0.06125 |
| Outer, deformed | \(-1.00073\) | \(-0.99925\) | 0.08422 |
| Release port only | \(-0.00151\) | \(-0.99970\) | 0.03829 |

The boundary readings are in charge units under the supplied coupling and readout calibration. The blank comparison puts the charge at port 0, outside the signal cuts, and returns values consistent with zero on all four. A batch mixing parked and moved whole units has the same regional mean as the supplied sharp-half control. The mean product of the two regional readings is **\(0.00052\pm0.03978\)** for the whole-unit mixture and **\(0.25019\pm0.03977\)** for the sharp halves. This distinguishes the two diagnostic preparations without relying on mean flux alone.

## Scope and replay

This comparison preceded the adoption of the electric seam operations. The same local current entered the electric and matter updates. The circuit tested consistency and receiver access on one cell. Without further source events the linear update preserves both the whole-unit flux and the separately prepared sharp half-fluxes. The half-flux arm calibrates the detector and demonstrates a limit of the linear evolution. Establishing an indivisible source requires excluding independently settling half-charge daughters in the released material dynamics.

The current electric operations reproduce the exact inputs to the archived pointer model for all 30 seams at all 11 sampled steps, across five arms. They also reproduce the 12 local charge budgets. The held receiver at seam 7–10 first distinguishes the charge placements at step 3, with contrast −1/81. The curl-off contrast is zero. This test uses the same cell, ideal booked swap and simulation step as the archived comparison. [Implementation cross-check](native.py)

From the research checkout:

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.seam_field.native
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.seam_field.measure --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean)
~~~
