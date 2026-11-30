# Incoming material and sign records on the level-202 screen

The registered center has an incoming material response through the active port-10 gateway. A matched-sector orthogonal tag from the neighboring owner moves its local polarization reading. The two antipodal gateways post incoming signs with unchanged material readings. Both readouts belong to the angular screen. The same source supplies no calibrated inner and outer areal sections or time-stamped displacement of a null front between them. [Registered center replay](../horizon_diamond_transport/README.md) · [Complete incoming records](result.json)

## The center's receiving records

The replay reconstructs the closed 14-owner region and reproduces every center sign bank and both detector words through sweep 140. The four probe appointments keep the center's archived stock immediately after its internal bookings. Each local sender either supplies the enrolled waiting stock, rotates that stock within its native sector, or writes a matched-sector ray parallel or orthogonal to the center reference. The control holds the recipient turn while keeping the actual orthogonal booking bank and detector draws. These are independent supplied sender preparations on the same matched center cuts. The original active gateway places the writer in the opposite sector. [Replay](check.py) · [Archived center first-contact instrument](../../../../../../experiments/mamenas_visser_formation/center_front.py)

On the active gateway, rotating the writer within its original opposite sector keeps every sign and receiver statistic unchanged. The two matched-sector tags have per-shot negative probabilities zero and one half. The table gives the center's marginal click probabilities by summing over all nine possible negative counts. The addressed detector outcomes are listed as separate recorded pairs. The control keeps the orthogonal tag's bank while suppressing the recipient turn.

| Sweep | Center reference visits | Aligned click probability | Orthogonal click probability | Recorded aligned → orthogonal clicks | Orthogonal, turn held |
| ---: | ---: | ---: | ---: | --- | --- |
| 130 | 472.291811837 | 0.68026809 | 0.78980301 | (1,0) → (1,0) | (1,0) |
| 133 | 483.156828461 | 0.08183628 | 0.22511724 | (0,1) → (1,1) | (0,1) |
| 135 | 491.539148007 | 0.57818579 | 0.76965614 | (1,1) → (1,1) | (1,1) |
| 140 | 510.786484178 | 0.31834034 | 0.58050345 | (0,0) → (0,0) | (0,0) |

At sweep 133 the bank is 45 on both orthogonal arms. The change in its polarization read is observed only when its native turn runs. On the two antipodal gateways all eight orthogonal attachments give a nonzero bank alongside a zero aligned bank. The exact identity turn keeps every polarization probability unchanged. These controls distinguish a posted sign tag from a material response. The paired addressed rows condition on the supplied draws. The marginal probabilities are calculated from the calibrated native instrument. [Detector distinctions](result.json)

The same aligned and orthogonal tags were offered from each of the six distance-two owners at sweep 130. Each relay owner receives a nonzero changed first-hop bank. For this intervention neither the center's gateway banks nor its material or clock records change through sweep 140. The four geometrically antipodal first gateways have zero transfer of material at all settings. The two active first gateways allow a dependency on a center bank in the passive calendar's upper bound. The enrolled tags and draw scope give equal center banks in those two cases as well. [Distance-two arms](result.json) · [Structural reach bound](../horizon_diamond_transport/README.md#bounds-on-the-reachable-aperture)

## What the area measurement would need

Registered owner placement is on a single sphere. Gateway assignment uses the normal projection of a chord between owners. If distinct endpoints \(x,y\) have the same ambient radius \(R\), their chord has \((y-x)\cdot x/R=(x\cdot y-R^2)/R<0\) while both endpoint radii equal \(R\). Its inward sign is present on a link in either direction relative to that link's source normal. A proper-area assignment and a null front observed at more than one independently located areal section would supply the missing inputs to the drift test. The isolated-link ruler has triangle violations at the matched local clock cuts. [Certified geometry and radial port score](../../../../../../experiments/mamenas_visser_formation/lss202_geometry/AUDIT.md#surface-and-wiring) · [Matched area-ruler controls](../horizon_diamond_area/README.md) · [Conditional tangency implication](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L134)

## Reproduce

From RER, use the center export and registered formation protocol. The replay compares its output byte for byte with the receipt.

~~~sh
review=model/candidate_laws/mamenas_visser/openwave/submission_readiness
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m \
  model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.horizon_null_precursor.check \
  "$review/new_material/archive_data" \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
~~~
