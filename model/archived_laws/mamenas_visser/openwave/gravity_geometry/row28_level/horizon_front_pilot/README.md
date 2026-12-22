# A level-202 tag at two successive receivers

A controlled replay of the archived Mamenas–Visser center cut carried a polarization phase tag through four retained comparisons across three owners. The six-owner baseline matched all 4,290 center comparison banks and 3,120 center detector bits through sweep 130. The probe starts after that sweep's internal pass and before its gateways, at 472.291811837 center reference visits. It supplies one first-sector launch and uses the four waiting receiver stocks reconstructed at the cut. The serial appointments hold those stocks and suspend ambient bookings. [Protocol](DESIGN.md) · [Archive and clock](../horizon_diamond_transport/README.md) · [Replay records](result.json)

## What the receivers can compare

At each appointment the observers retain the joint positive SWAP sign and read the waiting host at the source and the plane perpendicular to it at the receiver. For incoming polarization $v$ and unit waiting host $b$, this delivers the unnormalized receiver ray $(v-b\langle b,v\rangle)/2$. Refusals stop the trial. At the first receiver, observers either analyze that polarization or continue with the admitted ray and analyze it only at the center. The two measurements use separate copies of the same initial preparation. Appointment numbers identify the stages from a common launch. They do not give elapsed proper time for this protocol. [Retained one-link comparison](../../../row_29/level202_reach/README.md#a-coherent-receipt-on-the-same-inert-gateway) · [Joint calculation and controls](check.py)

| Launch preparation | First receiver admitted per start | First receiver bright given admission | Center admitted per start | Center bright given admission |
| --- | ---: | ---: | ---: | ---: |
| Positive phase | 25% | 100% | 0.005787% | 100% |
| Negative phase | 25% | 0% | 0.369226% | 95.5939% |
| Incoherent mixture | 25% | 50% | 0.187507% | 95.6619% |
| Aligned launch control | 0% | — | 0% | — |
| Positive phase with ordinary final delivery | 25% | 100% | 0% | — |

The values are Born probabilities calculated on the reconstructed stocks, with all refused weight included in the denominator per start. The incoherent control averages the two basis arms before conditioning on admission. The center's conditional analyzer separates the opposite phases by 4.406 percentage points. Admission rates also differ sharply. The composed transfer has singular values of approximately 0.06122 and 0.001585 at the center, so the accepted path retains both input directions with very unequal weights. Ordinary delivery at the final gateway leaves the center receiver in its waiting ray, yielding zero orthogonal admissions. [Complete sign, refusal and analyzer probabilities](result.json)

## What this says about the horizon

The two stops have distinct angular addresses on the same assigned screen. The measurements identify a retained polarization mode on the tested route. The shared appointment log supplies neither a proper time interval on a radial null trajectory nor two transverse-size readings. Reading the assigned radius at both stops would produce equality from the mesh construction. The finite de Sitter implication requires two independently calibrated areal radii of a single ingoing radial null front. The pencil-area test quantifies the required resolution, and the four-station ranges test each law's meter independently. [Radial calibration and law comparison](RADIAL_READOUT.md) · [Finite inference and same-area controls](../horizon_readback/README.md#test-the-assigned-screen-with-an-ingoing-front)

## Replay

Run from the RER root with the formation archive mounted. The script reconstructs the local cut, checks it against the archive and compares the result with the stored receipt.

```sh
MAMENAS_FORMATION='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.horizon_front_pilot.check \
  model/candidate_laws/mamenas_visser/openwave/submission_readiness/new_material/archive_data \
  "$MAMENAS_FORMATION/protocol.json"
```
