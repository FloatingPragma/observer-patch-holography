# Which OpenWave rows need the electric seam field?

**Reciprocal Seam's electric operations supply the source comparison for Row 1, Coulomb's law in Row 20, and electromagnetic waves in Row 29.** Row 5 can use the magnetic part, and the electromagnetic claim in Row 21 can use its static and travelling branches together. Row 12 uses the signed link readings around a delivered colour pair. The Row 4 phase comparison can include the same link. [Official tests](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

## Charge and curl comparisons

An electric comparison holds a persistent signed seam record. The actual charge-changing term of the local operation determines the change in the oriented record. The paired outward and inward pointer responses agree with reversed signs. With the common prepared background, two closed contours record −1 with the original charge inside and zero after its booked crossing. A disjoint third contour records −1 at the outside stop. Two separately supplied half responses give the same regional means as two equal bookings of the whole charge, with different second moments and cross moment. [Electric operations](../../electric.py) · [Level 202 closed contours](closed_cut/NATIVE_READOUT.md)

The pre-adoption one-cell experiment evolves the face and electric variables by curl. A held detector that touches neither birth port resolves the difference between two charge placements. The same detector reads a null difference when the curl is disabled. This tests finite propagation of the calibrated receiver response on the specified cell and simulation clock. [One-cell curl-off comparison](seam_field/README.md)

The current electric operations reproduce all 1,650 exact oriented seam values and all 660 local charge budgets that feed the archived comparison for the five material arms. The held receiver's exact contrast is −1/81 at simulation step 3. The curl-off value is zero. [Current one-cell implementation cross-check](seam_field/native.py)

The shared implication is $DE=\rho$, where $D$ takes signed divergence. Updating the electric comparison and charge with the same local current preserves this relation. Adding a face circulation $Cb$ preserves it because $DC=0$. The enclosed charge therefore fixes the flux sum while allowing different individual seam records and different dynamics. The Row 1 comparison can run independently of the Maxwell wave test. The repair collar and the signed electric comparison give different records. [Finite conservation proof](seam_field/SeamField.lean) · [Exterior visibility audit of the material records](fragmentation/README.md#why-the-native-records-do-not-yet-close-the-row)

## What transfers to other rows

| Row | What it shares | What observers must still establish |
| --- | --- | --- |
| **20 · Coulomb** | The same source $\rho$, longitudinal electric field and closed-cut charge calibration. | A static potential selected by the field dynamics and a test charge's independently measured work or phase versus physical distance. The finite discrete Green solution alone supplies no measured $1/r$ scaling or derived strength. |
| **29 · Maxwell waves** | The local current coupling, the paired seam records and the curl update. | A pulse that propagates independently of material transport, two transverse responses at the same propagation direction, a longitudinal control and timed arrival against the independently measured light cone. The one-cell result covers that cell and receiver. |
| **5 · Magnetic moment** | The face or magnetic field and a source-current measurement. | The same stationary charged excitation must source a static dipole. The observers need its spin, gyromagnetic ratio and Larmor response. |
| **21 · Lorentz covariance and EM** | The same operations would let observers compare stationary and moving electrical and magnetic records of one charge. | Independent frame and light-cone calibrations, the boost response and contraction. Equal graph-step rates alone supply no physical invariance. |
| **12 · Quarks** | The common gateway acquires two charge thirds when the prepared antisymmetric colour pair crosses. The closed dual perimeter records $+2/3$ of a turn and its enlargement agrees. [Delivered pair and enclosing readings](../row_12/README.md) | Full static credit requires the model's own process to select the localized coloured configuration. The tested pair and its separation bookings were supplied. |
| **22 · Confinement** | The electric field identifies the compensating charge and the connection on the prepared pair. | The separation-dependent colour energy and the calibrated string tension have their own force test. |
| **14 and 16 · Nuclear charge profile and quadrupole** | Multiple calibrated regions can measure charge distribution. | Physical geometry and enough independent spatial reads to resolve a profile or a quadrupole. One closed-cut sum gives total charge. |
| **6, 8, 9, 19, 23, 24, 25, 27 and 31** | Optional reuse for electromagnetic angular momentum, radiation, neutrality, charge accounting, ranged interactions, light probes or Coulomb binding, depending on the claim. | Each row still needs its own result on the same excitation or source. Electric flux conservation alone supplies none of these results. |
| **2, 3, 4, 7, 10, 11, 13, 15, 17, 18, 26, 28 and 30** | Their current tests have independent premises. Row 13 may reuse the eventual quark identification through Row 12. | Rest energy, autonomous frequency, material persistence, spatial exchange, decay, strong binding, gravitational response, geometry and matter dispersion have their own instruments or derivations. |

The formal library gives a finite Gauss/Green solution and a sourced Maxwell implication with a specified current satisfying charge continuity. Applying it requires linking the same comparison events to the receiver records and verifying its geometric and detector hypotheses. Gauge forcing identifies group actions and compatible charge generators for this comparison. [Finite Green solution](../../../../../Lean/Screen/PositionSpaceMaxwellAction.lean) · [Sourced field theorem](../../../../../Lean/Screen/SeamChargeContinuity.lean) · [Existing transverse-detector comparison](../../observer_tests/photon/TRANSVERSE_HELICITY.md)

## What happens to the Row 4 reader

On either strict-write orientation, the two weak branches shift the link by different amounts from the same sharp initial value. The endpoint-only comparison gives opposite-sign probability ½ on X and Y. The joint comparison includes the link shift required by the local Gauss budget. It restores opposite signs on all three axes. A relative phase reversal changes the joint X and Y records and keeps Z fixed.

| Comparison | Opposite on X | Opposite on Y | Opposite on Z |
| --- | ---: | ---: | ---: |
| Joint endpoint and link | 1 | 1 | 1 |
| Joint with reversed relative phase | 0 | 0 | 1 |
| Endpoint only | ½ | ½ | 1 |

The exact comparison verifies the sign distributions for the sharp-flux birth, with a joint analyser. Its availability over later native contacts remains a separate premise for Row 4. [Prior material-only certificate](../row_04/RELEASE_CERTIFICATE.md) · [Joint sign replay](../row_04/flux_phase.py)

## Remaining Row 1 premise

The booked enclosing replay identifies the electric reading of both charge placements and verifies sensitivity to a sharp half-flux. A Row 1 proof still needs a law-selected indivisible unit on a released dynamical domain with meaningful alternatives. It must connect any independently separating daughter in that domain to the enclosing records. [Closed-cut source and controls](closed_cut/NATIVE_READOUT.md) · [Completed primary transfer](fragmentation/README.md) · [OpenWave review and full criterion](README.md)

From RER, reproduce the comparisons with the project Python environment:

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_01
python3 -B -m "$row.closed_cut.native"
python3 -B -m "$row.seam_field.native"
python3 -B -m "$row.seam_field.measure" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.flux_phase
```
