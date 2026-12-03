# Which OpenWave rows need the electric seam field?

**The clearest reuse is Coulomb's law in Row 20 and electromagnetic waves in Row 29.** Row 5 can use its magnetic part, and the electromagnetic claim in Row 21 can use its static and travelling branches together. Row 1 can test enclosed charge before adding a free wave equation. The link update needs a separate check of the matter comparisons already used for Row 4. [Official tests](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

## The two additions already tested

The Level 202 cut experiment gives each oriented seam a persistent electric flux value. The actual charge-changing term of a local operation determines the flux shift. The two observers read opposite signs on the common seam, and summing the outward readings measures enclosed charge. With the common prepared background, the two closed cuts read −1 with the tagged stock inside and zero after its appointed crossing. They resolve a separately prepared third. This tests the electrical source and boundary readout with an added link and controlled transfers. [Level 202 closed cuts](closed_cut/README.md)

The one-cell experiment adds curl evolution through face variables. A held detector that touches neither birth port resolves the difference between two charge placements. The same detector reads a null difference when the curl is disabled. This tests finite propagation of a field response on the specified cell. It uses a supplied current coupling and simulation step. [One-cell field and curl-off comparison](seam_field/README.md)

The shared implication is $DE=\rho$, where $D$ takes signed divergence. Updating the field and charge with the same local current preserves this relation. Adding a face circulation $Cb$ preserves it because $DC=0$. The enclosed charge therefore fixes the flux sum while allowing different local field readings and different dynamics. This is why the Row 1 measurement can run before the Maxwell test. The signed repair collars of the registered law and the auxiliary electric flux reading are distinct instruments. [Finite conservation proof](seam_field/SeamField.lean) · [Native exterior visibility audit](fragmentation/README.md#why-the-native-records-do-not-yet-close-the-row)

## What transfers to other rows

| Row | What it shares | What observers must still establish |
| --- | --- | --- |
| **20 · Coulomb** | The same source $\rho$, longitudinal electric field and closed-cut charge calibration. | A static potential selected by the field dynamics and a test charge's independently measured work or phase versus physical distance. The finite discrete Green solution alone supplies no measured $1/r$ scaling or derived strength. |
| **29 · Maxwell waves** | The current-to-field coupling and a local receiver that reads the field. The curl extension gives a route to the radiating sector. | A pulse that propagates independently of material transport, two transverse responses at the same propagation direction, a longitudinal control and timed arrival against the independently measured light cone. A single remote seam response supplies only propagation on that test cell. |
| **5 · Magnetic moment** | The face or magnetic field and a source-current measurement. | The same stationary charged excitation must source a static dipole. The observers need its spin, gyromagnetic ratio and Larmor response. |
| **21 · Lorentz covariance and EM** | The same field would let observers compare a static charge with its moving electric and magnetic readings. | Independent frame and light-cone calibrations, the boost response and contraction. Equal graph-step rates alone supply no physical invariance. |
| **12 and 22 · Quarks and confinement** | The electric reader can recognize the fractional charge of a proposed endpoint. | A partial winding of an actual colour string and a separation-dependent colour energy. The Abelian electric flux provides neither the colour connection nor string tension. |
| **14 and 16 · Nuclear charge profile and quadrupole** | Multiple calibrated regions can measure charge distribution. | Physical geometry and enough independent spatial reads to resolve a profile or a quadrupole. One closed-cut sum gives total charge. |
| **6, 8, 9, 19, 23, 24, 25, 27 and 31** | Optional reuse for electromagnetic angular momentum, radiation, neutrality, charge accounting, ranged interactions, light probes or Coulomb binding, depending on the claim. | Each row still needs its own result on the same excitation or source. Electric flux conservation alone supplies none of these results. |
| **2, 3, 4, 7, 10, 11, 13, 15, 17, 18, 26, 28 and 30** | Their current tests have independent premises. Row 13 may reuse the eventual quark identification through Row 12. | Rest energy, autonomous frequency, material persistence, spatial exchange, decay, strong binding, gravitational response, geometry and matter dispersion have their own instruments or derivations. |

For the closest dependencies, the formal library already gives a finite Gauss/Green solution and a sourced Maxwell consistency implication. The latter takes a supplied current matching charge continuity. The observer-side work is to establish that this very current comes from the native events and drives the same field that the receivers read. Gauge forcing identifies possible group actions and compatible charge generators. It supplies hypotheses for this comparison while keeping the actual source, local coupling and detector as explicit premises. [Finite Green solution](../../../../../Lean/Screen/PositionSpaceMaxwellAction.lean) · [Sourced field theorem](../../../../../Lean/Screen/SeamChargeContinuity.lean) · [Existing transverse-detector comparison](../../observer_tests/photon/TRANSVERSE_HELICITY.md)

## What happens to the Row 4 reader

I applied the closed-cut flux shift coherently to both strict-write orientations with one sharp initial link reading. The two weak branches shift the link by different amounts. The resulting flux basis entries are orthogonal on the tested 31-setting pointer. Tracing out the link erases the off-diagonal weak-pair term, while both sharp endpoint loads still read one.

| Read only the two material endpoints | Singlet probability | Opposite on X | Opposite on Y | Opposite on Z |
| --- | ---: | ---: | ---: | ---: |
| Native strict write | 1 | 1 | 1 | 1 |
| Coherent link dressing, link unread | ½ | ½ | ½ | 1 |

This is an exact calculation on the proposed coherent extension and a sharp-flux preparation. The joint coherence belongs to the material and link together. To carry Row 4's singlet witness to that extended model, test a joint analyser whose phase comparison includes the link. The existing Row 4 proof concerns the registered material law. [Strict write and exact readout](../row_04/RELEASE_CERTIFICATE.md) · [Link and sign replay](closed_cut/coherence.py)

## Smallest next test for Row 1

Use the two Level 202 cuts already measured. Couple the live seam increment to the actual local charge transition, verify the original tag on both boundaries through its release, and compare the two candidate daughter regions with the same calibrated reader. The third-charge control tests the cut's fractional sensitivity. A separate half-charge comparison with a reader that resolves it tests the precise split in the criterion. The existing regional phase meter already distinguishes that control from a shared whole unit through the second moments. The proof needs to identify the enclosed charge of any independently separating daughter with that regional reading throughout the coupled domain. Keep the link in the matched phase-control arm so the effect on the material coherence is visible. [Closed-cut source and controls](closed_cut/README.md) · [Regional transfer](fragmentation/README.md) · [Half-charge comparison](README.md#splitting-one-unit-between-two-level-202-observing-stations)

From RER, reproduce the comparisons with the project Python environment:

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_01
python3 -B -m "$row.closed_cut.read"
python3 -B -m "$row.closed_cut.coherence"
python3 -B -m "$row.seam_field.measure" --verify
```
