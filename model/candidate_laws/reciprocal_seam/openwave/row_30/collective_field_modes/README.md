# Can a source-free field oscillation act as a bound body?

A single magnetic pulse launches an undriven, repeatable oscillation on the registered complete Level 1 and Level 2 spheres. Its sign and amplitude at a second face agree with the prediction from the source reading and the enrolled chart. **Every nonzero harmonic of the magnetic field has nonzero amplitude on every face in the tested component.** This excludes a standing mode confined exactly to a proper subset of those faces. We also measured how much of a harmonic can concentrate on a few faces, because arbitrarily weak tails would have little bearing on whether observers see a localized object. [Exact ranks and field readings](readings.json)

| Registered input | Level 1 | Level 2 |
|---|---:|---:|
| Owners and field faces in the tested component | 80 and 27 | 317 and 94 |
| Largest fraction of a harmonic's magnetic quadratic norm on any one face | 28.54% | 31.42% |
| Largest fraction on any three faces, allowing disconnected choices | 66.51% | 54.49% |
| Fewest faces carrying 90% for even the most concentrated harmonic | 8 | 11 |
| Signed magnetic line predicted at a separate face | −0.277882 | −0.106874 |
| Signed line read there after the pulse | −0.277882 | −0.106874 |

These percentages concern the area-weighted magnetic part of one harmonic. They are numerical extrema on the archived charts. The support conclusion above is exact. A localized transient may be made by superposing harmonics. There is no bound here on a different collective observable, a pulse travelling between successive regions or a bound system with material feedback.

## The source and the held reading

The complete release supplies the enrolled reciprocal seams. The experiment uses the largest enrolled component at each level and the area-weighted free field step of the declared Collider construction. Select, among its nonconstant modes, the one with the largest magnetic share on any single face. Make that face the source and take the face with the second-largest share in that mode as the listener. Each face is read by the owners around it, named in the receipt. On Level 1 the two owner sets are disjoint. On Level 2 the two faces have two owners in common. This is selection for sensitivity using the chart before the time series is taken.

Prepare a unit magnetic increment on the source face only. This commissioned initial condition changes the conserved total area-weighted magnetic flux and includes a constant mode. The support test and the fitted receiver amplitudes concern the nonconstant modes. Set every initial electric increment to zero, remove the drive, and take 2,048 magnetic readings at the two faces. The appointments use the construction's continuing read program, with one field step per record and h = 1/3. The source line is measured by fitting the known chart frequencies to its trace. Its signed level, together with the independently determined ratio of the mode amplitudes on the two faces, predicts the listener's line. Open the listener's trace and fit its line separately. A withheld-pulse replica on the same free evolution gives zero at the listener throughout. Only the wiring and enrollment come from the release. The pulse, continuing clock schedule and receiver records are commissioned. This comparison tests transfer of a line under the declared field dynamics.

On Level 2 the source is face 10, the listener is face 9 and the phase advance is 0.902256678 radians per declared step. Fitting the source data gives 0.314159956 for the dimensionless source-line amplitude. The predicted listener amplitude is −0.106873891. The free recurrence and the independent fit to that listener agree within 10⁻¹⁰. The spectral basis at the 2,048 appointments has condition number 3.96 or less on both levels.

## Exact finite test of confinement

Let C be signed seam–face incidence, A the diagonal matrix of declared face areas, and M = A⁻¹CᵀC. Magnetic readings obey Bₙ₊₁ = (2I − h²M) Bₙ − Bₙ₋₁ after the source-free step. A harmonic v thus satisfies M v = λ v. For each face f build a square matrix whose rows are the local reading e_fᵀ followed by e_fᵀM through e_fᵀM^(F−1), where F is the number of faces. If v_f = 0 then this whole matrix sends v to zero, since its kth row gives λᵏ v_f. Full rank therefore rules out a nonzero harmonic with a node at f, even if the mode or its frequency was unknown to the observer.

Face areas are integer corner counts divided by six. All denominators are invertible modulo the prime 1009 on these charts. Integer modular elimination gives full rank for all **27 of 27** Level 1 matrices and **94 of 94** Level 2 matrices. A nonzero determinant modulo that prime certifies a nonzero rational determinant, so the implication holds for complex-valued field amplitudes without a numerical threshold. For the concentration measurements, diagonalize the symmetric matrix A⁻½CᵀCA⁻½. The squared normalized component at f gives the fraction A_f |v_f|² / Σ A_j |v_j|². This also equals the source's fitted amplitude at that frequency after a unit kick at f and zero initial electric increment.

## What a collective rest mass would require

The reading settles that these field modes oscillate and gives their spatial profiles at a fixed preparation. Each discrete frequency is a charge-free standing-wave frequency on a finite sphere. The quantized construction can attach an energy increment to a mode given its declared action and time convention. An invariant rest energy needs a way to identify the **same excitation** in records with different measured total momentum and to predict its associated energy or velocity. The wave operator supplies an eigenvalue on one finite chart. Relabelling that eigenvalue as translational momentum would supply the identification under test. The three-phase field response already known on a Level 202 aperture persists when the original material source is replaced by a circulating field. A supplied transverse detuning on a periodic material guide has its own longitudinal band. Neither identifies these complete-sphere standing waves with a moving body. [Level 202 receiver control](../COLLECTIVE_RESPONSE.md) · [Transverse material bands](../MATTER_BAND.md) · [Mass-shell implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

Two independent counterpropagating light signals can have timelike total four-momentum in a calibrated Lorentz description. In the present construction this account would also require verified momentum addition for the two tagged signals and an observer comparison in motion. The stored null-wave experiment transforms a reconstructed stress tensor under an assumed boost; its moving readout was not acquired. The exact composite covariance theorem states its momentum-map and frame hypotheses. Neither gives a bound autonomous particle from these stationary lines alone. [Null-wave instrument](https://github.com/muellerberndt/large-defect-collider/blob/b30909d3633f441f7af13693aebd26621ae0e08f/science/sphere_field/NULL_WAVE.md) · [Composite four-momentum theorem](../../../../../../Lean/Geometry/CompositeMomentumCovariance.lean)

Run from the research repository root. The receipt pins the mounted manifests and Collider chart builder.

~~~sh
a='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B model/candidate_laws/reciprocal_seam/openwave/row_30/collective_field_modes/measure.py "$a" --check
~~~
