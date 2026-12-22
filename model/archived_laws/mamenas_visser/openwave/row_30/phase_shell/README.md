# Row 30 · A held test of the kinetic coefficient with a free rest gap

**The five moving windings determine a nonzero kinetic coefficient on every translating guide in both laboratories, even when the analysis can choose any common rest gap.** The same five launches on the unguided material give a coefficient below \(1.270\times10^{-5}\) on all three meshes. The measured standing turn independently predicts each guided coefficient. At 32 sites the data also resolve a finite-spacing correction to the ordinary continuum shell with unit speed per site and visit, even after refitting its rest term. The full OW-30 assessment remains **Partial**. [Observer tapes and apparatus](../README.md) · [New coefficient intervals](results.json) · [Finite OPH specialization](PhaseShell.lean)

| Sites | \(\cos(2g)\), independently read at rest | Kinetic coefficient from five guided windings | Upper coefficient from unguided windings |
| ---: | ---: | ---: | ---: |
| 32 | 0.992191–0.992209 | 0.990279–0.993910 | 0.00001270 |
| 64 | 0.998043–0.998049 | 0.996435–0.999417 | 0.00000273 |
| 128 | 0.999511–0.999513 | 0.998248–1.000980 | 0.00000073 |

The entries are outward enclosures of the two laboratories' simultaneous 99% counting intervals, conditional on the public booking. The coefficient has units of squared sine of temporal phase per squared sine of spatial phase. All bounds use the original temporal interferometer clicks and the separate spatial X/Y counts. This reanalysis uses the already available two-lab tapes. It adds an independent-of-rest dispersion test to those experiments. [Count reduction](__main__.py) · [Original records](../results.json)

## What closes the finite theorem

The two-visit guided word on the actual circular modes has determinant one and half trace \(\cos(2g)\cos(2q)\). An observer reads \(g\) at rest, \(q\) on a released wave by spatial interference, and \(E\) on the same launch by temporal interference. Substitute \(a=\pi/2,\ b=\pi/2-2g,\ \mathrm{clockPhase}=2E,\ \mathrm{placePhase}=2q\) into OPH's finite \(\texttt{lattice_phase_shell}\) theorem. The guide's trace and the measured principal branch close its hypothesis on this axial construction. Its exact conclusion is
\[
  \sin^2 E=\sin^2 g+\cos(2g)\,\sin^2 q .
\]
It applies to every admitted winding on this guide, including unsampled windings. With the guide removed, the same fixed-contrast two-visit word reduces to the same local rotation at every site and yields \(E=g\) at every winding. Two resolved spatial readings then force the kinetic coefficient to equal zero for **any** common intercept. [Guided trace](../../BookingRecords.lean) · [OPH finite phase shell](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean) · [Specialization and native flat-band proof](PhaseShell.lean)

For the count test the standing launch is held out of the coefficient fit. Each of the other five launches supplies a rectangle \(x=\sin^2 q\), \(y=\sin^2 E\). For a nonnegative candidate slope \(s\), the possible intercepts in rectangle \(i\) form \([y^-_i-sx^+_i,\ y^+_i-sx^-_i]\). Intersecting them eliminates an arbitrary common gap. This is the measured-box secant condition of the OPH wall-dispersion theorem. It permits either sign of the fitted intercept. An independently scaled linear program and exact-rational enumeration of all feasible polygon vertices verify the projection on all twelve sets of counts. Scaling the inequalities gives the linear solver a feasibility tolerance finer than the narrow native bands. The native upper bounds include zero and fall by over a factor of 17 between 32 and 128 sites. [Source secant theorem](../../../../../../Lean/Screen/OPHScreen/WallDispersionRecords.lean) · [Independent interval checks](test_phase_shell.py)

Applying the same free-intercept test to \(x=q^2,\ y=E^2\) at 32 sites gives **0.99205–0.99558** in laboratory A and **0.99177–0.99530** in B. Both exclude the independent unit pulse-speed squared on the guide. The sine-shell identity, the previously bounded long-wave correction and this eight-site wavelength probe are compatible. An exact propagating Klein–Gordon matter law on the native material still needs a spatial update carrying the released packet and a calibrated refinement on the same observer records. The electromagnetic theorem additionally requires a transverse vector field and its source. These scalar phase records supply the test above. [Finite-spacing bound and independent pulse calibration](../README.md) · [Native polarization and light-signal premises](../../observer_metrology/field/README.md)

From the repository root run

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_30.phase_shell --check
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_30/phase_shell
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_30/phase_shell/PhaseShell.lean)
~~~

