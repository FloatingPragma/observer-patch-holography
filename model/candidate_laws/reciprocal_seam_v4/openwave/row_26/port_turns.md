# A common origin for five surface orientations

**Report 8054 is the only origin in the tested set with all eight placements available in all five settings.** Signed transfers locate them on the same Level 202 registration. Each of the 34 distinct marks can resolve two surface directions. The [first field returns](../row_27/turned_clock.md) fail to reproduce the blank distances. The experiment determines which comparisons to make and which timing rule to exclude.

[Search](port_turns.py) · [Reports and settings](port_turns.json) · [Independent checks](test_port_turns.py) · [Turn identities](PortTurns.lean) · [Sign test](ScreenSign.lean)

## 2a · Why use these orientations?

[Three cyclic views](turned_screen.md) give a simple calculation of the leading spatial curvature from six projected comparisons. But in a common length unit any displacement between marks on [this terminal lattice](paired_screen.md) is \((\sqrt3\,a,b)\) with rational a,b. In the cyclic view along Y, the two unit legs Y and Z would project to nonzero perpendicular legs of equal length. This is impossible. A quarter turn sends \((\sqrt3\,a,b)\) to \((-b,\sqrt3\,a)\), outside the lattice unless both entries vanish. An overall change of scale or orientation preserves the obstruction.

Keep the original pair \((X,Y\pm Z)\). Turn the volume axes by \(+60^\circ,-60^\circ\) in XY and then separately in XZ. Allow a fixed reflection in each output coordinate at each setting. Reflecting the depth offset interchanges the two projected displacement formulas about their respective origin marks. The absolute marks can change. The mean of the two planar squares is preserved. The search tests only whether each required placement occurs with a usable detector. The assignment of different bookings to one physical comparison must be justified separately.

Use the [three-home registration](../row_27/three_homes.md), Level 202 r3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The centre is the pair 1597166799 and 1597170410. Require rank two and bounded incident faces at every mark. Search the 4,884 eligible placements for these offsets with orthogonal legs of lengths \(\sqrt3,1,1\).

| Required offsets from the common origin O | Origins surviving all five settings |
|---|---:|
| X, Y, Z | 460 |
| Also X+Y, X+Z and Y+Z | 4 |
| Also −Y−Z | 1 |

The five lists use 30 distinct registered bookings. The signed electric reader returns the same 28 paired squared lengths in each orientation. This is a check of the flat placement geometry. A calibrated time, equality of the physical preparations and a change in the geometry remain open.

## 2b · Which combination could measure curvature?

For a triangle with wedge \(w=(x,y,z)\) in physical orthonormal axes, the two squared projected areas in the first setting sum to \(2(y^2+z^2)\). For the two XY turns together the sum is \(3x^2+y^2+4z^2\). The XZ turns give \(3x^2+4y^2+z^2\). These are parallelogram areas. An equal curvature slope κ on both planes of each setting contributes κ times half its corresponding sum to the sectional coefficient, **if** the projected metrics combine as in the [first variation argument](turned_screen.md).

Require an isotropic response to a common κ and weights summing to one. Cancelling the two mixed terms forces equal weights within each opposite pair. Matching the three diagonal coefficients then fixes the five weights at \((1,2,2,2,2)/9\), giving \(2\kappa |w|^2/3\). Removing any setting loses this exact identity within the stated five. With independently measurable coefficients the ten projected squares span all six symmetric components. Isotropy, equal surface slopes and the common metric rule are hypotheses to test. Fitting a different gain on each driven chord would bypass the test.

## Why the eighth placement matters

For each pair x,y from X,Y,Z put \(p=x+y\). Use the [six squared ranges](screen_curvature.md) making \(L=|x+y-p|^2\) on a flat chart. For an isotropic curvature change K at a flat blank the leading change is \(-K |x\times y|^2/3\) in these units. Any scalar affine dependence on the seven points is a combination of those three closures. For coefficients a,b,c on the three sum corners, the leading change of its squared norm is

\[
 -K(3a^2+3b^2+c^2)/3 .
\]

All nontrivial squared closures therefore have the same sign. Add \(h=-Y-Z\) and use three more chords. Now

\[
 J'=3(D_{OY}+D_{OZ}+D_{Oh})-D_{YZ}-D_{Yh}-D_{Zh}
\]

reduces to \(|Y+Z+h|^2\) on the blank. Its leading change is \(+K\) in the same units. This extra point is sufficient and necessary for an opposite sign within these tests on the fixed seven. \(J'\) uses a different corner and coefficient from the half-sum test J. The [finite algebra](ScreenSign.lean) keeps the geodesic expansion and its error as explicit inputs.

In the synthetic test the surface curvatures move together through zero. The five settings give slopes \((-2/3,-2/3,-2/9,2/3)\) within \(4\times10^{-8}\) at a step of .0005. The independent field timing trial on these placements already fails at zero drive. Neither check measures the curvature caused by a source. Use the [source comparison](entropy_chords.md) only with a compatible physical calibration, its specified half-sum corner and controlled errors.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.port_turns` at the repository root.
