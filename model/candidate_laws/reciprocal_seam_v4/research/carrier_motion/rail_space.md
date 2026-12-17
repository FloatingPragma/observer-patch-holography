# Which three-dimensional view do the surface readings determine?

**2a · A prediction for P.** On a monitored release from G, suppose the next three reports are B, A and J. P recovers the following positions in contact units and average velocities in contact units per G modular unit. The columns use the calibrated axes of the [angular counters](rail_modes.md). Each velocity divides a measured displacement by the interval between consecutive marks.

| Arrival | Position | Velocity component intervals since the preceding mark |
|---|---|---|
| G | (0, 0, 0) | Launch |
| B | (1.70130, 0, 0) | ([18.496, 18.648], 0, 0) |
| A | (.85065, .27639, .44721) | ([−9.324, −9.248], [3.005, 3.030], [4.862, 4.902]) |
| J | (.85065, 1.17082, .89443) | (0, [9.724, 9.804], [4.862, 4.902]) |

**2b · A comparison with Q.** The same four shared homes determine the change of axes and origin. Q and P can then check seven further positions. The two panels also agree with the [independent material reader](rail_motion.md) within errors on all 216 steps in the [72 monitored histories](rail_history.md) and all ten changes of the mean in separate unmonitored releases. The latter experiment makes no claim about a path between detections.

[Calculation](rail_space.py) · [Coordinates, velocities and uncertainty](rail_space.json) · [Permutation and calibration tests](test_rail_space.py) · [Finite lemmas](RailSpace.lean) · [Spacetime proof, N.296](../../../../../paper/tex_fragments/OBSERVER_SURFACE_DYNAMICS.tex)

## From a surface measurement to a position

Use the [three-stop experiment](rail_transfer.md) with the same observers, preparation, signs and error allowances. The archive supplies Level 202 contacts for the simulated apparatus. The reader gets the names for addressing the challenges, five complex angular coefficients on each sharp calibration, and the signed comparisons. It receives no edge list, coordinates or gate frequencies. Two additional assumptions enter the first reconstruction.

1. Each return crosses a fixed tree of potential contacts, with one service per edge. A nonzero amplitude in each direction in one return forces adjacency. A longer path would have strictly increasing service times in both orders. Inferred lower bounds exceed .176 on ten pairs. They exhaust a tree on eleven homes.
2. Use the twelve directions of the calibrated polarization ruler with a consistent choice of which ends to compare. The directions have no assigned homes. The second even and odd quadratures give a complex number \(F_i\) per home, with positive normal sign restored. For the difference \(d=x_j-x_i\), read
\[
   \frac{F_j\overline F_i}{|F_j F_i|}
   =\exp[iE(d_X+\sqrt3\,d_Z)/2].
\]
   The twelve possible phases have minimum chord separation above .1090 at P and .0756 at Q. Each observed miss is below \(2.7\,10^{-11}\) against an allowance of \(2\,10^{-8}\). A phase can encode a direction here because the allowed list is finite.

Sum the decoded directions from G along the recovered tree. For any observer at home \(i\), the range to \(j\) is \(\lVert d\rVert\) and the bearing is \(d/\lVert d\rVert\) for nonzero range. G, A, B and J span a tetrahedron of volume .07837137 in cubic contact units. The smallest singular value of the three anchor vectors exceeds .169. A plane fails for this ruler. Permuting the private names together with their interventions preserves the distances.

## How much of the third direction is supplied?

At fixed tilt the phases are insensitive to \(Y\). If the twelve directions are dropped, arbitrarily changing \(Y\) leaves these phases alone unchanged. In a second reconstruction take **one extra independent real projection per home**, \(f_2=uX+(1-c)Y/2+cZ\), \(c=1/\sqrt5\), \(u^2=(1+c)/2\), \(u>0\). Use a box \([-10,10]^3\) in the same units. For the two signs of the normal component let \(\theta_n^\pm\) be the measured phases at harmonics \(n=2,3\). Set \(k=E/4\) and \(q_n=E\sqrt{1-n^2/16}\). Enumerate all windings of
\[
 2q_n Z=\theta_n^+-\theta_n^- \pmod{2\pi},\qquad
 kX=\theta_3^+-\theta_2^+-(q_3-q_2)Z\pmod{2\pi}.
\]
Use \(f_2\) to solve for \(Y\). On these records each panel selects a single branch within the box. The position radius is below .00155 and the anchor singular value remains above .166 after errors. This removes the finite list while retaining the calibrated response and length scale.

## Which predictions could fail?

* With the twelve directions, reserve all 33 individual bearing projections and all 55 squared ranges per panel from the [separate sign trials](rail_dials.json). Maximum errors are below .000170 and .00569 respectively, within .000427 and .01280. The second reconstruction spends one projection per home. These trials share the chosen endpoint registration.
* For unmonitored motion predict \(\mu_n=\sum_i |(U^n)_{iG}|^2 x_i\). With position radius \(r\), measured diameter \(d\) and return error \(\eta\), the mean error is at most \(r+nd\eta\) by telescoping. The ten noninitial mean displacements resolve three directions even after errors. In a frame \(x'=Rx+b\) with matched dates \(s'=\alpha s+\beta\), velocities transform as \(Rv/\alpha\). The dates use the G modular reference, never scheduler time.
* The port-class comparison at Q changes **JK, JL, KF and LF** while preserving the inferred motion operator and clock. It changes the measured angular calibration. This is an ambiguity in choosing the physical ruler. A [separate occupied release](rail_depth.md) distinguishes the registrations on a restricted domain under an affine response hypothesis. It cannot transfer that choice to this launch without a common calibration.

All results here are simulated Reciprocal Seam v4 follow-ups on `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202. Manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Exact input digests accompany the coordinates. The experiment establishes a conditional finite material geometry. For a spacetime reading, the [optical measurement](rail_circle.md) must be made on the same marks and related to the material ruler. The [branch test](rail_branch.md) explains the extra reading needed for expansion.
