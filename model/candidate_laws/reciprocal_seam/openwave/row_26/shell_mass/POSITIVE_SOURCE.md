# When does a smaller boundary force more exterior pull?

A six-owner experiment can establish the upstream premise of a gravity theorem even when nobody can detect a microscopic acceleration. There is a direct spherical route. Compare two preparations of the same region at the same proper volume. If the held preparation has a smaller areal radius and the extra mass enclosed by each inner shell is at most the total extra mass, the exterior mass must increase. Nonnegative added mass in every shell is one sufficient way to meet the profile condition. This statement assumes a regular static spherical Einstein description with a vacuum exterior and the same scale for the two preparations. The formulas below use zero cosmological constant and geometrized units. [Existing two-profile comparison](README.md) · [OPH Einstein and Newton deductions](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## Derivation on the stated branch

Write \(a>b\) for the ordinary and held boundary radii. Areal radius means the sphere has area \(4\pi r^2\). Write \(m_o(r),m_h(r)\) for the two enclosed mass lengths. Assume regular centres, nonnegative reference mass, a common compactness ceiling \(2m/r\le k<1\) and exterior mass difference \(\Delta\mu\). All changed material and supports lie within \(b\). In the spherical Einstein description a shell contributes \(4\pi r^2(1-2m(r)/r)^{-1/2}dr\) to proper volume. Matching volumes gives

\[
V_h(b)-V_o(b)=V_o(a)-V_o(b)\ \ge\ (4\pi/3)(a^3-b^3)>0.
\]

The derivative of the shell integrand with respect to mass length is \(4\pi r(1-2m/r)^{-3/2}>0\). Consequently some inner shell must enclose a positive mass change. If \(m_h(r)-m_o(r)\le\Delta\mu\) throughout, this already proves \(\Delta\mu>0\). Bound the positive integrand changes with the ceiling and integrate to get

\[
\Delta\mu\ \ge\ \frac{2(a^3-b^3)}{3 b^2}(1-k)^{3/2}.
\]

A released observer in the weak exterior then infers the additional radial acceleration \(-\Delta\mu/r^2\) in these units. To credit its strength to Reciprocal Seam, its active mass and independently determined \(G_N\) must give \(\Delta\mu=G_N\Delta M/c^2\) on this same construction. On a finite shell survey with positive weights, subtract the volume error, including the shell approximation, before dividing by the total weight. The Lean lemma checks the finite implication and the requirement that the positive volume difference exceed its error. The volume integral and its bound above are analytic. [Finite shell proof](ShellMass.lean) · [Numerical controls and full bond ledger](positive_source.py)

## Test with two sources that have exactly the same rim reading

Both registered spherical controls reproduce the area decrement \(-\log(5)/66\) at the same volume. Both satisfy \(k=1/32\). On the fixed-core control every radial shell gains or keeps its mass. The lower bound is **0.00018503** in chart-length units and the independent exterior survey gives an increase of **0.00021104**. The other control moves existing mass inward. An inner sphere gains **0.00293560**, while the exterior gains **zero**. Our test distinguishes these by the radial increments before looking at the predicted pull. The control parameters were chosen to reproduce the six-owner rim comparison. They are simulated spherical sources. [Geometry and measured shell volumes](readings.json)

## Which part did the six owners establish?

On the Level 202 preparation the independent material meters give a positive increment of **27/880 exchange units** on each of the shared guard's three enrolled bonds. Each of the other nine bonds gives zero. All twelve electric squared-flux increments give zero on this comparison. The total material-energy increment is **81/880**. This compares sign-agreement fractions 6/11 and 25/44 with the registered within-sign weights. A passive outside station on a commissioned replica now predicts the same total from its two current readings. [Twelve-bond energy meter](../instrumented_survey/ordinary-stress.json) · [Outside observer's independent readout](../../row_27/optical_transfer/FACE_PROBE.md)

The physical implication to establish is that these positive bond increments supply the complete added mass in the shells of the observers' shared description, at ordinary gravitational normalization, with any support or compensating energy accounted for. The same rim reading allows inward redistribution at fixed exterior mass until that implication or an independent exterior mass comparison selects the physical profile. The OPH paper also gives a route without measuring every local pressure. For a stationary isolated source with the supports included, conservation and a vanishing outer traction moment cancel the integrated pressure. A measured complete energy change then fixes the angularly averaged exterior clock-potential difference at two radii. Both routes use the Einstein premises on the same decoded region. [Pressure-independent exterior-clock proof](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1532) · [Local work and boundary controls](../source_force/README.md)

From the research root, run `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.shell_mass.positive_source`. From `Lean/`, run `lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/shell_mass/ShellMass.lean`.
