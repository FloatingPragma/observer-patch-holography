# Which geometric reading would weigh this source?

The tagged −e comparison supplies a material energy difference and the probabilities of that same charge reaching named receivers. The formation also has a separate experiment measuring the change in detector entropy when a tagged stock enters a local receiving region. The two charged quark paths supply a signed electric work contrast and three named receiver histories. The entropy experiment specifies a distribution over sharp births or receiver outcomes. These deposits contain no common proper-volume survey with independent boundary area, matter entropy in the material-vacuum convention and action stress for either tagged source. The published fixed-volume area calibrations use specified comparison geometries. The tagged return, insertion and pulse measurements can all be retained in a future joint preparation. [Source measurements](README.md) · [Regional entropy and its measured reference](../../row_02/ENTROPY_MASS.md) · [Separate fixed-volume and area experiments](../rim_capacity/README.md)

The finite Einstein theorem takes the measured discrepancies in three comparisons on each of the same regional balls. The matter entropy first variation measures the projected stress with a specified coefficient. The area change at fixed volume measures projected curvature with another coefficient. Generalized entropy is stationary against the common reference. The ten-direction version estimates the complete tensor; even just the source-observer projection needs its one-region calibrations. Native contact units, an arrival count, a triangulated rim or a rule for adding causal events alone supplies no unit or reading for the missing proper area. [Finite small-ball theorem and quantitative bounds](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) · [Observer-spacetime theorem and premises](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## An ambiguity that preserves calibrated clocks

Suppose the finite observer history has a smooth spacetime description with timelike clock trajectories. Select a segment of the source observer's trajectory away from crossings with the other clock trajectories. A small tube around that segment can exclude all other clocks in the measured finite family. In local orthonormal spatial coordinates about the source let \(r\) be transverse distance. Multiply the metric by \(\Omega^2\), with \(\Omega=1+\alpha r^2\chi\), where the smooth cutoff \(\chi\) equals one near the chosen event and vanishes outside the tube. Choose the radius so the factor stays positive.

Positive conformal rescaling preserves the entire causal order and the unparametrized null paths. Every enrolled timelike clock retains all its proper intervals because \(\Omega=1\) on its trajectory. At those clocks the first derivatives of \(\Omega\) also vanish. Thus any prior geodesic condition imposed on those clock trajectories is preserved, along with endpoint times and local ray bearings. The second transverse derivatives at the central event are \(2\alpha\) in each of three orthonormal spatial directions. With signature \((-+++)\), the central value changes by

\[
 G'_{uu}-G_{uu}=-12\alpha .
\]

This is an ambiguity in the inference from the clocks, endpoint rays and agreed causal order, even granting a smooth description. It holds the recorded source and native repair law fixed. It does not establish equivalence for every possible material detector, a stress tensor or a jointly satisfied Einstein equation. In particular these local metric comparisons make no assignment of an asymptotic Schwarzschild mass.

## A measurement that distinguishes the alternatives

Use a locally flat comparison and place the ball inside the region where \(\chi=1\). On a constant-time slice its geodesic spheres are the coordinate spheres. Choose each rim to enclose the same proper volume \(4\pi R^3/3\). The proper volume out to coordinate radius \(r\) and its proper area are

\[
 \frac{V(r)}{4\pi}=\frac{r^3}{3}+\frac{3\alpha r^5}{5}
        +\frac{3\alpha^2 r^7}{7}+\frac{\alpha^3 r^9}{9},\qquad
 \frac{A(r)}{4\pi}=r^2(1+\alpha r^2)^2.
\]

At the flat reference, fixing \(V\) gives \(dr/d\alpha=-3R^3/5\). Consequently \(dA/d\alpha=16\pi R^4/5\), exactly \(-C_R\,dG_{uu}/d\alpha\) with \(C_R=4\pi R^4/15\). The executable computes the central Einstein tensor from the second derivatives of the metric and separately inverts the finite proper volumes by rational bisection. In comparison units at \(R=1/4\), \(\alpha=-1/16,0,+1/16\) gives central \(G_{uu}=+3/4,0,-3/4\), with fixed-volume area ratios **0.9968531860, 1, 1.0031035626**. All three have identical readings on the enrolled clocks. These numbers calibrate a distinguishing measurement and do not assign curvature to a catalogue candidate. [Exact computation](fixed_volume.py) · [Rational area intervals](fixed-volume.json)

An observer-derived same-source theorem that fixes the missing area, or a measurement of that area at fixed proper volume with its reference and stress calibration, rejects this freedom. The source-budget theorem then gives the remaining work, support, pressure and boundary obligations in the static weak-field case. [Source weighing and residual bound](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)

Run `python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response.fixed_volume --verify` from the RER root.
