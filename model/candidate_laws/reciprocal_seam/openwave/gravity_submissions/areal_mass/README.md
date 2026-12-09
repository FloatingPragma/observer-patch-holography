# How a shell's area changes with distance

In the spherical dust comparison, a stationary observer can tell from light signals that an outer shell's circumference grows more slowly with proper distance when the source is populated. Eight separate intervals show positive angular spacetime curvature on both populated arms. The blank includes zero. The reader needs one area standard and an envelope on the rate of the clocks between stations. It uses neither the dust field equation nor a free-fall record. [Original station appointments and calibration](../../row_26/tagged_mass_response/annular_survey/README.md) · [Results for all 24 strips](result.json)

## The finite implication

In the static spherical comparison, the inner observer's radar coordinates give

\[
 ds^2=N(x)^2(-dT^2+dx^2)+R(x)^2d\Omega^2,\qquad N(0)=1.
\]

Here \(4\pi R^2\) is the physical area of an orbit of the spherical symmetry. The inner observer measures \(x\) by half its echo time. The reciprocal clock exchanges determine \(k_i=N(x_i)\). Conservation of the same impact parameter on the forward and reverse oblique rays gives \(R_i=8 k_i\sin\psi_0/\sin\psi_i\). This step uses static circular symmetry along the ray, reciprocal signal identity, the local angular calibration and the supplied inner areal radius 8. A bearing interpreted as an image diameter on an arbitrary screen would not determine this area.

Assume \(R\) increases on the strip and the positive lapse stays between its endpoint values, as in the dust and blank controls. In physical length units \(d\ell=N\,dx\). The proper thickness \(L\) therefore lies between the smaller and larger endpoint lapse times \(x_j-x_i\). There is an interior point with \(dR/d\ell=(R_j-R_i)/L\). At that same point the geometric Misner–Sharp mass length and the curvature of the angular two-plane in **spacetime** obey

\[
 m=\tfrac{R}{2}[1-(dR/d\ell)^2],\qquad K_{\theta\phi}=2m/R^3 .
\]

These are geometric identities for round spheres. The curvature is evaluated on unit angular vectors. It differs from the intrinsic curvature \(1/R^2\) of the round sphere. In a time-dependent spherical geometry the full identity is \(2m/R=1+(uR)^2-(sR)^2\), where \(u,s\) are orthonormal time and radial directions. Staticity sets \(uR=0\) on this experiment. A moving sphere needs a separate areal expansion reading. [Definition of spherical gravitational energy](https://doi.org/10.1103/PhysRevD.53.1938)

The computation encloses the witness radius between the two measured radii. It propagates two clock ticks per stamp difference and \(10^{-8}\) radians per angle as in the [radar release reader](../radar_release). Each strip therefore supplies an interval for the mass at *some* sphere in it. If the exterior mass is constant, one value must lie in all eight intervals. Smooth variations between stations remain possible.

| Source arm | Intersection for a constant mass length | Dust prediction from the source |
|---|---:|---:|
| Blank | [−0.00035477, 0.00035472] | 0 |
| Ordinary | [0.07860215, 0.08809056] | 1/12 |
| Held | [0.13640908, 0.15152543] | 19/132 |

Each arm excludes both of the other arms' predicted masses. Positive curvature somewhere in each of the populated strips already follows without a constant-mass premise. A rival with the same station clock ratios, the same echo times, a bounded intermediate lapse and Euclidean static spatial geometry must give a different reciprocal bearing on each such strip. An analytic control with a clock gradient and Euclidean spatial geometry includes zero. A second control with exactly the same clock and range readings, and altered areal radii, excludes it. For the dust matter calculation, the conversion from summed source counts to mass length uses the coupling supplied by the construction. [Dust source and transfer](../../row_26/tagged_mass_response/annular_survey/README.md)

## Reproduce

From the RER root run `python -B model/candidate_laws/reciprocal_seam/openwave/gravity_submissions/areal_mass/experiment.py` with mpmath installed. The recorded input is the Interval Echo dust survey at SHA-256 `319a8a93104d5f701a754688eb488eb7b1d3057c5c0f63f58ed6d1471cb5b9b0`. Reusing this inference on Reciprocal Seam would take an identified round shell, its independently calibrated area standard, reciprocal clocks, radial echoes, oblique bearings and control of intervening clock rates around the same weighed source. Its presently measured material scattering does not supply those appointments. The result gives a comparison for both gravity rows on the dust fixture and leaves the native coupling open.
