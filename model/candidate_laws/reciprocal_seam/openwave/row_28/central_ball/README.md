# Can four flashes identify a regular centre?

**Four emitters on one round orbit can identify a centre without measuring curvature or clock rates.** They must lie off every common circle and make first causal contact at one event of the receiver. This would exclude a constant-radius product vacuum. The registered electric experiment resolves four such angular labels on the same reading. The next reading exposes a problem with identifying the complete launch surface as one orbit of first contacts.

[Design](DESIGN.md) · [Results](record.json) · [Replay](read.py) · [Independent forward check](test_ball.py) · [Finite algebra](Contact.lean)

## Why four are sufficient

Suppose the effective causal region is smooth and spherically symmetric. Use ordinary round orbits with common angular labels. Away from regular centres require a full warped product, with no angular identifications, walls or missing routes. At positive areal radius r its metric has the form

    g = g_B + r² dΩ².

Fix the launch events on one symmetry orbit. This means one base event b and different unit angular labels nᵢ. A common clock setting on unrelated emitters cannot establish this condition. The receiver compares signals at one event p. First causal contact means each emitting event is in the causal past of p and outside its chronological past. A launch undetected for several appointments needs a separate detector calibration.

If all connecting paths considered stay at positive r, divide by r². Causality is unchanged. A projected path on the two-dimensional base with metric g_B/r² has proper duration at least the angular length traversed. Conversely a timelike base path of duration greater than the angular separation lifts to a timelike path by following the shorter great circle at constant angular speed below one. A zero-separation null base path lifts at fixed angle. Thus each contact has the **same angular distance** from the receiver direction v, namely the supremum of base durations from b to the receiver base event. A longer duration would give a timelike connection.

Consequently all nᵢ·v are equal. Subtract one row from the other three. Their determinant must vanish by [circle](Contact.lean). Any three unit vectors admit a common plane. Four affinely independent directions exclude the entire positive-radius product, even with varying radius or time-dependent base geometry. In particular the [constant-radius vacuum](../normal_plane/README.md) dS₂(R) × S²(R) cannot return this reading.

For precision, if p is off centre and a connecting causal curve passes through a regular centre, it must be a null geodesic throughout, since a timelike segment or a corner between different null directions admits a timelike shortcut. Rotate the incoming segment at the centre while leaving the outgoing segment fixed. Regular rotations act as ordinary spatial rotations there. Rotations sending its launch point to a distinct angular label can be chosen to change the incoming tangent. The resulting corner gives a timelike connection from that label, contradicting common first contact. Thus the four contacts identify p itself as a centre. All points of the emitting orbit are then causally equivalent relative to p, since the rotations fix p. A fifth point with a different first reception on that same timelike worldline falsifies the interpretation.

## Implication for the vacuum term

Require a connected smooth Einstein vacuum Ric = Λg with the [same stress reference](../vacuum_source/README.md) up to this centre. Put X = |dr|² and t = □r in the base metric. The warped product Ricci equations are

    Ric_B − 2 Hess r/r = Λg_B,       1 − X − rt = Λr².

In two dimensions Ric_B is proportional to g_B. Taking the traceless part gives Hess r = t g_B/2, hence dX = t dr. The [first integral](Contact.lean) C = r(1−X) − Λr³/3 is constant. At a regular centre X stays bounded and C vanishes. Then X = 1−Λr²/3 and Hess r = −Λr g_B/3. The base, mixed and orbit sectional curvatures all equal Λ/3 by the same warped product equations.

**One marginal orbit at an independently calibrated radius R would now suffice.** If either normal null expansion vanishes there, the corresponding null derivative of r is zero, giving X = 0. Then ΛR² = 3, or ΛA = 12π. This argument needs no stationary clock or prior de Sitter assumption. It retains vacuum, marginality and proper area as physical premises. The [Level 202 area theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32) applies only with that same measured area. The geometric argument above is informal. Lean verifies the determinant, derivative cancellation and marginal algebra.

## What the first receiver actually records

Use the [electric sky](../spectral_area/SKY.md) on the complete Level 3 and 4 spheres. On a fresh copy launch a unit circulation on each face in turn. Observer 0 compares the outward difference at its first nonbridge seam with a parked preparation. Omit the two faces directly on this seam. Measure at launch and after one and two field steps. The [receipt](record.json) includes the release hashes, labels, angular Gram matrices and exact rational differences. Reversing the launch reverses every sign. The parked control stays zero.

| Chart | First changes at 1 | First changes at 2 | Still quiet | Circle residual at 1 | At 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Level 3 registered | 4 | 17 | 372 | 0.006170 | 0.001965 |
| Level 3 full | 7 | 12 | 621 | 0.002715 | 0.004386 |
| Level 4 registered | 4 | 11 | 1,661 | 0.000408 | 0.000239 |
| Level 4 full | 7 | 12 | 2,541 | 0.000515 | 0.000843 |

Choose the first four labels increasing affine rank in address order. The residual is the minimum root-mean-square error of nᵢ·v against any common value and unit v. Subtract the mean of the four vectors and divide the smallest singular value by two. It bounds from below the required RMS displacement of the angular labels in unit-vector norm. The directions are numerical. A planted latitude control has zero residual. The control adding a point beyond this circle passes the rank test.

For example, at Level 4 observer 0 reads toward 1024. Launch faces 2, 183, 269 and 270 give zero at launch and −1/15, 2/15, 1/45 and −1/9 at the next comparison. Face 3 still gives zero, then −2/675. This last comparison prevents claiming the centre from the first four. If the entire launch surface were one orbit and its first changes marked true causal contact, all five should arrive together. The simulation uses extended rim sources, discrete appointments and a spectral direction map. None independently establishes the corresponding point launch, null boundary or orbit. This result excludes the joint interpretation on these small charts. It leaves the effective central region and the supplied Level 202 branch open.

From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/central_ball
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.central_ball.read
python3 -B -m pytest -p no:cacheprovider -q "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Contact.lean")
~~~
