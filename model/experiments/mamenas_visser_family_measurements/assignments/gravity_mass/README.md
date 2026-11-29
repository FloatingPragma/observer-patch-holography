# Inferring active mass from area and clocks

On a spherical dust preparation made from Interval Echo publication counts, observers recovered the same active mass from two different records. They measured the boundary of an interior ball at fixed proper volume, then compared two exterior clocks. On a Mamenas–Visser cell, 30 measured radar ranges support a finite volume estimate under an explicit Euclidean filling. Changing the source produced no resolved volume contraction. Two clock materials also assigned different raw rates to the same loaded source. [Results and source ancestry](results.json) · [Atlas summary](atlas.json)

## A positive test with one ordinary calibration

The spherical dust experiment assigns ordinary and coincident publication counts to homogeneous matter inside an initial unit areal radius. The interior survey sets the proper volume to $4\pi\ell^3/3$ and reads the boundary area relative to a blank of that volume. Six pairs of archived phase stamps determine each observer's Lorentz factor $\gamma$. On this preparation the fixed-volume area theorem and the dust curvature law give

$$
\frac{\Delta A|_V}{\ell^4}
  =-\frac{4\pi}{15}G_{uu}+O(\ell^2)
  =-\frac{8\pi}{5}\,\mu\,\gamma^2+O(\ell^2),\qquad \mu=GM .
$$

These identities permit an area-only estimate of the active mass length for every frame. Separately, an inner clock at areal radius 2 sent two pulses to a clock at radius 4. From the four recorded stamps, $z=\Delta\tau_{\rm in}/\Delta\tau_{\rm out}$ gives $\mu=(1-z^2)/[2(1/r_{\rm in}-z^2/r_{\rm out})]$. Only the ordinary stock of mass count $1/3$ calibrates the conversion back to source-count units. [Proper-ball records and domain](../../../../candidate_laws/interval_echo_published_records/spherical_dust/PROOF.md) · [Exterior clock and independent free release](../../../../candidate_laws/interval_echo_published_records/spherical_dust/EXTERIOR_READER.md) · [Finite dust identities](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SphericalDust.lean)

| Source reading | Interior area estimates over ten frames at $\ell=1/8192$ | Exterior pulse estimate |
| --- | --- | --- |
| Blank | 0 | 0 |
| Ordinary | 0.08333333357–0.08333333933 | 0.08333333333 |
| Same ordinary stock plus the held collar | 0.14393939465–0.14393941182 | 0.14393939394 |
| Half-strength collar control | 0.11363636408–0.11363637478 | The archived half-strength area tests the changed coupling. |

The ranges describe variation across frames. They are numerical refinement results, with the area error falling by a factor of about 16 each time $\ell$ falls by a factor of four. The ordinary exterior meter gives $G=0.2499999999998$ per ordinary count. The held area then gives **0.57575716 active count** using the coarsest ordinary rest aperture as its calibration. The independent exterior clock gives **0.57575758**, consistent with the posted count $19/33$. Free release gives held $\mu=0.14393939392$. When only the light apparatus is blind to the collar, the clock instead gives $0.08333333333$ while the release still gives $0.14393939392$. Blinding only the work meter preserves the measured held area. [All aperture, timing and control results](results.json)

The finite inference uses pressureless homogeneous matter of known initial radius, a shared proper-volume survey, an identified ordinary coupling and a stationary spherical exterior. For an unknown body radius, the local homogeneous area measurement fixes $GM/R_0^3$. Scaling both exterior radii and $GM$ by the same factor also preserves the redshift. Two free tracers with different input rest masses took the same measured paths. The exterior measurements concern the active source and do not weigh the tracer. A separate native Interval Echo exterior-material experiment gave one net outward crossing per ordinary addition and exactly zero additional flux from an enclosed rerouting. Those registered crossings measure a different source from the supplied dust. [Native material field and signed crossing theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ExteriorMaterialField.lean)

## A three-dimensional volume from the native Mamenas–Visser radar

A fresh reanalysis used the two source chambers of the concurrent native OW-26 experiment. Each chamber recorded 524,288 radar round trips on **each of the 30 edges**. A local hand counted the time taken to receive two native marks. Dividing total ticks by twice the number of trials gives each edge's declared distance. The chamber perturbation changes the mixture of two material labels. On the same source preparations, external spin readers resolved a signed entropy slope of $+0.36772$ [0.32811, 0.40787] or $-0.37216$ [−0.39569, −0.34886] under reversal of their analyzer labels. [Frozen native counts, source hashes and spectra](native_inputs.json)

We reconstructed a star-shaped Euclidean interior with the 20 registered triangular faces and used their tetrahedra to measure its volume. All 30 edge residuals were below $1.4\times10^{-15}$, and the oriented triangles subtended $4\pi$ about the center. The chord convex hull replaces two native faces, so its volume would answer a different measurement prescription.

| Native source chamber | Measured surface area | Reconstructed volume |
| --- | ---: | ---: |
| $-1/8$ | 11.92007 | 3.38484 |
| $+1/8$ | 11.91027 | 3.37990 |

The measured volume difference is **−0.00494**. A conditional randomization test of the two identical link-rate laws gives **$p=0.2522$** using the linear response of the reconstructed volume at the pooled lengths. At each edge, conditioning on the pooled number of ticks makes the two-chamber split exactly beta-binomial under that null. The statistic was compared with 8,191 random splits. The native source preparation gives identical expected distances on every edge in both chambers, hence the same reconstructed volume **3.37951** from those expected distances. Under the separate hypothesis of a single common dilation, the simultaneous 99% link intervals bound the volume ratio to **[0.97646, 1.02372]**. This last bound concerns uniform dilation. [Edge reconstruction and randomization](__main__.py) · [Numerical checks](test_gravity_mass.py)

The material of one probe is an effective sensitivity control. Replacing just the $(2,3)$ reading of 1.24630 by its measured alternative 1.00166, while keeping the other 29 readings, gives a reconstructed volume of 3.27506. This hybrid substitution measures the influence of a probe choice. The source chambers already rule out an exact proportionality between their nonzero signed entropy response and this particular reconstructed volume change at any finite coefficient.

Even the same measured polyhedron admits different proper volumes. Inside a ball of radius 0.31214 strictly away from its boundary, multiply the spacetime metric by $\exp(2a\psi)$, where $\psi=(1-r^2/b^2)^4$ inside the ball and zero outside. Every boundary clock, edge and face retains its geometry. The three smooth-interior choices $a=-1,0,+1$ give **3.35433, 3.37990 and 3.47867** with the identical boundary area **11.91027**. The spherical screen control in the archived gravity experiment gives an independent example with equal clock and light endpoints. A proper-volume or gravity inference requires an interior attachment that distinguishes these completions. [Volume readout theorem](../../../../../Lean/Screen/VolumeReadoutBridge.lean) · [Nested shell and independent radius conditions](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean)

## Can the same source mass be read by different clocks?

On the native 20-cell Mamenas–Visser clock receipt, station A was given source load $1/4$ and B remained blank. The same gateway carried both signal directions. We inferred the A/B rate from the 32- and 128-tick trains with B sending and repeated the inversion with the reciprocal route. The geometry of these stations supplies no measured Schwarzschild radii. Assigning A and B radii 2 and 4 tests the proposed clock interpretation against itself.

| Clock material at identical source load | Measured A/B rate | Apparent $GM$ under the trial radius identification | A/B after independent intrinsic-rate correction |
| --- | ---: | --- | --- |
| xy | 1.25029 | −2.57905 [−3.364, −2.005] | 1.00157 [0.96565, 1.03798] |
| xz | 0.99976 | +0.00095 [−0.107, 0.096] | 1.00146 [0.95794, 1.04562] |

The two raw mass intervals are disjoint at simultaneous 99% coverage. The control read the intrinsic rates from independent spin clicks at both stations. Each corrected rate is consistent with one under a new joint 99% allowance covering both gate and spin errors. On the blank both uncorrected hands also agree with one. This source's raw clock shift therefore fails a common proper-lapse interpretation using those radius labels. A particle's gravitational mass would require a source-dependent proper-volume deficit or a universally calibrated lapse for that *identified excitation*. To turn that active mass into its inertial rest mass, measure its dispersion or recoil on the same preparation, or establish a finite equivalence theorem with the same domain and normalization. [Source comparison and portable original inputs](native_inputs.json) · [Full records](results.json)

## Clock readings on the four excitations with measured rest masses

At level 13, cell 0, the rest-mass experiment selected a circular polarization at ports **1, 2, 4 and 10**. The axial polarization in the same returned sector is each excitation's own host. This comparison uses the identical 84-entry archived seam word, the same fired addresses and the same circular sign as the independent standing-frequency measurement. Mesh 1 uses the archive's original booking. At mesh 64 the same contacts use the rest experiment's frozen weak booking. New observers count a negative SWAP between each prepared source and two probe materials, xy or xz, minus the negative rate on its axial host. The preparation is conditional on the original source selection. The comparison consumes fresh copies. [Enrolled rest sources, stands and recoil](../../rest_mass/README.md) · [New clock, range and original phase counts](same_source.json)

| Port at mesh 64 | Measured rest ratio, A / B | Calibrated xy clock ratio, A / B | Calibrated xz clock ratio, A / B |
| --- | --- | --- | --- |
| 1 | 1, reference | 1, reference | 1, reference |
| 2 | 0.59293 / 0.59300 | +1.42691 / +1.43545 | −0.48680 / −0.48695 |
| 4 | 0.41577 / 0.41575 | −1.82585 / −1.82935 | −0.24579 / −0.24424 |
| 10 | 0.61743 / 0.61740 | −0.31053 / −0.31093 | −0.12012 / −0.11996 |

Each fixed material distinguishes the four circular preparations from their hosts. Scaling its host-subtracted rate to the first mass failed on **all 24 held comparisons**, across both meshes, hands and laboratories, even using absolute responses. Freezing the calibration once at port 1 of mesh 64 also missed all 28 other hand/port/mesh/lab readings. Recomputed exact intervals on 128 fresh SWAP banks, 32 fresh two-mark banks and 32 archived phase banks give at least 99% simultaneous coverage.

For a real normalized probe direction $m$ and rotation axis $n$, the native negative-SWAP probability on a pure source is $(1-|\langle m\mid\psi\rangle|^2)/2$. The circular-minus-axial difference is therefore **$(3|m\cdot n|^2-1)/4$**. The eigenangle that sets the rest energy drops out. A separately matched axial probe gives a large response of $1/2$ for every source. At an actual opposite-sector neighbor the overlap is zero on both alternatives and stays zero under every registered sector-preserving turn. With the range clock's reference rate $1/2$, receiving two marks therefore gives expected distance one for both. Each of the 32 independent range intervals includes one. This exact blindness holds for the opposite-sector tag comparison; same-sector probes can carry polarization information, as the table shows. [Readout and finite controls](same_source.py) · [Verification](test_same_source.py)

These local clock and rest readings now share a source and word. The mass ratios reject a universal proportional conversion from either tested clock to the independently measured inertial masses. Determining the active gravitational masses still requires a common properly calibrated exterior response or an Einstein-theorem precursor on these sources.

## Replay

The native inputs file preserves the raw columns from the concurrent workspace study needed for independent replay. The Interval Echo data remain at their in-repository paths. When the full native source files are available, the last command checks their hashes and column contents.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.assignments.gravity_mass --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/assignments/gravity_mass/test_gravity_mass.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.assignments.gravity_mass.same_source --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/assignments/gravity_mass/test_same_source.py
.venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.assignments.gravity_mass.archive --verify
~~~
