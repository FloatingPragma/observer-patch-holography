# Can two local observers recover signed depth from electric differences?

**2a · A field reading.** Two groups L and R compare signed seam histories at separate sets of regular faces. They predict a scalar reading half a unit away from their plane. The observer can tell which side by changing the strength of the same probe. Without the fourth-power response, reflection gives identical readings.

**2b · A shared spatial description.** In the shorter example each group recovers a planar launch point, a normal centre and a normal velocity. Three shared beacons fix relative planar axes. A common signed pulse fixes the remaining reflection. Both groups use local elapsed marks. The errors against the launch and clock settings are larger than the disagreements between groups.

[Approximation proof](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=333) · [Finite bound](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=335) · [Motion and shorter calculation](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=336) · [Tests](test_seam_window.py) · [Finite identities](SeamWindow.lean)

## Three different statements

| Question | Result | Assumptions that matter |
| --- | --- | --- |
| Can electric differences supply the two Wick comparisons of [one regular patch](plane_motion.md)? | Yes for any fixed finite list of transitions in the successive planar and continuum limits. The physical aperture can shrink. | Enrolled free vacuum, an open interval on the calibrated clock, controlled local electric phases, repeatable branch comparisons. The cost may grow without bound. |
| Can we give a finite duration and an error valid for any input in the two- and four-leg sectors? | On the infinite regular lattice the error is below .073 for each group at the central mark. | Exact weights, complex mean errors at most \(10^{-6}\), 8,589,934,593 marks, prepared transition access. Inputs are compared in the isometric spectral embedding. |
| Can much shorter recordings recover a moving example? | With 4,097 writes per filter the groups locate the detected waves of 75 alternative preparations. Later readings distinguish all 72 nonzero signed components. | Numerical comparison on a calibrated family. The signals are prepared phase comparisons. Temporal supports overlap. There is no duration bound here for a generic input. |

All three statements use the regular face step of Reciprocal Seam v4 with the material source held fixed. These calculations contain no Level 202 measurements. [The separate waiting experiment at P and W](wick_contact.md) recovers two finite transitions but rejects a proposed travelling pulse on its own calibration. The [moving-frame comparison](plane_frame.md) makes additional assumptions about filters in relative motion.

## Why the local records suffice in the limit

Each face reads the oriented differences to six neighbours. Their sum, divided by nine, gives the negative second time difference of the free face coordinate. The observers can apply any finite time filter with zero sum and first moment by weighting those six measurements. They can form that filter even when the additive constant of the scalar is unavailable.

In the limit an angular mode of order \(m\) comes from this sum and \(|m|\) further spatial differences. The shrinking stencil gives a factor \(r^{2+|m|}e^{im\varphi}\) on the planar wave of frequency \(r\) and azimuth \(\varphi\). For a nonzero smooth time pulse the allowed small time shifts span a dense set of radial amplitudes at that angular order. A missing amplitude would have a positive-frequency overlap vanishing on an interval. Analytic continuation then forces it to vanish everywhere. The radial factor and the time pulse have no zero set of positive measure. The [positive energy argument](https://arxiv.org/pdf/1803.04993#page=6) is also used in the Reeh–Schlieder theorem.

The observers measure the two phase components of interference between chronological products of electric controls. A vacuum comparison calibrates their phase. Varying the real strength and comparing sums of controls gives the symmetric two- and four-leg products. This supplies the input tests used in [the planar reconstruction](plane_motion.md) without a growing spatial reference. A coherent sum to prepare a selected output has its own success probability. An independent source and detector may use separate intervals in the existence proof.

For an open set of velocities, any normal position \(z\) with \(zv_z>0\) can be reached from the plane by launching \(z/v_z\) earlier and shifting the two planar launch coordinates accordingly. The stable five-reading inverse then gives three position and three velocity parameters on compact subfamilies away from the degeneracies. The short calculation below varies normal motion only.

## What the bound covers

[The compact filter](seam_window.py) samples a Cauchy profile of width \(s\), removes its endpoint height and subtracts a triangular reference of equal mass. The profile has compact support. The double sum of these weights gives the required control strengths on the six differences. Each group uses three rings of six stations and four widths. The rings of R are rotated by 30 degrees. All local stars used by one array are disjoint from those used by the other. The two arrays have separate weights.

For the two detector strengths \(\sqrt2\) and 2 let \(y_1,y_2\) be the ratios to the corresponding vacuum words. The square and fourth readings in the calibrated units are
\[
 A=(y_2-4y_1)/(2\sqrt2),\qquad B=\sqrt3(y_2-2y_1)/2 .
\]
The estimator uses a weighted sum at each home. [The certificate](seam_window.json) bounds the error in four parts.

| Contribution to the off-plane reading | Upper bound for either group |
| --- | ---: |
| Approximation by the chosen ideal tests | .048425 |
| Common triangular subtraction | .017521 |
| Actual dispersion, leg measure and compact cutoff | .000497 |
| Propagated meter errors | .006120 |

The subtraction is the same low-frequency reference in many terms. Factoring it out before taking norms retains the cancellations. No measured direction or time is supplied by a spectral cutoff. The number of marks is an upper bound for this particular construction. No minimal duration is claimed.

## The shorter experiment

[The source comparison](seam_words.py) uses 25 signed displacements of the same compact word. Polarity averaging and interpolation of the squared strength give the indicated two terms through degree 24. [The exact moment check](seam_words.json) bounds the vector remainder by \(1.2\cdot10^{-8}\). The raw signed means use a gain of 4,096. The supplied coefficients encode the preparation. A phase comparison on two branches implements the test even when the source and detector words overlap. This does not demonstrate a signal sent after the last preparation write.

[The generator](seam_pulses.py) integrates the native rotation of each planar lattice mode for matched writes. Its [sign means](seam_pulses.json) include vacuum calibration, independent clock pilots, interstation ranges and two detector strengths. The phase is hidden. The stored final digit is \(10^{-9}\) after gain restoration. That precision is computational. No physical sampling rate is inferred.

For a common leg overlap \(K\) the channels have the form \(A=cK^2\), \(B=2cwK^4\) where \(w\) is complex and \(c=(1+2|w|^2)^{-1/2}\). The ratio \(B/(2A^2)=w/c\) determines \(w\) at every nonzero overlap. Its magnitude squared is \(u(1+2u)\) with \(u=|w|^2\). This cancellation holds independently of propagation. It therefore cannot itself establish motion.

For the 450 initial comparisons at each group the restored means have magnitude below one. The two blank moduli exceed .459 and .211. Here \(|A|>.363\), \(|B|<.57\). If each complex mean after gain restoration has an additional absolute error at most \(10^{-8}\), division by the blank and the two linear combinations give errors below \(2\cdot10^{-7}\) and \(3.6\cdot10^{-7}\) in \(A,B\). Substitution bounds the error in \(B/(2A^2)\) by \(4\cdot10^{-6}\). The inverse radial map to \(w\) and the map \(w\mapsto w/(1+|w|^2)\) have Lipschitz constant at most one. This is a stability bound for the normal centre and velocity parameters. It does not include the clock or model error.

The additional prediction is the whole displaced scalar
\[
 c(1/S+2zw/S^2),\qquad S=(1+it)^2+|x-X|^2+z^2.
\]
Its energy-weighted detector has centre \((X,(\operatorname{Re}w+t\operatorname{Im}w)/(1+|w|^2))\). The real and imaginary parts can vary independently. The measured centre and velocity are properties of the smoothed transition wave. They have no established identification with a catalogue particle or a gravitational source.

[The inverse](seam_paths.py) uses six stations of the middle ring at one width at the first mark. Each group obtains the planar axes and ranges from three named beacons. The known coincident response minus the measured one corrects the missing low frequencies in each contraction. Apply the correction separately to each reading before forming powers. The first clock pilot converts 32 writes to .239866 units. The two later pilots test this conversion. The average displacement per write is not fixed by an external clock.

[The reconstruction](seam_paths.json) precedes [the audit](seam_audit.py), which pins it by digest and opens the generator settings. [The independent checks](seam_audit.json) include a separate lattice sum. Numerical refinement compares two integrations. It tests convergence. The reported discrepancies do not include an allowance for physical sampling noise.

| Measured or calculated comparison | Result |
| --- | --- |
| Reserved square and fourth readings per group | 42,300 complex comparisons, worst errors below .062 and .075 |
| Combined depth reading at three later marks | 225 per group, discrepancy below .059 against the fit and .066 against the nominal launch and lag |
| Wrong sign against nominal settings | Above .249 at a later mark in every nonzero case. Three zero cases survive. |
| Without the correction | Worst discrepancy above .36 over four marks |
| 300 centres and 11,100 distances between alternative launches | Largest cross-group differences below .00035 and .000004 |
| Comparison to the independent calibration | Largest position error .01663. Clock interval drift reaches .01694. |
| Three directions | Smallest singular value of the initial centred table exceeds .80 at both homes. |

## Can another observer fit those distances on a plane?

[Proposition N.136](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=339) tests the 2,775 distances at each mark after discarding the frame. At each home and each mark the saved distances have a three-dimensional Euclidean representation. **Every planar Euclidean assignment misses at least one distance by more than the following tolerance.**

| Local writes after the first mark | 0 | 32 | 64 | 128 |
| --- | ---: | ---: | ---: | ---: |
| Excluded tolerance for either group | .020 | .019 | .018 | .015 |

The [integer calculation](seam_rank.py) checks that the third eigenvalue of the centred Gram matrix exceeds .654. A planar table has rank at most two. A change of at most \(\delta\) in every distance can change the Gram matrix in operator norm by at most \(\delta\|D\|_{\rm F}+75\delta^2/2\), where \(D\) is the distance matrix. Each tolerance in the table keeps that change below .654. [Exact minors and squared bounds](seam_rank.json). This excludes the planar Euclidean description of these calibrated ranges. The result does not prove uniqueness of the physical ruler.

With constant relative velocities of rank one the three earlier range tables also determine the trajectories up to a common translation, boost and orthogonal axes. The quadratic coefficient of the time-dependent Gram matrix fixes the velocity weights. Its linear coefficient fixes their common direction in the initial frame. A separate reader with only those three tables recovers the last centred positions to within \(10^{-6}\) after alignment at the first mark. This is an internal test of the fitted motion. The separate pulse predictions test the fit against later signs.

The two groups share a finite-duration bias. Agreement alone would understate the position error. Applying this method to measured particle histories requires identifying the two transition amplitudes, the phase standard, the clock correspondence and the effective ruler on those same records. [Research map and replay](RECONSTRUCTION.md)
