# Can two groups locate a pulse using a surface alone?

**2a · Observer measurements.** L and R read the square and fourth power of the same regular patch scalar, with the internal vacuum contractions subtracted. Two launches travelling in opposite normal directions give identical square readings, even after any number of waits. The fourth power separates them. The same limiting surface evolution transports the decoded signal in three directions.

**2b · Consensus geometry.** Each group can reconstruct the centres of the detected waves, their velocities and all mutual distances in the specified family. On 125 alternative preparations there are five distinct depth layers at the comparison mark. For every preparation one common detector predicts a click in the correct ball with probability above .673, including misses. This is a statement about spatially resolved detections in the model. The calculation uses no measured three-dimensional positions.

[Proof of the transition, motion and localization statements](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=325) · [Two small observation windows](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=328) · [Checks](test_plane_motion.py) · [Finite algebra in Lean](PlaneMotion.lean)

## What supplies the apparatus

These are calculations on the enrolled regular planar limit of Reciprocal Seam v4. They use the free face step, its vacuum on a growing region, a reference phase, coherent combinations of two calibrated Wick tests and matched preparations. They contain no archived Level 202 clicks. The [surface scalar and the two Wick comparisons](../../../../../paper/executable_observer_construction.pdf#page=66) fix the normalization. The [two- and four-wave calculation](../conformal_path/normal_translation.py) explains the momentum variable used in the filters.

* L and R each count their own writes. A separate faithful reference on finite sets of complete modes has modular parameter −1 for the calibrated face rotation. Each group times its pulse on corresponding copies. Neither the modular action on a restricted owner's algebra nor the existence of the required test controls on such a home follows from this calibration.
* A complex reading is a pair of signed interference means relative to the local phase. The two settings of the reference distinguish the real and imaginary parts. Restore the calibrated preparation and detector gains. All uncertainty figures below are bounds on calculated means. They give no sampling budget or claim of physical precision.
* The detector is defined on the space of single transitions from the vacuum to the two Wick channels. A square creates two surface quanta and a fourth power creates four. The resulting scalar one-particle description is exact on this transition space. A single patch has further correlations. For the Gaussian field at all orders [Theorem 20.5](../../../../../paper/executable_observer_construction.pdf#page=70) takes another limit over many independent patches. [Proposition N.177](RECONSTRUCTION.md#one-surface-history-and-the-growing-ball) provides a second route using a long time filter in the regular continuum on one patch. The signal must be prepared with the matching filters.

## Why the third coordinate moves

Use surface momentum \(p\), frequency \(E\) and \(q^2=E^2-|p|^2>0\). Adding two or four planar null momenta gives this whole timelike region. Let \(f,g\) be the two surface preparation weights. With the normalization in [Proposition N.126](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=325) the only change of variables needed here is

\[
 F(p,\pm q)=f\mp iqg,\qquad
 \frac{|F_+|^2+|F_-|^2}{2q}=\frac{|f|^2}{q}+q|g|^2 .
\]

The half sum and scaled difference recover the inputs. Each branch acquires exactly the same \(e^{-isE}\) in an elapsed surface interval \(s\). For a detector of width \(\sigma\), form the wave \(u\) by integrating \(F e^{-\sigma E+ik\cdot r-isE}\) against \(d^3 k/(4\pi E)\). At the plane \(u\) and its normal derivative are the two transition readings. The scalar translated through \(z\) uses the even filter \(\cos(qz)\) and the signed filter \(\sin(qz)/q\). The clock advance comes from the surface. The later apparatus never sets a depth.

This also gives a ruler independent of any launch list. At equal marks two scalar filters of combined width \(w\) have overlap \(1/(w^2+d^2)\). Subtracting the reciprocal at coincidence from the reciprocal overlap gives squared distance \(d^2\). The resulting Gram matrix for three independent increments has rank three. This ruler has its own calibration. [A moving-frame comparison](plane_frame.md) recovers the clock offset and boost with access to rest-frame filters. The match to the [slow triplet material arms](arm_lengths.md) and to a physical light return on the same events is open.

## Which five readings predict the later observations

Write \(X\) for the launch position on the plane, \(\beta\) for planar bias and \(\gamma\) for signed gain. Use the two analytic multipliers \(\cosh(\gamma q)\) and \(i\sinh(\gamma q)/q\) on a common planar exponential with width \(\alpha-\sigma\). Only \(q^2\) enters either power series. At each group independently do the following.

1. Send a calm pulse at combined width one. The zero-lag ratio to a displaced test minus one gives squared distance. The imaginary part of the positive-real-part square root of the ratio to a delayed coincident test gives local elapsed time. The fourth-power pilot sets its gain. Three receivers define planar axes. Check the surplus links among all eight stations.
2. Use four receivers off a common circle. Fit \(1/u=a+\ell\cdot x+c|x|^2\) to the measured square transitions. Measure the fourth-power transition \(B\) at the first receiver. Allow an unknown launch depth \(Z\). The inferred complex planar centre is \(-\ell/(2c)=X+i\beta\). The normal one is \(B/(2cu^2)=Z+i\gamma\). Subtract their bilinear squares from \(a/c\) and take the root with positive real part to get \(\alpha+is\). The signs retain the age and the direction.
3. Predict velocity \((\beta,\gamma)/\alpha\) and centre \((X,Z)+s(\beta,\gamma)/\alpha\) of the **detector-smoothed** wave. Use three separate shared beacons to compare the charts, and the first common pulse with nonzero normal velocity to align their normal signs. This fixes a relative frame. A common reflection and the two choices of local clock zero have no effect on the reported comparisons.

The [surface calculation](plane_source.py) produces the [input means](plane_source.json) by summing planar derivatives. The [reader](plane_motion.py) uses interval arithmetic. The scales are \(2^{26},2^{40}\) and the allowed component errors on the scaled meters are \(40\cdot10^{-24}\). Three of the four initial fourth-power answers are stored but unused. Changing them leaves the fit unchanged. The [forecast](plane_motion.json) is pinned by digest before the [angular integral](plane_later.py) computes the [reserved means](plane_later.json) from the launch settings. This is a second calculation of the same theory. It tests the inverse and the dynamics without an independent empirical run.

| Comparison on 142 launches | L and R |
| --- | --- |
| Three spare fourth powers, fifth receiver, all five receivers after another 1, 4 and 8 units | All 4,970 complex means per group agree within propagated intervals and final digit rounding |
| Launch depths | Every interval contains zero, with absolute endpoints below \(4\cdot10^{-8}\) |
| Centres and velocities in the common frame | 568 centres, largest disagreement below \(3\cdot10^{-9}\) for position and \(3\cdot10^{-10}\) for velocity |
| Distances between alternative preparations at the four marks | 40,044 comparisons, maximum difference below \(6\cdot10^{-9}\), maximum radius below \(2.5\cdot10^{-6}\) |
| Reverse the normal sign | The fourth power rejects 141 of 142, sparing the zero-bias pulse. Leaving the two frames reflected spoils 140 of the 141 other trajectories. |

[Comparison code](plane_score.py) · [Results](plane_score.json). The five-reading inverse assumes the given family. More general pulses can have the same five readings.

## What localizes

Each of four filtered transition measurements gives one derivative of the detected wave. Integrate \(D=|u_s|^2+|\nabla u|^2\) over a bin with multiplier \(e\sigma/(2\pi^2)\). Plancherel bounds the total by one on unit inputs. This defines a positive operator valued measure with a no-click complement. On detection the positions have density \(D/\int D\). This density has a conserved current bounded in magnitude by the density itself. Identifying it with a microscopic gravitational source would require a new implication.

On the 125 array trials vary the two launch coordinates, the sign and the elapsed wait. Use ages 0, 2 and 4 at normal speed \(4095/4096\), combined width one and \(\sigma=2^{-13}\). At the first comparison mark the conditional mean square radius is below .009279. The smallest centre separation exceeds 1.9995. Even allowing the inferred centre uncertainty, a radius .99 misses less than .0095 of its own conditional detections. The response probability exceeds .6796. These are 125 alternatives with the same spatial detector. The [general construction](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=327) gives arbitrarily large cubical arrays as bandwidth, precision, aperture and preparation times are allowed to change.

The [discrete check](plane_check.py) uses a low band on the infinite triangular lattice with the oscillator measure compensated on each planar leg. At spacing \(\sqrt6\,2^{-76}\) and total planar frequency at most \(2^{20}\), through age twelve the native face rotation changes the scaled comparisons by less than \(10^{-25}\). The sharp cutoff is handled by a norm estimate on the detector probabilities. No finite-lattice second moment bound is needed. Independent quadrature for a tilted pulse reduces both errors by a factor near four at each halving of the step, while reversal of the clock changes each reading by more than .09 in restored units. [Numbers and settings](plane_check.json). The very fine step and Fourier interpolation are supplied. This gives no estimate for a finite Level 202 patch.

## How small can an observation window be

**Compact surface tests.** On the limiting transition space, either group can approximate a fixed finite set of comparisons in any open spacetime window. It needs complex transitions on the translates of one nonzero smooth test per channel supported strictly inside that window. Positive frequency makes an overlap vanishing on an interval vanish for all times by analytic continuation. At fixed frequency the available planar momenta are bounded, so vanishing on the spatial patch implies vanishing everywhere. This proves density. The [proof and detector extension](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=328) use the same positive energy argument as the [Reeh–Schlieder theorem](https://arxiv.org/pdf/1803.04993#page=6). Errors can be amplified by the required coefficients.

**A finite error test.** With supplied frequency smoothing \(e^{-E/2}\), each of two disjoint planar arrays uses four earlier marks at sixteen sites to predict the same scalar reading half a unit from the plane. These are centres of smoothed tests. Their time support is extended. The [rational calculation](plane_window.py) bounds the error for every unit input, with the vacuum kernels calibrated exactly. It uses the squared norm of the difference between the target test vector and the linear combination of available tests, and adds the sum of coefficient magnitudes times the reading error.

| 128 complex readings per group | L | R |
| --- | ---: | ---: |
| Error from the chosen span and coefficients, below | .071312 | .087676 |
| Sum of coefficient magnitudes, below | 7,256 | 9,351 |
| Error including \(10^{-6}\) per complex reading, below | .079 | .098 |

Two unit pulses with opposite signs have identical square readings and target answers differing by more than .287. Both groups separate them. Using only the square forces worst-case error at least .5 on the unit ball, even with perfect data. [Coefficients, error bounds and predictions](plane_window.json). [The compact comparison](seam_window.md) supplies a different estimate from local electric tests of finite duration. Its short example has a restricted pulse family. Achieving these precisions on the measured algebra of a named owner remains open.

## How this bears on holography

An effective surface CFT supplies two observable channels, their relative strength and their time evolution. Together they determine a volume of spatial tests. The comparison with [bulk reconstruction in AdS](https://arxiv.org/abs/hep-th/0606141) is the explicit reconstruction of selected readings. The calculation uses a flat patch. It does not identify the observer's screen with a conformal boundary or establish a full duality.

A catalogue claim needs a source in the same calibrated channels on the actual launch. The finite [Maxwell waiting test](light_wait.md) shows why a fit at one stop is insufficient. For a metric claim compare independent clocks, material and [timed replies](beam_gate.md) on the same source, retain [distant comparisons](order_metric.md) when testing a fitted geometry and derive which geometric changes the measured source forces. [Research map and replay](RECONSTRUCTION.md)
