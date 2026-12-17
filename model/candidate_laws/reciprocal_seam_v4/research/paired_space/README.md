# Three spatial directions in a comparison of two signals

**Two observers can agree on what the centre of a pair of signals does and still disagree about where the signals went.** The signed difference resolves a third direction. Under a specified matching of clock and phase records the earliest possible joint report and the summed frequency give the same three-dimensional geometry.

[Spacetime paper, Appendix M](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=109) · [Finite identities in Lean](PairedSpace.lean) · [Could selection favour this rule?](SELECTION.md) · [Same-source gravity test](GUIDE.md)

| Question | Evidence | Scope |
| --- | --- | --- |
| 2a · Do three combinations predict a new frequency? | [Four stations](pulses.json), [decoder](readings.py), [results](readings.json) | Prepared free pulses on registered wiring. The two new copies have the same local stencil. |
| 2b · Do measured times give the same ranges and velocities? | [Timing calculation](timing.py), [records](timing.json) | Exact consequence of two calibrated planar signal cones. The timing example uses synthetic controls. |
| 2b · Do the gravity observers have those three directions? | [Six-holder experiment](GUIDE.md) | All thirty directed returns fit one guide. No transverse boundary for either triple follows. |

The [original journal comparison](EXTERIOR.md) tests an independent prediction on all 5,107 receivers outside the six holders in their component. They resolve the control branches, while 481 and 480 have identical arrival versions and suppliers at every outside receiver.

A [separate experiment with one moving colour](../carrier_motion/README.md) resolves three directions in the carrier's slow band. The correspondence of that material measurement to the two-signal distance here needs a joint experiment.

On the [Level 202 patch](../carrier_motion/ALIGNED.md) matching two material transfers by their individual ranges gives the equal-weight distance below with the transverse readings sorted. It supplies a comparison of material positions and changes per write. The relation to the signal phases and the earliest transmission time remains open.

## 2a · How the stations measure the third direction

In the [parent face step](../../../reciprocal_seam/SPEC.md) held fixed in this follow-up, one calibrated local write corresponds to one step of size 1/3. Each observer counts its own writes after the launch. The measurements use fresh preparations and compare corresponding labels afterwards. The modular calibration of [Proposition 20.1](../../../../../paper/executable_observer_construction.pdf#page=59) uses a specified reference. The four local traces alone do not recover this reference or a clock rate between remote stations.

* Observer 416 reads face 161 and compares two adjacent phases with 336. Observer 1826 reads face 631 with 1824 and 1825. These are the two pilots.
* Observer 2581 with 2580 reads face 896 and its two phase references. Observer 3152 reads face 1101 and both references. These are new copies on disjoint neighbourhoods. The source checks that the two teams received identical spatial settings and stores one copy of the common phases.
* Six unit launches per station give six central gains of 1/9 after two steps. With cyclic directions D = (1,0), (0,1), (−1,1) and their negatives, the quadratic propagation matrix on phase increments is Dᵀ diag(gains) D/2. Its inverse fixes the two surface axes up to a rotation and reflection. Fix the first length to one, giving speed 1/√6 per write. Axis identification between the two arms is supplied.
* The paired cosine and sine reports at two neighbouring faces give two phase increments. Resolve these on the calibrated axes to get p and k. The central cosine readings on three successive writes give the principal frequency E in those units by cos(θ) = (B₀+B₂)/(2B₁), E = θ√6. The pilots use writes 0,1,2. The check uses writes 1,2,3.

The source scans each pilot to set q = E+p. The matched trials use equal q on both arms. Changing the second q to 0.6 times the first tests the restriction. The check team uses the same launch settings. Pilot tuning therefore carries information about the answer. The test predicts a shifted triple on a different neighbourhood given those settings. It does not test spontaneous synchronization.

For each scale fit a general homogeneous quadratic form to the squared sum of the pilot frequencies on 25 settings. Use all four spatial readings and all ten coefficients. In the equal-weight limit the unique form is

    (p_A+p_B)² + (k_A+k_B)² + (k_A−k_B)².

Its eigenvalues are 0,2,2,2. The data leave a small **negative** fourth eigenvalue. The finite matrix alone cannot define an exact Euclidean metric. The table gives that value and the worst relative errors on eight new settings at each scale.

| q | Small eigenvalue | Fitted form | Three components | Drop the difference | Separate surfaces |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .40 | −.006077 | .001074 | .002859 | .77786 | .002626 |
| .20 | −.001487 | .000269 | .000713 | .77983 | .000654 |
| .10 | −.000370 | .000067 | .000178 | .78032 | .000163 |
| .05 | −.000092 | .000017 | .000045 | .78045 | .000041 |

At q = .05 a mismatch raises the worst equal-weight error to .09514. The inferred frequency is an effective long-wave prediction from short traces. The [independent test](test_readings.py) checks the four values directly with the six-neighbour symbol. These are calculated expectations, rounded to 14 decimal places. The pilot residual is below 2 × 10⁻¹², and the code checks the expected recurrence within 2 × 10⁻¹⁴. A laboratory comparison would need an error on each phase and amplitude. In particular the inverse cosine amplifies error at small θ. Comparing the two successful predictors would need much higher precision than rejecting the dropped difference.

## 2b · Which events have these distances?

In the regular planar limit compare receipts with the same s = t+x on both arms, after matching launches and axes. Keep the measured fraction a = q_A/(q_A+q_B) fixed, b = 1−a. The sum of phases on an open band resolves the two transverse readings, s and the weighted mean w of the two t−x readings. The teams can alter the split of w without shifting any of those phases. If they can use both planar signal cones and freely vary the split, the minimum increments of t−x for a positive increment h of s are (Δy_A)²/h and (Δy_B)²/h. Check whether both fit within the recorded mean. For zero h both transverse changes must vanish.

In T = (s+w)/2 and X = (s−w)/2 the earliest possible ΔT equals

    d = √[(ΔX)² + (ΔY)² + (ΔZ)²]
    Y = a y_A + b y_B
    Z = √(ab) (y_A − y_B).

At equal weights, moving both signals one transverse unit moves the centre by one. Moving them one unit in opposite directions leaves the centre fixed and costs one unit of signal time. Acquiring the two reports at a particular third station can take longer. The paired order counts feasible transmissions between equivalent reports. The causal order of the [original journals](../../openwave/slice202/ranges_space.md) has a different definition.

**Two independent frames.** The ideal control starts from longitudinal and transverse settings on the two surfaces. It brackets each feasible delay on a grid of 1/4096 using the two inequalities, with no spatial norm in the generator. The resolution is supplied. Teams use beacons 0,1,2,3 and 4,1,3,2 respectively. Match a labelled launch and the time unit. At effective times −1 and 2, range to the packet using four beacons per team. Withhold all data at time 5, the earlier packet ranges to beacon 5 and the direct displacements between sightings.

Assume stationary beacons, reciprocal propagation, a flat joint chart and free straight motion. Two synthetic planar rays have transverse slopes 0 and 1 per unit s. For the forecast use only the first two sets of ranges. The determinant lower bounds for the two range Gram matrices exceed 4094 and 9206 respectively. This excludes every planar Euclidean realization within the bins. Squared speed lies in [.998735,1.001197] and [.997469,1.002514]. The forecasts for the squared distance to beacon 5 at the third sighting are [9.981913,10.020789] and [9.960140,10.041437]. The withheld comparison gives [9.998935,10.000480]. Both also predict a positive projection of the final line of sight on the last displacement. The interval calculation encloses all consistent three-dimensional fits with the stated calibration.

For a representative comparison, align the two independently reconstructed frames at one address and use the other three common displacements to fix the orthogonal map. The two estimated velocities differ by less than .00006 and the sighting positions by less than .00023. These are residuals of midpoint fits. The interval bounds give the uncertainty of the underlying predictions. The comparison permits reflection.

**Identification with a physical particle.** The paper derives the centroid and velocity of a joint packet, including a timelike case with an extra resolved frequency. An independent material test would have to tag the same release in the two reports and at local detectors. With the timing geometry fixed, withhold a later range and bearing and test a displaced launch against one with the same centre and a different relative displacement. An ordinary colour on [the six-holder path](GUIDE.md) has no such identification. Independent surface signals still explain this phase experiment.

## Registration and replay

Use release `20261203-electric-seams-v1`, Level 4, seed 2026120113. The mounted manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` and the archive SHA-256 is `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The archive supplies the registration. Every pulse and echo is a separate preparation. The [v4 release](../../SPEC.md) governs the colour experiment. The phase experiment uses the inherited free field with matter held. There is no joint evolution of the two experiments.

From the repository root with the Collider beside it, use the following commands. Omit `--mounted` to check only the deposited archive. The main tests run from the deposited readings without the Collider.

```sh
base=model.candidate_laws.reciprocal_seam_v4.research.paired_space
python -m "$base.verify" ../large-defect-collider/science/paired_space --mounted
python ../large-defect-collider/science/paired_space/run.py --verify
python -m "$base.readings"
python -m "$base.timing"
python -m "$base.selection"
python -m "$base.exterior"
python -m "$base.echo"
python -m "$base.reverse"
python -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/paired_space
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/research/paired_space/PairedSpace.lean)
```

