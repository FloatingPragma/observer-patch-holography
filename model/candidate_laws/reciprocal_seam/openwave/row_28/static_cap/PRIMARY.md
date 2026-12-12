# Reconstruct the flat comparison before reading the predicted ratio

The published [clock table](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum) and its approximate agreement with the conformal prediction were known before this audit. This is an independent construction of the numerator, blind to the table during acquisition. It is retrospective.

Keep every Level 3 centre and share in the existing clock experiment. Use ordinary enrollment on seed 2026120113 and all offers on the same wiring. Repeat on the separate conformal scalar control on its two-dimensional round mesh of the same refinement. Use the existing LDC flux dipole and the same unresolved-share threshold. Report unresolved trials. Hold all angular-profile choices fixed. Do not run a large sphere or select a centre from its answer.

The cap observer records the relative entropy S of a calibrated flux displacement and the corresponding face energies. Construct a flat disk from the *counted* patch area alone. Use equal-area radial ordering of the measured face directions, placing equal-angle layers at their common area midpoint. With R the disk radius, each element at distance r gets flat weight (R²−r²)/(2Rc), using the chart optical speed. Compute q = 2π times the weighted energy divided by S. Check the size of the effect with the independent regular lattice speed. Also reconstruct the LDC angular weighting by mapping polar angle to flat radius with the equal-area map. Compare that second result to the archived sky ratios **after** computing all readings. Keep the angular and counted-area comparisons separate.

Compare the two reconstructed q values with unity and report (1−q²)/s against the measured area share s. Test whether the same apparent relation occurs in the separate two-dimensional conformal field. The cap preparation, modular observer and optical standard are assumptions. No clock lapse, vacuum scale or third spatial direction is an input to the disk calculation.

## What the two references measure

Write Q for the reconstructed ratio and reserve q for the stationary clock interpretation in the [area argument](README.md). With face area a and neutral dipole flux d, the displacement energy is d²/(2a). The disk numerator uses the sum of these energies times the flat weights. The denominator comes from the Gaussian cap reduction conditioned on total flux. The overall speed is the chart's optical calibration from the three lowest modes and total area. The regular lattice speed is an alternative calibration from a different geometry. Neither is a recorded shell clock. The auxiliary `temperature` entries use the inverse modular quadratic form for the mean-subtracted taper against the same counted disk weights, with the reader's unresolved-mode bracket. They play no part in the acceptance rule.

The angular reconstruction reproduces all 23 accepted `q_sky` values at the ten significant digits printed in the [receipt](receipt.json). For a round sphere of radius L and cap angle α the equal-area map is r = 2L sin(θ/2), R = 2L sin(α/2). Therefore

    (R²−r²)/(2Rc) = cos(α/2) · (L/c)(cos θ−cos α)/sin α.

The second factor is the two-dimensional conformal cap weight. An exact response to it gives Q = cos(α/2) = √(1−s) for continuous round share s. The separate conformal mesh realizes this alternative approximately. The counted comparison does not use α in its flat weight. Its response depends on the measured relative entropy. It distinguishes the area profile from unity in these numerical comparisons, but cannot distinguish the conformal explanation from the proposed shell reading.

## Two checks added after acquisition

* Remove a common clock gain. For Q² = g²(1−βs), each pair at one centre gives β = (Q₁²−Q₂²)/(s₂Q₁²−s₁Q₂²). For the registered nominal 0.2 to 0.3 pair the pentagon gives 0.494741 and generic_1 gives 0.524359. The calculation uses measured shares. The twelve fully enrolled pairs span 0.381742–1.118064 and the twelve conformal pairs 0.937157–1.026828. Switching speeds leaves every pair result unchanged. A common gain alone cannot turn the registered profile into the exact unit-slope law. These pairs share observations.
* Check the unresolved tail. The LDC acceptance rule uses an estimated unresolved share below 0.001. The [reader](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/caps.py#L19-L26) explains that this estimate can undercount. A displacement along an exactly pure mode can have infinite relative entropy. Three nominally accepted half-share probes contain such modes, the full pentagon and both conformal centres. Excluding all caps with flagged pure modes leaves the same extrema of (1−Q²)/s in every bank. In registered, full and conformal order the surviving counts are 5, 9 and 6. RMS differences from √(1−s) are 0.03363, 0.01244 and 0.00520, compared with 0.15823, 0.16680 and 0.17477 from unity. Neither screen supplies an error bound for a physical clock.

## Reproduction

The mounted Level 3 observation manifest for `20261203-electric-seams-v1` has SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Its NPZ and the repository copy agreed byte for byte. The receipt records the archive and Collider source digests. With the Collider checkout beside RER, run from this directory using Python 3.13.7, NumPy 2.3.5 and SciPy 1.16.3 or compatible versions.

~~~sh
python3 -B replay.py
python3 -B -m unittest -v test_replay
~~~

To recheck the original mount, append `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level3"` to the first command. The replay checks accepted readings to relative tolerance 10⁻⁵ and absolute tolerance 10⁻⁸. Unresolved displacement ratios are archived only for diagnosis. The tests block access to the comparison table and two LDC time-weight routines during acquisition, then check the controls and a deliberately changed meter.
