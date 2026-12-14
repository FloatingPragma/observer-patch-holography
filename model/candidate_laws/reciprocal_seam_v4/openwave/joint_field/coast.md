# What returns to the same seam after the exchange stops?

**The field at 84–87 returns toward the source reading while the charges stay held.** At count 50 the local excess second moment is almost three times its count-30 value. The branch that would attach energy to a defect must distinguish this free propagation on the same chart from a field sustained by matter.

[Level 3 preparation](SPHERE.md) · [Compute the release and coast](coast.py) · [All 51 stops](coast.json) · [Check in face coordinates](test_coast.py)

## Held from the fourth count

Use the same [six simulated launches](SPHERE.md#what-observers-compare) of the experimental joint operation on observer 0's complete Level 3 registered chart. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Keep four visits of the contact and then disable exchange for 46 matched field counts. Freeze each stock in its own alternative without observing whether it returned. The lower on the sharp launch has returned with probability .981665 at count 4. Keep the other outcomes and their field correlations. Turning the gate off is a change to the apparatus. No claim about energy cost of switching is made.

The sharp launch starts with the lower at 84. Compare the same launch held from count zero (`sharp_held`) and the earlier parked equal mixture with its initial write. The sharp blank has zero transverse excess throughout. A fraction of this excess is undefined. Every result is a predicted comparison on prepared copies. The archive itself has no such release.

Use q in the face-amplitude normalization of [the source](sphere_field.py) with action unit one. On seam 123 read X = q₄₀ − q₄₁, the signed transverse electric component after removing the static part determined by charge on the chart. This requires a calibrated transverse projection or a face comparison. A total electric link reading alone includes the static part. Use fresh copies for the different stops. The excess is ⟨X²⟩ minus the same c5 vacuum variance.

| Matched count | Sharp mean | Sharp excess | Parked mixture excess |
|---:|---:|---:|---:|
| 4 | −.233251 | .064699 | .008022 |
| 5 | −.008868 | .024573 | .000545 |
| 12 | .080836 | .014634 | .004050 |
| 30 | −.006427 | .002407 | .000243 |
| 40 | −.047956 | .003712 | .001220 |
| 50 | .084130 | .007070 | .001996 |
| Independent phase average | 0 | .001114 | .000230 |

The sharp mean change from 4 to 5 already excludes stationarity of this reading. Even .01 absolute error per mean resolves it. The rebound from 30 to 50 is an exploratory comparison selected after inspecting the series. Absolute error below .002 per second moment would separate those stops. The local excess is one measured quadrature, with no conversion to enclosed energy. The complete transverse energy above vacuum stays at .166280 for the sharp launch and .040211 for the parked mixture after count 4. No further matter input is needed for the return. A persistent component within a changing signal remains possible.

## Exact propagation once the contact is off

In the noncentral eigenmodes V of A⁻¹ᐟ² CᵀC A⁻¹ᐟ² let k be the eigenvalues, h = 1/3, ν² = k(1−h²k/4) and θ = 2 asin(h√k/2). For each additional integer delay n apply to every column of the count-4 coordinate map

    x′ = cos(nθ) x + sin(nθ) p/ν
    p′ = cos(nθ) p − ν sin(nθ) x.

This includes the column carrying the actual tip indicator. The linear update transports first and second moments exactly even on a non-Gaussian input. The [four-contact numerical limitations](sphere_error.md) still apply. Direct iteration in raw coordinates gives the same readings. The export uses face q = A⁻¹ᐟ² Vx and centred flux A¹ᐟ² Vp. It retains the initial vacuum and the covariance changes.

As a control, randomize each mode phase independently at fixed modal energy eⱼ above vacuum. Its two excess second moments in x,p are eⱼ/νⱼ² and eⱼ. The mean and all cross-mode terms vanish. Thus the excess on the seam is the sum of eⱼ times the square of (C A⁻¹ᐟ² V)₁₂₃,ⱼ/νⱼ. This is also the infinite discrete average if the angles are distinct and strictly between zero and π. Products of oscillations then have only nonzero frequencies modulo 2π except the diagonal difference terms. The computed minimum angle gap is .000074755. The finite observation window need not approximate that average.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.joint_field
.venv/bin/python -B -m "$p.coast"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$p.test_coast" -o consider_namespace_packages=true
~~~

Add `--export faces50.npz` with a fresh path to keep the complete data. For count t and launch j use `mu[t,j]` in q then centred flux order. The symmetric covariance is `vac + F[t] @ delta[t,j] @ F[t].T`. The file retains face and seam order, areas, incidence and total transverse `H_eff` above vacuum. Use `--mounted` to check the original release.
