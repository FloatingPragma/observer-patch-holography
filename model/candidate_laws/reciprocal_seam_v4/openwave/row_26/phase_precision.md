# How accurately could one shell be surveyed?

**At each of two specified shells, three angular phase differences determine a unique nearby radius, relative clock rate and common frequency shift.** The radius error is at most .00090 in the chosen length units for the tolerances below. This is a local conditioning test of the [phase survey](phase_volume.md).

[Interval calculation](test_phase_precision.py) · [Two-band ambiguity and held comparisons](test_phase_finite.py) · [Independent synthetic volume check](test_phase_volume.py)

## 2a · Required readout

Take four rim pitches π times (1/8, 1/4, 1/2, 2/3) and frequencies ω=acos((1+cos k)/2). Compare consecutive pitches on the same angular path. For x=(r,a,s), let a be rim lapse divided by local lapse, s a common shift in frequency units, and r the area radius. The predicted phase differences per radian are

    F(x,ω) = r Δψ(aω+s),    ψ(t) = acos(2cos t−1),    0<t<π/2.

Here Δ takes consecutive differences. The nominal angular readings in the table are rounded for display. The bounds use the formula directly.

| Nominal (r,a,s) | First | Second | Third |
|---|---:|---:|---:|
| (1, 1, 0) | .39269908 | .78539816 | .52359878 |
| (.8, .96, .02) | .30169033 | .60044115 | .39186854 |

Allow absolute errors **3.1×10⁻⁶ λ** per frequency and **10⁻⁶ λ** per angular difference, including calibration and rounding, with 0≤λ≤1. Correlated errors are allowed. These are requirements on the survey. The common dispersion, phase branch, direction calibration and matched local units are supplied.

## 2b · Local inverse and error

Write x₀ for either nominal triple, h for the perturbed angular readings and w for the perturbed frequencies. The [test](test_phase_precision.py) gives a fixed rational matrix M for each arm. Use the map

    P(x) = x − M(F(x,w)−h).

On the cube of radius .002 about x₀ in maximum norm, every local frequency stays inside the branch. With d=ψ′=√(1+1/cos t) and e=ψ″=sin t/(2d cos² t), the Jacobian columns are Δ(ψ, rwd, rd). The five nonzero upper-triangle Hessian entries in order ra, rs, aa, as, ss are Δ(wd, d, rw²e, rwe, re).

The calculation uses 36-decimal interval arithmetic. For each row i it bounds the displacement at the centre by λEᵢ, using the row sums of absolute entries of M and M∂F/∂w weighted by the two tolerances. It bounds the Lipschitz constant Lᵢ by the absolute row sum of I−M∂F/∂x at x₀ plus .002 times the sum of absolute entries of the corresponding preconditioned Hessian over the whole cube. Include both copies of each mixed derivative. Across both arms max Eᵢ<.001164 and max Lᵢ<.16. The rowwise calculation gives the stronger bounds

    Eᵢ + .00135 Lᵢ < (.00090, .00108, .00135)ᵢ.

Thus P maps the smaller cube of radius .00135 λ into itself and contracts on the larger cube. Its Jacobian bound implies M is invertible. There is exactly one solution in the larger cube, with absolute errors at most **λ times (.00090,.00108,.00135)**. The result certifies the nearby root, independently of how a numerical solver locates it. An unrestricted phase lift or a remote root is outside the test.

The resulting relative errors in area and reciprocal clock ratio 1/a are below .00226 λ and .00113 λ. For a positive first-band radial phase increment dz at that shell, the volume weight is 4π dz r³/h₁. If dz also has relative error at most 10⁻⁶ λ, the relative weight error is below .00339 λ. Indeed h₁>.30 at either centre. Bound the change by expanding (1+10⁻⁶ λ)(1+.00090 λ/r₀)³/(1−10⁻⁶ λ/.30)−1 in absolute powers. This argument concerns the two tested local settings. Other shells, the small-radius limit, radial quadrature, finite differences between preparations and identification of the proper region need their own budgets.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase_precision"
~~~
