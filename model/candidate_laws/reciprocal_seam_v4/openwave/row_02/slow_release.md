# Can slow motion give a rest-energy estimate?

**It gives a local approximation to the change in energy with movement.** On two electrical preparations of the same charge the corresponding rest parameters are .06419 and .19030 radians per six-count sweep. They are incompatible with identifying a single electron rest energy on the declared record clock. The [stationary transition](stationary_cost.md) and [energy above the lowest accessible line](launch_floor.md) answer different, measurable questions.

[Calculation](slow_release.py) · [Terminal rates and bounds](slow_release.json) · [Tests](test_slow_release.py) · [Clock conversion](planck.py) · [Unit checks](planck_test.py)

## Use two returns and predict a current

Repeat the [staggered preparation](STAGGERED.md) on Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. At holder 40 use only two sharp returns at counts 6 and 12 for each setting. The wiring and priorities come from the archive. Releases, fields and detectors are supplied in simulations. Infer the crossing probability p, nearest half-gap δ and kinetic inertia m = sin δ/p as in the [return inversion](STAGGERED.md#the-physical-test).

The [current identity](two_edges.md) gives the derivative v of sweep angle with respect to phase k per two-site cell. For inverse curvatures m and h at opposite edges,

    1/v² = 1 + m²/[4 sin²(k/2)] + h²/[4 cos²(k/2)]
          = m²/k² + A + B k² + O(k⁴),
    A = 1 + m²/12 + h²/4 = m²/3 + cos δ/p,
    B = m²/240 + h²/16 > 0.

Ask which positive square root gives the same change in angle through order four near k = 0. Write Δω_fit = √(R² + c_fit² k²) − R. Differentiation gives 1/v_fit² = (R/c_fit²)²/k² + 1/c_fit². Thus the unique match **in that class** is

    c_fit² = 1/A,       R = m/A.

The constant subtracted in Δω_fit matters. Replacing the underlying angle by ω plus any constant gives the same fit. This method cannot find that constant. The speed parameter also exceeds the maximum group speed on this guide since v_max⁻² − A = m²/6 + mh/2 > 0. It has no independent identification with light speed.

| Reference f | Fitted speed in cells per sweep | R in radians per sweep | Nearest half-gap |
|---|---:|---:|---:|
| −1 | .7068402–.7068412 | .0641901–.0642005 | .0642784–.0642886 |
| 0 | .7047985–.7047995 | .1903021–.1903062 | .1926240–.1926276 |

On fresh copies of the [43 and 40 preparation](two_edges.md#which-preparation-realizes-v), compare holder 40's occupation before and after the first contact. The apparatus supplies a coherent mode at a programmed k. This measures the model current on one link. It does not track a moving packet. At k = .025 and .05 both currents fall within the uncorrected prediction intervals. At k = .1, the two simulated currents .523074 and .244759 miss the exact square root, but agree within the error bound below. Recording the launch side destroys that agreement at all six slow settings. The existing k = π/2 control misses the square root by more than .12 in each preparation. These checks use the [two-edge](two_edges.md#precision-and-replay) absolute error target 10⁻⁷ per terminal probability.

## Bound the approximation error

For 0 < k ≤ K = .1, use y = k². The cosine series gives

    1 − y/12 ≤ 4 sin²(k/2)/y ≤ 1 − y/12 + y²/360 ≤ 1/(1+y/12).

For the other term use cos²(k/2) ≥ 1−y/4. Consequently

    0 ≤ 1/v² − 1/v_fit² ≤ C k²,
    C = m²/[144(1−K²/12)] + h²/[16(1−K²/4)].

Apply the derivative bound of the inverse square root on this positive interval. This gives 0 ≤ v_fit−v ≤ C k⁵/[2(m²+A k²)^(3/2)]. Integrating gives a difference in kinetic phases of at most C K⁶/(12m³). At adverse return endpoints this is less than 9.86 × 10⁻⁶ and 3.74 × 10⁻⁷ radians respectively. This controls the change with motion only.

## What the clock converts

The [paper](../../../../../paper/screen_microphysics_and_observer_synchronization.tex) declares one Planck time per committed record. The [v4 protocol](../../SPEC.md#which-clock-and-which-order) counts continuing records including waits. [The finite clock result](../../../../../Lean/Thermodynamics/PhysicalCalibrationImport.lean) separates the declared calibration from what the records alone force. This is holder 40's clock. No global tick or duration per transported report is assumed.

Adopting that convention and the quantum phase relation, a phase x over n such records has energy equivalent ħx/(n t_P). Use [CODATA 2022](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf#page=45) t_P = 5.391247(60) × 10⁻⁴⁴ s and the [SI values of h, e and c](https://www.bipm.org/en/measurement-units/). The tables use the nominal time. Its relative standard uncertainty is about 1.1 × 10⁻⁵. Converting an energy equivalent to kg uses the SI speed c in E/c², independent of the fitted guide velocity. In volts an equivalent potential difference would require a specified charge and work transfer.

| f | Conditional energy equivalent of R | Equivalent E/c² |
|---|---:|---:|
| −1 | 1.306 × 10²⁶ eV | 2.329 × 10⁻¹⁰ kg |
| 0 | 3.872 × 10²⁶ eV | 6.903 × 10⁻¹⁰ kg |

A 511 keV rest scale would require about 2.51 × 10⁻²² radians in six Planck times. These R values exceed it by factors of about 2.56 × 10²⁰ and 7.58 × 10²⁰. Calibrating the first to 511 keV would discard the stated time conversion. Neither the small fitting error nor changing the origin of the clock fixes the discrepancy. This excludes that particle identification for these preparations. It says nothing about a differently prepared collective excitation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
python -B -W error -m "$p.slow_release" --mounted
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_slow_release" "$p.planck_test"
~~~
