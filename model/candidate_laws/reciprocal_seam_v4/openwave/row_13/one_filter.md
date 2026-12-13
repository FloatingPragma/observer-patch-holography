# One extra preparation pass suffices for the twenty-sweep comparison

After a single successful sweep comparison on [the six-input release A](protected_split.md#how-the-input-is-made), the twelve holders record a mean visit cost below **2.768 radians per sweep** for each of twenty free sweeps. With one connection removed and each side carrying a neutral colour determinant, the calibrated minimum exceeds **2.84** over all five allowed divisions. The [two successive minus readings](double_port.md) give a separate conserved test on the joined guide. One extra pass suffices for that test too.

[Calculation](one_filter.py) · [Worst banks](one_filter.json) · [Independent check](test_one_filter.py)

## Count preparation attempts separately

Use the twelve holders from 1557806156 to 1557806862 in the receipt. Their order and priorities come from Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The following are simulated experiments on that path. Keep the signed ten, both vacancies, uniform neutral sector K = 1, electric writes, parked faces and zero exterior of A. A already includes four coherent delays and a supplied choice of modes.

Compare one full sweep U to the matched bypass in equal arms. Erase the arm label. Supply the same phase as in the [three-pass experiment](filtered_split.md) and accept the plus port. Write

    Y = (I + exp(1.82 i) U) A / 2,     A₁ = Y (Y†Y)⁻¹ᐟ².

The uncorrected pass rate on A lies between .97157 and .98955 in the simulation. The 36 binary probes certify a lower bound of .971 under the error allowance below. Keeping a record of the arm gives exactly .5 before correction. Reversing the relative sign gives less than .029.

For arbitrary private input coefficients, apply the calibrated contraction √.971 (Y†Y)⁻¹ᐟ² before A. Success of the two operations together has probability .971 and gives A₁. Including the earlier .688 preparation stage, the uniform yield is **.668048** per initial attempt. This assumes coherent control of the complex preparation amplitudes. Every rate below counts all releases of A₁.

## What holders compare after release

Each holder counts continuing records including waits, starting at release. Use fresh copies at every stop with no intervening measurements. Follow the [same instruments and disconnected calibrations](protected_split.md#calibration-independent-of-the-low-preparation). For the static cost, sample all four settings on copies at the specified count. For the visit cost, use each setting immediately before its scheduled visit at counts 4m through 4m+3. Each sum prices squared electric cuts in thirds divided by 108 and odd exchange probabilities multiplied by π/2. The binary cost instrument divides the sum by 32. The independent visit floor uses this same clock origin.

| Comparison on every input | Bound |
|---|---:|
| Static cost at counts 0…80 | < 2.600 |
| Cost at visits for sweeps starting at 0, 4, …, 76 | < 2.768 |
| All three signs even on positive ranks 12, 34 and 56 | > .791 |
| Even with all three pairs adjacent | > .0807 |
| Even and return to A₁ | > .301 |
| Even with three adjacent pairs and return | > .005 |
| Both colour determinants at any positions | < .0027 |
| Even with all positives inside nine consecutive holders | > .007 |

The sign and return comparisons cover counts 0…80. Keep only the joint sign flag before asking for return on the same copy. With the [calibrated inverse for a known stop](protected_split.md#what-survives-release), .301 is also a uniform achievable success probability for recovering the private input after the even answer. At count 77 the least joint rate is about .30129, so the .313 guarantee for A fails. The visit cost can reach 2.76418 at counts 12…15, above the three-pass bound of 2.752.

Replay checks every stop by [integer leading minors](protected_split.py) on 36 probes per effect. The receipt retains the limiting banks. Assume at most 10⁻⁶ absolute error per binary frequency including propagation, calibration and rounding. This costs less than 16 × 10⁻⁶ in operator norm. The [test](test_one_filter.py) also reconstructs the limiting sweep directly from the cuts and signed swaps. These tolerances are experimental requirements.

**Scope.** In the family of repeated identical plus passes on A, zero extra passes already give a low mean for twenty sweeps. Zero fails the [two-minus split exclusion](double_port.md), which one extra pass achieves. Its small outside weight excludes complete determinant separation at any specified count. The mean cost can vary and allows a higher-cost tail. Neither test establishes permanent spatial binding or a conserved rest-energy deficit. The original sharp N and P preparations have squared overlap below 1.3 × 10⁻⁹ with this distributed release space. The three signs label collective rank pairs and leave the constituent identities open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.one_filter"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_one_filter"
~~~
