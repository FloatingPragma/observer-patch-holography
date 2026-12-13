# Does the first echo change when the charge can travel farther?

**Doubling the mobile length moves the first transition from .252680 to .0670375 radians per sweep.** The six-holder echo and the two free returns predict that its amplitude falls from .02047174 to .00565971. A direct twelve-holder comparison gives .00565971. Dividing out the independently measured endpoint weights and visibility gives the same pulse strength on both guides.

[Short-guide ports](charged_onset_echo.json) · [Free returns](mixed_scale.json) · [Twelve-holder ports](held_echo.json) · [Forward replay and held comparison](test_held_echo.py)

## What the holders measure

Use the [one-link experiment](charged_onset_echo.md#one-charge-two-pulse-times) with the same driver and receiver on the first cut, between 14 and 32. Close both along 32 → 70 → 29 → 17 → 14. On fresh copies release the lower uniformly over the first six or all twelve [balanced holders](mixed_scale.md#preparation-and-rulers). All eleven colours and the compensators remain present. The simulated follow-ups use Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

Keep the same coherent arms, field alignment and three-count clocks. Apply a driver of strength zero or t = 9 on count one. On count 3n+1 compare zero against t and read the two quadratures. Use the complex difference of the driven and undriven overlaps before taking moduli. Delays n run from 1 through 32 on six holders and through 128 on twelve. This exploratory transfer uses the existing free-return calibration on both guides and holds out the longer driven comparison.

The [receipt](held_echo.json) lists each strength under `ports`, in delay order. Each row gives two pairs of frequencies, first without the driver and then with it. Within each pair the real port precedes the imaginary port. Divide by 10⁹. The replay checks the calibration digests and repeats both long runs within one rounding unit per frequency. The held comparison reads these stored frequencies.

## Separate the pulse from propagation

Remove the common free phase. Write v for the uniform launch, U for a free sweep and P for the first position. The first count leaves that cut inactive. Relative to any other position, a lower at 14 changes the writing by −4. Including the common circuit phase λ the extra pulse is therefore

    D = λ (I + δ P),   δ = exp(8 i t χ) − 1,   |λ| = 1.

Put γ = |δ|². The undriven overlap has modulus V = |1 + δ/N| = √(1 − γ(N−1)/N²) on N holders. With f(n) = ⟨14|Uⁿ|14⟩ the driven minus undriven overlap is

    λ δ ( |1 + δ f(n)|² − 1 ) / N.

Indeed Uⁿ v = v. Inserting the driver before this flight changes its endpoint amplitude from 1/√N to λ(1 + δ f(n))/√N. Only this probability enters the second overlap after removal of the common term.

Use the calibrated [dispersion](local_onset.md#why-one-endpoint-suffices-here). Only the uniform and first excited lines have difference a equal to the first gap. The free endpoint weights there are 1/N and p. In f(n) the first positive frequency has coefficient p, and in |f(n)|² it has coefficient p/N. The resulting modulus at a in the **complex** overlap difference is exactly

    C = V γ p / N.

The test extracts p from delays 0 to 36 of the separate endpoint returns. It extracts C by resolving all 23 or 83 distinct signed differences, using the corresponding row of the left inverse of exp(−inω). These are scalar frequency calibrations. No mobile eigenvectors enter the inference.

| Mobile holders | First gap | Endpoint weight p | Visibility V | Measured C |
|---:|---:|---:|---:|---:|
| 6 | .25268026 | .29576611 | .96980629 | .02047174 |
| 12 | .06703750 | .16125943 | .98350818 | .00565971 |

From the short row alone γ = 6C/(Vp) = .42822548. Using the long guide's **free** p and predicted V gives the held value. Both recover χ = asin(√γ/2)/(4t) = 1/108 on the supplied branch 0 < 4tχ < π/2. A deliberate extra unit on both long-guide pulses changes C to .00690009 and γ to .52406223. This control checks sensitivity to a change in pulse area. Without known t that change could imitate a coefficient change.

At absolute error 10⁻⁶ per port probability, a complex overlap has error below ε = .00000283. With exact frequencies the inverse row sums are below 1.50 for the weights and short response, and 1.02 for the long response. Allow 1.50ε on p, ε on V and 3ε on the short C. Monotone substitution gives a forecast in (.005657, .005663). Error on the held amplitude is below .000006. These are required precisions with calibrated clocks, phases and pulse alignment.

This comparison varies the length available to a single prepared charge. Its first kinetic transition falls as π²/N². A common phase on every free position cancels. The experiment gives no rest-energy ordering of charged species and no intrinsic running with transferred momentum. The short and long amplitudes differ even with a common local coefficient.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_held_echo"
~~~
