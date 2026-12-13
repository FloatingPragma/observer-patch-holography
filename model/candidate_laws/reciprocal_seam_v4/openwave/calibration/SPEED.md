# How fast does the compact triple travel?

**The incident mode predicts .632456 sites per sweep. The raw observers report .633658.** At 50 sweeps the finite packet also gives a prediction that speed alone cannot supply. The probability of finding fewer than ten vacancies in both gaps must reach at least .983708 under the calibration below. The [direct calculation](release.json) gives .994183. Whole swaps give almost the same centre of travel but only .278138 on that compactness test.

[Finite input](TRIO.md) · [Priority conversion](INVARIANT.md) · [Prediction](speed.json) · [Calculation](speed.py) · [Independent checks](test_speed.py)

## The comparison

The same 457 holders, starting at 1557807087, stop on matched continuing records 0 or 350, waits included. A sweep takes seven records. Average the three occupied path indices and compare this centre across fresh launches. Separately count all replies with both gaps below ten vacancies. These are direct address readings, with no terminal conversion of the replies. The preparations use the same inverse prefix as the original [release](RELEASE.md).

For the [three-upper travelling mode](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) at t = (1+√10)/2 the slope of the phase gives 2/√10 sites per alternating sweep. The [priority identity](INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts) maps a complete registered sweep to one alternating sweep. The slope is a carrier prediction. Finite bandwidth, discarded tails, rounding and the preparation prefix can affect the actual displacement. To include these effects, take the nearest even translation to 50 × 2/√10, namely 32 sites. Shift the original rounded packet by 32 **before** applying the inverse prefix. This comparison preparation undergoes zero release sweeps.

| Registered path measurement | Shifted comparison | Direct v4 at 350 | Free control | Whole swaps |
|---|---:|---:|---:|---:|
| Mean centre in sites | 234.82773 | 234.44859 | 227.76150 | 234.10823 |
| Both gaps below ten | .995012 | .994183 | .000837 | .278138 |

The starting centre is 202.76571. The two controls share that actual prepared input. The figures are calculated on the finite guide. The proof below uses neither the outgoing measurements nor a fit to them. This is a retrospective check on an existing record.

## A finite error bound without evolving the flight

Use the cell of the leftmost upper, its parity and the two gaps. Take a discrete Fourier transform on 256 cells of that **common translation coordinate only**. Both gaps retain their unbounded ranges. This periodization is exact for the norm of the difference at issue. At launch the first upper lies between 104 and 303. After 100 alternating layers it lies between 4 and 403. The shifted input lies between 136 and 335. No two occupied terms with the same relative coordinates in that union differ by 512 sites. The alternating infinite path evolution agrees with the finite path for this preparation through this stop by the [guards](TRIO.md#finite-horizon-and-control).

For δ = 2πj/256 and K = −π+δ put

    c = 3 tan(δ/2),    t = (1+√(10+c²)−c)/2,    H = −3/2+it.
    λ = H(H+3−i) / [(H+3)(H−i)].

Substitution gives the two-site multiplier exp(iK) and the sweep multiplier λ of the [exact normalized relative mode](../../research/strings/README.md#finite-relative-norm). Retain this one direction at each of j = −16,…,16. The 33 projections are orthogonal. For each j the squared projection wⱼ is the normalized squared Fourier coefficient of the rounded sine taper at δ times the squared overlap of the normalized rounded relative input with that mode. The factor (−1)ᵏ of cell k accounts for the shift by π. The finite relative input has only 1,152 terms and the mode uses its full infinite norm.

A translation by 32 multiplies each retained direction by exp(−16iδ). Choose the common reference phase λ₀⁵⁰. The interval calculation with the integer source gives

    W = Σ wⱼ > .9992,
    B = Σ wⱼ |λⱼ⁵⁰ − λ₀⁵⁰ exp(−16iδⱼ)|² < .00004.

The complement is invariant under both unitaries. Its difference has norm at most twice the input norm there, without any assumption on its dispersion. Thus the squared norm of the entire difference is at most B + 4(1−W) < .057². The inverse prefix preserves this bound. No spectral completeness beyond those 33 projections is needed. The interval check uses the exact cell grid with outward arithmetic. The independent test checks the weights by an FFT and the original mode formula.

## Two observable bounds

Call the shifted comparison centre mean m and its standard deviation σ. The inverse prefix takes only 17 layers. Its calculation keeps every reachable gap, since an initial gap below 24 grows by at most two per layer. Use calibration tolerances of .001 site for m and σ and .000001 for the close probability p. These tolerances are assumptions on the short numerical comparison. A check at zero shift reproduces the independent raw input measurements.

Write the actual output as the comparison plus a difference of norm at most d = .057 after the common phase adjustment. Expand the mean of the centred position X−m. Cauchy bounds the cross term by 2σd. The quadratic term is at most max(m,456−m)d². The recorded comparison has σ = 36.51863 sites. Allowing the stated tolerances gives **234.82773 ± 4.928 sites**. This interval excludes the free control. Whole swaps pass this centre test.

Project instead onto replies with a gap of at least ten. The norm there is at most √(1−p)+d by the triangle inequality. With the lower calibration for p the predicted close fraction is at least **.983708**. Both controls fail this test. The result is specific to this prepared triple and horizon. It gives no proper-time calibration, species assignment or absolute mass.

## All complete sweeps

**At every one of the 51 stops, from local count 0 to 350 in steps of seven, the same narrow gap probability is at least .983172**, conditional on the .000001 absolute calibration of each shifted input. The direct solver samples seven of these stops. No claim is made on intermediate parts of a sweep.

For sweep m choose h = round(m/√10) and shift the rounded source by 2h before applying D†. There are only 17 different comparison preparations. For a shift of h cells the carrier sign (−1)ʰ is common and can be removed. The same 256-cell grid contains the whole support for every earlier stop. In the preceding interval sum replace 50 by m and 16 in the translation exponent by h. This gives a norm bound dₘ at each stop. If pₕ is the comparison probability, the squared norm of the failure projection is at most

    [√(1−pₕ+.000001) + dₘ]².

The lowest rounded-down guarantee occurs at count 77, where the shift is six sites, pₕ = .994808666 and dₘ ≤ .057659. No outcomes of the long release are used in this calculation. The [51 bounds](window.json) and [interval calculation](window.py) have an [independent Fourier check](test_window.py). This is a bound for each stopping experiment on fresh preparations. Simultaneous monitoring of the positions would change the interference.

## Replay

Level 202 wiring from `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit `--mounted` to use deposited inputs.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.speed --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_speed.py
