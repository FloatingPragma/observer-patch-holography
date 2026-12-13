# Can the conserved duration be read alongside one endpoint charge?

**No on this guide.** Even after averaging the four-visit price over arbitrarily many complete sweeps, a component survives beyond the [neutral exchange calibration](companion_shift.md). Its root mean square over the full signed sector exceeds .124 radians per sweep. By the [endpoint theorem](../row_13/sweep_cuts.md) the conserved duration is incompatible with the sharp colour question at either end.

[Calculation](residual.py) · [Normalized traces](residual.json) · [Interval and character checks](test_residual.py) · [Stationary comparison](stationary.md)

## Which duration?

Use the [signed ten on twelve holders](../row_13/escape.md#one-launch-and-one-release), from 1557806156 to 1557806862. Include the moving companion, both vacancies, fixed zero exterior, parked faces and all writes. The holders compare four continuing records per sweep including waits. These are simulated follow-ups on Level 202 wiring, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

On independent copies just before each visit compare squared cuts divided by 108 and add π/2 times the odd probabilities on active contacts. Sum the four visit means. For a common multiplier d of the four durations write U(d) for the ordered visit product, U = U(1). The [sum of readings](mass_order.md#can-the-price-of-extending-a-visit-choose-the-branch) measures D = i U† U′(1). This is a derivative identity at the registered visits. The experiment needs no continuously adjustable clock. The first two such sums need not agree.

With Πλ the equal-phase projectors of U define

    D̄ = Σλ Πλ D Πλ
    D₀ = 52/27 + (π/4)(34/3 − K).

The [duration projection](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) D̄ is the limit of averaging the sum over successive sweeps, preserving full degenerate blocks. K is the mean of the six neutral exchanges. The [randomized comparison](companion_shift.md#how-much-of-the-duration-price-does-this-measure) gives D₀ as the normalized trace of D separately at each K value. K commutes with every visit and its generator. The sector traces are therefore unchanged upon passing from D to D̄, so if D̄ were a function of K it would equal D₀.

## One sweep suffices to test that equality

Write τ for trace divided by dimension, either on the full sector or at fixed K. By cyclicity within these invariant spaces,

    Z = τ((D̄ − D₀)U) = i τ(U′(1)) − τ(D₀ U)
    τ((D̄ − D₀)²) ≥ |Z|².

The inequality is Cauchy–Schwarz with τ(U†U) = 1. No estimate of the time to reach the average enters the test. The individual charge layouts below need not be invariant, so cyclicity is used only after summing them.

| K | Dimension | Real Z | Imaginary Z |
|---|---:|---:|---:|
| 0 | 138,600 | .11208163 | .05058397 |
| 1/3 | 207,900 | .09845886 | .08603756 |
| 1 | 69,300 | .03914675 | .13857290 |
| All | 415,800 | .09311443 | .08297559 |

The full squared lower bound exceeds .0155. A conserved mean compatible with either endpoint colour test must be a polynomial in K by the endpoint theorem. Hence D̄ fails that compatibility condition. This permits comparing the duration and endpoint separately on fresh copies. The trace weights the whole sector equally, so it does not prove unequal conserved prices for any particular pair of compact launches or fragments.

## How the trace is evaluated

Group the arrangements by the 13,860 orders of six +1, two −3 and four zero charge reports in thirds. A trace term must end at its initial charge layout. Each bond acts once. An unequal-charge hop would change a prefix cut permanently within that sweep. Thus only stays contribute there. With g = π/4, Q the sum of the eleven squared cuts and Δ the change of a squared cut under a proposed hop, use the following factors.

* Include exp(−id Q/27) once for the four visits, including waiting links.
* On each unequal pair put t = Δ/216 and w = √(g²+t²). The remaining stay amplitude is exp(−id(g+t))[cos(dw) + i(t/w) sin(dw)].
* On equal charges retain the full ordered rotation (I+S)/2 + exp(−2igd)(I−S)/2. Use the five-dimensional signed colour space and the six orders of the neutral seats. Two lowers have S = I.

Multiply these factors and differentiate by the product rule. The receipt reports τ(U), i τ(U′) and their combination Z. The [independent check](test_residual.py) uses the two scalar frequencies g+t±w with weights (1∓t/w)/2 on unequal pairs. For equal pairs expand the product into permutation words. At d = 1 a word with m transpositions from n factors has coefficient (1−i)ⁿ⁻ᵐ(1+i)ᵐ/2ⁿ. Its derivative times i multiplies this by g[n+i(2m−n)].

For a permutation let fⱼ count its fixed j-subsets, with f₋₁ = 0. The traces on the three neutral spaces in table order are f₂−f₁, f₁−f₀ and f₀. The colour trace is the permutation sign times f₃−f₂. The checks verify these identities by rational matrices on all 24 neutral and 720 colour permutations using the signed tensor. The permutation coefficients before division use small exact Gaussian integers. Interval arithmetic at 28 decimal digits encloses every reported trace component within 10⁻¹¹ of its stored value. This checks the finite calculation for the stated source parameters. It supplies no apparatus error budget or choice of absolute mass origin.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.residual" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_residual"
~~~

Omit `--mounted` for the deposited wiring.
