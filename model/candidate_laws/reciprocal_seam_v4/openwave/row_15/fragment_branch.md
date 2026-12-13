# Do the fragments keep the same energy distribution after reconnection?

**No common choice of energy zero or whole turns can make the two sweep energy distributions agree on the measured splits.** A second test uses just two positive launches. Their mean prices calibrated in isolation differ by over .7145 radians per sweep. A single phase cycle on the joined guide permits less than .4593. Reproducing both means requires a wider spectrum or a different energy prescription.

[Joint probabilities](fragment_branch.json) · [Calculation](fragment_branch.py) · [Integer and interval tests](test_fragment_branch.py) · [First contact cost](../row_13/bridge_cost.md) · [Conserved fragment calibration](../row_13/fragment_meter.md)

## Compare the same successful split twice

Use the [six signed preparations](../row_13/escape.md#one-launch-and-one-release) on the twelve holders from 1557806156 to 1557806862. The Level 202 path of radius 7,904 comes from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups with fixed zero exterior, parked faces and four continuing records per sweep including waits. At count 20 take the minimum-price split with both colour determinants, retaining the alternatives within success. Keep every miss in the denominators below. On fresh copies use two settings.

* U continues the intact visits.
* V replaces only the middle exchange at each fourth count with the electric wait. Each half keeps its entire charge and identity stock.

For a normalized successful input y let R(k) = ⟨y|Uᵏ|y⟩ and D(k) = ⟨y|Vᵏ|y⟩. For mixtures average the same quantities over successful inputs. Use the [two bypass quadratures](phase_price.md#what-the-holders-can-compare), with a coherent supplied reference, keeping all outputs. If success has rate p, the comparison bank records p and three joint plus rates x, yₚ, v per original attempt. Thus

    p Re R = 2x−p,   p Im R = 2yₚ−p,   p Re D = 2v−p.

At one sweep the two complex returns coincide exactly. The final bridge, acting on the reference side of the overlap, sees two vacancies and a zero middle field. This is a useful blind control even though [the visit costs differ](../row_13/bridge_cost.md).

At **17 more sweeps**, count 88, the data give

    |D(17)| ≥ −Re D(17) > |R(17)| + 1/800.

This holds on every coherent combination and mixture of the six launches. For example the first N column gives .026590 on the middle expression and .002187 for |R|. The delay was selected using [existing return data](phase_price.md). The direct replay releases all six successful outputs on the native guide for both settings. The independent control uses powers of the two six-holder gates for V.

To verify the gap, the eight points (±1,±.42) and (±.42,±1) enclose the unit disk in their convex hull. Test −Re D > a Re R + b Im R + 1/800 at each vertex (a,b), multiplying through by p. The [36 probes](../row_13/escape.md#how-36-binary-frequencies-suffice) give every entry of each six-dimensional form. Exact leading minors give strict positivity including the error allowance below. Taking the maximum proves the bound. It also gives a lower bound on |D| even if its phase origin is unknown.

For any Hermitian generators whose one-sweep exponentials are U and V up to scalar phases, the two returns are characteristic functions of their spectral readings. Translating either energy distribution or changing any line by whole turns preserves the modulus at integer delay. Since the modulus differs, even the best translated distributions have total variation distance **above 1/1600**. This follows by testing their difference against a complex exponential of modulus one. The spectra can still overlap extensively. This test concerns generators of the respective sweeps. A conserved duration reading need not generate its own sweep.

## Can at least the two means agree?

Take (P_A − iP_B)/√2 and (P_A + iP_B)/√2. A single preparation phase changes. For the successful outputs use the [isolated duration price F](../row_13/fragment_meter.md#a-separate-reference-for-the-cost-of-two-fragments). Its two parts are calibrated by the four visit costs on the isolated stationary branches. This test makes no assumption that F generates V. A supplied binary analyser reports yes with effect F/20. The price lies between 0 and 20 in these units.

| Preparation | Success per million launches | Conditional mean F, radians per sweep |
|---|---:|---:|
| Minus | 422.65 | 10.220328 |
| Plus | 376.77 | 10.934900 |

Could a generator K of the joined sweep reproduce both means up to one common additive constant? Suppose its occupied energies on the two inputs lie in an interval of width B. Subtract the lower endpoint, giving X between 0 and B. Apply the [trigonometric lower bound](mean_floor.md#a-finite-proof-using-just-the-reported-moments) T to X on minus and to B−X on plus. It holds on the whole positive half-line. Use N = 21 and its coefficients c₀, cₖ. With R₊,ₖ and R₋,ₖ the two intact returns, this gives

    mean₊ K − mean₋ K
        ≤ B − 2c₀ + 2 Σₖ | cₖ exp(ikB) R₊,ₖ + conjugate(cₖ) R₋,ₖ |.

Indeed exp(−ikX) supplies the same phase factor for both returns at delay k. Taking the modulus eliminates it. No agreement of phase origins across delays is needed. For B = 2π the bound is below .4593. Even B = 2π + .30 gives less than .7088. Every narrower support would also fit that interval. With **independent bypass phases for each input** and one shared energy zero the triangle inequality on the two terms still gives less than .6692 for B = 2π.

Consequently any single-cycle generator misses at least one isolated mean by over .1275 radians per sweep for a common reference, even allowing a shared offset. For a broader generator, subtract any common origin and write K as a value in [0,2π) plus 2π times an integer. To reproduce both means the plus input must carry over .0406 additional turns **in expectation**. This is a constraint on the unidentified turn assignment. It does not fix it.

## What happens without reconnection?

**The same two-mean test on the independent halves gives a cap below .4890 for B = 2π.** The failure to transfer both means into one phase cycle is already present before the halves interact. It cannot diagnose binding.

One sweep suffices for a stronger control. On the independent halves calibrate F as above. Resolve the two isolated prices jointly on fresh copies and assign their sum f to each outcome. Average exp(−if) to get C. The receipt's `isolated.cost_ports` are joint rates for success followed by a randomized yes with probability (1+cos f)/2 or (1−sin f)/2. This implements the real and imaginary parts of C with no further release. On other copies read D(1) through the bypass. For every successful combination and mixture of all six launches,

    |C| > |D(1)| + .040.

The test uses the same eight vertices z of the octagon. For each it supplies a complex v of unit modulus with rational coordinates, and checks Re(v C) > Re(z D(1)) + .040 using integer minors of the unconditioned records. This proves the inequality simultaneously on all inputs. The duration calibration therefore gives a conserved reading whose distribution differs from that of every generator of V on these preparations. The total variation distance exceeds .020 even after shifting the energy zero. The two separate price averages or a single binary mean test cannot replace this joint reading. The result assumes the specified stationary analyser and the same error allowance as the other port tests.

The pair bank gives success, joint price-yes and the twenty joint real then twenty joint imaginary plus rates. The proof uses 10⁻¹¹ total error per joint rate including propagation and rounding. Integer positivity allows 16 times that per reconstructed form before combining them. The two scalar comparisons use interval arithmetic before division by each success rate. This is an assumed accuracy, with no claim of finite sampling precision. These two tests still leave the energy of each nine without its mobile companion, an independent absolute scale and a conserved breakup threshold open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -m "$p.fragment_branch" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_fragment_branch"
~~~
