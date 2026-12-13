# Does the conserved sign total tell a clock what to read?

**Two modes with identical sharp totals acquire opposite clock signs.** With a coherent comparison of the two, the detectors agree at launch and disagree after one period. Each isolated travelling group admits a better prediction from its own two [sign readings](../tie_price/README.md). Taking the totals first loses the information required by that prediction.

[Calculation](study.py) · [Exact mode checks](test_study.py) · [Records](result.json) · [Mode derivation](../strings/README.md)

## A finite comparison with no unwrap convention

The active contacts form two disjoint cycles on the Level 1 sphere. The [receipt](result.json) and mounted replay verify their enrolment against release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Starting at the first holder, alternate even and odd pairs, including the closing edge on the odd layer.

* 1, 25, 66, 67, 64, 46, 49, 69, 30, 31, 28, 18
* 2, 5, 7, 6, 9, 37, 78, 20, 23, 21, 62, 24

Supply one neutral upper per cycle with every other seat vacant, zero flux, zero reserve, other links and faces parked. Count local returns to the even layer. The joint preparation and sign analysers are supplied. These are fresh simulated launches.

Use four consecutive amplitudes (1,w,Z,Zw) repeated three times on each cycle and normalize. The two staggered sign sums and the period multiplier are **sharp**. Direct multiplication of the two layers and the sign operators yields

| Mode | w | Z | Even Q | Odd Q | Period |
|---|---|---:|---:|---:|---:|
| U | −1 | +1 | 4 | 4 | −1 |
| V | i(√2−1) | −1 | 4+2√2 | 4−2√2 | −i |
| W | −i(√2+1) | −1 | 4−2√2 | 4+2√2 | −i |

Compare A = U⊗U and B = V⊗W. Both have the same tag counts, work, simultaneous cell shift +1 and summed staggered signs (8,8). A returns with phase +1 and B with −1. To read the difference, prepare (A+B)/√2. On the first cycle measure in the normalized U±V basis and on the second use U±W. The probabilities of equal signs at counts 0, 1 and 2 are **1, 0, 1**. Copying the choice A or B into an unread memory gives **1/2** throughout. An absolute probability error below 1/4 distinguishes the control at any of the three counts. No comparison requires an absolute phase.

This excludes even a nonlinear function of the listed totals as a universal period multiplier, including any linear identification of the two sign sums with clock energy. The proof uses no unknown winding. It leaves other conserved quantities and more detailed records available.

## A prediction that does work for an isolated group

On the exact family of n ordered tags put A = n²/4+t² and B = n²/4+(t−1)². Write a = 2n/A and b = 2n/B for its odd and even sign readings. They determine t = (1+2n(1/a−1/b))/2 away from the zero limit. Substitution into the two-visit formula gives

    λ = 1 − ab/8 − i[(a+b)/4 − ab/(8n)].
    λ = exp(−iE),     E = ∫₀¹ n ds / [(t−s)²+n²/4].

The second equality follows by integrating the arctangent. The sign tests sample **the two endpoints** of twice that integrand. Neither is an integral over the interval. For independent groups predict each multiplier and multiply. The table gives a direct check for n=1. This prediction uses the mode hypothesis and n. The formula applied to the summed signs on the two rings would even give a real part of −7.

## Comparing separated groups on a continuous phase branch

Choose E continuously from zero at large |t| by the integral above. This is an extra choice for a clock that sees phases only modulo 2π. For cell angle K put p = |K|/2 in [0,π/2]. On the lower branch set eₙ = E/2. Eliminating t gives

    cos p = cos eₙ − n sin eₙ,
    eₙ(p) = atan(1/n) − asin(cos p / √(1+n²)),
    eₙ′(p) = sin p / √(n²+sin² p).

The upper branch has half phase 2 atan(1/n)−eₙ. Among any two **independent modes of this family** with counts m and n−m the least sum uses the lower branches and nonnegative half angles a+b=p. Indeed the absolute half angles sum to at least p even after folding. Reducing them to sum to p can only lower the cost.

For p>0 the minimum is internal because each derivative starts at zero and increases strictly. Equality of the derivatives gives sin a / m = sin b / (n−m). Their common ratio exceeds sin p / n since sin a + sin b > sin(a+b). The derivative of the minimum as a function of p is that common velocity, strictly larger than eₙ′(p). Both costs vanish at zero. Integration proves a strict gap for every p>0. Repeatedly merging groups proves the bound for any number of fragments of this family.

| Tags at K = π | Group phase in radians | Least split phase in radians |
|---:|---:|---:|
| 2 | .927295 | 1.047198 |
| 3 | .643501 | .725937 |
| 9 | .221314 | .233325 |

The [sign bound](../tie_price/BOUND.md) treats arbitrary independent fragments. This **phase** bound covers only the analytic modes, requires an additive choice of unwrapped phase, and has no positive lower-branch margin at K = 0. A complete fragment spectrum, transferable work calibration and physical rest mass remain open.

From the research root run

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_clock
    .venv/bin/python -B -m "$m.study" --mounted
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_study"
