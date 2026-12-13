# Which receivers see the compact triple at rest?

**A sequence of receivers advancing two addresses every four sweeps sees zero mean drift, compact internal gaps and a positive local frequency curvature together.** Fixed holders cannot get that same combination near zero momentum by mixing the two [exact neutral branches](../calibration/INERTIA.md) with a common signed clock. The translating comparison is a genuine change of the receiver addresses. It leaves open whether a freely moving observer carries that ruler and clock.

[Finite comparison](branch.py) · [All probabilities](branch.json) · [Independent priority replay](branch_test.py) · [Exact relative probabilities](../../research/strings/README.md#finite-relative-norm)

## A receiver sequence with a minimum

Let k be phase per site, |k| ≤ π/2, g = atan(1/3). The two frequencies of three neutral uppers on the alternating guide are

    E±(k) = 2g ± 2 asin(sin g cos k).
    E−′(k) = 2 sin k / √(9 + sin² k).
    E−″(k) = 18 cos k / (9 + sin² k)^(3/2).

Use the local matched counts and [terminal alignment](../calibration/INVARIANT.md). At elapsed four sweeps, read a joint arrival two sites to the right of the initial comparison. The predicted signed multiplier is exp(2ik − 4iE). In the phase convention fixed by independent one-sweep and two-site comparisons, the inferred frequency per sweep is F = E − k/2. Reading only every fourth sweep would alias frequencies separated by π/2.

At k₀ = asin √(3/5), the low branch has velocity 1/2 in sites per sweep. There F has zero derivative and curvature 5√6/32. This gives the unique minimum of the two unwrapped curves on this interval, by strict convexity of the lower one in the interior and E+ ≥ E−. The inverse curvature is about 2.61 sweeps per squared site. This value differs from 1.5 in the slow fixed-holder limit. There is no inference of a frame-independent mass. The minimum value is a relative frequency and can be negative.

### A packet with exactly zero mean drift in that comparison

On the infinite alternating guide take a normalized low-branch packet weighted symmetrically in velocity v between .45 and .55, for example with density proportional to cos²(10π(v−.5)) in dv. Use the [cell-normalized modes](../../research/strings/README.md#compactness-and-normalizable-packets) and include dv/dk in the squared envelope per dk. Each sweep multiplies the amplitudes by exp(−iE−). In the cell Fourier representation the first occupied position is i∂ₖ plus its parity, since the first cell contributes exp(2ikℓ). The derivative hitting the multiplier adds the average E−′ to the position expectation. All other terms cancel in the difference. Thus the mean advances two sites every four sweeps. Fourier orthogonality also keeps the marginal gap distribution unchanged.

For either internal gap the probability of at least 2L vacancies at fixed k is ρᴸ, with independent pair counts for the two gaps. In this interval

    k = asin(3v/√(4−v²)),   a = 3 cot k = √(4−10v²)/v,
    t = (1 + a + √(a²+10))/2,
    ρ = (1 − 2/(9/4+t²))(1 − 2/(9/4+(t−1)²)).

Here t decreases from below 4.284 to above 3 and ρ increases with t. Hence ρ < .765 and the chance of both gaps below 64 is at least (1−.765³²)² > .9996 at **every aligned sweep**. This bounds the internal size while the location of the whole packet can spread. The exact minimum belongs to a relative mode. A normalizable packet samples a band around it. These are infinite-guide statements. The finite test below checks the local phase prediction.

## Why mixing is a different experiment

At fixed holders, call a family tight if an aperture of fixed internal gaps can retain arbitrarily close to all probability uniformly as k approaches zero. The low mode loses every such fixed aperture by its geometric tails. Let w be its weight in a normalized mixture of the two distinct eigenmodes at common k. The norm inside any such aperture is at most

    √(1−w) + √(w p_low),

where p_low is the low mode's probability there. Thus tightness forces w → 0. The argument also holds for packets supported in shrinking bands about zero using the total low weight and the supremum of p_low on the band.

For a fixed k the autocorrelation C = (1−w) exp(−iE+) + w exp(−iE−) has

    |C|² = 1 − 4w(1−w) sin²((E+−E−)/2).

A rigid single line requires one weight to vanish where the frequencies differ. Even if contrast loss is ignored, the signed phase −arg C and the mean frequency are both at most E+(k). For tight mixtures both approach 4g as k tends to zero. Since E+(k) = 4g − k²/3 + O(k⁴), this point cannot become a minimum. Oppositely moving packets can have zero average displacement without a single stationary frequency minimum.

A constant carrier offset, positive clock rescaling and a smooth invertible change of momentum coordinate preserve the curvature sign at a stationary point. A conjugated amplitude with a new carrier **can** label the compact mode by 4g − E+ = E− at reversed momentum. That operation reverses the quadrature orientation, which the signed comparison below fixes relative to its reference. Reversing all references consistently gives another description of the same records. Interpreting a deficit from a filled reference as a positive excitation energy would require identifying that reference and measuring the exchange against it.

## Finite signed test and false positive

Use the registered 457-holder path from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a prepared v4 follow-up on the inherited geometry. Initialize three neutral uppers, remaining sites vacant, zero field. Use the 969 increasing triples in the window of aligned indices 220 through 238. Let u be uniform there, v the truncated mode or control, each normalized. Supply the inverse alignment at preparation and alignment at the terminal comparison. The reference, phase settings and detectors are supplied.

Use fresh launches proportional to u+zv for z = 1, −1, i, −i. At each stop read the probability p(z) that three consecutive holders all reply upper. The two triplets start at indices 226 and 228, within the five holders 1557806660, 1557806704, 1557806680, 1557806683 and 1557806682 in order. From each bank of four form

    A = Σ conj(z) ‖u+zv‖² p(z) / 4.

Divide by the initial A at 226. Compare the shifted release at 228 (Z), the original triple after 7 and 14 matched counts (r and q) and the shifted triple after 28 counts (H). These counts include the waits on the selected path. The four-sweep predecessor cone of the last triple lies entirely in the launch window since each rank can move by at most eight. Thus the uniform reference is unchanged at the tested outputs and the finite initial truncation preserves the ratios exactly.

For three low modes the independent prediction is H = Z r⁴. The first two comparisons fix the local phase convention. Here |4F| < π, so −arg H/4 gives F directly.

| k | Measured −arg r | Held −arg H/4 |
|---|---:|---:|
| k₀ − π/24 | .178809 | −.198780 |
| k₀ | .240785 | −.202253 |
| k₀ + π/24 | .309315 | −.199174 |

A **local** one-delay ratio can fool the test even when the autocorrelation cannot. Normalize each branch to unit amplitude on the initial triple. With h = exp(−iE+), l = exp(−iE−), target τ = exp[−i(4g + k²/3)], add the low mode to the high one with coefficient (h−τ)/(τ−l), then normalize. This deliberately makes r = τ with apparent positive curvature. The prediction at the next delay is q − r² = −(τ−h)(τ−l). The measured magnitudes at π/24, π/12 and π/6 are .013695, .054626 and .216186. The single-line prediction fails in every case.

The raw priority replay applies the inverse prefix, the seven native layers repeatedly and a fresh terminal prefix at each stop. All 120 probabilities agree with the aligned calculation within 10⁻¹³. The smallest initial |A| exceeds .0017. With exact launch weights and absolute probability errors ≤ ε, each A error is ≤ 2ε by the sum of the four squared norms. Each unit-modulus ratio phase error is ≤ 2 asin(2ε/.0017). At ε = 10⁻⁹ the error in F is below 6×10⁻⁷. For a ratio x the complex error is bounded by d(x) = 2ε(1+|x|)/(.0017−2ε). The residual error is at most d(q) + 2d(r) + d(r)², below 8×10⁻⁶ here. This is a resolution requirement without a claim of finite sampling accuracy.

**Scope for rows 13 and 15.** Internal compactness and a positive relative kinetic coefficient coexist for this receiver sequence. No single freely moving observer has been derived from that sequence. No absolute rest energy, charged composite or independent worldline action follows. The common same-stock phase cancels throughout.

From the RER root, append `--mounted` to the first replay to recheck the source disk.

    m=model.candidate_laws.reciprocal_seam_v4.openwave.transfer
    .venv/bin/python -B -W error -m "$m.branch"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.branch_test"
