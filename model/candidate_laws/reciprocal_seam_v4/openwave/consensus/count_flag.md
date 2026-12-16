# One bit per scalar mode keeps seven eighths of the source response

**Observer C can read a definite fraction of the regional entropy slope by asking only odd or even.** With b low bits per mode the fraction is \(1-2^{-3b}\). For the two prescribed preparations, observer D's independent stress integral therefore predicts three readings without a fitted conversion.

| What C records in every mode | Expected fraction | Finite partition j=10 | Limit |
|---|---:|---:|---:|
| Odd or even | 7/8 | 4.605814 | 4.605815 |
| Remainder on division by 4 | 63/64 | 5.181541 | 5.181542 |
| Remainder on division by 8 | 511/512 | 5.253507 | 5.253508 |
| Remainder on division by 16 | 4095/4096 | 5.262503 | 5.262504 |

Numbers are entropy slopes in nats divided by R⁴. They are predictions for a prepared free scalar field. The comparison between a scalar field on a ball and an actual measurement of that ball's proper area is still open.

[Detector and sums](count_flag.py) · [Frequencies](count_flag.json) · [Checks](test_count_flag.py) · [Thermal arithmetic](CountFlag.lean) · [Controlled turns](guide_control.md) · [OW-26 matter experiment](../row_26/current_ball.md)

## 2a · What is counted

Use [the same C and D, clock interval and untagged launches](../row_26/current_ball.md#preparation-and-measurements). C uses one scalar and three gradient channels of the interval clock. A mode here is a calibrated pair of field quadratures in one frequency bin. Its integer is an oscillator count in that effective description. A literal mark count on the path would be conserved. On each trial keep **all four channels and all bins together**. One can read the first b bits of a longer count and pool the rest.

D measures the mixed derivatives of correlations on other copies. The specified difference of two right slopes at zero squared drive gives the stress integral \(8π²R⁴/15\). The waves are T, the three coordinates divided by √3 and the two profiles (1±P)/2 with P=T²+|r|²/3, combined with the weights in the linked preparation. The diagonal squared-field change vanishes pointwise, so the scalar rim term cancels. The conclusion below depends on that contrast. A constant field shift has a rim term and zero bulk stress.

## How a flag asks for one bit

The [controlled guide construction](guide_control.md) implements a choice between two real linear field kicks. Changing the flag basis therefore allows exp(iuQX) or exp(iuQY) for either calibrated quadrature Q and the Pauli flag operators X,Y. The two branches can apply opposite kicks by composing an unconditional and a controlled kick. For the conjugate quadrature P use its own real test. The [clock strip preparation](../row_26/strip_limit.md#1--which-clock-comparisons-suffice) supplies both tests in the limit. The following calculation explains how these operations replace an assumed number coupling.

For a fixed Q put

    G(u) = exp(iuQX) exp(iuQY) exp(−iuQX) exp(−iuQY).

At each spectral value x, G(u) starts with I−2iu²x²Z. The product G(u)G(−u) cancels the cubic term. With u=√(a/(8r)), r repetitions converge strongly to exp(−iaQ²Z/2) for a≥0. Indeed the pointwise error per repetition is at most (8⁴/24+8)|ux|⁴ by Taylor's theorem for eight unitary factors and the target exponential. Telescope and use dominated convergence for any fixed input, or multiply (8⁴/24+8)a²/(64r) by the norm of Q⁴ on the input when finite. P works the same way. No unbounded-operator norm convergence is assumed.

Write H=(Q²+P²)/2 with [Q,P]=i, and Nop=H−1/2. Three such quadratic operations yield the flag rotation exp(−itHZ). On the positive flag component use

    exp(−iaQ²/2) exp(−icP²/2) exp(−iaQ²/2),
    a=tan(t/2),   c=sin t,   0≤t≤π/2.

The negative component uses the adjoint. For the product U, twice iU′U† on Schwartz inputs is

    a′Q² + c′(P+aQ)² + a′((1−ac)Q−cP)² = Q²+P².

This follows by the two linear conjugations and fixes even the overall phase from U(0)=I. The equality extends by unitarity. The construction uses conditional linear kicks and a separate flag, with the general commutator technique of [Lloyd and Braunstein](https://arxiv.org/abs/quant-ph/9810082). An experimental precedent for the binary question is [Haroche's nondestructive parity readout](https://static.sif.it/SIF/resources/public/files/va2008/Haroche_III.pdf#page=21).

For bit k starting at zero set \(t=π/2^{k+1}\). Split a fresh flag equally. If the lower k bits give l, apply the rotation and multiply flag letter 1 by exp(−2it(l+1/2)). On a number n consistent with l the relative phase is now exp(2it(n−l)), precisely the sign of bit k. Recombine and read sharply. The remaining number-dependent phase commutes with subsequent counts. This suffices for joint number records. For observations of other quantities the phase must also be retained or undone.

**Discriminating check.** The numerical replay uses matrices of 48 and 80 oscillator levels, four separate initial numbers 0…3 and two bits. Using 256 repetitions per quadratic operation, the largest wrong frequency is below .002 in both runs. At four repetitions it exceeds .87. Feeding Q into both quadrature ports puts every correct frequency below .60. This check is on the oscillator calculation. The [short flag experiment](turn_phase.md) is the direct simulation of individual v4 contacts.

**Order of limits.** First fix the binning, bit count, control precision, number of repetitions and a finite smooth approximation to every quadrature. At that point there are finitely many linear kicks and finite flags. Their history probabilities converge by the [guide argument](field_histories.md) with [the paired refinement](paired_moment.md). Then approximate the quadratures and the rotations to the desired accuracy. The finite output word has continuous entropy. For the slope take these limits at fixed positive drive and at zero before differentiating. Equivalently, at fixed binning and bit count require entropy errors little-o of the drive. No derivative has been interchanged with an uncontrolled guide limit. Neither bit index nor pulse count measures cosmic time.

## Why the fraction is exact

At the reference, different modes are independent. A single mode has mean N, thermal ratio q=N/(1+N) and β=−log q. Its number law is (1−q)qⁿ. With m=2ᵇ the remainder and quotient are independent and the quotient has ratio qᵐ. For the [displaced thermal tangent](../row_26/field_entropy.md), every marginal changes to first order as a change of N. Hence the entropy derivative per unit mean change of the remainder is

    β [1 − m² qᵐ / ((1−qᵐ)² N(1+N))].

Indeed the full thermal entropy derivative is β. Subtract the quotient derivative using its inverse temperature mβ and mean qᵐ/(1−qᵐ). At the product reference the logarithm of the word probability is a sum of marginal logarithms, so this suffices for the derivative of the joint entropy even when the drive correlates the channels. The [Lean checks](CountFlag.lean) also bound the error for events evaluated after clipping a residue instead of the true number.

For the [same four channels and bins](../row_26/current_ball.md#a-finite-word-c-can-count) multiply the summed mean changes in each bin by the displayed derivative. As the bins shrink β tends to 2πx. The multiplier relative to β lies in [0,1] by the thermal variance split. The unmodified positive integrable density and the bin estimates in that calculation therefore control the tails. On compact frequency ranges away from zero the factors converge uniformly. The slope per R⁴ tends to

    16π³ ∫₀^∞ x⁴ [1/sinh²(πx) − m²/sinh²(mπx)] dx
        = (1−m⁻³) 8π²/15.

The change of variable y=mx in the second term gives the fraction. One bit here distinguishes parity. Zero versus nonzero gives a different answer. Dropping the gradient channels also changes the ratio.

## 2b · Which premise this reaches

On this contrast, at the calibrated scalar limit, C's parity slope multiplied by 8/7 and D's independent stress integral give the same source. Two more low-bit tests can reject that calibration. The [area comparison](../row_26/area_counts.md) must concern the same region and preparation with independent proper-volume and rim measurements. Neither a click frequency nor the scalar field's boundary contribution defines that area. The [tilted-cap control](../row_26/residue_cap.md) separates two contributions at a finite radius. The [small-ball calculation](local_source.md) extends the leading result to smooth profiles. A physical clock, a common geometry and the absolute coupling still have to transfer to a population of v4 observers. No data here measure an isolated particle mass.
