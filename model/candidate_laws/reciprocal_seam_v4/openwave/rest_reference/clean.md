# Can energy stored near the electric step pay for the crossing?

**The registered guide admits a release with no lower in the central 24 places at either stop and over 72.1% transmission.** This forces the mean electric price up by more than 9.079 radians per sweep. A kinetic price with total width at most 2π cannot balance it, even with an arbitrarily large Hermitian correction that vanishes between all pairs of alternatives outside those 24 places. The exclusion applies even if the correction connects the centre to the far ends.

[Calculation](clean.py) · [Receiver probabilities](clean.json) · [Independent checks](test_clean.py) · [Guide and voltages](step.md)

## What the observers compare

Use the [200-holder path and its fixed exterior](step.json) from release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive gives the contacts. The coherent launches and readings are simulated follow-ups. Keep the registered order, hold other operations fixed and use the same exterior electric price for every alternative.

One lower moves among 199 identical colours, each position carrying the matching electric writes. On separate copies receivers compare the lower's location at release and after **400 continuing counts** from release including waits, 80 sweeps of five. Positions below are zero-based indices into the path. The left group is 0–87, the guard 88–111 and the right group 112–199. Each trial counts once. Do not measure during flight.

Holders 4927 and 4925 at positions 99 and 100 compare their cut. With the supplied circulation u = 34 it reads 32 when the lower is left of the cut and 36 when right. All other path squares are constant. Use the [independent detuning comparison](../threshold_readout/origin.md) transferred with the same count, exchange and waiting prices. The registered values are g = π/4 and χ = 1/108. The difference per count is f = (36²−32²)/108 = 68/27, including idle counts. In sweep units the relative electric price is

    V = (340/27) × probability of a lower at position 100 or beyond.

This is the electric part of the generator in the chosen units. A phase recorded modulo a turn by itself cannot fix this unwrapped price. Its identification here uses the calibrated quadratic law and signed cut readings.

## Why the guard can be exactly empty

Let W transport the 200 complex launch amplitudes through 80 sweeps, including the electric writes. The calculation constructs 25 independent columns X supported in the 88 places on the left. For **every** nonzero complex column combination Xb it proves

    ‖(WXb)_right‖² > .721 ‖Xb‖².

The 24 guard amplitudes of WXb give at most 24 homogeneous linear constraints on b. Thus some nonzero b makes every guard amplitude vanish exactly. Normalize that launch. Its initial electric price is zero relative to the left reference and its final price exceeds (340/27) × .721. The proof does not require estimating a tiny singular value of the guard or inferring exact darkness from a run of zero detections. It relies on the registered 24-dimensional guard. Additional independent records in the guard can change this argument.

Suppose a fixed price K + V + C has conserved mean across sweeps on all these releases. Here K is any Hermitian kinetic operator, with no locality assumption. For P the projector onto the two outer groups suppose PCP = 0. This permits arbitrary matrix entries of C touching the guard. Both endpoint means of C vanish on the witness even if the lower crossed the guard earlier. A difference of two K means cannot exceed its largest eigenvalue minus its smallest. Thus

    width(K) > 9.07925.

More generally, if width(K) ≤ 2π, the width of PCP **on the outer groups** must exceed 2.796. A common offset is immaterial. Dividing the whole account by five gives a required width greater than 1.81585 per count against the rescaled 2π/5. No bound of 2π per count has been excluded.

## How to check the implication with terminal frequencies

The observer test does not need to synthesize the exactly dark combination. For the 25 calibrated columns xᵢ of X take normalized versions of each xᵢ, and of xᵢ+xⱼ and xᵢ+i xⱼ for i < j, **625 settings**. The receipt gives the terminal right frequencies on the diagonal, above it and below it respectively. Multiply each frequency by the squared input norm before normalization, writing the result as h(x). For the Gram matrix H of the right outputs this gives

    Hᵢᵢ = h(xᵢ)
    2 Re Hᵢⱼ = h(xᵢ+xⱼ) − Hᵢᵢ − Hⱼⱼ
    2 Im Hᵢⱼ = Hᵢᵢ + Hⱼⱼ − h(xᵢ+i xⱼ).

The input Gram G = X†X is at most 1.0001 I. With absolute errors ε per frequency the diagonal errors are at most 1.0001ε and each off-diagonal component error at most 2.0002ε. The Hermitian operator error is bounded by the maximum absolute row sum, below 98ε. Test whether the reconstructed H minus 98ε I exceeds pG. For ε = .001, even allowing adverse shifts in the records and subtracting the error again, the certified minimum below gives

    (.8498 − .00033)² − .196 > .525 × 1.0001.

Thus p = .525 still suffices to exclude width 2π with PCP = 0. This uses exact calibration of the input Gram, coherent linear evolution on the stated support and the same clock and price standard throughout. Preparation, detector and timing errors must fit the frequency bounds or be propagated separately. These are precision targets.

## A single practical comparison

The receipt also supplies an integer launch on the first 88 holders, one real and imaginary pair per position. Normalize once. It is a rounded transmitting direction selected for this guide.

| Trial | Left | Guard | Right |
|---|---:|---:|---:|
| Coherent release | .185694 | .000000211 | .814306 |
| Keep an unread copy of the launch position | .526944 | .095240 | .377816 |
| Disable the central exchange, retaining the waits | .999999904 | .000000096 | 0 |

The integer check independently proves right probability above .814 and guard probability below .0000003 on the coherent trial. This particular launch is only approximately dark. If guard probability is at most δ, the final mean of a guard correction with PCP = 0 has magnitude at most 2√δ ‖C‖ by the trace distance to the normalized outer projection. With an exactly left launch, right probability at least .814 and guard probability at most .000001, this one comparison excludes width 2π plus any such correction of norm at most 1,900 in sweep units. The dimension argument above removes that norm restriction on the full comparison family.

## Precision certificate

1. Floating-point singular vectors of the left-to-right map suggest the 25 columns. The estimated 25th squared singular value is .7222533763. Set each largest component real and positive, rounding real and imaginary parts to multiples of 2⁻²⁰. The proof checks those rational columns directly. The receipt hashes their signed little-endian 64-bit integers at scale 2²⁶, real plane then imaginary, holder then column.
2. Each layer is a direct sum of blocks of dimension one or two. The local generator is the field diagonal 0 or f plus g times the adjacent difference outer product on a visit. The calculation encloses π/4 within 10⁻¹⁵ of a rational via the alternating series for 4 atan(1/5) − atan(1/239). Changing g by that much changes the unitary by at most twice as much, integrating its derivative. The rational generator has norm below 5. The degree-40 Taylor polynomial of its unitary exponential has remainder at most 5⁴¹/41! by the integral remainder and unitarity. Round both parts of each entry to multiples of 2⁻²⁸. The total layer operator error is below 2⁻²⁷.
3. Propagate the 25 columns with integer products, rounding each resulting component to multiples of 2⁻²⁶ after each layer. The Euclidean error per column per layer is at most (2+20) 2⁻²⁷, using column norm below two and 400 real components. Unitarity adds these bounds through 400 visits or waits. The input norm bound plus this error remains below two, justifying the induction. The Frobenius error of all 25 columns is at most five times the single-column bound, below .00033. Size checks protect the integer products and Gram accumulations from overflow.
4. Exact integer Gram matrices and diagonal-minus-row-sum bounds give .9999 I ≤ G ≤ 1.0001 I and a rounded right Gram at least .7222 I. Hence the exact right output norm is greater than (.8498−.00033) ‖b‖, proving the transmission inequality. The same single-column error bounds certify the rounded example. The tests rebuild all five dense generators independently, compare the receiver reconstruction and reject duplicate or poorly transmitting columns.

This excludes a class of **fixed conserved prices** on this supplied guide. A wider kinetic spectrum, separate reference shifts on the two sides, a different electric interpretation, additional dynamical records, or work supplied when contacts switch require independent comparisons. The result gives no absolute rest energy or universal energy law.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.clean" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_clean"
~~~

Omit `--mounted` to use the deposited chart.
