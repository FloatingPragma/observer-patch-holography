# One receiver reads the stationary source through three transmissions

**At counts one and three, observer 291 can recover the pressure and energy profile on the five-holder guide.** This needs three different sends on matched copies. Every stationary preparation is covered, including coherent mixtures at a repeated sweep phase. The reconstruction predicts a separately measurable return at 290.

[Calculation](end_receiver.py) · [Readings](end_receiver.json) · [Exact witness](end_boundary.json) · [Native transmissions](test_end_native.py) · [Inversion and controls](test_end_receiver.py)

## 2a · All reports arrive at 291

Use [the Level 4 reference and aligned bases](contact_clock.md) on 291–290–481–483–480 with a fixed exterior. Number the holders from zero. A serves 01 and 23, B serves 12 and 34. Each holder counts continuing records from the preparation, including waits. Choose one of the twelve rays uniformly in the four common bases. Use independently prepared copies for each operation. The receiver records whether the ray is present, including misses.

| Sender | Count and operation | Read at 291 | Contrast |
|---|---|---|---|
| 290 | 0, apply −π/6 or +π/6 on the ray | 1 | P = negative hit rate minus positive |
| 481 | 1, after undisturbed A, same pulse choices | 3 | Q = negative hit rate minus positive |
| 483 | 0, replace its colour by the ray or the uniform blank | 3 | G = 3/2 times tag hit rate minus 3/2 times blank hit rate |

The supplied operations include frame alignment and the ability to send these pulses and tags. The last test discards only the previous colour of the sender. Keep all concurrent contacts live and leave intermediate colours unmeasured. An earlier read at 291 cannot see the choice in any of these trials.

For a BA-stationary preparation the three mean contrasts give the outer and inner odd rates o and i at A and the [signed wait gain](../row_27/wait_loops.md) L,

    o = 1/3 − 2P,
    o+i = 32G/3 + 8Q − 2/3,
    L = (1−o−2i)/4 − Q.

Thus 291 predicts the two [local repeats and all eight sign rates](stationary_pair.md), the [energy and momentum balance](stress_balance.md) and the first-order [receiver entropy changes](contact_tensor.md). With absolute error ε per mean hit, the error bounds for o, i and L are 4ε, 52ε and 27ε. This uses the common contrasts once in the L formula. It assumes exact alignment and stationarity.

| Preparation | P | Q | G | o | i | L |
|---|---:|---:|---:|---:|---:|---:|
| Correlated reference | 0 | −1/360 | 61/480 | 1/3 | 1/3 | 1/360 |
| Uniform blank | 0 | 0 | 1/8 | 1/3 | 1/3 | 0 |
| Uniform random odd pair | −1/30 | −1/30 | 13/80 | 2/5 | 2/5 | −1/60 |
| X | −2/15 | −1/12 | 7/32 | 3/5 | 2/5 | −1/60 |
| Y | −1/30 | −1/12 | 7/32 | 2/5 | 3/5 | −1/15 |
| Coherent ψ | 0 | −1/12 | 7/32 | 1/3 | 2/3 | −1/12 |
| Erase the relative phase | −1/12 | −1/12 | 7/32 | 1/2 | 1/2 | −1/24 |

**Controls.** The four rows from X through erasure have identical Q and G. P separates them. Reversing the last trial changes G to 19/64 on ψ. Using that number in the same inversion would give i greater than one. Even at the correlated reference the reverse reading is 633/5120, differing by 53/15360 from the forward one. A direction dependence of this replacement apparatus alone cannot establish gravitational redshift or a failure of metric reciprocity.

## Finite proof and transients

Let U = BA. Pull a later hit back to the send by U or the indicated shorter sequence. For the phase experiment the two opposite launches differ exactly by the expectation of i times the commutator of the source projector with that hit, since 2 sin(π/6) = 1. In this formula i is the imaginary unit. To average, replace a product of two aligned ray entries by its [second moment](mechanical.md), (I+Swap)/12. This gives the matrix-unit sum in `signed`. For the tag use the [complete replacement effect](live_echo.py), with all erased alternatives and the blank averaged before subtraction. In both cases the same identity acts on all spectators.

Now treat the readings as effects on the undisturbed launch, with identity I. Put D₁ = o+i−(32G/3+8Q−2I/3) and D₂ = L+Q−(I−o−2i)/4. Here L is pulled back from the four unpulsed repeat trials. On **all** colour inputs,

    6P = I−3o,        Dⱼ = Xⱼ−U† Xⱼ U    for j=1,2.

To reproduce the certificate form the lexicographic list of permutations of (0,1,2,3,4). Each [triple](end_boundary.json) gives the zero-based index and real and imaginary integer coefficients. The permutation matrix has a one in row v at column v transposed by that permutation in the five-axis index array, exactly as in `terms`. Write Z for their weighted sum. With Sₐᵦ the exchange of a,b,

    X₁ = (Z+Z†)/112,
    X₂ = X₁/2 − (4 S₀₁ + 3 S₁₂ + S₀₂)/4.

One way to find Z is to solve UX−XU = UD₁ over permutation matrices on the 30 words containing two copies each of two colours and one of the third. The [verification](end_receiver.py) instead checks both displayed identities entry by entry on all 243 words after clearing denominators. The numerators are Gaussian integers. The [native replay](test_end_native.py) checks the four actual sends independently through the full circuit. The identities need no eigenvalue separation.

The two differences telescope. They vanish in expectation on any sweep-stationary preparation. On a uniform sample of N successive A origins from an arbitrary release, the absolute mean residuals are below 8.2/N and 2.24/N. Indeed the maximum row sums of the absolute real and imaginary parts of (112 X₁)⁴ and (224 X₂)⁴ are 43806541616 and 3913094352. Hermiticity gives norms below 4.1 and 1.12. Thus the mean inner estimate has error below 8.2/N and the mean L estimate below 6.34/N before measurement errors. A [moving launch](test_end_receiver.py) misses the inner estimate by more than .1 at its first stop. A bound on averaged readings alone establishes no static spacetime.

## 2b · What would a released probe do?

The [stationary shell calculation](stationary_pair.md) gives a condition visible to one receiver. If δP = 0 then the change in mean pressure vanishes everywhere on the path. In that case both shell means change by the same amount

    M = 48 δi = 512 δG + 384 δQ.

For ψ minus reference this gives M = 16. Erasing the relative phase leaves δG and δQ unchanged but violates δP = 0. The pressure check is essential.

Assume the [fixed proper volumes, geometry, monotonicity and pressure transfer](../row_27/equal_shells.md) on this variation, with one area coefficient η and length unit ℓ. Then on 1 < x = r/ℓ < 3 the lapse derivative is κM/x², where κ = ln(2)/(2400 × 8πηℓ²). Static observers releasing probes from rest infer an outward-positive [initial acceleration slope](shell_action.md#what-the-late-observers-should-see) of −κM/(ℓ x²) in c = 1 units. At twice the radius the magnitude is one quarter. From x = 1 to 2 the log clock ratio changes by κM/2. The outward ray at launch sine 1/2 changes the bend by κM(√15−2√3). All are first variations. No radial stations, free probes or spatial light bearings are supplied by this tag receiver. The [absolute normalization test](entropy_limit.md) limits one way to interpret the region. The readings alone give neither an unfitted gravitational strength nor a measured rest mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.end_receiver"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_end_receiver" "$m.test_end_native"
~~~
