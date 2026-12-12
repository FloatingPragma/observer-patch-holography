# Price, phase and a bound from three waits

## Reduction to one receiver

Use the [checked two-face incidence](../../row_04/confined_birth/README.md#why-every-unmeasured-exterior-change-vanishes) and [single-contact identity](../../row_04/confined_birth/single/README.md#why-the-exterior-drops-out-of-an-absolute-reading) on the [stated preparation](README.md). Let J be the signed transfer on the common seam and K the transfer on one rim. They have disjoint supports. The normalized oscillating direction is d/√(7N), supported on the two faces. Put

~~~text
A = (Jᵀd)(dᵀK)/(7N),     c = cos θ = 11/18,
U₋₁ = 0,   U₀ = 1,   Uₙ₊₁ = 2c Uₙ − Uₙ₋₁,   rₙ = Uₙ − Uₙ₋₁.
~~~

The rotating part of J lies entirely along d, and the remainder is stationary. The projection of K onto J is zero. Thus its stationary contribution paired with J is −A, cancelling the oscillating +A at launch. This remains true with any other modes in the writer's signal, including those leaving the aperture. The area-weighted free update gives r₀ = 1 and r₁ = 2c−1 with the same two-term recurrence, since the initial magnetic change is zero. Consequently

~~~text
Jᵀ ΔE(n) = A(rₙ−1),              Wₙ = A(rₙ−1)/9.
~~~

W is the signed mixed price. Expanding the two differences of squares gives the second equality on either sharp receiver word. Common background and variance cancel. These are mean work comparisons on separate copies. The calculation does not jointly measure two noncommuting field quadratures. At this level the aperture measures |A| = 9/7 or 9/14.

Independently recover c from the sum of the first and third price increments divided by twice the middle increment. Recover A from −9W₁/(2−2c). The first fit uses four sharp prices. Geometry is an independent check and fixes the domain for continuation. The time mean of r is zero since θ is nonzero. Thus the stationary mean of W is −A/9. It need never be reached at an individual appointment.

## An independently adjustable scale

The power series of r is (1−q)/(1−2cq+q²). The scheduled mean of W in units of its stationary component, including the weight 1−q at launch, is therefore

~~~text
F = 2(1−c)q/(1−2cq+q²) = (1−c)/(cosh s−c),      q = exp(−s).
~~~

It is strictly increasing from zero to one in q. Its half point obeys cosh s = 2−c. Since |rₙ| ≤ 1/cos(θ/2) = 6/√29, the tail after count 16 contributes less than 2.12 q¹⁷. Waiting one extra record changes F to F/q because W₀ is zero. For 0 < q < 1 its denominator 1−2cq+q² is at most one, so the result is at least 7/9. No continuum extrapolation or free propagation speed is used.

## Separating the turn into two coefficients

For each writer outcome form a complex number with its two joint contrasts as real and imaginary components. Compare the argument of the write-to-zero ratio at n to that at zero. A fixed phase offset and a common incoming phase cancel. The [coherent overlap](../../row_04/confined_birth/README.md#separate-coherent-experiment) on the same construction gives the phase difference

~~~text
φₙ = A σ (n − Uₙ₋₁),      σ = h/κ,
φₙ₊₁ − φₙ = −9 σ Wₙ.
~~~

Indeed the change in the label b in that formula is dᵀK, X = dᵀJ, and Im Rⁿ = −sin(nθ) = −sin θ Uₙ₋₁. Since sin θ = ω/3, substitution gives both terms with their relative sign. This also follows by accumulating the paired electric readings, beginning with the zero response at launch. The phase formula uses the common local electric implementer and stationary exterior of the coherent test. The separate detector records are simulations of the same specified law.

Consider a response A(nL − T Uₙ₋₁) with independent stationary and retarded coefficients. At n = 1 it gives A(L−T). For a phase built from a sum of seam-local electric squares, disjoint writes have exactly zero mixed phase in one step. The first measurement therefore forces equality within this class on the resolved branch. With two measurements,

~~~text
T = (φ₂−2φ₁)/(2A(1−c)),       L = T + φ₁/A.
~~~

A 1% change in one coefficient alone would already change the first reading by at least 0.000119 radian. If phases have integer-turn ambiguities the first two measurements cannot resolve arbitrary large couplings. The alternative independent Level 1 calibration assumes the same electric units and step convention across levels. It uses none of these phase readings.

For the contact with two writers the third report contributes the same rotation on both arms of the ratio. Summing over that report first multiplies numerator and denominator by a common factor, which can be small or zero. Measuring both groups avoids this loss. The price difference itself is exactly independent of the third report.

## Hidden delayed lines

Allow an arbitrary finite positive measure μ on x in [−1,1] with signed phase after orienting by sign A equal to

~~~text
pₙ = ∫ mₙ(x) dμ(x),      mₙ(x) = (n − Uₙ₋₁(x))/(2(1−x)).
~~~

Use polynomial continuation at x = 1. This is a superposition of delayed lines each cancelling at count one. It assumes their contributions to the count-two phase have the same sign. A cross comparison at distinct sites need not satisfy that hypothesis in other models. Take the branch with unwrapped phases in (−π,π) at 2,3,9. Here m₂ = 1, m₃ = 2(1+x). The [polynomial certificate](Lines.lean) gives, at x₀ = 11/18,

~~~text
m₉ − α m₃ + β = (x−x₀)² B(x),
α = 4720723/531441,       β = 29603200/1594323,
B(x) ≥ 3 on [−1,1],       B(x) ≥ 74 on [1/2,1].
~~~

The certificate expands the ninth Chebyshev expression and proves positivity by writing the remainder in nonnegative powers and products on each interval. Exact equality p₉−αp₃+βp₂ = 0 forces every visible line to have x = x₀. With error ε in each angle, the fraction of p₂ outside |x−x₀| < 0.1 is bounded by

~~~text
(|p₉−αp₃+βp₂| + (1+α+β)ε) / ((p₂−ε) · 0.01 · lower bound on B).
~~~

Using 74 assumes **all** lines lie in the registered free field band. The resulting upper limit is 0.0000127. The broader bound needs no such restriction. For a resolving control place 1% of the weight at x = 0.9 and shift the rest to (x₀−0.009)/0.99. The count-two and count-three readings are unchanged, but count nine resolves the change even at the smaller amplitude.

Without a sign condition, take 257 cosine values xⱼ = 1/2 + j/1024, j = 0,…,256. Add weights proportional to (−1)ʲ binomial(256,j). Their sum against any polynomial of degree below 256 is zero by the finite difference identity. Each mₙ for n ≥ 2 has degree n−2. The added lines preserve every recorded phase up through 256, even though their count-258 response is nonzero. This ambiguity concerns the larger response class. No such new sector is asserted for the registered law.

## Precision and scope

The sharp records use exact fractions. The bound for additional lines assumes component errors at most 10⁻¹⁰ on simulated signed contrasts and the stated exact calibration of the geometry. Each complex signal has length above 0.235. The four arguments in a comparison cost at most 4 asin(√2 · 10⁻¹⁰/0.235) < 3 × 10⁻⁹ radian. Use that ε in the certificate. Pooling two groups reduces the smallest length to 0.000239 and doubles component error, giving a separate angular allowance below 5 × 10⁻⁶. These are calculation tolerances, with no finite-shot sensitivity claim.

For the two local coefficients propagate 3ε/(2|A|(1−c)) on T and an additional ε/|A| on L. The resulting held angle allowance is ε plus |A| times n times the L error plus |A Uₙ₋₁| times the T error. For the independent scale add 3.6 × 10⁻⁹ |A(n−Uₙ₋₁)| to ε. Late comparisons use circular distances. The charged spectrum away from this observed channel, phase aliases, and the physical conversion from receiver age to momentum are unrestricted by these checks.
