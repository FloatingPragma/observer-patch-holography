# A four-site source for the ordered current on one path

**One guide suffices for the inverse-square time comparison, including the contact term.** Two distinct colours must enter in an antisymmetric combination for this construction. A separate receiver four sites away sees the sign of a local intervention after four continuing writes.

[Terminal rates](wedge_current.json) · [Two-colour calculation](wedge_current.py) · [Checks](test_wedge_current.py) · [Two-guide comparison](guide_current.md)

## 2a · A source and a disjoint receiver

Supply the [v4 path](../../SPEC.md) with fixed compensating exterior, colour 1 throughout and equal charges for colours 1, 2 and 3. Use 140 homes numbered 0 through 139. Visit A on 01,23,… then B on 12,34,…, with waits at the ends. One sweep is two matched continuing writes. The receipt stops by sweep 32 before a wall can matter. This is a prepared guide, separate from the Level 202 catalogue.

Let Eⱼ be the equal normalized amplitude on sites 68+2j and 69+2j. Prepare the pair f=E₀∧E₁. Its amplitude for colour 2 at i and 3 at j is

    [E₀(i)E₁(j)−E₁(i)E₀(j)]/√2.

Supply the local comparison J between the all-1 word and f on those four sites. It exchanges the two words and vanishes on their orthogonal complement. Launch their equal coherent sum. At sweep n read J once on fresh trials, with outcomes +1,−1,0. Its mean is Re Wₙ, the real part of the return amplitude. Launch with relative phase −i to read Im Wₙ. These are the two parts of the ordered comparison ⟨J(n)J(0)⟩ on the all-1 reference. Outcomes outside the comparison contribute zero, implemented by splitting them evenly for the tabulated plus rates. The readout needs a local phase reference and a coherent preparation. It uses one path per attempt.

Move the receiving instrument by d cells to the right. Apply the pulse exp(−iθJ) at the source. The receiving mean is sin(2θ) Im Wₙ,ᵈ because the pulse prepares cos θ times the blank and −i sin θ times the pair. The pair cannot reach that receiver as a pair before sweep d. At the first opportunity

    Wᵈ,ᵈ = [((1+i)/2)^(2d−1)/2]² = i(−1)^(d+1)/2^(2d+1).

Indeed the one-colour transfer from a cell to the furthest cell starts with a unit even turn, then needs every transfer across 2d−1 bonds and overlaps each endpoint with factor 1/√2. The pair transfer is triangular in cell order, with that diagonal twice. At d=2 the receiver on sites 72–75 sees zero after one sweep, then ∓1/32 for θ=±π/4. At d=3 the first answers are ±1/128. Absolute errors below 1/64 per signed mean resolve the first onset at d=2. This onset concerns the specified pair detector. A single colour can reach a nearer part sooner.

## Why the second colour matters

For a bond with just one mark the turn is (I+i Swap)/(1+i), of determinant −i. When both marks meet, the antisymmetric colour word also acquires −i. Disjoint turns act independently and neighbours cannot cross without meeting. Hence the physical two-colour propagation on this subspace is the exterior square of the one-mark propagation. This is a finite identity, with no statistics assumption in physical space. The [collision control](../row_27/collision_phase.md) illustrates why a symmetric pair would fail. Here reversing the minus in f to plus changes the first return from −5i/8 to 1/4−3i/8. The calculation advances the actual two-colour words. The tests check both layers on every word of an eight-site [registered sector](../../dynamics.py).

Write Aₙ for the E₀ return and Gₙ for the return of (E₀−E₁)/√2. Reflection about E₀ gives equal cell transfers in both directions. The two-by-two determinant therefore gives

    Wₙ = Aₙ²−(Aₙ−Gₙ)² = 2AₙGₙ−Gₙ².

In the cell Fourier variable k the one-mark sweep F has determinant −1 and trace −i(1−cos k). Thus F−F⁻¹=−i(1−cos k)I, giving Gₙ=i(Aₙ₊₁−Aₙ₋₁). The even cell entry of (I−zF)⁻¹ is

    [1+z−a z(1−cos k)]/[1−z²+i z(1−cos k)],     a=(1−i)/2.

Averaging over k at small z gives 1−a+a(1+z)/√(1−z²). Thus A₀=1 and Aₙ=a C⌊ₙ/₂⌋ for n≥1, where Cⱼ=binom(2j,j)/4ʲ.

Set L=2j−1 and U=2j+2 for j≥1. W₀=1, W₁=−5i/8. For n=2j take b=L and for n=2j+1 take b=U. Then

    Re Wₙ=−Cⱼ²/b,       Im Wₙ=−Cⱼ²/(2b²),       W₋ₙ=conj Wₙ.

The six-site control replaces E₁ by (E₋₁−E₁)/√2. Reflection cancels the cross terms. Its return is Aₙ[4Gₙ+2(Aₙ₊₂−2Aₙ+Aₙ₋₂)] by 1−cos(2k)=4(1−cos k)−2(1−cos k)². It starts at 1,−i/2,−3i/16. From n=3 its real part is twice the four-site result. For all n≥2 its imaginary part is −3Cⱼ²/(LU).

## Contact, scaling and the frequency control

Put q=2 for the four-site source and q=4 for the six-site source. Both satisfy

    Σₙ Re Wₙ = 0,    Σₙ₊ n Im Wₙ = −q/2,    n² Re Wₙ → −q/π,

where the middle sum runs over positive lags. For the first two identities use

    Cⱼ²(1/L+1/U) = 2j Cⱼ²/L − (2j+2) Cⱼ₊₁²/(2j+1),
    Cⱼ²/L² = Cⱼ₋₁²/(2j)².

Summing the left side of the first gives 1/2. Summing Cⱼ²(1/L²−1/U²) gives 1/4. The tail follows from Cⱼ∼1/√(πj).

Use smooth compact tests f and a sequence of paths long enough for their full support. The rescaled mesh pairing is

    (πN/q) Σₙ Wₙ f(n/N)
      → −∫₀^∞ [f(t)+f(−t)−2f(0)]/t² dt − iπ f′(0).

Indeed the real sum cancels the constant and leaves a bounded second difference divided by t² at zero, integrable at infinity. The tail limit gives the Riemann integral. The imaginary first moment is absolutely summable, so dominated convergence applies to the odd difference. This is the distribution −1/(t−i0)². Scaling t=n/N is a comparison convention.

There is a microscopic limitation. The periodic Fourier density is continuous because the coefficients are absolutely summable. At π it equals 4 Σⱼ≥₁ Cⱼ²/U > 1/4 for the four-site source by the same sums, and twice that for the other. Continuity across ±π excludes support restricted to [0,π] in the principal frequency interval. A scaling limit with positive frequencies does not give a microscopic positive-frequency assignment.

**2b · Scope.** This proves a time correlation and a finite causal response of a supplied colour instrument. It leaves open the delivery of independent directions, their absolute gains, physical elapsed time, a common spacetime and a geometric stress response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$m.wedge_current"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_wedge_current"
~~~
