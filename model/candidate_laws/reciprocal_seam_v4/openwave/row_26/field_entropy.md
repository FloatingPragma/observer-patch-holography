# A finite number record for the Maxwell entropy variation

**2a · What can C and D compare?** In the [prepared Maxwell field](sky_pair.md) the observers can use their central clock strip to count excitations of specified local modes. Keeping an overflow label yields a finite word. Its entropy derivative captures 99.66% of the leading small-ball answer for the crossed packets. Just recording presence in each mode captures 56.77%. The leading coefficient follows from the clock covariance. No detector gain uses a gravitational or ball entropy fit.

[Numbers](field_entropy.json) · [Calculation](field_entropy.py) · [Checks](test_field_entropy.py) · [Independent ball prediction](first_curvature.md) · [Remaining premises](../GRAVITY_PLAN.md)

C marks T=0, fixes ℓ in the same inverse-frequency units as the two bands and uses |T|<ℓ. D needs the corresponding bearing and delay records in C's frame. On fresh copies use the same signed preparation t=±1/8. In each trial read every number below, including zero and overflow. For any word probability its derivative at zero is exactly (1+t²)[p(t)−p(−t)]/(2t). The reference is measured at zero. Phase erasure kills every signed contrast.

The calculation assumes faithful continuous vacuum and packet response, coherent access to the strip and a joint number detector. The finite part is the outcome alphabet. Resolving these filters to the endpoints, transporting the readings and preparing the amplitudes are **supplied effective-field operations**. There is no identification with a finite v4 archive or a measured proper volume here.

## A detector fixed by vacuum and clock alone

Put s=2 atanh(T/ℓ). For either component F=Eᵧ or B along −x, take J(s)=(dT/ds)² F(T,0). The vacuum correlation 1/[π²(T−T′−i0)⁴] becomes 1/[16π² sinh⁴((s−s′−i0)/2)]. The two components have zero cross correlation by angular parity. For dimensionless frequency x>0 expand

    J(s) = ∫ √D(x) [b(x) exp(−ixs) + b†(x) exp(ixs)] dx,
    D(x) = x(1+x²)/(6π²),      n(x) = 1/(exp(2πx)−1).

Indeed the difference of positive and negative spectral weights follows from the singular terms (s⁻⁴−s⁻²/6)/π². Shifting down the analytic strip by 2πi fixes their ratio exp(−2πx). This gives commutator δ(x−x′) for b,b† and mean number n. Only smeared modes enter the test.

Select the frequency profile h from a *constant local field* through the same clock transformation. With w=(dT/ds)²/ℓ²=sech⁴(s/2)/4,

    h(x) = ∫ w(s) exp(ixs) ds / (2π√D(x)),
    h²(x) = (2π²/3) x(1+x²)/sinh²(πx).

The integral follows by substituting y=(1+tanh(s/2))/2 and using the beta integral. Split [1/512,1] into sixteen bins per octave, then [1,4] into widths 1/16. In each bin I=[a,b] use b_I=∫ᵢ h b dx / √m with m=∫ᵢ h² dx. These 192 disjoint modes per component commute across bins. They have a product thermal reference by Gaussianity, with N=⟨n⟩ᵢ, the h²-weighted mean. Compact smooth strip tests approximate the modes in the vacuum norm. First smooth the bins away from frequency zero, then cut off the resulting rapidly decreasing tests at finite |s|. Finite detector accuracy on actual records needs a separate bound.

## Why the number entropy works even for a coherent change

Write β=log(1+1/N) and q=exp(−β). The vacuum number probabilities are (1−q)qⁿ. On this finite collection of oscillators, the negative log reference is constant plus the sum of β times number. Hence any admitted differentiable entropy variation with finite first moments and the first law has slope Σβ δN. Off-diagonal variations in this basis have zero first-order trace against that operator. The number measurement reproduces this derivative. Joint correlations can change, but the reference surprisal is additive, so only the marginal number probabilities enter the first derivative.

Use M=1+ceil[24/(2πa)] and report min(number,M). For this packet tangent the number probabilities vary as a geometric law with mean slope δN. To see this, the vacuum to two-packet matrix element of a one-mode displacement is the Gaussian vacuum factor times a homogeneous quadratic in its two real arguments, by normal ordering. Averaging the displacement phase removes its traceless part. The remaining term is −δN |α|² times exp[−(N+1/2)|α|²], fixed by the second moment. This is the N derivative of the diagonal thermal characteristic function, multiplied by δN. The same argument does not assert that the varied field is thermal.

**Joint word check.** The same trial can include E and B together, even all six components after a common spatial rotation. The vacuum transverse angular integrals give a multiple of the identity in each electric and magnetic triple and zero between them. Their mutual commutators vanish on this common central strip. Use the same disjoint bins per component. Averaging each mode's displacement phase independently kills *every* mixed quadratic term, leaving −Σⱼ δNⱼ |αⱼ|² times the product vacuum characteristic. Thus even with coherent pair creation, for a word of capped counts c the exact score is

    p′(c)/p₀(c) = Σⱼ δNⱼ [cⱼ−Nⱼ 1(cⱼ<Mⱼ)] / [Nⱼ(1+Nⱼ)].
    E₀[(p′/p₀)²] = Σⱼ (δNⱼ)² (1−qⱼ^Mⱼ) / [Nⱼ(1+Nⱼ)].

The second line follows by independence and subtracting the conditional geometric variance lost in overflow. For a rotated component use the product of the two signed packet direction cosines in δNⱼ. The six-component entropy slope is invariant by orthogonality. The **score variance need not be invariant**. In a rotated frame opposite-axis cancellation of the entropy slope can leave component contrasts. Restricting to two components is justified only in the original aligned frame for the stated entropy tangents. The tests check a rotated joint displacement over two bins, and also replay a coherent pair with two thermally entangled oscillators and their partners before taking the actual capped probabilities.

The conditional excess given overflow is geometric at the reference. Subtracting qᴹ times the geometric entropy H=Nβ+log(1+N) gives the capped entropy. Its slope replaces β by

    β_M = β(1−qᴹ) − M qᴹ H/[N(1+N)].

This accounts for the entropy inside the unresolved sector. A different tangent could redistribute weight within that sector and would need its own check. For a direct readout one can instead sum −log(reference probability) times the measured probability slopes, without assuming a thermal tangent. An absolute error ε in each arm's mean joint surprisal contributes at most ε(1+t²)/t with exact reference. There is no sampling accuracy claim.

## Packet response and independent checks

For the crossed pair let τ=2AₐAᵦ as in the sky comparison. Only Eᵧ contributes. For a constant packet profile δN=2τℓ⁴m. Indeed either sign of the frequency projects a constant amplitude A to Aℓ²√m. Both orders of annihilating the two packets contribute to the number matrix element and the conjugate doubles its real part. Thus the ideal fine-bin coefficient in the small-ball limit is

    ∫₀^∞ 4πx h² dx = 8π²/15,

using 1/sinh²(πx)=4Σⱼ≥₁ j exp(−2πjx). This is exactly the independently normalized leading conformal ball coefficient. It is a limit of derivatives, with no assertion of a finite absolute entropy of the full algebra.

For the actual bands expand exp[−ikℓ tanh(s/2)] in powers of kℓ. After dividing by the constant-field transform its coefficients are Rⱼ(x)/j!, with R₀=1, R₁=x/2 and

    (j+4) Rⱼ₊₁ = 2x Rⱼ − j Rⱼ₋₁

by integration by parts against w. Average this series with k² dk on each band and h² dx on each bin. Denote the two resulting values at ±x by A±, B±. Multiply the constant δN by (A₊B₋+A₋B₊)/2. For parallel axes B along −x adds an equal contribution. For opposite axes it cancels exactly. An electric reading alone therefore fails the reversal control. The two-component derivative suffices for these orientations only.

| ℓ | Finite slope, nats per t | Ball quadrature | Occupancy-only fraction of leading slope |
|---|---:|---:|---:|
| 1/8 | .00005358609 | .00005391073 | .55910 |
| 1/4 | .00081942784 | .00083100501 | .53389 |

**Bounds independent of the quadrature.** In units of the crossed leading slope, the ideal density is g=5πx²(1+x²)/sinh²(πx). The two omitted tails cost <.00311 and <.000001 by sinh(πx)≥πx and x²(1+x²)≤272 exp(x−4) for x≥4.

Within each bin Jensen's inequality gives β≤⟨2πx⟩ᵢ. Taylor's bound on ⟨n⟩ᵢ−n(⟨x⟩ᵢ) is n″(a)(b−a)²/8. Divide by b's minimum absolute n′ and by a for a fractional loss. The overflow loss uses H≤(1+β)N. Together these losses are bounded by

    π(b−a)² [sinh(πb)/sinh(πa)]² / [4a tanh(πa)]
    + exp[−2πa(M−1)] [1+M(1+1/(2πa))] < .00457.

Odd total packet degrees cancel. In every even degree 2 through 18 bound |Rⱼ| by replacing x with b and subtraction by addition in the recurrence. For x≤4 induction gives |Rⱼ|≤2ʲ, so the remaining product tail is ≤2(10ℓ)²⁰/20!. Sum the absolute bounds against each bin's upper mass (b−a)5πb²(1+b²)/sinh²(πa). The interval checks give <.03942 and <.16429 for the two radii. Including all losses gives errors <.048 and <.173 relative to the leading slope. To compare directly to the ball add the [separate ball errors](first_curvature.md) 4/63 and 16/63. The quadrature differences are smaller.

## 2b · What remains

This bounds a specific finite-word entropy derivative against the regional field prediction on one fixed flat comparison. It does not imply equality of the strip and ball algebras or control a change of the region itself. For a gravity inference C and D still need the finite-law access and error budget, the matched regional algebra and vacuum convention, the same boundary completion calibration and fixed proper volume. Any use of the number words in a completion count must include their actual vacuum probabilities and use the same preparation.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.field_entropy"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_field_entropy"
~~~
