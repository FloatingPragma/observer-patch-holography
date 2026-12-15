# Can a v4 return supply the current used in the angular measurement?

**Yes, on two prepared colour paths.** Four holders on each path compare two signs. Their answers give both the long tail and the short contact of a positive-frequency current in the scaling limit. The inverse square here relates a correlation to elapsed sweep count. No spatial force has been measured.

[Sample of rates](guide_current.json) · [All lags](guide_current.py) · [Checks](test_guide_current.py) · [Finite sums in Lean](GuideCurrent.lean) · [One-path version](wedge_current.md) · [Scalar limit](current_field.md)

## 2a · Which signs do the holders compare?

Use two copies of a supplied open path with fixed compensating exterior, zero internal flux and background colour 1 at every home. Colours 1 and 2 carry the same electric charge. A serves pairs 01,23,… then B serves 12,34,… . One complete sweep costs each holder two continuing records including waits, matched from release. Use 4H+8 homes numbered from zero for a maximum of H sweeps. The four taps start at 2H+2. Here H=770, so holders 1542 through 1545 on each path take the readings. The front cannot encounter an end before a reading. These are prepared experiments, independent of the archived slice.

Call the background Ω. Let Xᵢ flip the two colours at tap i and use Yᵢ with Y|1⟩=i|2⟩. On the first guide prepare the marked profile E, on the second D. Write X(f)=Σ fᵢXᵢ.

    E = (1,1,0,0)/√2,       D = (1,1,−1,−1)/2,
    launch = [Ω + X(f)Ω]/√2.

Each tap takes one terminal sign on fresh copies. A common colour phase reference, launches and choice of sign are supplied. All attempts count. The outgoing one-mark amplitude at that tap equals

    2 p(Xᵢ=+) − 1 + i [2 p(Yᵢ=+) − 1].

Only the blank and the mark at i have identical records elsewhere in this comparison. Multiply the four complex answers by the real launch weights and sum. Call the returns Aₙ and Bₙ at sweep n. The product Wₙ=AₙBₙ on independent paths is the ordered comparison ⟨J(n)J(0)⟩ on the blank, where J=X(E)⊗X(D). Indeed the blank is invariant and J creates the two launched profiles from it. Opposite operator order gives W₋ₙ=Wₙ*. These two orders use the same nonnegative waiting times.

## What fixes the return without a fit?

The [registered turn](../../SPEC.md) acts in this sector as aI+b Swap with a=(1−i)/2 and b=(1+i)/2. Group sites by A pairs. In cell momentum k the sweep is F=(aI+b Sₖ)(aI+b X), with X the exchange matrix and Sₖ its version with off-diagonal entries exp(∓ik). The trace is −i(1−cos k) and the determinant is −1. For the even cell vector (+) the resolvent entry is

    ⟨+|(I−zF)⁻¹|+⟩ = [1+z(b+a cos k)] / [1−z²+i z(1−cos k)].

Average over the circle, weighting by 1 for E and by 1−cos k for D. Near zero the mean of the reciprocal denominator is 1/[(1+iz)√(1−z²)] by the cosine integral. The power series with coefficients Aₙ and Bₙ are therefore

    A(z) = b + a(1+z)/√(1−z²),
    B(z) = b − b(1+z)(1+iz)/z + b(1+z)√(1−z²)/z.

The apparent pole cancels. For Cⱼ=binom(2j,j)/4ʲ one gets Aₙ=a C⌊ₙ/₂⌋ at n≥1. For j≥1 the B coefficients at 2j and 2j+1 are −bCⱼ/(2j−1) and −bCⱼ/(2j+2). Multiply coefficients at **equal lags** to get

    W₀ = 1,                       W₁ = −1/4 − i/2,
    W₂ⱼ = −Cⱼ²/[2(2j−1)],         W₂ⱼ₊₁ = −Cⱼ²/[2(2j+2)].

Finite propagation makes these infinite-path coefficients exact through H. The computed signs agree with this formula within 10⁻¹² at all 771 stops. Independent checks use the full registered sector through sweep 5 and a finite Fourier sum through 64. Applying fixed weights (1,2,1)/4 to adjacent stops leaves a maximum relative deviation .000514 or less from −1/(πn²) over n=64,…,769. This smoothing is unnecessary for the proof.

**Controls.** Two E profiles give a purely imaginary tail of order 1/n. Frozen turns give 1 at every stop. Reversing the Y reference on both paths keeps the real tail and reverses the frequency orientation. Only the first lag distinguishes the latter in the ordered result.

## 2b · Why the short lags matter

The real symmetric sum through |n|≤2j+1 is CⱼCⱼ₊₁. The [Lean proof](GuideCurrent.lean) telescopes adjacent pairs given the coefficient recurrence. The bound (2j+1)Cⱼ²≤1 follows by induction. Thus the entire real sum vanishes, even though the finite sum through 769 is .00082732. The signed imaginary first moment is −1. Dropping lag one loses both identities.

For a smooth compact test f and N sweeps per chosen delay unit, the limit is

    πN Σₙ Wₙ f(n/N)
      → −∫₀^∞ [f(t)+f(−t)−2f(0)]/t² dt − iπ f′(0)
      = ⟨−(t−i0)⁻², f⟩.

To see this, use the exact zero sum to subtract f(0) on the real part. The resulting second difference divided by t² is bounded at zero and integrable at infinity. The factors n² Re Wₙ are bounded and tend to −1/π by Cⱼ∼1/√(πj). Cut off near zero and infinity, apply ordinary Riemann sums between the cutoffs, then remove both bounds. Only lags ±1 contribute to the imaginary difference. Use paths long enough for each test's support before subtracting the constant in the proof. No physical infinite waiting time is assumed in a finite comparison.

The distribution is the limit of ∫₀^∞ ω exp(−iωt−εω) dω as ε decreases to zero. This identifies the frequency sign in the limit. [Finite frequency windows](guide_spectrum.md) test it with two clocks. [Local pulse timing](../row_27/angular_pulse.md) tests why an ordered correlation alone gives no independently timed radial delivery.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$m.guide_current"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_guide_current"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_28/GuideCurrent.lean)
~~~
