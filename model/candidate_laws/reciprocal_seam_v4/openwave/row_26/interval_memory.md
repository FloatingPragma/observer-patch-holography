# A clock interval that retains the earlier pulse

**One interval entropy slope and one matched quadrature can certify the energy of either compact pulse.** The quadrature checks whether the shape really repeats, including when the station receives no shape or sign label. Even *all* the incoming interval entropy slopes alone can miss a 73% increase in energy.

[Calculation](interval_memory.py) · [Expectations](interval_memory.json) · [Tests](test_interval_memory.py) · [Local clock](incoming.md) · [Independent source](compact_current.md) · [Two clock averages](middle_clock.md)

## 2a · Inner's two comparisons

Use the supplied [effective scalar field](../row_28/current_field.md) and the [compact comparison](pulse_curve.md), increasing m, c=ℏ=1, horizon length one. Consider also a hidden lottery of smooth radial pulses. Each has an even primitive H(v) about v=1/2 supported in [.4875,.5125], with H′(v)=h(v−1/2). Forget a fair sign on each displacement of amplitude √t. Derivatives are from the right at the blank. The softened two-sided path gives the same derivatives for the original pulses, taking finite detectors first. D's excess energy per t in static clock units is

    E = π ∫ v 𝔼[H′(v)²] dv = M/2.

At areal radius x let q=√(1−x²), χ=atanh x. Inner uses x=1/4. Its own proper clock qτ labels v=exp(τ+χ)/2=m(1+x). The clock calibration and field gain are held fixed on the blank. The windows [A,B] satisfy .01<A exp(−2χ), B<.99 and B exp(−2χ)<.4875. This keeps the entire test in the prepared diamond, with the other limb absent. The scalar displacement is 2xΦ=H(v). The rescaled clock field ψ̂=qΦ/v has vacuum covariance −1/[4π²(v−v′−i0)²]. Equivalently the station's boosted flat time is u=qm=v exp(−χ), and ψ̂ is exp(−χ) times the canonical field there.

1. On this interval take the [clock number words](current_ball.md#a-finite-word-c-can-count) with both quadratures accessible before counting. Write S for their limiting entropy slope. Use σ=log[(v−A)/(B−v)], f=dv/dσ, K=f/v² and cₓ=π²q²/(2x²). With G(v)=𝔼[H(v)²],

       S(A,B) = cₓ J,      J = ∫ K G dv.

   Indeed on each arm the displacement spectrum uses B₁(ω)=∫ψ̂(v) exp(iωσ) dv, with ψ̂ here denoting the unit shift. The [thermal count limit](compact_current.md#one-central-number-detector) gives 2π∫₀^∞ |B₁|² dω = 2π²∫ f ψ̂² dv by Parseval. Take the derivative on finite words including overflow, refine the bins and then extend the band. The energy integral is finite even for B₁(0)≠0. This is one clock channel. It does not measure the entropy of a whole off-centre ball.

2. On fresh copies fix A=.47, B=exp(χ)/2 and a template H★ before testing. With F=v K H★ measure the bit with effect (1+cos(X/σ₀))/2 for X=∫F ψ̂ dv. Calibrate σ₀² on the blank. Equivalently it is ∫∫[(F(v)−F(u))/(v−u)]² dv du/(8π²) with F extended by zero. The blank contrast is exp(−1/2). The yes slope is

       p′ = −exp(−1/2) q² U /(16 x² σ₀²),      U = 𝔼[(∫ K H★ H dv)²].

Write J★=∫K H★²>0. Cauchy gives **U≤J J★**. Equality forces H to be a scalar multiple of H★ on almost every trial because K is positive throughout the support. Thus E=(J/J★) E★ and every central entropy slope scales by that same factor. This verifies the shape assumption within the stated radial family. Timing, aperture, vacuum and field calibrations still matter.

For finite errors set d=J−U/J★ and C=π√(∫[(v H★′)′]²/K dv), integrated on the support. Project H=a H★+w in the K norm. Then 𝔼a²=U/J★², 𝔼∫K w²=d. Integrating by parts bounds the rms energy inner product of H★ with w by C√d. Taking the reverse triangle inequality and projecting onto H★ in the energy norm gives

    E ≥ [ (√U/J★) E★ − C√d ]₊²/E★.

Use a lower limit on U and upper limit on J for uncertain data. A relative deficit of 10⁻⁶ at J=J★ retains over 99% in both tests. Without bandwidth control an arbitrarily small hidden admixture of rapid oscillations spoils an upper bound.

## What changes even at identical interval entropies?

Choose with equal chances √2 H★ cos θ or √2 H★ sin θ, still forgetting the sign, with θ=π[(v−.5)/b]². The two profiles obey the same smooth support and parity. They preserve G pointwise, hence every S even on clipped incoming windows, while increasing E by π∫v H★² θ′² dv.

| Width b | D's E | Hidden E | Matched p′ | Hidden p′ |
|---|---:|---:|---:|---:|
| 1/80 | 14.20217 | 24.58039 | −.0000818131 | −.0000760290 |
| 1/160 | 28.40433 | 49.16078 | −.0000207480 | −.0000192720 |

An absolute error of 6×10⁻⁷ on each p′ would resolve both contrasts with the stated calibration. These are computed expectations. One bounded quadrature setting requires repetitions and the ideal entropy slope requires a sequence of detectors.

## A lower bound without a template

For a geometric grid aⱼ from .47 to .53 with n gaps Δ in log time, use A=aⱼ(1−ε), aⱼ, aⱼ(1+ε) at B=βaⱼ, β=exp χ, ε=.04/n. All closing events are in the empty interval −.062<τ<.059. Take the second difference in A of (B−A)S/cₓ and divide by aⱼ Z. The positive-part factor (v−A)₊ gives

    Gⱼ = ∫ w(s) G(aⱼs) ds,     w(s) = (ε−|s−1|)₊(β−s)/(Zs²),

where Z normalizes w. Absolute slope error e costs at most 4(β−1)e/(cₓ Z) in each Gⱼ. Take the distance between adjacent square-root uncertainty intervals in place of the absolute jumps below.

    E ≥ π Σⱼ (√Gⱼ₊₁ − √Gⱼ)² / Δ.

Indeed √Gⱼ is the norm of H(aⱼs) over w and the lottery. Bound differences of norms by the norm of the difference, then apply Cauchy in log v. For each s the shifted intervals have disjoint interiors. The summed derivative cost is at most ∫𝔼[(v H′)²] dlog v. For either nominal pulse equality is approached as n grows. On compact subintervals of the nonzero profile the slopes of these smoothed norms converge uniformly to the derivative of |H| in log time. Exhaust the interior and use the upper bound E. For n=128 the 387 slope settings with illustrative e=10⁻¹³ give numerical lower bounds 14.16 and 28.16. The error allowance concerns slope inputs alone.

## 2b · What a separate area or timing test must decide

For a fixed opening A before the pulse and a closing event B in the empty collar,

    ∂τ S = cₓ B/(B−A)² ∫ (1−A/v)² G(v) dv.

This is positive and strictly decreasing for either pulse. A constant gain and offset on S therefore cannot be the change of elapsed proper time at a stationary rate over that collar. The [receipt](interval_memory.json) gives the three slopes for A=.47 and τ=−.1,0,.1. Inner's wide slopes are .00239527, .00269888, .00285614. Narrowing the pulse roughly halves these slopes while doubling E.

The certified source predicts C's weighted entropy difference π E Δ(1/q) on enclosing caps. If the [weighted residuals agree](shell_readout.md), the required shell volume response is η δV=π E Δ(1/q). Under the additional [Middle clock hypotheses](middle_clock.md) and equal clock averages, the strength test is ηP=(2162/165)E/4 on both bands. At fixed geometry both responses vanish despite the same source and detector readings. No proper area change, physical entropy ceiling, absolute η or finite guide implementation follows from the clock entropy alone.

Run .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.interval_memory at repository root.
