# Recovering a shell when the initial estimate is poor

**The [four-frequency inverse](phase_volume.md) has at most one solution on its band, but a numerical iteration can miss it.** On a synthetic shell with radius 1, frequency ratio 1/2 and shift 0, the original forty damped Newton steps failed to resolve the input. The [solver](phase_volume.py) now follows an unsuccessful iteration with two nested scalar searches. The [tests](test_phase_bracket.py) recover this and four further examples within 3×10⁻¹¹ per parameter. The existing [calibration receipt](phase_volume.json) is unchanged.

## 2a · Use ratios of consecutive fringes

Keep the four increasing rim frequencies w and three positive unwrapped angular differences h of the original comparison. Put P=π/2, x=(w−w₀)/(w₃−w₀) and write the four local frequencies as

    y = u + t(P−u)x,     0<u<P,    0<t<1.

Here u is the lowest local frequency and t is the fraction of the remaining band occupied. With ψ(y)=acos(2 cos y−1), the differences d=Δψ(y) must satisfy d₁/d₀=h₁/h₀ and d₂/d₁=h₂/h₁. The radius cancels.

**First ratio.** For fixed u the first ratio increases strictly with t. For fixed positive t it increases strictly with u. To see this, each d is the integral of ψ′(y) over the corresponding x interval times a common factor. That factor cancels. With F=1/(log ψ′)′ from the [uniqueness proof](phase_volume.md#2b--a-finite-inverse), the two log derivatives of the integrand are

    ∂ₜ log ψ′(y) = (P−u)x/F(y),
    ∂ᵤ log ψ′(y) = (P−y)/[(P−u)F(y)].

Both increase strictly with x. The first uses positive decreasing F. The second follows because F is strictly convex and tends to zero at P, so F(y)/(P−y) decreases. The later interval has the larger weighted mean derivative.

At t=0 use the ratios of Δx. At u=P use those of −Δ√(1−tx), since π−ψ(y) is asymptotic to 2√(P−y). Boundary values only bracket the search. If the first ratio exceeds what is possible at u=0, first find the lower limit of u by setting t=1. The admissible u values then form a single open interval ending at P. For each such u the first ratio fixes t by a bracketed root search.

**Second ratio.** Along this continuous curve the second ratio is injective. Two matches would give two solutions after setting r=h₀/d₀, contradicting [four-sample uniqueness](PhaseVolume.lean). It is therefore strictly monotone. Bracket this last ratio to find u, then recover a=t(P−u)/(w₃−w₀) and s=u−aw₀.

## Numerical limits

The fallback checks a positive solution inside the band against the original differences, requiring a maximum residual no greater than 5×10⁻¹² times the largest fringe. This is a numerical consistency test. Near coincident frequencies, vanishing radius or a band edge, small residuals can coexist with large parameter errors. A failed numerical search leaves the reading unresolved. The [local error bounds](phase_precision.md) apply on their stated boxes. The search supplies no radial or angular measurements, phase winding or proper ruler.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase_bracket"
~~~
