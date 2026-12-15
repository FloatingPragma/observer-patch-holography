# Weighing a compact field pulse on two clock intervals

**Two independent readings give the same total energy ratio, 2.** C compares regional entropy at R and 2R. D measures local velocity correlations across the source. A finite count detector on C's clock gives **1.999938** in ideal expectation. The packet has zero total momentum and disperses at light speed. Its energy is the rest-frame energy of a prepared collection of waves. This provides a control for the [relative weight proposal](relative_weight.md). No catalogue particle or gravitational pull has been measured.

[Guide contacts](../row_28/guide_current.md) · [Field construction](../row_28/current_field.md) · [Entropy theorem and rim convention](current_ball.md) · [Calculation](compact_current.py) · [Numbers](compact_current.json) · [Checks](test_compact_current.py)

## 2a · One preparation, two readouts

Use the canonical flat field ψ of the independent angular guides, c=ℏ=1. Set T=m−m★ with m★=1/2. C uses the central line, D compares translated copies in that frame. Take R=1/40. The wide and narrow packets have b=R/2 and R/4 respectively. On each preparation displace the field by either sign of √t times the radial solution w with equal probability, forgetting the sign. Compare with vacuum at t=0. All changes below are right derivatives in t. Define

    g(r) = b⁻² exp[1−1/(1−r²/b²)] inside r<b, zero outside,
    h(T) = T g(|T|),      w(T,r) = ∫[T−r,T+r] h(v) dv / (2r).

This is the angular average of the common pulse h(T−ν·r). The [coherent control](current_ball.md) uses 2π times its compact primitive, possible because h is odd. The central waveform is h. The zero field and initial time derivative g follow by differentiating the endpoints. At any time the support lies in ||T|−r|≤b. The wave passes through the centre, then leaves. Its spatial centre never moves.

C and D need the supplied field limit, local quadratures, common clock and spatial settings of that construction. For a finite guide check, the four taps on each of two 24-home paths read both signs at lags 0 through 4 as in the [return test](../row_28/guide_current.md). The only nonzero imaginary contact at positive lag is −1/2 at one sweep. Applying it to the pulse primitive gives the centred difference with step Δ=b/n. At a common Δ=1/10240 the estimates πΔ Σ h² for the two energies are 28.3972 and 56.7519. Freezing the contact gives zero. This checks the response kernel, with no claim of a finite implementation of the full field apparatus.

**D's pressure and energy.** In the flat field, on the initial slice, the improved stress of the [scalar action](../row_28/current_field.md) has energy density g²/2, pressure g²/6 in every direction and zero flux. For example the pressure receives −∂²_T(w²)/6=−g²/3 from the improvement. D can estimate g² from the excess of two time derivatives of the smeared correlation at equal positions, taking the coincidence limit after vacuum subtraction. With that velocity variance,

    M = 2π∫ r² g² dr,       I = 2π∫ r⁴ g² dr.

Doubling the inverse width doubles M and halves I. The four-vector of the **mean** energy and momentum is (M,0) per unit t. This uses the free field's conserved energy above vacuum. A random mixture of coherent waves has no sharp mass eigenvalue. The numbers use inverse chart length. The physical duration and conversion to eV remain open.

**C's entropy.** Write Y(S,d) for the vacuum-subtracted entropy slope on a flat ball of radius S at T=d. For S>b+|d| there is an open gap to the rim. The [untagged regional theorem](current_ball.md#two-independent-routes-to-the-derivative) then gives

    Y(S,d) = π[S M − (I+M d²)/S].

Indeed conservation and tracelessness give (∫r² T₀₀)″=2∫Σᵢ Tᵢᵢ=2M by two integrations by parts. The first derivative vanishes at release. Independently, with f(T)=[S²−(T−d)²]/(2S), the same answer follows from the central field variance alone,

    Y(S,d) = 2π²∫[d−S,d+S] f(T) h(T)² dT.

The equality follows by evenness and the definitions of M,I. This formula has an independent detector interpretation below.

| Quantity per t | Wide | Narrow |
|---|---:|---:|
| D's integral M | 28.40433 | 56.80867 |
| C's Y(R,0) | 2.08599 | 4.38930 |
| C's Y(2R,0) | 4.38930 | 8.88726 |
| [2Y(2R,0)−Y(R,0)]/(3πR) | 28.40433 | 56.80867 |
| Same estimator from finite counts | 28.40035 | 56.79894 |

The estimator stays exact at d=R/4 for the ideal detector. At d=3R both windows instead see vacuum. The pulse is outside even the larger diamond and the 4R check still sees it. At d=0 the independent 4R and 16R windows pass the [regional moment test](relative_weight.md#removing-the-profile). Errors bounded by e₁,e₂ in the two slopes cost at most (e₁+2e₂)/(3πR) in M. Only ratios remove the common unit.

## One central number detector

Set s=2 atanh((T−d)/S), so f=dT/ds. For the [clock field](current_ball.md#a-finite-word-c-can-count) fψ, the coherent mode shift per √t at frequency x>0 is ±B(x)/√x, where

    B(x) = ∫[d−S,d+S] h(T) exp(ixs) dT.

Thus the limiting number entropy slope is 2π∫₀^∞ |B(x)|² dx, equal to the central variance formula by Parseval. This channel suffices here because the pulse is radial. A translated or anisotropic excitation needs a separate check.

Use d=0. In each band J of width 1/16 from 1/16 to 96 count the normalized mode √x/√(∫ⱼ x dx), including an overflow label at L=1+ceil(36/(2π inf J)). Every launch contributes one 1,535-entry word. The reference mean is N=∫ⱼ x/(exp(2πx)−1) dx / ∫ⱼ x dx. Its shift is |∫ⱼ B dx|²/∫ⱼ x dx. Multiply by the [geometric entropy derivative](field_entropy.py) for min(number,L). Reference independence makes this sufficient at first order. At fixed positive finite frequency limits the sum converges to the integral by shrinking the bins and raising L. Then extend the limits by square integrability. Counting once per band requires access to both quadratures before the number measurement.

The table uses quadrature with 112 nodes over the positive half of the pulse, checked with 184. These are theoretical expectations, without a statistical error claim. High-frequency reference populations can be extremely small. The displayed derivative takes t down to zero before refining the instrument. Neither a finite sampling budget nor an identified delivery of these modes by catalogue defects follows.

## 2b · Testing the same pulse with a curved ruler

Independently assume the de Sitter reading A=m, horizon length one, with the same field and the same [static slice](current_ball.md#2b--the-same-test-on-three-candidate-caps). Put q(a)=√(1−a²) at areal radius a. The corresponding flat diamond has S=a m★/q, d=m★/q−m★. All three choices a=1/4,3/8,1/2 enclose both pulses. Substitution gives

    aYₐ/(2π) = E − q(a) N₀,    E=m★ M,    N₀=E+I/(2m★).

These two coefficients are also ∫q δTₙₙ dV and ∫δTₙₙ dV on the static slice by the [cap kernel](cap_curvature.md) at two radii. E is the energy for translations of the central static clock. The checks propagate the wave independently and integrate its improved stress on that tilted slice. The first two clock intervals predict the third. E is 14.20217 and 28.40433 respectively. Applying the flat finite-difference rule directly to the areal radii 1/4,1/2 overestimates both by more than 8%.

**Spatial consequence if the area premise holds.** Write the spherical radial response (da/dℓ)²=q²−2t μ(a)/a on the reference rest slice with proper radius ℓ. At a fixed areal rim, δV₃=4π∫₀ᵃ x μ(x) dx/q(x)³. Holding proper volume fixed instead gives −δArea=2q(a)δV₃/a. If the independent balance Y=−η δArea holds with the same positive η at two apertures u<v, subtracting them forces

    ∫ᵤᵛ x μ(x) dx/q³  /  ∫ᵤᵛ x dx/q³  =  E/(4η).

This uses d(1/q)/dx=x/q³. It fixes an annular mean. Varying both rims continuously would fix μ throughout the empty region. The flat calculation q=1 separately gives the mean with weight x and value M/(4η) by the two-radius combination. Neither uses a lapse equation.

**Prepared domain.** For the [two-sided preparation](pulse_curve.md), restrict the full shell to −.20≤τ≤.13. The [updated clock and bearing comparison](../row_27/pulse_window.md) gives launch times for both time orientations. The longer window below concerns the analytic support alone.

**Held clock, ray and release predictions.** The material vanishes throughout 1/4≤a≤1/2 and |τ|≤.20 in central static time τ=log(mq/m★). Indeed the two arguments of the primitive are m★[exp(τ±atanh a)−1], on opposite sides beyond the support of h. This supplies a vacuum window despite the expanding wave. To infer motion require a common static spherical exterior there, no other excess sources, and the [independent directional vacuum balances](../row_27/exterior.md#what-two-directions-give) with the same cosmological subtraction. They give constant μ and lapse proportional to √F with F=q²−2tμ/a. They are additional hypotheses. At fixed gain the [field interval](ball_metric.md) stays unchanged.

Let Inner and Outer mark the two rims. Under the common geodesic and null calibration, two nearby outward pulses give arrival-to-emission spacing ratio Z=√(F(v)/F(u)). For a fixed launch angle θ, sin θ_out=(u/v) Z sin θ by conservation of angular momentum and frequency. At u=1/4, v=1/2 the predicted logarithmic change of Z is 8μ/5. For sin θ=1/2 the reference travel time is at most [atanh(v)−atanh(u)]/√(3/4)<.340. Launch near τ=−.18 to fit both trials in the window. Releasing a probe locally from rest gives d²a/dτ_probe²=−F′/2=a−t μ/a². The **inward correction** is four times larger at Inner than Outer, after removing the vacuum expansion. A lapse multiplied by exp(t λa) preserves every spatial reading and changes δlog Z by λ(v−u). The test checks this ambiguity.

The conditional comparison requires measured area, common clocks for the material and the ray, the independent vacuum balances and freely falling probes. These are open. It does not identify a photon or particle, a universal coupling, or an unexplained galactic source.

Run from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.compact_current`. The adjacent test checks the propagated stress, clock estimates, controls and static exterior formulas.
