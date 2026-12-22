# What an autonomous rolling reference predicts

**2a and 2b · Conditional derivation for Rise.** An observer can compare a free transition phase with the response of a separately prepared, biased transition. In the homogeneous model their instantaneous rates are reciprocal after calibration. A third optical epoch tests the sign and size of a departure from the de Sitter gain law. If the same transition sets the physical clock and a dimension-one scalar sets the same local unit of distance, the inferred closed expansion obeys a Friedmann equation with a cosmological constant and a term proportional to inverse volume.

This is a derivation for the proposed instrument. It supplies no experimental readings. In particular the OPH [two field readings](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1043) concern a quiet field, and the [common scalar calibration](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1995) requires comparisons of centres, dilation and interval units. Neither theorem forces the rolling equation or the coupling below. The latter proposition's exact de Sitter conclusion cannot be invoked throughout a nonzero dust history.

## Assumptions and normalization

Use a unit optical cylinder with two-sphere sections. The label η is an angular time inferred from propagation in the proposed optical description. To compare homes 0 and 15, match their pulse events and calibrate the conversion of each home's active counts to η. Comoving comparisons require an identified correspondence between their epochs. A numerical integration step by itself gives no physical elapsed time.

A real scalar with canonical kinetic term in three spacetime dimensions has inverse-length weight 1/2. Its square has frequency units and its sixth power has action-density units. The conformal curvature coupling is (d−2)/[4(d−1)] = 1/8 for d = 3. The scalar curvature of this cylinder is 2. One local classical Lagrangian density in optical units is

    ℒ = (χ′² − |∇χ|²)/2 − χ²/8 + χ⁶/8.

Primes denote optical derivatives. Variation gives

    χ″ − Δχ + χ/4 = 3χ⁵/4.

The powers have a dimension and conformal motivation. The focusing sign, field normalization, homogeneous preparation, absence of other interactions and autonomous evolution without probe backreaction are choices. With a coefficient λχ⁵ the constant 1 in the first integral for r below becomes 4λ/3. A field rescaling can normalize a positive λ only with a corresponding change of the clock coupling. The potential is unbounded below. This classical reference supplies no stable quantum vacuum for the sextic theory. Using it alongside a quiet field requires keeping their roles and disturbance budgets separate.

On a homogeneous interval with χ ≠ 0 set

    Ω = μχ²,    r = χ⁻²,    g = Ω⁻¹ = r/μ,    μ > 0.

Here Ω is phase per optical angle and g is the predicted reciprocal response. Use one fixed transition unit. Choosing a different common frequency scale rescales inferred lengths and curvatures.

## Two readings of one gap

Write a two-level generator in the convention (B σₓ + Ω σ_z)/2, with signed bias B per optical angle. The following predictions require that the same opening and trigger history give the same gap in each preparation. A matched repeat, a separately available probe, and two incompatible measurements on one spin are different experimental resources.

* **Ramsey.** Prepare X = 1 and set B = 0. The transverse quadratures obey X+iY = exp(i∫Ω dη). The phase increment per optical width Δ is the interval mean of Ω. Single-axis readout leaves a branch ambiguity. Both quadratures and a phase-unwrapping bound, or independent shorter intervals, are needed to identify a multi-cycle increment.
* **Biased response.** Prepare Z = 1, X = 0 and hold B ≠ 0. For constant Ω and κ² = Ω²+B², X = BΩ(1−cos κΔ)/κ² and 1−Z = B²(1−cos κΔ)/κ². Hence (1−Z)/(B X) = g whenever X ≠ 0. A full return gives 0/0. These are expectation values estimated from outcome frequencies. They require separate axes or a calibrated joint readout.

For variable Ω the Bloch equations give X′ = −ΩY and Z′ = BY. Thus

    (Z_initial − Z_final)/(B ΔX) = ∫ g dX / ΔX.

For piecewise constant steps the right side is Σ gⱼ ΔXⱼ / Σ ΔXⱼ exactly. For monotone X the answer lies within the range of g. Otherwise the deviation from g at the interval centre is bounded by sup |g′| Δ/2 times the total variation of X divided by |ΔX|. Inverting the mean Ramsey rate gives the harmonic mean of g, also within its range. A long changing-gap trial need not give equality. An apparatus that alternates rotations about separate axes requires its own transfer calculation.

If the errors in the differences are bounded by ε_Z and ε_X and Q denotes the true biased ratio, its absolute error is at most

    (ε_Z/|B| + |Q| ε_X) / (|ΔX| − ε_X),     |ΔX| > ε_X.

For an unwrapped Ramsey rate with fractional error at most δ < 1, the inferred reciprocal has fractional error at most δ/(1−δ). A transverse vector of length A measured within Euclidean error e < A has angular error at most arcsin(e/A). Add endpoint angular errors before dividing by Δ. These bounds assume the bias and optical width are calibrated. For M estimates of ±1 means with n independent trials each, simultaneous errors at most √[2 log(2M/α)/n] hold with probability at least 1−α by the bounded-variable tail inequality and a union bound. Shared disturbances or a single outcome per setting require a different uncertainty analysis.

Agreement tests the response law. To use τ′ = Ω as proper clock and g as the gain of the **same** dimension-one field, check a transported transition against a local reference and a calibrated scalar response at matched events. Reading a bias ratio from a spin with this Hamiltonian alone cannot establish that coupling.

## Exact homogeneous evolution

Multiply the homogeneous equation by 2χ′. Then

    E = χ′² + χ²/4 − χ⁶/4                         is constant,
    r′ = −2χ′/χ³,                  r′² = 1 − r² + 4E r³,
    r″ + r = 6E r².

The last identity follows by differentiating χ⁻² twice and substituting the field equation, so it holds through a turning point without dividing by r′. The sign of χ is invisible in both gap readings. A value of E fixes neither the direction of motion nor, in general, the branch.

Assume in addition the [round optical bulk transfer](../unison/round_screen/LATITUDE.md) and the physical gain calibration. Locally the leading dimension-one covariance has the usual reciprocal squared optical interval multiplied by gᵢgⱼ. One common physical coefficient then gives the metric in transition units

    ds² = a²(−dη² + dΩ₃²),      a = 1/g = μ/r,      dτ = a dη.

The extra angular direction and the common scalar normalization are premises here. The rolling magnitude alone supplies neither. Dots below denote τ derivatives. Direct substitution gives

    H = ȧ/a = −r′/μ,
    H² + 1/a² = 1/μ² + 4Eμ/a³,
    ä/a = (1 − 2E r³)/μ².

These are the closed 3+1 Friedmann equations with Λ = 3/μ² and an effective pressureless density ρ = 3Eμ/(2πG a³) in units c = 1. The coefficient is determined by the preparation and the transition scale. The power three follows from this oscillator and this gain map. Interpreting it as material dust would require further evidence for clustering, stress, transport and coupling to other probes. No Newton constant is measured by this identity. A scalar conformal factor cannot by itself predict the [tidal shear of an isolated source](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2791).

For comoving signals of fixed optical separation, successive pulses traverse the same angular interval, so their proper spacings have ratio a_receive/a_emit = r_emit/r_receive in the infinitesimal limit. For finite packets integrate μ/r over the two matched optical windows. This is a held prediction only if the signal path, clocks and emission standard are independently identified. Expansion of distances at fixed optical separation and growth of the observed region are separate comparisons.

## A finite comparison at three epochs

The [six-setting argument](../unison/round_screen/CHORDS.md) allows any two positive homogeneous gains at independent epochs to determine a positive candidate curvature. Keep a further epoch out of the calibration. For optical labels u < x < v with L = v−u < π let

    S(x) = [sin(v−x) r(u) + sin(x−u) r(v)] / sin L,
    G(x,s) = sin(min(x,s)−u) sin(v−max(x,s)) / sin L.

The derivative of G in x jumps by −1 at s and G vanishes at both ends. It follows that

    S(x) − r(x) = 6E ∫ᵤᵛ G(x,s) r(s)² ds,
    W(x) = ∫ᵤᵛ G(x,s) ds = cos(x−(u+v)/2)/cos(L/2) − 1.

Thus for E > 0 and 0 < m ≤ r ≤ M, the gap lies between 6E m² W and 6E M² W. For E < 0 the sign reverses. For E = 0 the gap vanishes exactly. At the midpoint W = sec(L/2)−1, approximately L²/8 for small L. The same sign test uses g without knowing μ. To test the magnitude, fix E and μ from independent preparation data or earlier readings. A second-order fit to the very three epochs being tested would consume the contrast.

If each inferred r differs by at most ε, the contrast changes by at most [1+sec(L/2)] ε. An optical time error ≤ δ_η at each sampled point adds sup |r′| δ_η to ε when comparing against the assigned epochs. For a residual |r″+r−6E r²| ≤ b, add bW to the predicted gap allowance. Short intervals suppress the signal quadratically. Near π endpoint interpolation is ill conditioned. An unresolved sign leaves the competing histories open.

## Branches, errors and stability

Put F(r) = 1−r²+4E r³. For E > 0 its interior minimum is at 1/(6E), where F = 1−1/(108 E²). Write E₊ = 1/(6√3). Decreasing r means expansion.

* At E = 0 the nonzero branch has r = sin(η−η₀) on its positive interval and a = μ cosh((τ−τ_b)/μ). The zero solution χ = 0 has no ticking transition.
* For 0 < E < E₊ there are two positive roots. Below the smaller root there is a bounce at minimum a. Above the larger there is expansion from a = 0 followed by recollapse. Only the first region reaches a future de Sitter end.
* At E = E₊ the double root r = √3 permits a static solution and branches asymptotic to it. The static solution is unstable since a homogeneous perturbation obeys δr″ = δr to first order.
* For E > E₊ an expanding branch goes from zero scale to a de Sitter end. Negative E instead gives a bounce with negative effective density. Time reversal exchanges future and past ends.

At a future end r → 0 with r′ < 0, the remaining optical interval y = ∫₀ʳ F(s)⁻¹ᐟ² ds is finite. Taylor expansion gives r = y−y³/6+Ey⁴/2+O(y⁵). Hence H → 1/μ and τ = −μ log r + constant + O(μr²), whereas |χ| grows as y⁻¹ᐟ². For r²+4|E|r³ ≤ d < 1 the absolute error in μH from 1 is at most (r²+4|E|r³)/(1+√(1−d)). The dust contribution relative to the vacuum term in the first Friedmann equation is 4E r³. These are asymptotic statements. A finite register cannot follow a diverging gap or prove an infinite future by iteration. At a zero of χ with E > 0, a instead behaves as (9Eμ)¹ᐟ³ |τ−τ₀|²ᐟ³. The reciprocal response and the inferred spacetime curvature diverge there.

On a compact optical interval a perturbed reference with residual f = χ″+χ/4−3χ⁵/4 obeys E′ = 2χ′ f and r″+r = 6E(η)r²−2f/χ³. Thus |ΔE| ≤ 2 sup |χ′| ∫|f|. For two paths bounded by |χ| ≤ C the maximum norm error in (χ,χ′) over duration T is bounded by exp[T max(1,1/4+15C⁴/4)] times the opening error plus the integrated residual difference inside the same factor, by the first-order equations and Grönwall's inequality. On a common sign branch with |χ| ≥ c > 0, converting the field error to r costs at most 2/c³. A stepwise implementation needs a truncation, quantization and disturbance bound on its actual interval.

Spatial gradients supply f = Δχ at each site. Linearizing about a homogeneous trajectory gives angular perturbations

    δχℓ″ + [ℓ(ℓ+1)+1/4−15χ⁴/4] δχℓ = 0.

Near the runaway the leading powers are y⁻³ᐟ² and y⁵ᐟ². The growing component includes a shift of the singular time and can grow relative to the homogeneous reference as 1/y. Convergence of the inferred homogeneous H does not ensure synchronization under perturbations. Agreement of different homes, persistence of the gap calibration and a common optical chart all need checks before applying the homogeneous result to their records.
