# Modular time on one line of the quiet cylinder

**2a · Conditional field result.** On a fixed comoving line, choose an optical interval (0,π). For the quiet conformal Gaussian field on the screen, the forward modular parameter on that interval is

    2π u = log tan(η/2)

up to a choice of origin and orientation. The Gaussian bulk field, if reconstructed, gives exactly the same parameter on a comoving line. The result holds already for the screen. It uses neither joint value and slope modes at one energy nor a Gaussian assumption about the unsummed Wick square.

**2b · Conditional geometric result.** Suppose calibrated comoving clocks read these modular increments in proper units and matched optical signals give a common round chart. For an interval of length π this gives a de Sitter metric. Other widths give other measured distance laws. A neighbouring mirror tests the width, even though a single line has the same thermal kernel in its own modular coordinate for every width.

The [OPH expansion argument](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1907) uses a current on a flat optical line. Here the spatial optical metric is round. The following derivation checks the interval action directly and gives a different geometric test.

## Which algebra has this clock?

Use dimensionless optical time η = t/R on the covering cylinder of radius R. Choose one fixed spatial direction. Work with real smooth time tests of compact support in an interval shorter than 2π. Let F be either of the following centered Gaussian fields restricted to this line.

* The screen field √(4πR) φ has scaling dimension Δ = 1/2.
* The bulk field 2πR Φ has Δ = 1, conditional on the Gaussian bulk reconstruction.

At equal spatial address the [ordered cylinder kernels](LATITUDE.md#the-ideal-comparison) give, with z = exp[−ε−i(η−η′)],

    screen     √z/(1−z) = Σ_{l≥0} exp[−(l+1/2)(ε+i(η−η′))]
    bulk       z/(1−z)² = Σ_{n≥1} n zⁿ.

Use the indicated branch on the time cover. In both cases the boundary kernel as ε decreases to zero is

    KΔ(η−η′) = [2i sin((η−η′−i0)/2)]^(−2Δ).

The line means a limit of time-smeared measurements. At fixed angular bandwidth first narrow a unit-integral positive angular average to the station. Then remove the bandwidth. By Cauchy–Schwarz the angular projector between two such averages is bounded by its same-point diagonal. The series above grows at most linearly in frequency before smearing. Smooth time tests give faster than polynomial decay. These bounds justify the limit for each fixed list of tests and, by Gaussian pairing, its joint moments. The [Arc estimate](CONVERGENCE.md#conversion-to-the-cylinder) concerns whole fixed bands. It must be taken first for each finite angular approximation. The argument never requires an unsmoothed point reading on a finite mesh.

Take the Weyl operators exp(iF(f)) for real interval tests f in the cyclic representation of their restricted Gaussian expectation. Take their von Neumann closure. This specifies the algebra for the modular assertion. It is a line algebra. It need not equal a full spacetime diamond algebra. A commuting journal with a faithful probability law has trivial modular automorphisms. The [private append hand](../SPEC.md) has a separate finite reference and the [driven pulse hand](CLOCK_LIMIT.md) is a proposed operational comparison.

## Why the interval action is modular

Let I = (a,b), c = (a+b)/2 and d = (b−a)/2 with 0 < d < π. Define

    x(η) = log[sin((η−a)/2)/sin((b−η)/2)],
    w(η) = dη/dx = [cos(η−c) − cos d]/sin d.

The interval maps increasingly onto the whole real x line. Equivalently tan((η−c)/2) = tan(d/2) tanh(x/2). These formulas follow by expanding the two sines. They imply

    sin((η(x)−η(y))/2) = √[w(η(x)) w(η(y))] sinh((x−y)/2).

Consequently the transformed field J(x) = w(η(x))^Δ F(η(x)) has the stationary ordered kernel

    kΔ(x−y) = [2i sinh((x−y−i0)/2)]^(−2Δ).

The boundary prescription follows by analytic continuation from the lower half-plane on the increasing coordinate, including the diagonal distribution. The nonzero Jacobian maps compactly supported tests in either coordinate bijectively to tests in the other. This change of density does not change the generated algebra. The modular action transports the field **with** this weight. A shift of the original times alone would generally change the two-point function.

Here is a check of the thermal condition and its normalization. Let αₛ send J(x) to J(x+s). The ordered pairing of a first test with the translated second has kernel kΔ(x−y−s). It is analytic for 0 < Im s < 2π. At the upper edge the sign change of sinh gives precisely the reversed pairing kΔ(y+s−x) for real s, with the reversed boundary prescription. For Δ = 1/2 this sign change is essential. Both fields obey the ordinary bosonic Kubo–Martin–Schwinger condition.

Indeed for Weyl operators of tests f and g the expectation of the first times the translated second is

    exp[−K(f,f)/2 − K(g,g)/2 − K(f,gₛ)],

where K is the ordered pairing of J. Smearing gives continuous strip boundaries. The mixed pairing is bounded on the strip by continuity on compact real parts and exponential decay at large real parts. Its exponential thus supplies the bounded analytic interpolation, and the upper boundary interchanges the two operators. Weyl multiplication and linearity cover the algebraic span. The translations are unitarily implemented and strongly continuous in this representation by continuity of the smeared kernel. Uniformly bounded strong-star approximation of the von Neumann algebra by that span extends the boundary condition. For example, the two boundary errors are bounded uniformly in real s by the vector errors on the cyclic vector for the approximants and their adjoints, using invariance and Cauchy–Schwarz. The strip maximum principle then gives the extension inside.

The cyclic vector is separating here. If A annihilates it, for an entire analytic element B and arbitrary C the thermal identity gives

    ⟨C* A B⟩ = ⟨α_{−2πi}(B) C* A⟩ = 0.

Gaussian convolution in the translation parameter supplies a strongly dense set of analytic B. Thus A vanishes on a dense set. By the uniqueness of modular automorphisms for a faithful normal state, translation by 2πu gives the modular flow in the forward convention. With the opposite sign convention reverse u. This agrees with the [half-line normalization used by OPH](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1991). In particular I = (0,π) gives x = log tan(η/2) and w = sin η. The construction determines the flow **once the interval is specified**. No step picks its endpoints.

The [delayed product](CLOCK_LIMIT.md#a-wrong-delay-that-passes-the-central-test) at any delay D in (0,2π) measures a quantity proportional to x on its overlap I = (0,2π−D), since sin((2π−D−η)/2) = sin((η+D)/2). Every delay thus gives an interval clock with its own normalization in the ideal limit. This explains the ambiguity of a central test. An antipodal transit selects the special width only when the apparatus uses that transit as its delay.

## What matched geodesic clocks would imply

Assume a common optical cylinder of unit spatial metric γ with fixed comoving station addresses, balanced isotropic first arrivals in all required directions, and a smooth Lorentzian metric describing those signals. Testing both signs of every optical unit direction kills the time-space cross terms and sets the spatial form proportional to γ. Write

    g = W(η,y)^(−2)(−dη² + γ).

Assume each comoving station assigns proper duration dτ = 2πL du = L dx for some positive constant L on its chosen interval. Initially allow L, c and d to vary by station. Then W = dη/dτ = w/L.

On a connected common domain, freely falling fixed-address stations imply spatial constancy of W. Their spatial geodesic equation contains Γⁱ₀₀ = −γⁱʲ ∂ⱼ log W. Alternatively, equality of the calibrated rates at three distinct common optical labels modulo 2π suffices for the observed stations. The difference of two proposed W functions is a constant plus a sine and a cosine, with at most two distinct zeros per period unless it vanishes identically. For W = A + B cos η + C sin η one has B² + C² − A² = 1/L². The coefficients fix L, d and c modulo the time period. Equality on a sparse station set alone supplies no interpolation between stations.

Use the interval midpoint as the zero of the resulting proper coordinate. Inverting x gives

    g = −dτ² + S(τ)² γ,
    S(τ) = L [cosh(τ/L) + cos d]/sin d.

Thus for d = π/2 the scale is L cosh(τ/L). This is global de Sitter in closed slicing on the indicated domain, in 2+1 dimensions for γ on S² or 3+1 dimensions if the round S³ reconstruction and clock identification extend off the equator. The latter requires separate evidence. The closed slicing contracts before the midpoint and expands afterward. The flat-chart constant expansion criterion cannot simply be transferred to this chart.

## A comparison using a neighbouring mirror

In the ideal optical chart let a comoving mirror at fixed angular separation χ reflect a marked pulse promptly. The sending station records emission and return. Their proper midpoint is τ and half their proper difference is Dχ(τ). No synchronization with the mirror is needed. Require a verified direct route, known turnaround and both marks inside the interval.

**Finite separation.** Put U = τ/L and v = Dχ/L. The two optical times correspond to x = U ± v and differ by 2χ. Substituting the inverse tangent formula above gives

    sin d sinh v = tan χ [cosh U + cos d cosh v].

Take 0 < χ < min(d, π−d). On the antipodal-width clock sinh v = tan χ cosh U. In particular, with F(U) = sinh v(U), reserve a third echo for the prediction

    F(U+s) + F(U−s) = 2 cosh(s) F(U),       s ≠ 0.

This test uses the specified dimensionless modular units. It eliminates the mirror distance and the choice of clock origin. Other widths miss this identity. To see the sign, put p = tan χ/sin d and q = p cos d. Then |q| < 1 and solving the echo equation gives

    F(U) = [p cosh U + q H(U)]/(1−q²),
    H(U) = √[p² cosh² U + 1−q²].

Differentiating yields H″−H = −(1−q²)(p²+1−q²)/H³ < 0. Integrating that inequality with the positive kernel sinh(|s|−r) on each side of U shows that the left side of the held identity minus its right side has sign −sign(cos d). Thus three exact echoes at equally spaced proper midpoints discriminate the width in this ideal family. A fixed list of equally spaced **emissions** is a different design.

**Unknown common scale.** If L is unavailable, use small angular separations. On compact time intervals Dχ(τ) = χ S(τ) + O(χ³), by Taylor expansion of the two optical labels about the proper midpoint. Form

    Jσ = lim_{χ→0} [Dχ(τ+σ)+Dχ(τ−σ)]/[2Dχ(τ)].

For u₀ = τ/L and r = σ/L the scale formula gives

    J₂σ − (2 Jσ² − 1)
      = 2 (cosh r − 1)² cosh u₀ cos d / (cosh u₀ + cos d)².

At nonzero lag, zero selects width π, and Jσ = cosh(σ/L) then predicts L in the clock's units. This version needs a family of close, freely carried mirrors and five midpoint readings. A finite-distance implementation needs an error allowance or the exact echo relation.

Both comparisons test what the calibrated clock and optical signal assumptions jointly predict. Their hypotheses include the association of the modular flow of the quiet reconstructed field with physical readings of observers. They do not follow from the existence of that flow alone. See the [independent standards](STANDARD.md) and [one-way pulse records](TRANSIT.md). A finite list of measured powers does not establish convergence of modular operators, a faithful continuum interval algebra on one finite device, or an observer's proper duration.
