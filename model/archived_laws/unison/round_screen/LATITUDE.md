# Reconstructing the latitude dependence of a field

**2a → 2b.** A round screen gives a different test from the [flat comparison](../channels/README.md). At one angular degree, the square and the fourth power should occupy alternating energy lines. Their strengths have a fixed ratio between adjacent lines. If the entire ideal spectrum agrees, the two covariances determine the value and the normal derivative of a free field on the equator of a three-sphere. A receiver can then predict a covariance at two specified latitudes. The receiver has no detector at either latitude.

[Preparation](PLAN.md) · [Calculation](latitude.py) · [Tests](test_latitude.py)

## The ideal comparison

Use a spatial sphere of radius R and the real time line, with wave speed one. This is the covering cylinder. Let x be the cosine of the angle between two directions, s a positive Laplace argument in time units, z = exp(−s/R) and Q = 1 − 2xz + z². Real time differences t use the boundary value s → 0⁺ + it. The Laplace argument adds no measured time to a journal.

On the two-sphere the conformal curvature term is (1/8)(2/R²). Adding it to the scalar Laplacian eigenvalue ℓ(ℓ+1)/R² gives frequency (ℓ+1/2)/R. The quiet positive-frequency kernel is the harmonic projector (2ℓ+1)Pℓ(x)/(4πR²) divided by twice this frequency, summed with its Laplace weight. Hence

    D = √z Σ_{ℓ≥0} z^ℓ Pℓ(x) / (4πR) = √z / (4πR√Q).

Here Pℓ is the Legendre polynomial with Pℓ(1) = 1. This calculation requires the uniform ℓ = 0 oscillator. It has positive frequency. The [round comparison](PLAN.md) supplies its restoring term and position readout. The unmodified Unison difference instrument lacks this readout.

Use the [paper's two Wick readings](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1043), α = √2 :φ²: and β = (4π/√3) :φ⁴:. Wick subtraction uses the quiet covariance. With ordered Gaussian pairing their cross covariance is zero. The pairings between two different points give

    A = ⟨αα⟩ = 4D²     = z / (4π²R²Q),
    B = ⟨ββ⟩ = 128π²D⁴ = z² / (2π²R⁴Q²).

The factors are 2·2! and (16π²/3)·4!. Positive s gives convergent series. The polynomial growth of the coefficients also permits the time boundary values on smooth tests. Several useful checks follow directly,

    B = R⁻² ∂ₓA = −∂ₛA / [R sinh(s/R)] = 8π² A².

None of the derivatives is used to **measure** B here.

### Why there is a shift of one line

Write A in units 1/(4π²R²) and B in units 1/(4π²R⁴). In these units expand

    4π²R² A = Σ_{n≥0} z^(n+1) Uₙ(x),
    4π²R⁴ B = Σ_{n≥0} z^(n+2) U′_{n+1}(x).

The generating function of the second-kind Chebyshev polynomials Uₙ is 1/Q. Their Legendre coefficients aₙℓ vanish unless n = ℓ + 2j with j ≥ 0. For those indices

    aₙℓ = (2ℓ+1) (1)_{ℓ+j} (1/2)_j / [(3/2)_{ℓ+j} j!].

Here (v)ⱼ is the rising factorial. This follows by induction from U₀ = 1, U₁ = 2x and Uₙ₊₁ = 2xUₙ − Uₙ₋₁, substituting (2ℓ+1)xPℓ = (ℓ+1)Pℓ₊₁ + ℓPℓ₋₁. In particular every allowed coefficient is positive.

Let Δ = (1−x²)∂ₓ² − 2x∂ₓ. The Gegenbauer equation gives ΔUₙ = xU′ₙ − n(n+2)Uₙ. Since Uₙ₊₁ = xUₙ + cos((n+1) arccos x), differentiation gives

    U′ₙ₊₁ = [Δ + (n+1)(n+2)] Uₙ.

Therefore the Legendre coefficient of B at (n+2)/R is

    bₙℓ = [(n+1)(n+2) − ℓ(ℓ+1)] aₙℓ.

At fixed ℓ the A energies start at (ℓ+1)/R and increase by 2/R. The B energies start at (ℓ+2)/R and increase by 2/R. Equivalently, with λℓ = ℓ(ℓ+1)/R², the physical coefficients obey

    Bℓ = e^(−s/R) (∂ₛ² − R⁻¹∂ₛ − λℓ) Aℓ
       = e^( s/R) (∂ₛ² + R⁻¹∂ₛ − λℓ) Aℓ.

The second form follows from U′ₙ₋₁ = [Δ + n(n+1)] Uₙ with U₋₁ = 0. It annihilates the first A line. Using the flat formula at the same frequency would miss this parity split.

## Extension from the equator

For signed latitude ψ the spatial line element is R²(dψ² + cos²ψ dΩ₂²). Two spatial points on the three-sphere have direction cosine

    X = x cosψ cosψ′ + sinψ sinψ′.

The conformal term is (1/6)(6/R²), so a degree N harmonic has squared frequency [N(N+2)+1]/R². Its projector is (N+1)U_N(X)/(2π²R³). Indeed rotational invariance reduces the projector to the regular zonal eigenfunction U_N, and the trace fixes its normalization. The volume is 2π²R³, U_N(1) = N+1 and the multiplicity is (N+1)² by subtracting degree N−2 polynomials from degree N polynomials in four variables. Dividing by twice the frequency gives the bulk covariance

    W = Σ_{N≥0} z^(N+1) U_N(X)/(4π²R²) = z / [4π²R²(1−2Xz+z²)].

At ψ = ψ′ = 0 this is A. The single normal derivative vanishes. The mixed derivative R⁻²∂ψ∂ψ′ gives B because the mixed derivative of X there is one. The choice of a common normal orientation is conventional.

Conversely, at fixed N and angular degree ℓ ≤ N, separation in the metric above gives

    g″ − 2 tanψ g′ + [N(N+2) − ℓ(ℓ+1)/cos²ψ]g = 0,
    g(ψ) = (cosψ)^ℓ C_{N−ℓ}^{ℓ+1}(sinψ).

C is the Gegenbauer polynomial. Substitution gives the displayed equation. These regular profiles times the spherical harmonics account for Σ_{ℓ=0}^N (2ℓ+1) = (N+1)² modes. If N−ℓ = 2j, then g(0) = (−1)^j (ℓ+1)ⱼ/j! and g′(0) = 0. If N−ℓ = 2j+1, then g(0) = 0 and g′(0) = 2(−1)^j (ℓ+1)_{j+1}/j!. Thus at energy (N+1)/R propagate the equatorial α harmonic by g(ψ)/g(0) for even parity and the β harmonic by Rg(ψ)/g′(0) for odd parity. Initial value uniqueness for the regular differential equation at the equator fixes each extension.

This determines W from A, B and the zero cross covariance under the stated bulk equation and angular symmetry. In particular, the coefficient of Pℓ(x) in U_N(X) is a_Nℓ times the two even profile factors, or b_{N−1,ℓ} times the two odd factors normalized by angular derivative. [The addition test](test_latitude.py) checks these sums at unequal latitudes and several angles. Changing latitude is not a two-by-two translation at fixed energy and angular degree.

## What the finite reader computes

The inputs to `compare` are signed estimates of the elementary Pℓ coefficients in units 1/(4πR), one row per independent block, and one angular energy per ℓ in units 1/R. The ideal inputs are one and ℓ+1/2. With one equatorial edge as length unit and the supplied speed c per active commit, a phase θ per commit corresponds to Rθ/c. Assigning a Legendre kernel to each shell assumes spherical symmetry and combines any split frequencies within that shell. The reader does not establish this symmetry or bound that splitting.

For r = 2 or 4, enumerate ordered tuples of elementary angular indices with sum n ≤ 4. Multiply their Legendre polynomials. For each coefficient take the average product of the corresponding signed estimates over ordered **distinct** block indices. The prefix sums in the code enumerate increasing block tuples. Averaging over all permutations of the angular tuple restores exactly the average over ordered block tuples. Multiply the fourth-order answer by two in the dimensionless units above. For unequal block laws the expectation is the same average of products of their individual means. Reusing blocks across different terms correlates the answers. The test infers both channels from linear estimates with Gaussian pairing. There is no direct measurement of a quartic operator or of Gaussianity.

The output order `LINES` is (0,0), (1,1), (2,0), (2,2), (3,1), (3,3), (4,0), (4,2), (4,4). The first coordinate is the **sum of elementary angular indices**. This protects the comparison from higher angular degrees in the specified positive-frequency expansion. It is not a cut on measured frequencies. It offers no protection against angular misclassification, leakage in the initial estimates or negative-frequency contamination. The finite tests keep the following distinctions.

* `prediction` multiplies the measured square coefficient by the prescribed adjacent-line factor. `delta` subtracts this prediction from the fourth-power estimate. `double_delta` doubles the prediction before subtracting. No noisy denominator is required.
* `alpha_energy_error` and `beta_energy_error` give the maximum absolute differences of the supplied constituent energy sums from n+1 and n+2 on tuples with a positive angular coefficient. `shift_error` bounds the deviation of every such B minus A energy from one. These are deterministic conditional errors given the supplied frequencies.
* `delta_without_zero` deletes every tuple containing the uniform mode and uses the full gain. The ideal incomplete kernels have series z(Q^(-1/2)−1)² and 2z²(Q^(-1/2)−1)⁴. For example at (2,0), the square retains 1/3 and the fourth power becomes zero. At (4,0) the coefficients become 1/5 and 2/5, giving ratio 2 in place of 30. `corrected_without_zero` subtracts the prediction using the incomplete series' own ratio. For n < 2 both incomplete coefficients vanish, and for n < 4 the incomplete fourth power vanishes identically. Those zeros have no discriminatory power.

For the latitude prediction use **all** bulk degrees N ≤ 4, hence A through n = 4 and B through n = 3. At s/R = 1 and x = 1, the three tests have these values in units 1/(4π²R²).

| Latitudes | Ideal through 4 | Ideal full series | Through 4 after removing the uniform oscillator |
| --- | ---: | ---: | ---: |
| 0°, 30° | 0.740323 | 0.738492 | 0.031982 |
| 30°, 30° | 0.894864 | 0.920674 | 0.039902 |
| 30°, −30° | 0.478161 | 0.479349 | 0.039902 |

The last two controls agree because every odd latitude contribution has disappeared at this cutoff. For the ideal series |U_N(X)| ≤ N+1, so the omitted tail is at most z⁶(6−5z)/(1−z)², or 0.025811 here. This bound applies only to the ideal comparison. `depth` retains the supplied energy sums, `depth_index` uses N+1, and `depth_frequency_bound` sums absolute contributions times the absolute changes of the Laplace weights. Neither controls errors in the measured amplitudes. `depth_without_zero` repeats the first calculation without the uniform oscillator.

## Limits of the inference

The two-point result alone does not give a Gaussian bulk. For example the connected three-point function of α at separated points contains 8(√2)³ D₁₂D₁₃D₂₃. The [plane history filter](../channels/LIMIT.md) cannot remove this on the fixed ideal cylinder. The even Wick readings have integer frequencies in units 1/R, including energy differences. Multiplication by exp(iλE³) is exactly periodic in λ with period 2πR³. Along repeated periods the original connected moment returns.

If independent identical copies with all required ordered moments exist, sum their centered readings with weight 1/√m. Connected moments of order r then scale as m^(1−r/2). In that further limit joint moments become Gaussian, and the extension gives the free bulk correlations. A finite list of blocks with different conditional covariances does not establish that limit. The entire reconstruction also presumes the stated conformal coupling, units and detector interpretation.

Finally the static cylinder on |t| < πR/2 is conformal to global de Sitter spacetime of radius L with factor Ω = (L/R) sec(t/R). A comoving proper time is T = L artanh(sin(t/R)). Scalar and normal derivative readings acquire factors Ω⁻¹ and Ω⁻². With adjustable local gains and clock conversion these descriptions agree on the conformal data. With an independent proper clock and common fixed gain one could compare the scalar magnitude at two positive lags on the same comoving line. The ratio at 2δ versus δ is 1/[4 cos²(δ/(2R))] on the cylinder, 1/4 in flat space and 1/[4 cosh²(δ/(2L))] in de Sitter. This follows by continuing W to real time and rescaling each endpoint. Use δ < πR/2 for the cylinder and account for detector smearing. These are proposed discriminating readings. The supplied R does not determine L.
