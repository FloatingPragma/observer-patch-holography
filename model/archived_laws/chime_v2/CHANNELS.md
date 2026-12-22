# Two readings from the same thermal histories

**2a · Field measurements.** The first and last home can compare an early position report, the sign of an impulse and a later position report on shared corner addresses. Those readings give both parts of an ordered correlation. New trials on the 20- and 80-home load records resolve time-dependent correlations in both the square and the fourth power of a spatial average. Some fourth-power components are too noisy to resolve.

**2a to 2b · Reconstruction.** In successive limits, the same linear observer readings admit the two local channels of the [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1032). The proof below specifies the order of regularization, filtering and limits. It gives a free scalar in one more spatial direction as a reconstruction of ordered moments. The depth convention is supplied. Identifying a particular depth with an independent physical range, clock or light return remains open.

## What an observer measures

Each trial uses an independent set of thermal meters on a fixed [load record](../chime/SPHERE.md). The public initial occupation is averaged out. [Acquisition](channels_measure.py) applies the complete two-end position and momentum comparisons, including recoil. No trial is selected by the outcome. The experiment uses the ideal canonical circuit with floating-point recording.

Observers add local reports with the same real unit weight w. Project the first corner of home 0 onto the whole lowest positive triplet of K = BᵀB and normalize. B is the area-weighted seam difference. This choice of an extended standing wave isolates one temporal line. A seam report contributes with weight Bw and a momentum report with w. The projected reports have signal factors k and 1, respectively, for Kw = kw. Orthogonality of the meter noise and the independent Gaussian input let the [reader](channels.py) estimate both conditional means from these sums alone. Both sums are needed. The early and late answers are held out of the filter.

For release count r define

    θ = 2 asin(h√k/2),  ω² = k(1 − h²k/4),  A = cos(rθ),  H = sin(rθ)/ω.

A count is one acknowledged local release round. Ambiguity by an integer number of turns per sample is resolved by the declared step. Write Y for the early noisy position minus its forecast, J for the weighted sum of the independent unit kick signs and R for the sharp terminal position minus its forecast before the kick. This J is local to the formula and differs from the initial occupation header. Put Z = R − HJ. On the canonical convention [the mixed-input proof](MIXED.md) gives

    C = ⟨X(r) X(0)⟩ = E[YR] − i E[JR]/2.
    E[Y²] − 1/2 = a,    E[YZ] = Aa + Hc,
    E[Z²] − H²/2 = A²a + 2AHc + H²b.

Here a, c, b are the centred position variance, symmetrized position-momentum covariance and momentum variance. The impulse response H supplies the commutator since the step sends X to AX + HP. A classical Gaussian sampler with the same disturbance reproduces the public probabilities. The ordered interpretation uses the quantum premise. A commuting interpretation drops the imaginary term.

The first half of each lag panel determines a, c, b jointly by least squares. This predicts C = Aa + Hc − iH/2 at all three lags. The independent second half estimates C directly. At 20 homes and lag one the forecast is 0.2138 − 0.1667i. The held answer is 0.2067 − 0.1688i. Ignoring preparation reports gives 1.742 − 0.163i.

| Homes | Trials per lag | Lags | a | c | b |
| ---: | ---: | --- | ---: | ---: | ---: |
| 20 | 32,768 | 1, 2, 3 | 0.2803 ± 0.0041 | −0.0447 ± 0.0041 | 0.9409 ± 0.0115 |
| 80 | 8,192 | 1, 2, 4 | 0.5109 ± 0.0113 | −0.0131 ± 0.0100 | 0.5018 ± 0.0219 |

## Measuring both powers

For this finite average use α = √2 :X²: and β = (4π/√3) :X⁴:, with each normal ordering subtracting its own same-time contractions. Gaussian pairing predicts 4C², 128π²C⁴ and zero mixed moments. In the replay, the fields named alpha and beta multiply **independent** held estimates of C. These estimate the Gaussian predictions without a power-of-sample-mean bias.

The direct readings below use products from the **same** trial. Define Hₙ(x,v) by the exponential generating function exp(tx − vt²/2). Use calibration estimates of v = Var Y and w′ = Var Z. For early degree n and late degree m, before multiplying by the channel constants, the estimator is

    Σⱼ binom(n,j) binom(m,j) j! (−iH/2)ʲ Hₙ₋ⱼ(Y,v) Hₘ₋ⱼ(Z,w′).

Indeed the independent early imprecision and late recoil multiply the joint generating function by exp((t² + H²s²)/4). Subtracting the measured self-variances removes these terms and the field's self-contractions. Multiplication by exp(−iHts/2) converts the remaining symmetrized expression to late-before-early order. This uses calibrated response H. The separate signed reading tests it. Estimating variances on a finite calibration panel leaves plug-in errors. The quoted errors are marginal standard errors of the differences from a 32-group delete-one jackknife that repeats calibration.

| Homes and lag | Channel | Prediction | Direct reading | Real and imaginary errors |
| --- | --- | --- | --- | --- |
| 20, 3 | αα | −0.265 + 0.226i | −0.263 + 0.228i | 0.012, 0.012 |
| 20, 3 | ββ | 1.51 − 9.47i | −0.82 − 10.28i | 2.57, 2.64 |
| 80, 1 | αα | 0.801 − 0.637i | 0.718 − 0.612i | 0.061, 0.015 |
| 80, 1 | ββ | 18.65 − 80.54i | −1.69 − 66.34i | 14.50, 15.12 |

The full replay includes both mixed orderings and every lag. The largest mixed deviation in units of its estimated error is the real early-square, late-fourth reading −0.1411 ± 0.0446 at 20 homes and lag one. The same ordering at 80 homes and lag two gives −1.823 ± 0.654. These shifts remain in the evidence. The mixed expectation of zero follows exactly in the ideal Gaussian calculation with exact widths. The finite measurements alone leave small mixed correlations unresolved.

## From measured linear readings to local powers

The previous experiment tests powers of an average. To obtain **averages of local powers**, take these steps in order.

1. For each fixed finite set of linear probes use the ordered characteristic functions in [MIXED.md](MIXED.md). Take the finite-instrument approximation to the ideal comparison at fixed supports and counts. Alternatively send its error to zero along the stated budget for the covered bounded probes. For any fixed finite collection of real Weyl arguments the detector noise multipliers are nonzero. Keep all flags. Take derivatives only after recovering the limiting Gaussian characteristic functions.
2. Use the patch limit of the [linear field theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L937). First move away from the twelve exceptional corners in lattice units. Then send patch spacing to zero, with time per count h√(3/2) times that spacing. Use seam differences, taking a broad reference average to infinity to recover the missing spatial mean. At fixed smooth smearings the mixed source's covariance error vanishes by the uniform normalized error in MIXED. The commutator is unchanged. These Gaussian moments therefore converge to the positive-frequency massless kernel D in 2+1 dimensions.
3. At each spacetime point translate one smooth compact mollifier of integral one and width ε. At fixed ε form each Wick power of this linear probe, then integrate against a smooth spacetime weight. Riemann sums use only finitely many such probes for each tolerance. The Gaussian covariance bound transfers through each finite product by expanding the difference one factor at a time. Apply the ordering conversion before forming contractions. This reconstruction uses ensembles of compatible preparations and the linear law. It does not require sharp simultaneous values of noncommuting probes.
4. Remove ε **after** the linear limit. For positive mollifiers each edge of a Wick diagram carries bounded Fourier factors of modulus at most one tending to one. Each edge has positive energy r and measure proportional to dr dθ. Across any cut in the ordered product the sum of crossing energies is a partial sum of external frequencies. Every edge crosses a cut. Thus each r is bounded by the sum of absolute external frequencies. Rapid decrease of the weights dominates any finite diagram, with an integrable bound independent of ε. Dominated convergence gives the local powers as distributions, including the mixed-order zero. This avoids taking a power of an unsmeared lattice divergence.

The resulting ordered covariances are 4D² and 128π²D⁴. Since D = 1/(4π√S) with S = |X|² − (T−i0)², these are 1/(4π²S) and 1/(2π²S²). The [spectral lemma](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1042) gives densities 1/q and q on E > |p|, where q² = E² − |p|². This spectral statement uses the continuum limit. Six finite lag panels cannot determine two continuous spectra.

## A history filter and its finite control

Multiply each time test in Fourier space by exp(iLE³). For fixed L the filtered smooth rapidly decreasing tests remain in that class. Opposite frequencies in stationary pairs cancel the phases. The [connected diagram argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1072) bounds every higher connected correlation by a constant times L⁻¹ᐟ² for smoothly band-limited weights. Removing the frequency cutoff is uniform in L by the same edge domination as above. Take L to infinity last. The joint limiting moments are Gaussian.

The [numerical check](channels_limit.py) tests one continuum consequence independently. At the same spatial point use the common time weight with transform exp(−|E|). It follows by smooth approximation since the exponential controls every edge integral. In a connected third moment of three equal channels the three pairs of vertices carry one line each for α or two each for β. Call their total energies r, s, t in order 12, 23, 13. The positive radial measures are proportional to dr ds dt and rst dr ds dt respectively. The external frequencies are r+t, s−r, −s−t. Set u = t + max(r,s) and w = |r−s|/u. The amplitude is exp(−2u). The two possible signs of the phase give cos(3Lu³w(1−w)).

Integrate t from 0 to u(1−w), including the Jacobian u. Normalizing by the unfiltered third moment gives a gamma density in u of rate 2 and shape 3 or 6, independently of w, with w densities 2(1−w) and (10/3)(1−w)³(1+w). The code rotates the radial contour by π/6 before taking the real part. The cubic then damps the integrand. Two quadrature orders differ by less than 10⁻¹¹. Splitting at distance (3Lu³)⁻¹ᐟ² from the stationary point 1/2 and integrating by parts on both tails bounds the w integral by 8 times the maximum density divided by √(3Lu³). Integrating gives bounds 11.58/√L and 4.23/√L, capped at one.

| Filter L | α connected third moment ratio | β connected third moment ratio |
| ---: | ---: | ---: |
| 0 | 1 | 1 |
| 1 | 0.38813 | 0.03636 |
| 10 | 0.08168 | 0.000943 |
| 100 | 0.01119 | 0.0000142 |

Contrast the single measured standing wave. The replay propagates its fitted a,c,b over a phase cycle and computes both Wick covariances and third moments by pairing. Nine phase points exactly resolve harmonics −4 through 4. The cubic multiplier returns to one for **every** harmonic at L = 2π/θ³, about 26.78 and 162.29 in count units. These are predictions from a finite line. Even the pair moments can change at intermediate L because this finite release is not exactly stationary. No amount of repeating this one line supplies the continuous spectrum.

## Which part of depth follows

On the two limiting channels assume a real two-component continuous translation preserving their covariance, with the derivative of α equal to β. Its generator must obey GK + KGᵀ = 0 for K = diag(1/q,q), with first row (0,1). The second row is then (−q²,0). By the [normal translation theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1113),

    Φ(z) = cos(qz) α + sin(qz) β/q.

The spectral pair at z,z′ is cos(q(z−z′))/q. Integrating both signs of the extra momentum gives the massless 3+1D kernel. The history filter supplies all higher Gaussian moments. This proves the free scalar reconstruction under the given translation convention. Its length scale uses the coefficient of the fourth power. A physical identification still needs the same field events marked by independent clocks and ranges. [Static tests](STATIC.md)

## Replay

From the repository root run `.venv/bin/python -m model.candidate_laws.chime_v2.channels`. To regenerate the two receipts first run `.venv/bin/python -m model.candidate_laws.chime_v2.channels_measure`. The [receipts](channels_data/) hold clock schedules, load digests, weights, projected early reports, signs, terminal answers and both conditional means for every trial. The first 256 trials per lag also retain every projected preparation report so the replay checks the filter. The remaining trials store just the two sufficient mean outputs of the filter. Full local tapes for those trials require regeneration. Counts use the common local schedule up to each terminal read. The experiment stores no hidden oscillator coordinates.

## Independent audit

The [regeneration and subtraction control](CHANNEL_CONTROL.md) verifies that the archived forecasts use preparation readings only. The direct polynomial ordering corrections use the theoretical response. Removing the probe contribution leaves those direct polynomial estimates unchanged. The [new reader](WITNESS.md) instead estimates the response from signed records and tests normal translation using the measured corner correlations.
