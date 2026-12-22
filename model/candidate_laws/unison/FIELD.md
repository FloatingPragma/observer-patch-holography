# 2a · The field in the repair record

**Claim.** After settlement, homes with the same complete journal can estimate an ordered two-point function using only comparisons made while repair was active. The conditional identity below is exact for the ideal instrument at finite size. The [survival theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/SURVIVAL.md) supplies enough comparisons for the block estimates to converge in probability. In successive flat-patch and continuum limits, each fixed finite menu of smooth field comparisons described below has the predictions of the massless scalar field in two space dimensions and one time dimension. The canonical interpretation, local comparison instrument, full enrollment and conversion of counts to field units are inputs. There is no measurement after the stop.

For example, home 0 and the last home can compare their first and last seam reports within the same pass, together with the intervening rates at the two corners. A random load transfer makes a separate prediction for that difference. The proof requires access to the matched columns, including their orientations and pass numbers. A load receipt alone is insufficient.

## One pass and one clock

Let N = 20·4ᴸ, n = N/2 + 2 and E = 3N/2. Use the area-weighted incidence B of the [corner comparison](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/FIELD.md), with each edge oriented in increasing corner order. Thus B takes the difference of x divided by the square root of corner area, K = BᵀB ≤ 9I and the normalized common direction is excluded below. The signed load transfer Jₑ is the gain at the lower-numbered **home**. This assignment to the oriented **corner** edge is part of the law. Let h = 1/3 and s = h/(L+1).

Use one full set of first differences Y, rates P and last differences Z per active pass. One completed pass is one count on each participating home's clock. The first and last differences at that count bracket one change in x. Label the first position x₀. The final Z of pass r, counting from 1, reads xᵣ. The actual duration T is the first jointly certified load minimum, possibly zero. When there are too few passes for a requested comparison report that fact.

Start with independent thermal inputs of mean number one, with each quadrature variance v = 3/2 in action units one. The argument also works for fixed v ≥ 1/2. For a comparison of F with fraction f, the ideal operation at reported value y has amplitude

    (fs/π)^(1/4) exp[−fs(F−y)²/2] exp[−ifhF²/2].

Use f = 1/2, 1, 1/2. In the [implemented split](candidate.py), lo and hi each measure the same directed difference with variance 2/s. Set Y = (lo+hi)/2 and D = √s (lo−hi)/2. The identity (lo−F)²+(hi−F)² = 2(Y−F)² + 2D²/s factors the joint amplitude of two quarter-strength comparisons into the displayed half-strength amplitude times a scalar function of D. Hence D is standard normal, with fair sign independent of the combined report and back action. Independence of the marginal sign probabilities alone would not suffice.

The [Gaussian instrument calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/FIELD.md) gives the following exact rule for the joint probabilities of the public reports. Variables x,p in the calculation are integration variables. The reader receives Y,P,Z and the load records.

    Y  = Bx + ε₁
    p* = p − hKx/2 + BᵀJ + Bᵀξ₁
    P  = p* + η
    x' = x + hp* + ζ
    Z  = Bx' + ε₂
    p' = p* − hKx'/2 + Bᵀξ₂.

The six noises are independent centered Gaussians, independent across passes and of the allocation differences and opening loads. Each coordinate variance is 1/s for ε₁,ε₂, 1/(2s) for η, s/4 for ξ₁,ξ₂ and s/2 for ζ. The input is Gaussian. One can draw independent sequences of these noises and of D in advance and use exactly their active prefixes. The opening loads, priorities and signs of D determine all J and T. Conditioning on the entire discrete load history, even on all D, leaves the thermal input and the six noise sequences independent with their original laws. The predicted means generally **do** change. The sign of D can affect later rates, later differences and the stopping pass through J. Conditioning on survival need not preserve the sign law. A stopping rule testing Y,P,Z would require a new argument.

## Conditional and averaged readings

Condition additionally on the combined reports **strictly before** a chosen block of complete passes. Compute the initial mean μ and symmetrized covariance G by the [Gaussian update](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/FIELD.md#conditioning-on-the-transcript). For a positive eigenpair K V = k V, ‖V‖ = 1, the mode reports are the edge projection on BV/√k and the rate projection on V. Their coefficient vectors are l = (√k,0)ᵀ and (0,1)ᵀ. Starting with G = vI, each report y updates the mode by

    S = lᵀG l + 1/(2fs),    H = I + fh Ω l lᵀ,    Ω = [[0,1],[−1,0]]
    μ ← H(μ + G l (y − lᵀμ)/S)
    G ← H(G − G l lᵀ G/S + (fs/2) Ω l lᵀ Ωᵀ)Hᵀ.

Add VᵀBᵀJ to the second component of μ between the first and second strokes. This shift leaves G unchanged. Transforming the rates and differences is just addition of public reports. Orthogonality leaves all positive mode noises independent. The common coordinate is never needed for these differences.

**Freeze the predictor at the start of the block.** Within the block propagate the mean by the noiseless pass equations including the recorded J. Subtract these predicted means. Do not condition the late predictor on the first report or on intervening reports in this block. Updating throughout would compute innovations and remove the very correlation being tested. Resume the full update when preparing the next block.

The combined Y,P,Z residual block is Gaussian conditional on the prefix and loads. Its covariance depends only on the number of preceding passes and on the block length. In particular, if b complete passes precede it, write Gᵦ for the input covariance and M for the matrix taking the initial quadratures to all homogeneous noiseless block readings. Form D₀ by applying the same pass equations to each independent noise input in turn with zero initial data and zero transfers. If Λ is the diagonal noise covariance, this residual vector has characteristic function

    E exp(i tᵀ residual) = exp[−tᵀ(M Gᵦ Mᵀ + D₀ Λ D₀ᵀ)t/2].

This formula gives the conditional law, including the effects of all intervening measurements. Integrating over the preceding reports changes nothing. Given the load history, centered disjoint blocks using the updated prefix at each new start are independent, since each conditional law is independent of the preceding pointer values. Averaging over load histories mixes only the block indices and availability. For deterministic indices on T ≥ b + length, the same law holds after this averaging. If a comparison is assigned zero on short histories, its unconditional mean is its available mean times the availability probability. Keep the short-history indicator separately.

## What identifies the ordering

Use centered variables in this section. Write Y₀ for the first edge projection divided by √k, P₀ for the first rate projection and Wᵣ for the last edge projection in pass r divided by √k. Let x,p now denote the centered initial mode and put d = hk/2. Then

    Y₀ = x + ε,        P₀ = p* + η,        p* = p − d x + ξ,
    Var ε = 1/(sk),    Var η = 1/(2s),    Var ξ = sk/4.

For r ≥ 1 the later reading has the form Wᵣ = aᵣ x + bᵣ p* + ν. All subsequent back action and the last imprecision enter ν, independently of x,p*,ε,η. This includes the middle recoil in the first pass. The following estimator requires no later impulse or theoretical value for bᵣ. Put U = (Y₀,P₀)ᵀ and use the measured covariances with the two known pointer variances removed.

    Γ = E[U Uᵀ] − diag(1/(sk),1/(2s))
    (aᵣ,bᵣ) = E[Wᵣ Uᵀ] Γ⁻¹.

Indeed Γ is the covariance of (x,p*) and is positive definite. The first edge recoil **stays** in Γ. A finite noisy estimate can be ill conditioned. Report the determinant or smallest eigenvalue and the resulting uncertainty. When pooling different prefix lengths the same row multiplies every Γ, so the identity holds also for their averages.

Write Xᵣ for the initial linear observable obtained by pulling the final position back with the homogeneous part of r passes. Then Xᵣ = (aᵣ − d bᵣ)x + bᵣp. The independent first recoil has no correlation with Y₀. Consequently

    E[Wᵣ Y₀] = ⟨{Xᵣ,x}/2⟩,       [x,Xᵣ] = i bᵣ,
    ⟨Xᵣ x⟩ = E[Wᵣ Y₀] − i bᵣ/2.

At zero separation use E[Y₀²] − 1/(sk). At finite r the numerator is a cross product of two actual reports and needs no imprecision subtraction. The commutator is inferred from measured transport under the canonical detector model. Two classical reports always commute. The same probabilities can be sampled by a classical Gaussian process with the displayed disturbance rule.

For a general ordered list of centered linear readings, subtract the known noise covariance D₀ΛD₀ᵀ from the measured symmetrized covariance. For rows mᵢ of M, the ordered pair in order i,j adds i mᵢΩmⱼᵀ/2, using the direct sum of the canonical forms. The ordered Gaussian characteristic function for exponentials in this order multiplies the noise-corrected real characteristic function by exp(−i Σᵢ<ⱼ tᵢtⱼ mᵢΩmⱼᵀ/2). This follows from the scalar commutators. Differentiation of the ideal Gaussian expression gives the ordered pairings. These higher pairings are a consequence of the Gaussian instrument hypothesis. A single recorded product of many noisy pointers need not equal a Wick product.

### Calibration on the saved passes

The [passive reader](passive.py) estimates the potential shear from adjacent passes. For a positive mode let y be the projection of Y in pass t and z the projection of Z in pass t−1, both on BV/√k. Each reads √k x at precisely the same position with independent noise. Let pₜ denote the projected **rate report**, and Fₜ = VᵀBᵀJₜ. The two adjoining half kicks give

    pₜ₋₁ − pₜ + Fₜ = hk x + ηₜ₋₁ − ηₜ − VᵀBᵀ(ξ₂,ₜ₋₁ + ξ₁,ₜ).

Every displayed noise is independent of x,y,z, conditional on the load history. Thus

    E[(pₜ₋₁ − pₜ + Fₜ) √k (y+z)/2] = h E[k y z].

This justifies the [ratio of sums](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/native_monitor.py) as an estimating equation, without asserting that a finite random ratio is unbiased. Also E[(y−z)²]/2 = 1/s. For the [1,280-home sample](passive.json), the two imprecision checks give 11.990 and 11.979 against 12. The inferred shear is 0.33315 ± 0.00047 on k ≥ 6 and 0.33352 ± 0.00133 on the held modes. The signed transfer coefficient on those held readings is 0.934 ± 0.055 against one. Errors here use the reader's grouping by distinct eigenvalues. These measurements test the shear and the coupling. The following comparisons give separate ways to check the kinetic step.

### Two independent controls on the transport

1. For an edge weight g with Bᵀg nonzero form q = gᵀBP and u = gᵀ(Z−Y) in the same pass. The identity

       h = E[u q] / (E[q²] − ‖Bᵀg‖²/(2s))

   follows by independence of the imprecisions and the middle recoil. It also holds for the raw second moments before subtraction of load means, since the same p* enters both readings. A reversed sign of the drift reverses the numerator. The recurrence predicts b₁ = h, b₂ = h(2−h²k) and bᵣ₊₁ = (2−h²k)bᵣ − bᵣ₋₁ with b₀ = 0. Reserve other blocks to test these predictions. The [raw drift estimate](PASSIVE.md#does-repair-itself-matter) is 0.33532 ± 0.00199 on the held modes. It uses the separate noise estimate from the split contrast. A predictor built with the known h is not a blind measurement of h.

2. Choose a comparison last at both its homes, for instance the last comparison in a legal serial pass. On an odd incoming total, let σ = ±1 say whether the extra unit goes to the lower or higher home. Condition only on the pass being active and the preceding load history through the incoming loads. Then Jₑ varies by σ/2 about its conditional mean and the choice can affect no later transfer in that pass. With e the edge unit vector, the **raw** readings satisfy

       2 E[σ P] = Bᵀe,          2 E[σ (Z−Y)] = h BBᵀe.

   The coin is independent of all centered noises. These equations use actual random allocations as interventions and can detect loss of the load coupling even when the centered field is unchanged. Do not select on a future stopping pass, which can depend on σ. A record with no eligible allocation has no such direct control. The field covariance proof does not assume a positive density of eligible allocations.

   The [direct reader](reader.py) projects both sides onto the selected edge, applying B first to the rate, and divides by the corresponding diagonal of BBᵀ. In the [1,280-home history](results.json), homes 0 and 1279 received identical columns at delivery versions 47 and 43. The [pass-grouped analysis](PASSIVE.md#does-repair-itself-matter) gives 1.025 ± 0.205 for the rate against one and 0.388 ± 0.124 for the position change against h on 2,808 eligible events. At even incoming totals the transfer cannot depend on σ. These 45,592 controls give −0.028 ± 0.055 and −0.012 ± 0.027 against zero. The errors are descriptive. Grouping individual events instead gives the smaller errors in results.json. The event equations are conditional expectations. Neither independence of these overlapping samples nor exact unbiasedness of a stopped random ratio is assumed.

## Why a typical record is long enough

The only lifetime input needed here is

    Pr(T ≥ M) → 1,       M = floor(N^(3/4)).

Here M denotes a pass count, distinct from the matrix used above. The [survival argument](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/SURVIVAL.md) proves the result for every deterministic horizon o(N) on the matching load law. Unison draws the same independent opening loads with probabilities (1,5,1)/7 and independent priorities. Fix the priorities. Reveal the split signs in legal service order, keeping unrevealed ones private in the probability calculation. Each next sign is conditionally fair by the factorization above. Every active pass visits all contacts and the same global flag is checked at the opening and after each pass. Thus the discrete load and stop process has exactly the law required by the theorem, even though transfers drive the subsequent pointers. This transfer relies on the prescribed order, with no scheduling decision based on pending signs.

The first four saved stops are 6, 61, 65 and 220 passes. The corresponding M values are 9, 26, 75 and 213. The exact identities above still apply to available comparisons on shorter histories. No clock is extended to meet the bound. For an estimate with error tolerance ε the total probability of a shortage or an inaccurate available estimate is bounded by Pr(T < M) plus the conditional error probability given T ≥ M. This is how the high-probability result enters.

### A consistent calibration without the predictor

Fix a single edge, g its unit vector, independent of the readings. Use the raw q,u ratio on the first M active passes when available. This calibration has a consistency argument even if the displacement and the unconditional energy grow. Condition on the discrete load path as above. At pass t put

    vₜ = gᵀB p*ₜ,     qₜ = vₜ + νₜ,     uₜ = h vₜ + χₜ,
    νₜ = gᵀB ηₜ,      χₜ = gᵀ(Bζₜ + ε₂,ₜ − ε₁,ₜ).

Here vₜ is a proof variable. Immediately after revealing the first recoil, before revealing νₜ and χₜ, these last two are fresh independent centered Gaussians with variances O(1/s). This reveal order is legitimate since the load path is fixed independently of all six Gaussian noises. The middle recoil in χₜ can affect future v. No temporal independence of the vₜ is assumed.

Let R = Σ vₜ². Conditional on the past before the first recoil, vₜ has Gaussian variance s‖BBᵀg‖²/4 ≥ c s with c uniform, since the same-edge diagonal of BBᵀ is at least two. For every conditional mean there is a fixed positive probability of |vₜ| ≥ √(cs). Subtracting the conditional expectations of these event indicators gives bounded martingale differences. Thus R ≥ c′Ms with probability tending to one. For either fresh noise eₜ of variance τ², the exponential of λΣvₜeₜ − λ²τ²R/2 has mean one by successive conditioning. Choosing λ = ±ε/τ² bounds

    Pr(|Σvₜeₜ| ≥ εR, R ≥ c′Ms) ≤ 2 exp(−ε² c′Ms/(2τ²)).

Also Σ(νₜ² − Var νₜ) and Σνₜχₜ have standard deviation O(√M/s). Since √M s² → ∞, dividing each error by R gives convergence to zero in probability. The denominator divided by R tends to one and the numerator divided by R tends to h. Replacing 1/s by the average of (lo−hi)²/4 over that edge adds only Oₚ(√M/s) to the denominator, since the squared D values are independent of the signs and stop. This proves consistency of a concrete raw drift reading. It does not license inserting an estimated h into an arbitrarily long prefix filter without a stability estimate.

### Suppression of the initial thermal covariance

Let b ≥ floor(M/2). Conditioning uses the full b-pass prefix no matter how many subsequent blocks are examined. Define

    ω² = k(1−h²k/4),     θ = 2 asin(h√k/2),     sin θ = hω,
    Sₖ = diag(√ω,1/√ω),    ηᴸ = sup ‖2 Sₖ Gᵦ Sₖᵀ − I‖

where the supremum is over positive modes and these prefix lengths. Then ηᴸ → 0. Here is the change of scales in the [thermal comparison proof](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/MIXED.md#how-the-initial-uncertainty-is-lost). The displacement changes only linear terms. For the two branches of the position kernel set

    z = diag(s+ih,s−ih),     W = sqrt(k(I+k z²/4)),
    A₀ = v [[1,−1],[−1,1]] + (1/(4v)) [[1,1],[1,1]],
    R₀ = (A₀−W)(A₀+W)⁻¹,   Pᵦ = exp[−2b asinh(z√k/2)].

The two half additions and the intervening momentum comparison give Rᵦ = PᵦR₀Pᵦ and Aᵦ = (I−Rᵦ)⁻¹(I+Rᵦ)W. The positive real part of A₀+W bounds ‖R₀‖ uniformly, and

    ‖Rᵦ‖ ≤ C exp[−4b asinh(s√k₁/2)],      ‖W/ω−I‖ ≤ √5 s/2.

The first positive eigenvalue k₁ is of order 4⁻ᴸ by the [fully enrolled surface refinement](../../../paper/screen_microphysics_and_observer_synchronization.tex). Thus b s √k₁ grows at least as fast as a constant times 2^(L/2)/(L+1). Both errors vanish. Indeed for ‖Rᵦ‖ < 1 the deviation ‖Aᵦ/ω − I‖ is at most ‖W/ω−I‖ + 2‖Rᵦ‖ ‖W/ω‖/(1−‖Rᵦ‖). For Aᵦ with diagonal a ± ic and off-diagonal −y the centered covariance has entries Gₓₓ = 1/(2(a−y)), Gₓₚ = −cGₓₓ and Gₚₚ = (a+y)/2 + c²Gₓₓ. Substituting a/ω → 1 and c/ω,y/ω → 0 gives the uniform claim, without taking a pure initial input or postselecting small innovations.

The homogeneous part of the same monitored pass acts as the rotation with first row (cos θ,sin θ) on the normalized quadratures. There is no switch to a separate evolution. Its exact ordered position covariance at lag r differs from exp(−irθ)/(2ω) by at most ηᴸ/(2ω). For arbitrary sums of pulled-back linear readings the error is at most ηᴸ times the product of their quiet standard deviations by Cauchy–Schwarz. The actual pointer comparison above extracts this covariance even though the unconditioned late variance also includes all intervening recoils.

### Repeated comparisons inside one history

This part concerns statistical consistency, a separate question from the conditional identities. Use the segment between floor(M/2) and M on a surviving history. Split it into complete disjoint blocks with a fixed design. Use the prefix at each block's start. The conditional independence proved above permits a variance bound for their sample mean even though their initial covariances differ slightly.

* **Fixed patch and finitely many counts.** For a fixed seam combination g, the quiet variance of gᵀBx is bounded by ‖g‖² max k/(2ω), uniformly in the graph. Rates also have bounded quiet variance. The intermediate shears and recoils for finitely many passes stay bounded. Adding the actual imprecision gives O(L+1) variance per recorded linear form. The variance of a product of two centered Gaussian readings is at most twice the product of their variances. Subtracting known noise constants costs no variance. With order M blocks the standard error is O((L+1)/√M). This covers seam cross products and local same-pass transport. For the lagged regression on a fixed positive spectral band bounded away from zero, Γ has a uniform positive lower bound for large L. Debiased sample matrices therefore give consistent gains. The common h and K fix the remaining retarded polynomial under the declared local law. Neither a regression on a vanishing mode with a fixed sample size nor a fit with arbitrary per-mode gains is needed.

* **A fixed number of long waves on the compact surface.** Consider sequences with k comparable to 4⁻ᴸ, hence ω comparable to δ = 2⁻ᴸ. Put each block length at order 1/δ, long enough to include any fixed list of rescaled times. Within a block average w = ceil(1/(δ(L+1))) consecutive first pointers and rates near each requested time. Use √ω Y₀ and P₀/√ω in mode units with the predicted means removed. The latter differs from the initial normalized momentum by an O(δ) shear and the first normalized recoil. A displacement of w counts changes the homogeneous rotation by O(wδ) = O(1/(L+1)). The independent pointer imprecisions have averaged variances ω/(ksw) and 1/(2sωw), both O((L+1)²).

  For clarity about back action, in normalized units each edge recoil has variance sk/(4ω) and each rate recoil ωs/2. A partial pass has bounded norm, and whole passes rotate. The total covariance from these noises over O(1/δ) counts is O(s), also after averaging, by Cauchy–Schwarz. Thus either subtract their exact covariance by D₀ΛD₀ᵀ above or carry this vanishing bound. Subtract the known overlapping imprecision covariance, including its full diagonal. The remaining averaged covariance differs from the desired point values in these units by O(ηᴸ + s + wδ + δ). The same estimates hold for the commutator coefficients under homogeneous transport. Alternatively regress the late averaged normalized position on the two early averaged quadratures after removing their known noise covariances. The limiting reference covariance is I/2, so the second coefficient tends to sin(rθ) up to vanishing error. This is bᵣ in normalized units, namely ω bᵣ.

  At least a constant times 2^(L/2) disjoint blocks fit for large L. The product standard error is O((L+1)² 2^(−L/4)), which tends to zero. This proves consistency for the indicated finite collections from one typical history. It does not assert this precision for the first few saved levels. Both arguments use a bounded number of comparisons at a time. For a fixed higher degree, the Gaussian moment bound costs only a fixed power of L+1, again beaten by the block count.

These covariance estimates use the calibrated full-prefix predictor. Predictions based on an estimated instrument need their own error propagation. Without centering, load impulses and accumulated random back action generally survive. Without the rate or equivalent calibration the symmetric covariance alone need not identify the ordered one.

**Separate finite diagnostics.** The [raw regression](PASSIVE.md#measure-the-transport-before-comparing-with-the-formula) uses repeated same-position readings at adjacent passes and retains the observed future transfers as regressors. At the true coefficients each original row has the noise-corrected moment equation by the same independent-imprecision argument as above. The error in the initial position and rate columns has variance 1/(2s) in the reader's units. Temporal overlap creates cross-row correlations. Solving those equations, including eliminating the later transfers, is a finite diagnostic. No unbiasedness of the resulting inverse or projected score follows. The lowest mode at eight passes gives 1.239 against 2.460. The full-window Fourier peak, stopped allocation ratios and raw energy are also distinct from the centered block estimator. In particular the imprecision variance 1/s diverges, and the raw energy contains continuing drive and recoil. Neither the unscaled pointers nor every statistic of the journal is asserted to approach a vacuum reading.

### The continuum implication

Apply the [patch-field theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L937) to the recovered linear covariances. First keep a finite collection of seam combinations and count separations fixed and recede in lattice hops from the twelve exceptional corners. This is precisely the first statistical regime above. The quiet kernel has positive-frequency factor exp(−irθ)/(2ω) with action unit one. The theorem's face variable is q = A⁻¹ᐟ²x with A the diagonal corner areas. Its staggered rate is A⁻¹ᐟ²(p+hKx/2). This identifies the homogeneous kernel and the seam commutator in the theorem's convention.

On the limiting flat patch give neighbouring corners spacing a, and set

    t = h√(3/2) a r,      φ = [√(3/2) / ((√3/2)a)]^(1/2) q.

At fixed real smooth rapidly decreasing spacetime smearings with zero spatial integral at each time, now take a to zero. First approximate by smooth compact tests, preserving zero spatial integral by subtracting the residual spatial integral times a fixed smooth bump of integral one. The cone integral of the theorem is continuous in the rapidly decreasing test topology. For each fixed spacing the compact tests involve finitely many sites and counts. Make the spatial sums exactly zero at every count by the normalized discrete bump subtraction in the theorem. Join the resulting weights by paths of differences. Commonly shift the finite list of times so they all fit in a block. The quiet pair depends only on the time difference and the centered finite comparison has the uniform covariance error bound above.

At each such fixed approximation use the first statistical regime before refining the smearing. For any prescribed finite menu and tolerances, choose the smoothing and discretization errors first, then take L large enough to control the patch and measurement errors simultaneously by a finite union bound. Equivalently one can take a diagonal sequence for a fixed countable collection of tests, treating its first j entries to accuracy 1/j with failure probability at most 1/j at stage j. This is not a uniform claim over arbitrary tests chosen after reading the data. The ordered limiting kernel is

    D(t,X) = ∫ d²p exp(i p·X − i|p|t) / ((2π)² 2|p|)
           = 1 / (4π sqrt(|X|² − (t−i0)²)).

The broad-reference limit of the same theorem removes the mean restriction. For f with spatial integral m(t), use f − m(t)βᵨ(X), with βᵨ a smooth unit-integral bump dilated to radius ρ. The quiet variance of the removed reading is O(1/ρ) on the limiting plane. Cauchy–Schwarz controls its cross terms. This step takes ρ to infinity last. Gaussian pairing transfers the result to finite products of smeared linear fields.

### Which measurements this covers

Let f₁,…,fₖ be any **fixed finite list** of such real tests, and write Dᵢⱼ for the limiting ordered pair, S = Re D and σ = 2 Im D. Write W(f) = exp(iφ(f)) for the effective Weyl reading. For a real list t in the indicated operator order,

    ⟨W(t₁ f₁) … W(tₖ fₖ)⟩
      = exp[−tᵀS t/2 − i Σᵢ<ⱼ tᵢ tⱼ σᵢⱼ/2].

The sign follows by commuting exponentials with [φ(fᵢ),φ(fⱼ)] = iσᵢⱼ. The expression is continuous in the finitely many measured pair entries. For example, use the symmetrized debiased sample matrix and the calibrated commutator, clipping the real variance tᵀŜt below at zero if necessary. The estimate then has modulus at most one and converges in probability and in mean. This uses the Gaussian deduction from the estimated covariance. Directly dividing an empirical characteristic function by a vanishing pointer characteristic function need not be statistically consistent at the available block count.

The same result covers a finite outcome experiment in the effective description when each outcome has finitely many specified Kraus operators, each a finite complex linear combination of these Weyl operators, with the usual completeness relation. Expand the probability of a branch with Kraus product K = Kᵣ … K₁ as ⟨K†K⟩ and sum over the unobserved Kraus indices. Every term is one of the ordered words above. A finite adaptive decision tree simply uses the union of its branch menus. Projecting an estimated probability vector onto the probability simplex is continuous and leaves the true vector fixed. Subsequent finite randomized relabeling preserves convergence. Normalized probabilities conditional on a selected branch require positive limiting branch probability. These are inferred predictions for the specified effective instruments. The journal does not contain the outcomes of arbitrary interventions on the meter.

For mutually commuting readings, convergence of their covariance matrices also gives weak convergence of the corresponding centered Gaussian laws. This covers bounded continuous classical postprocessing and bins whose boundaries have zero limiting probability. For noncommuting fields the ordered words alone do not give a joint classical distribution. A general detector, a discontinuous rule at an atom, a singular point field or a changing family of increasingly sharp tests needs its own approximation and error bound. No independent physical time conversion, particle sector or additional spatial direction follows here.

## Finite meters and the random stop

The ideal law has no deterministic bound on the number of journal entries over all coin histories. For instance, two separated opposite defects can persist through any prescribed finite number of passes if all odd services keep the extra unit with its current holder. A fixed finite memory cannot promise every raw transcript at arbitrary duration. The following is a growing finite approximation for the measured comparisons. It counts failures and never waits after the true minimum.

**Duration budget.** From any active load configuration choose a shortest path between a vacancy and a double. Its interior is singly occupied. In the next pass let all odd services keep their input allocation except for one chosen swap moving the vacancy along the first edge of that path. If a strict repair occurs, the number of opposite pairs drops. Otherwise the path distance drops, since every other load stays put. For distance one a strict repair is forced with all odd allocations held fixed. Iterating gives settlement in at most N² passes on some prescribed choices of signs. The probability of those choices is at least ρ = 2^(−EN²), uniformly in the starting loads. Therefore

    Pr(T > H) ≤ (1−ρ)^floor(H/N²).

For tolerance ε choose H making this at most ε. No extra comparisons are made at a short stop. An excess duration is an explicit transcript overflow, with a bounded failure output. The comparison budget can instead cover the first M passes for the consistency argument, which needs no later meter records. Storing a complete load history to the true stop still needs its own budget.

**Gate and energy budgets.** Use the finite local instruments of [Chime II](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/CUTOFF.md#what-is-finite). Generate the split by binning Y and D with an exact sign boundary at D = 0. The sign is an independent fair register, so it can be represented exactly. Store the allocation sign even for a tail bin. Integrate each instrument over its bin, project the operated outputs onto d levels per corner, and replace rejected local outputs by the flagged ground block. Keep the bin and flag and continue. Use the normalized truncated thermal input. This is a trace-preserving finite gate construction. It respects the exact joint binned ideal split before the output projection. The resolution of the two analog endpoint values is now that of the reconstructed pair Y ± D/√s. A finite rounded tie never overrides the stored sign.

For a fixed load path through at most H passes take

    C = n + H(4E+n),       G = 81(1+6H),
    U = G²(2vn + 5nH + 9E H²),       Q = 3U + 2/s + 1.

C covers preparation, both edge layers, rates, local load kicks and split differences. The propagator norm bound G follows from two partial ends of norm at most 9 each and the whole-pass rotation, using |sin(rθ)| ≤ r|sin θ| including the free common direction by continuity. The total recoil second moment per pass is s(tr K + n)/2 ≤ 5n. A partial or full displacement BᵀJ has norm ≤ 3√E. The deterministic shifts can add coherently, accounting for the H² term. Conditioning on the load path preserves independence of the zero-mean noises. Thus U bounds the expected sum of squared quadratures at every ideal gate, and Q bounds every pointer second moment in the Y,D,P,Z coordinates. For D one can condition on all allocation signs but leave magnitudes unconditioned. The [projection argument](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/CUTOFF.md#error-on-the-actual-recorded-comparisons) then bounds the trace norm change, including flags, by 3C√(U/d). The probability of any analog tail beyond range R is at most CQ/R² on the ideal circuit.

**Actual products.** For a finite family of comparisons at this H, every predicted residual is affine in the combined reports at fixed load path. Take A ≥ 1 bounding the sum of absolute coefficients including the intercept for each linear form used. This can be computed from the prefix filter or maximized over the finitely many discrete paths. Let V = A²Q. Each such form has second moment at most V and fourth moment at most 3V² by Gaussianity. Clip each form at ±K₀ before taking a product. On an available path the difference of the ideal product mean from the finite clipped mean is bounded by

    √6 V^(3/2)/K₀
      + K₀² [3C√(U/d) + 2CQ/R²]
      + 2 K₀ A Δ,

where Δ bounds the rounding error for each combined pointer outside the tails. The first term follows by Cauchy–Schwarz on either clipping event. The others follow from trace norm, tail probability and the Lipschitz bound for products of clipped factors. Choose K₀ first, then d,R and Δ for each tolerance. Known subtractions can be made exactly in the comparison. For unconditional products the duration tail must also be controlled. The M-pass estimators are defined on a fixed prefix with a separate short-history indicator and incur no duration truncation there. For a full-history comparison on T ≤ H use a separate overflow outcome and compare the same bounded statistic on the ideal history, with its failure probability included.

For convergence in probability of the fixed-prefix sample estimates, make the probability of any flag, tail or clipping event tend to zero by a union bound over the finite list at each level. The trace norm estimate compares whole record distributions. Make the rounding error of each averaged product tend to zero as well. Invert a debiased matrix only where its limiting smallest eigenvalue is positive. For the raw drift ratio require the averaged errors to be o(s) and mark an unresolved denominator below s². The lower bound on R in the drift proof makes that event negligible. These choices transfer the preceding consistency results with a growing budget.

Every retained finite transcript now has a finite alphabet. For computably specified calibrations and a fixed finite measurement menu, the clipped products, ordered Weyl estimates and branch probabilities can be evaluated with an additional absolute tolerance tending to zero. For example, regularize a scalar division by replacing its denominator below the stated positive threshold by the threshold and record the unresolved case separately. For the matrix inverse use an eigenvalue floor below the positive limiting bound. The finite set of inputs admits a finite precision approximation to these continuous functions, even by a table. This transfers the bounded Weyl predictions by continuity. It does not require exact canonical commutators of finite matrices or differentiation of a cutoff characteristic function. No uniform guarantee conditional on an arbitrarily rare analog prefix, fixed resource bound at all refinements or numerical execution of those large finite gates is implied.
