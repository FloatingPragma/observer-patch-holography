# From signed electric readings to a joint test at every positive wait

## One opening and two compatible measurements

Use the [registered strict column](../../../electric.py) with double 1 and vacancy 3. Use the [same background](../charge_release/PROOF.md) as the three-contact experiment. At 10 and 25 put lower singles, at 11 and 66 neutral singles. This preserves all initial charges and leaves just one strict comparison on the whole sphere. Keep both coin outputs. The two words are stay (5,4), zero flux change, and move (4,5), change +3 on seam j. Absorb the minus sign of stay. The symmetric coin factors out. No instruction, measurement, selection or reference is added during the free wait. Single stocks stay put by the [service check](../../row_23/released_onset/PROOF.md). The signed electric record evolves on every continuing c3/c6 comparison under [c4](../../../SPEC.md#declared-construction).

At appointment n, use the address qubit in the frame that subtracts the sharp +3 translation from the moved word. This is the local, gauge-compatible comparison made by the registered inverse, including the seam. With T = |0⟩⟨1| in the order stay, move, the two blank contrasts measure T+T† and −i(T−T†). Use the ordinary inverse and the inverse with a quarter turn on move, counting every nonblank as minus. On separate copies measure the sharp address projectors P₀,P₁. The phase convention and coherent receiver are supplied. A different dressing would be a different comparison.

Fix the same Gauss sector after dressing on all comparison copies. Compare the charge inventory on sacrificial copies. Unknown longitudinal offsets would invalidate the quadrature inversion. The outside pairs use signed E minus the initial stationary gradient measured on matched blank copies. A write on j affects no other E at that instant and does not translate the face flux Φ. At n the outside E and the **previous** outside E both commute with the address comparison, since

    E(n−1) = E(n) − h C A⁻¹ Φ(n).

This is the inverse of the last electric update, with C the signed face boundaries, A their areas and h=1/3. Thus read the earlier copy first and compare its address at n, or read both at n. An arbitrary later E need not commute with the inverse. Read it with the unchanged sharp address only, or verify the stronger separation below. Each appointment uses fresh copies. The observer correspondence and continued availability of the free comparison are assumptions. Graph distances give no ruler or travel time.

## A bound independent of the radiative preparation

For a list of outside operators Bᵣ define the test in the chosen detector units

    W = Σᵣ |⟨T Bᵣ⟩|² − p₁ Σᵣ ⟨P₀ Bᵣ†Bᵣ⟩,    p₁ = ⟨P₁⟩.

For every mixture of product preparations across the two calibrated algebras, W ≤ 0. On a product, |⟨T⟩|² ≤ p₀p₁ by positivity and |⟨B⟩|² ≤ ⟨B†B⟩. Apply the triangle inequality to the mixture, then Cauchy–Schwarz to the square roots of its weighted p₁ and weighted p₀⟨B†B⟩. Sum over r. This also holds for an integral with finite moments. The [scalar check](Bound.lean) gives the final sum inequality. A positive W excludes all such replacements under the specified calibration, including one with a private classical record of the charge. It is a trusted measurement test, with no Bell locality inference. An incoming entangled resource or a receiver with extra interactions can change the conclusion about origin.

## A distant station and its two faces

Observers 54 and 55 share the seam h₀ farthest in contact count from 1 and 3. The 15 seams in its two face boundaries omit j. For K₀ = C A⁻¹ Cᵀ/9, (K₀)ₕ₀ⱼ=0. This makes even the next E at h₀ insensitive to the terminal translation. On copies centred at n define

    M = [(I−K₀/2) E(n)]ₕ₀,      X = 7 Eₕ₀(n)/5 − M,
    Y = (Eₕ₀(n+1) − Eₕ₀(n−1))/2,      B = X+iY.

The [recurrence](../quantum_flight/PROOF.md) gives Eₕ₀(n±1)=M±Y. Thus the mean of the two squares minus the square of M measures Y², even for noncommuting M and Y. Use those squares weighted by the stay indicator. For the cross term with T use signed means. Each sign is read at n in all three settings.

For the real electric coefficients F on the positive modes write E=F(a+a†), c=cos φ, s=sin φ and σ=h/κ. Then K₀=2σ F diag(s) Fᵀ. Two successive electric increments at h₀ after its own unit sharp write are A₁=−(K₀)ₕ₀ₕ₀ and A₂=−2[(I−K₀/2)K₀]ₕ₀ₕ₀. Hence

    −i[X,Y] = (−7 A₁/5 + A₂/2)/σ,     B†B = X² + Y² − (−i[X,Y]).

This is 203/30 in the registered units. Use the [independent reverse-visit scale](../../row_23/pulse_scale/README.md) on this same chart and bracket. The [rational reader](read.py) allows 10⁻⁹ per increment, the recorded scale interval and 10⁻⁶ per reported sign product, weighted square and probability. Those errors include centring, orientation, detector response and any rounding. Each component of ⟨TB⟩ costs at most 10⁻⁶, the square combination costs 3 times that before subtracting the commutator. Extremize both terms outward. An inverted calibration or negative upper number is inconsistent.

## Recovering the whole joint record

Reuse the [26 disjoint pairs and exact sharp responses](../charge_release/electric_count/PROOF.md). None touches 1 or 3. Some are nearer than the distant station. For the first and second increments write −K,−2J on these pairs. The exact checks give 2J−K and K−J positive definite. Solve JV=KV diag(c) with VᵀKV=I. The transform H=√σ diag(√(2s))Vᵀ converts the outside electric readings to the 26 quadratures x=a+a† up to signs and ordering. This uses the known complete transverse rank of the sphere. For each line set y=−i(a−a†). With the earlier reading x₋=cx−sy the two sign correlations give

    ⟨Ta⟩ = [⟨Tx⟩ + i(c⟨Tx⟩−⟨Tx₋⟩)/s]/2.

On the stay branch P₀ the next reading satisfies x₊=cx+sy. Measure the sharp address without an inverse. The unnormalized stay-weighted number is

    ⟨P₀ a†a⟩ = [(1−c²/s²)⟨P₀ x²⟩ + ⟨P₀ (x₋²+x₊²)⟩/(2s²) − 2p₀]/4.

The three identical simulated stay matrices are stored once. The estimator allows independent errors on all three. Neither a ground nor a pure input is assumed by the inequality.

The [reader](outside.py) uses H/√σ with row absolute sums w. At error ε=10⁻⁹ per raw real component, including each probability, the norm error on the vector of cross terms before the scale is at most ε‖w(1+(1+c)/s)‖/2. The unscaled sum of the three weighted square terms costs at most ε Σ w²(|1−c²/s²|+1/s²)/4. Use the lower scale for squared correlations and the upper for the squares. Add 26ε/2 for the stay frequency and allow 10⁻⁷ numerical error separately on the number and final difference. These are deterministic precision assumptions under the exact rational impulse calibration. The numerical evaluation is cross-checked, without interval certification of the eigensolver. No finite-shot confidence is claimed.

## Why the wide test is strictly positive at every available n ≥ 1

Here use the **preparation** as well. The [Weyl calculation](../../row_23/released_onset/PROOF.md) with the [stationary background](../charge_release/PROOF.md) predicts, in the terminal frame, equal amplitudes for stay with vacuum and move with coherent displacement

    d = (Rⁿ−I)α,    R = diag(exp(−iφ)),    α = transverse write from the +3 shift.

The relative phase changes with the background. Its value drops out of W. The stay number vanishes. For Bᵣ=aᵣ the magnitude of each correlation is exp(−‖d‖²/2)|dᵣ|/2. Thus

    W = exp(−‖d‖²) ‖d‖² / 4.

One nonzero first electric response (1/6 at the first responding listener in array order) forces α≠0. The two positive-definiteness checks on the exact rational increments imply that **every root** c of det(J−cK) lies strictly between 1/2 and 1. This includes every algebraic conjugate of each root. Suppose one line returned at positive n. Its R would be a root of unity, so 2−R−R⁻¹=2−2c would be an algebraic integer. Its minimal monic polynomial over the rationals would have integer coefficients. But all roots of that polynomial lie strictly between zero and one. Their product cannot be a nonzero integer. Hence no such line returns. This proof uses the **exact** impulse law. No finite-precision spectrometer alone could exclude every rational phase.

It follows that the joint test is positive for each finite positive wait on this construction. The result starts at 1. At opening d=0 and the test is zero. On a finite set of modes, arbitrarily close returns are possible. Divide the phase torus into smaller and smaller boxes and take the difference of two powers in one box. No positive resolution works uniformly forever. This statement concerns a family of matched copies and ideal comparisons. The 21 reported lower bounds separately account for limited precision.

A replacement that copies the charge perfectly destroys the off-diagonal report while preserving all outside field statistics. Shuffling the two parties' reports independently within each setting preserves their separate marginal records, even the terminal fringes. The first replacement preserves the original classical charge correlations as well. Neither passes. A stationary charge entangled with travelling radiation **does** pass. Perfect readings of an endpoint still preclude decoding its phase from the field alone by the [independent receiver bound](../released_memory/ORDINARY.md#why-the-phase-has-no-independent-distant-reader).
