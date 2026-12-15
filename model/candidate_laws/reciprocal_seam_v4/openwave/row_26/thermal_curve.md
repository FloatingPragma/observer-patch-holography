# A two-sided entropy change on the whole scalar diamond

**The [beam](null_beam.md) admits a positive path through the reference on either side of zero, even with arbitrarily high frequencies.** A single preparation has the signed mixture’s first variation for all bounded regional measurements and for vacuum-subtracted entropy on all three overlapping diamonds. The construction reduces the change in very cold modes at each nonzero setting. This avoids the [shrinking range of the linear prescription](thermal_path.md).

[Bounds](thermal_curve.json) · [Calculation](thermal_curve.py) · [Independent controls](test_thermal_curve.py) · [Regional first law](current_ball.md#two-independent-routes-to-the-derivative)

## 2a · What C and D could compare

Keep the supplied free scalar, region, vacuum and untold profile choices of the beam comparison. C uses a finite set of local oscillator pairs and D compares the same calibrated tests. The vacuum on these modes can be put in independent thermal form. Supply control of the real and imaginary parts of their coherent amplitudes **before** any counting. Finite here refers to the number of modes. The sign tapes do not implement the lottery.

On a given finite set let n>0 be each mode's mean occupation and β=log(1+1/n). The Gaussian lottery of coherent amplitudes with independent real component variances n/2 reproduces this reference. Write vᵢ for the displacement vectors of f,g,h, with signs sᵢ=+1,+1,−1. Both components of each mode are included. For either sign of 0<|t|≤1 put

    a=|t|^(1/3),   wᵢ=√[n/(n+a)] vᵢ      component by component,
    Σₜ=Σ+t Σᵢ sᵢ wᵢ wᵢᵀ,                Σ=diag(n/2).

Draw this centred Gaussian and hide the amplitudes. On the single longitudinal band of the beam, L is the power of f and g,h cancel. The zero-count probability is p₀/√[1+2p₀ t L n/(n+a)]. At zero its derivative is −p₀²L as before. This formula uses the lottery built **on this band**. In a larger apparatus first apply the prescription there and then restrict. Softening and restriction generally do not commute.

## A bound independent of the number of modes

Use the [same nested exhaustion](current_ball.md#two-independent-routes-to-the-derivative) by regular finite symplectic families generating the open ball. Write j for the level. Assume faithful Gaussian restrictions and finite coherent relative entropies Kᵢ on the full ball. The coherent displacement vᵢⱼ costs

    Kᵢⱼ = Σ_components β vᵢⱼ² ↑ Kᵢ,     K = Σᵢ Kᵢ.

This is the thermal logarithm and convergence of relative entropy under increasing restrictions. Since 1/(n+a)≤1/[a(n+1)]≤β/a, the trace norm of B=Σ⁻¹ᐟ²(Σₜ−Σ)Σ⁻¹ᐟ² obeys

    ‖B‖₁ ≤ 2 |t| Σᵢ Σ_components vᵢⱼ²/(n+a) ≤ 2K |t|^(2/3) = b.

Take b≤1/2. The covariance is positive at every level. Preparing coherent oscillators from the lottery and restricting to any smaller family cannot increase relative entropy. For eigenvalues z of B, the classical Gaussian bound gives

    D(ρₜ ‖ vacuum) ≤ ½ Σ [z−log(1+z)] ≤ b²/2 = o(|t|).

Here z−log(1+z)≤z² for |z|≤1/2. The bound also applies to any further measurement. It controls the entropy remainder, **not** the error in replacing softened modular energies by the original energies at finite t.

## A single compatible path

Using the lottery separately on every family would leave a gap. It suffices to take a limit of the large preparations **after restricting**. Here are details to make this step precise.

1. A coherent mean on level j restricts to a coherent mean on k≤j by a real linear map, since the characteristic function acquires just a linear phase. The map contracts the modular norm squared Σ β v² by relative entropy monotonicity. Thus the restrictions wᵢⱼ→ₖ(t) have norm at most √Kᵢ. On each compact t interval away from zero they are equicontinuous in that norm since the derivative of the softening multiplier has magnitude at most 1/(6|t|). A common diagonal subsequence converges at every fixed k locally uniformly for t≠0. Call the limits uᵢₖ(t). They are compatible under restriction. The centred Gaussian at level k with reference **quantum** covariance plus t Σᵢ sᵢ uᵢₖuᵢₖᵀ in coherent amplitude units is the limit of the restricted Gaussian preparations. This follows by evaluating each Weyl characteristic function. Its uncertainty inequality and relative entropy bound persist. No positive classical lottery at the smaller level is required.
2. These consistent readings give a normal regional preparation. For clarity, the relative entropy bound on every finite family implies uniform absolute continuity on effects by the binary inequality p log(1/q)≤b²/2+log 2, where p and q are preparation and vacuum probabilities. On the union of the local algebras, bounded strong-star null sequences therefore have vanishing expectation by applying the inequality to scaled X*X and using Cauchy–Schwarz. Bounded strong-star approximation extends the functional to the generated von Neumann algebra, normally since the same bound persists on its effects. Equivalently use bounded nets. Relative entropy increases to its full value along this exhaustion.
3. In each fixed family the limiting means converge to the original means as t tends to zero. To see uniformity before restriction, a thermal mode can be obtained as the output √(n+1) b + √n c† of a two-mode squeeze on vacuum inputs. Displacing the first input by v/√(n+1) realizes mean v. The squared input displacement difference between the original and softened means is at most

       Kᵢ sup_{β>0} (1−√[n/(n+a)])² / [β(n+1)] = o(1).

   Above any large β cutoff the factor is at most its reciprocal. Below it the multiplier tends to one uniformly and β(n+1)≥1. Coherent input trace distance is bounded by the displacement distance and contracts under the channel and restriction. Thus all fixed-family Weyl phases agree in the limit. Boundedness of the finite vectors gives uᵢₖ(t)→vᵢₖ. In fact the convergence in the smaller family's modular norm is uniform in j for fixed k: the difference vectors have bounded norm and every subsequential limit must have trivial Weyl phases.
4. At each fixed k the derivative is exactly the signed displacement tangent of [the finite proof](thermal_path.md#why-every-bounded-reading-has-the-same-tangent). This agreement is uniform over bounded effects. In the large lottery expand the whitened Gaussian density along I+rB, 0≤r≤1. Its second derivative has L¹ norm at most 2 Σ[z/(1+rz)]²≤8b². Indeed the log derivative has variance ½ Σ[z/(1+rz)]² and the absolute second log derivative has mean at most three times this variance. The linear density term prepares t times the signed balanced-displacement tangent with w replacing v. The trace norm error is at most 4b². Replacing w by v in that tangent costs o(1) before multiplication by t, uniformly by the preceding vacuum-input estimate. The balanced coherent projector tangent is a continuous quadratic in its input vector, from the vacuum, one-particle and two-particle terms of the exponential series. The original tangent itself is normal by the smooth finite-norm coherent extensions of the three waves. Restriction, passage to the subsequence and bounded approximation now give o(|t|) error on the whole unit ball of observables.

## Entropy needs a separate limit

At each fixed t the modular costs of uᵢₖ(t) increase with k to Uᵢ(t)≤Kᵢ. Taking t to zero at any fixed k gives liminf Uᵢ(t)≥Kᵢₖ by step 3. Therefore Uᵢ(t)→Kᵢ. At finite k the entropy change is the expectation change of the reference negative log density minus relative entropy. The former is t times the signed sum of these costs. Both terms have limits, so for the same vacuum-subtracted entropy convention

    ΔS(t) = t Σᵢ sᵢ Uᵢ(t) − D(ρₜ ‖ vacuum),
    S′(0) = K_f + K_g − K_h = 8π²R⁴λ²/15.

No subtraction of divergent absolute entropies is used. This proves existence, without a uniqueness claim for the finite-t path.

## One preparation for all three observers

Run the construction once on a larger open diamond containing the three closures. The following argument shows why the smaller observers may use different mode decompositions.

For a compatible family of coherent shifts define its squared norm as the increasing limit of its modular costs. It is a quadratic form by the finite parallelogram identities. Each finite-cost shift defines a normal displaced reference on the larger region by the same binary bound as in step 2. Its relative entropy is this squared norm by increasing restrictions. The norm therefore contracts on restricting to any smaller open diamond. Write u=uᵢ(t), v=vᵢ on the larger region. Then

    ‖u−v‖² = 2‖u‖² + 2‖v‖² − 4‖(u+v)/2‖² → 0.

Indeed ‖u‖²≤Kᵢ=‖v‖² and the midpoint cost has lower limit at least Kᵢ by convergence on every fixed family. Apply contraction to the **difference shift**. On every smaller diamond the individual squared costs converge to the correct regional values, with error bounded by 2√Kᵢ ‖u−v‖. This bound is independent of the smaller diamond.

The covariance formula also restricts with the same shifts. On the union of the chosen families its characteristic function is the reference characteristic function times exp[−t Σᵢ sᵢ θᵢ²/2], where θᵢ is the phase the coherent shift uᵢ gives that test. For any local Weyl test approximate in the vacuum one-particle norm by tests of the union. The shift phases are continuous real linear forms there, since their finite-level norms are bounded by a constant times √Kᵢ by Cauchy–Schwarz and 1/(1+2n)≤β. Strong continuity and normality give the same identity for tests in the smaller region. Thus their own finite restrictions have the claimed modular cost changes. The entropy remainder bound contracts as well. This proves simultaneous first variations, without assuming equality of the filters used by different observers.

**Common support.** In the original flat chart take |m−1/2|+|r|<1/5. The six [tips](null_beam.json) have left side below .154. Causality puts the three closed diamonds inside this larger one, still in the prepared plateau. On its central slice |l|≤.206 because the null profile has flat time derivative α<1.03 and spatial gradient of the same magnitude. For radius r₀=1/5 and z=.206, summing the three canonical costs gives

    K ≤ (8π²r₀⁴/15) (1.03)²(1+2z²) + (4π²r₀²/3) [z²+(1+z⁴)/2] < .296.

The first term bounds the gradient contributions and the second the squared profiles. Thus b<.148 at |t|=1/8 even on this common preparation. The bound on the entropy remainder per |t| is 2K² |t|^(1/3). The modular convergence argument gives no rate for its separate error.

**Check on group 4077605815.** Use the three frames of the [beam receipt](null_beam.json). In flat rest coordinates l=d−λx at the central time. Integrate the canonical formula over transverse disks with u=R²−x². For profile F the cost is π²/R times the integral from −R to R of uF²+u²λ²(F′)²/2. Five Gauss nodes integrate the polynomial exactly up to numerical rounding. At rest the costs are .00013955, .01376213 and .01380926. The signed slope is .00009242593. For constructions on the three individual diamonds separately b<.015 at |t|=.125. In the −.6 frame the unsoftened [16,17] band already fails positivity at t=−.125. The softened single-band change retains only 2.18×10⁻⁴⁴ of its original coefficient at this setting. At |t|=10⁻¹⁵ the entropy remainder per |t| is below 2×10⁻⁸ for the individual constructions and below 1.76×10⁻⁶ for the common one. These bounds concern the assumed effective field.

**2b · What this removes and what remains.** The [finite stationarity lemma](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53) needs both sides of the reference. The field now permits them on fixed overlapping regions. This does not establish a globally allowed v4 preparation, the response of the same registers when boundaries move, or preservation of proper volume. An independently justified ceiling, an identified area contribution and physical admission at fixed proper volume are still needed. The area response has supplied no input here.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.thermal_curve` and test `test_thermal_curve.py` from the repository root.
