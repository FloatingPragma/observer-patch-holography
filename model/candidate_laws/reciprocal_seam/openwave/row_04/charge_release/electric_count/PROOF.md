# From electric products to a count

This is the finite inference for the [Level 1 experiment](README.md). The chart and free update are those of the [declared construction](../../../../SPEC.md#declared-construction). Assume 26 positive regular oscillators, no extra radiative channel, calibrated electric units in thirds, an unchanged charge sector after the blank herald and the same ensemble at each appointment. Only the detector calibration and comparison are inverted. [Generation](measure.py) uses the [original launch](../PROOF.md) including c5.

## Geometry and sharp probes

The enrolled graph has 105 seams, 80 owners and one component, hence 26 independent circulations. Each nonzero row of C joins two of 27 faces with opposite signs. Its restriction to any listener set has rank 27 minus the number of components on those faces, including isolated faces. The [listed links](readings.json) give a tree. Losing any one leaves rank 25. Requiring minimum graph distances 0 through 7 from the six launch addresses gives available ranks 26, 26, 25, 22, 18, 12, 7 and 1. Only 18–28 is at distance one in the chosen set. This proves minimality for reconstructing **all electric coordinates at one appointment**. A single pair and many waits can still give a [different bound](../coverage/README.md).

Use the measured charge divergence and the unique curl-free gradient for the stationary offset. The sharp calibrations use matched copies, each with a single booked full exchange of an upper and a colour (+1 change), or lower and upper (+3 on a source). Balance total charge with spectator singles elsewhere. Subtract a no-exchange copy to cancel the common initial readings. Write A and B for the 26 by 29 matrices of first and second successive changes on the listeners. These are stored as exact rational numbers. The first 26 columns use the listener inputs. The last three use the source inputs. With one initial impulse E₀ and zero flux change, the [face law](../../../../SPEC.md#electric-seams) gives

~~~text
L = h² C diag(area)⁻¹ Cᵀ,     E₁ − E₀ = −L E₀,
E₂ − E₁ = (2I − L)(E₁ − E₀).
~~~

Subtracting an equal pulse after one wait produces precisely these two consecutive differences at release and one wait later by linearity.

## Predict the two packets from these pulses

Set K = −A[:,0:26] and J = −B[:,0:26]/2. Use the positive frequency branch and the c4 bracket, leaving σ = h/κ unknown. In the [free mode construction](../../quantum_flight/launch.py), the electric coefficient F for mode i is the corresponding column of C diag(area)⁻¹ᐟ² in the right singular basis, multiplied by √(κ/(2νᵢ)) and restricted to listeners. Here cos φᵢ = 1 − h²λᵢ/2, sin φᵢ = hνᵢ and λᵢ is the squared singular value. Thus F₀ = √σ F satisfies

~~~text
K = 2 F₀ diag(sin φ) F₀ᵀ,     J = 2 F₀ diag(sin φ cos φ) F₀ᵀ.
~~~

Solve JV = KV diag(cos φ) with VᵀKV = I. All phases are distinct in (0,π/3], also checked [by exact rank](../../../row_23/price_spectrum/PROOF.md#distinguishing-every-travelling-line). Up to matched signs and order, W = diag(√(2 sin φ)) Vᵀ is F₀⁻¹. The transformed electric vector at wait k therefore has components (aᵢ exp(−ikφᵢ) + adjoint)/√σ. The estimator receives no area, action, source displacement or vacuum covariance.

Let x and y be W times the source columns of A and B respectively. Form d = (x + i(y − x cos φ)/sin φ)/2 rowwise. This solves for the two quadratures of each sharp pulse in common units. Use the [two fixed input columns](count.py) Q and the isometric polar factor U of dQ. Its two columns predict the packet pair. The unknown common scale cancels. At start n test diag(exp(−inφ)) U, also retaining U and the reversed prediction as controls. Local mode signs cancel between data and templates.

## Four successive waits

Each bank stores products **after subtracting the calibrated gradient**. For each wait the 351 upper triangle entries are in listener order. Divide the signed integers by 10¹¹. For each product assemble its unnormalized reference matrix by multiplying the four numbers by I, X, Y, Z respectively and summing with factor 1/2. Apply W on both spatial indices. The operators below are in the local frame at the first wait n of the bank. For each distinct pair i,j the four samples at k = 0,1,2,3 are combinations of exponentials exp(−ikω) with

~~~text
ω = φᵢ−φⱼ,  φⱼ−φᵢ,  φᵢ+φⱼ,  −φᵢ−φⱼ.
~~~

All four roots are distinct. The first coefficient is the reference matrix Zᵢⱼ = Tr_field(aⱼ†aᵢ ρ)/σ. On the diagonal use columns 2, exp(−2ikφᵢ), exp(2ikφᵢ). The first coefficient then includes ρ_ref/(2σ) from the commutator. This is an operator identity even on displaced or noisy inputs. The minimum singular value across these systems exceeds 0.0060. The off-diagonal system has four independent degrees of freedom per real Stokes component. Three consecutive samples alone leave an ambiguity in the general system.

## Count and scale

Write U for the template at the tested appointment and b = U†a. Use N for total number, S for the number in b and T for the two by two operator with entries Tᵣₛ = bᵣ† bₛ acting jointly with the reference. Form three contractions of Zᵢⱼ,ᵣₛ by summing against δᵢⱼδᵣₛ, Σₗ Uᵢₗ* Uⱼₗ δᵣₛ and Uᵢᵣ* Uⱼₛ. Call the outputs n, s, t. The extra diagonal terms give

~~~text
⟨N⟩ = σ n − 13,     ⟨S⟩ = σ s − 1,     ⟨T⟩ = σ t − 1/2.
~~~

For V = (b₁†, −b₀†), normal ordering gives T−S = I−V†V. In the one-quantum sector T equals twice the projector P onto (|0⟩ b₀† + |1⟩ b₁†)|vac⟩/√2. This target requires vacuum in every other radiative mode. S includes P there. On zero quanta all three observables vanish. With at least two quanta, 2(T−S)−N ≤ 2−N ≤ 0. All preserve total number, so for every input of finite second moments, including coherences across sectors,

~~~text
2⟨T−S⟩ − ⟨N⟩ ≤ p = ⟨P⟩ ≤ ⟨T⟩/2.
~~~

The largest squared Schmidt coefficient of this target is 1/2, bounding every separable preparation even after a source success flag. A prepared entangled replica remains indistinguishable.

Since N ≥ S and T−S ≤ I, for the observed positive denominators

~~~text
12/(n−s) ≤ σ ≤ 1/(2(t−s)).
~~~

Use a lower bound d on t−s and an upper bound u on n. With 2d ≤ u, even **without the bridge**, p ≥ 14 + σ(2d−u) ≥ 15 − u/(2d). See [Lean](Count.lean) for these scalar implications. At the first corrected start the registered scale lies within [0.0185126, 0.0189049] after errors.

Separately prepare a double at leaf 12, a vacancy at 16, three +1 colours elsewhere and remaining neutral uppers. Gauss gives outward −3 on the only link. The [strict write](../../../../electric.py) puts equal total weight on −3 and 0. No transverse update touches this bridge. After one record, apply phase −α to the moved arm and undo the write. Under the **c4 seam-local phase convention**, the blank probability equals (1 + cos(9σ/2 − α))/2. Use α = 0, π/2. Each whole turn adds 4π/9 to σ. Only one branch intersects the electric interval. An extra central phase or an independent bridge scale defeats this inference. The no-bridge bound remains available. The controls use the corrected calibration for their own action setting.

## Precision and independent checks

Use total error ≤ 10⁻⁹ on each reported signed product including background subtraction. The [reader](count.py) pulls each contraction back to real linear weights on those inputs. The largest absolute row sums across tested templates are below 4,109, 49,601 and 62,655 for n, s and t respectively. Use each individual sum and add 10⁻⁵ absolute allowance per contraction for calibration and arithmetic. Here the pulse differences are exact. For an inexact calibration the same allowance would suffice with error ≤ 3 × 10⁻⁷ in each weight row in ℓ¹ norm on products bounded by 15, and arithmetic error ≤ 5 × 10⁻⁶. These are conditions, not certified floating-point enclosures. Errors ≤ 1.5 × 10⁻⁷ per blank probability imply angle error at most arcsin(2√2 × 1.5 × 10⁻⁷), giving scale error below 10⁻⁷. For each output propagate the product of both error intervals before rounding lower bounds down and upper bounds up. Neither finite sampling nor an instrument achieving these tolerances has been demonstrated.

An independent reconstruction with real sine and cosine columns and symmetric whitening reproduced all displayed N, S and T to 5 × 10⁻⁸. [Tests](test_count.py) include displaced thermal input with a polarized reference, direct projection of every source bank, branch ambiguity, an omitted listener and wrong timing. An exactly calibrated step ratio does not determine an independent physical time or action unit.

## Check on another instrument

Let A₀ and B₀ denote the first 26 columns. On separate copies let r be the first electric changes at 52–56 from those listener pulses. For a sharp source held after opening, put z₀ = 0 and z₁ equal to the last three columns of A. Every subsequent electric change is a circulation. Since the listeners span that space, their successive changes obey

~~~text
zₖ₊₁ = B₀ A₀⁻¹ zₖ − zₖ₋₁,      ΔE₅₂₋₅₆(k) = Σⱼ₌₁ᵏ r A₀⁻¹ zⱼ .
~~~

The distant contact starts unchanged. The [price identities](../../../row_23/price_spectrum/PROOF.md#what-is-read) turn this prediction into three normalized signals, the first two equal to ΔE/3 and the third the average of this and the preceding signal. Use the same zero at the first appointment. [Replay](prices.py) compares both charge banks, averaging all four other-address possibilities before differencing, leaving every price outside the reconstruction. The separate sharp launch retains its address. The four-wait experiment erases it. Only the common pulse response transfers.
