# Two rotations of a tag test the area response

**An angular measurement reproduces the required first variation on all colour preparations near the clock reference.** It measures the input angle needed for a fixed separation of the receiver's frequencies. The same apparatus resolves changes invisible to the full contact record. This extra information rules out one finite entropy ceiling even though its first variation works.

[Rates and slopes](word_angles.json) · [Computation and tests](word_angles.py) · [Transmission protocol](word_survey.md#the-same-test-with-a-readable-clock) · [Reference](contact_clock.py)

## The comparison at count three

Use fresh copies of the same Level 4 stationary reference, exterior and 243-word comparison. At one, after undisturbed A, send 481→291. On separate copies send 290→483 and 480→481 together. Use independent settings, averaging the other tag to I/3 in each marginal. For rotated tags this requires a uniform choice of anchor, axis and sign on the other leg. Retain every answer.

In each of the four [common bases](../consensus/volume_response.py) take each ray x as anchor once. Use the displayed vector phases. The two transverse vectors are the next basis vector and **i times** the previous one, cyclically. For each axis a send cos(θ)x ± sin(θ)a, with θ = π/12. At the receiver, for each axis b on separate copies, count the two rays (x ± b)/√2 and the orthogonal remainder. Form the difference of the first two probabilities, then the difference between opposite sends, divided by 2 sin(2θ). This gives Jᵦₐ. Halving θ gives the same matrix. For the simultaneous tags the unobserved transmitter acts on the receiving holder. In relay–receiver order, average the pair with the product of its relay marginal and I/3. The [asymmetric control](test_word_probes.py) checks both directions on distinct colours against all four live holders. The input projector difference is exactly sin(2θ) times |x⟩⟨a| + |a⟩⟨x|.

J is the local derivative of **half** the receiver probability imbalance with respect to the two input rotations. Every reference matrix is I/4. Relative to reference, a small disk of fixed tolerance in the two receiver readings covers the following area in the input angle plane, averaged over frames,

    W = mean 1/(16 |det J|).

A singular response prevents that inversion. The receipt leaves finite readings unset there. The linearized comparison uses only the nonsingular reference. At θ = π/12, absolute error ε per raw probability costs at most 4ε per matrix entry and 32ε in each channel's slope per unit admixture, given the exact reference. No sampling precision is assumed.

## A single calibration and a held test

For a fixed channel Φ the mean g of the half traces of J equals (Tr Φ − 1)/8, with Tr the trace as a linear map on matrices. In each basis the six normalized axes give the three real and three imaginary off-diagonal matrices. The four omitted traceless diagonal planes are mutually orthogonal by unbiasedness and exhaust the eight traceless directions. Thus the 24 axes count the traceless space three times. The identity contribution to Tr Φ is one by trace preservation. Equivalently the twelve-ray match T has mean (Tr Φ + 3)/12 by the second moment of the rays. Hence g = (3T−1)/2. The angular experiment has different raw outcomes, but the averaged first derivative contains the same information as the match.

Differentiating at I/4 gives δW = −8 δg. For the three [registered paths](word_survey.md), with p₁ and p₃ the first A odd probabilities, this gives

    δW_left = −3 δp₁,      δW_twin = −3 δp₃/2 on each leg.

The [high mixture](contact_clock.json) at fraction t gives W_left = (1+t/10)⁻² and W_twin = (1+t/20)⁻². Its bulk slope ln(2)/30 and summed angular slope −2/5 calibrate ln(2)/12 nats per relative area unit. Hold that gain fixed. On all directions with the contact entropies conditioned on the common basis and then averaged,

    δH_A + [ln(2)/12] δ(W_left + W_twin1 + W_twin2) = 0.

For example, put the antisymmetric 01 pair at 291–290 and independent uniform colours elsewhere. The summed slope is −2, predicting the observed +ln(2)/6 bulk slope. Dropping the phase i works on the invariant calibration but gives slopes 2/3 and 7/6 toward equal pairs 00 and 11, which both require 1. Measuring output area at fixed input instead reverses the sign at reference.

## What would a spatial instrument have to read?

Use separate copies, the same volume convention and the same preparation fraction t for each derivative at zero. Suppose an independent spatial survey gives proper **area loss** slopes u toward the high mixture and v toward the held odd pair. The [ordinary calibration](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L86-L104) would require ηu = ln(2)/30 and ηv = ln(2)/6. Thus u must be positive, and **v = 5u** without any choice of gravitational unit. A null survey cannot establish the calibration. If the two stationarity residuals are bounded by eᵤ and eᵥ respectively, then

    η |v − 5u| ≤ eᵥ + 5eᵤ.

For measured slopes add the absolute v error and five times the u error to the tolerance after division by η. [ContactWords.lean](ContactWords.lean) checks the algebra of the angular balance and this transfer including both residuals. In the colour instrument the losses are 2/5 and 2. They pass this necessary check. The derivative is per unit admixture at the same reference. A ratio of finite changes, measurements at unmatched volumes, or a repetition of the colour measurement cannot establish the physical calibration.

## Where the finite ceiling fails

Perturb the reference by ±D/2000 on the first pair tensored with I/27 on the rest, with

    D = X⊗Y + Y⊗X,    X = diag(1,0,−1),    Y = |0⟩⟨1| + |1⟩⟨0|.

Both are positive by the [fifth-power bound](test_contact_clock.py) giving a reference floor above .011/243 and ‖D‖ ≤ 2. Every diagonal in each of the four common product bases vanishes for D. Y has zero computational diagonal and X has zero diagonal in each other basis. Hence all 243 contact probabilities, bulk entropy, completion counts and mean angular trace remain unchanged.

The left area increases by about 1.91 × 10⁻⁷ in **both** arms. For a sign check, the perturbation gives symmetric matrices J. In the two-turn expansion the terms involving a one-site marginal vanish, and the remaining double commutator is symmetric in probe and analyser because D commutes with swap. Each J stays positive definite near reference. At least one diagonal derivative is −1/12. Within a frame, 1/(λ₁λ₂) ≥ 1/mean(λ₁,λ₂)², strictly for unequal eigenvalues. Apply strict convexity of the inverse square to the **frame means** whose average stays 1/4. Equality would require every frame to remain I/4. The inner paths stay unchanged.

This contradicts a saturated **finite** ceiling with that angular term if these preparations share the same proper volume. It leaves first-order stationarity intact. The phase alignment, resolution convention and regional assignment are supplied. Identifying the angle plane of colour tags with an observer's spatial directions, obtaining the proper area and volume, and fixing ordinary gravitational units remain open [physical premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.word_angles"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.word_angles"
~~~
