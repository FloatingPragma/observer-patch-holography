# Can two observers recover an action from the full entropy comparison?

**Yes on a selected three-colour preparation.** The modular generator of each nine-outcome pair agrees, up to a scalar and a measured gain, with the generator of its registered exchange. This fixes the first entropy response in all 80 independent directions of each pair considered separately. The same action predicts a difference of **1/52** in two colour frequencies at holder 0 after two visits. The sharp launch records alone give zero difference.

If the nine outcomes give the regional entropy and an admitted variation changes the odd probability at fixed proper volume, stationarity requires **η(A_even − A_odd) = ln(9/8)** for the colour-invariant area response below. Here η is entropy per proper area. The regional identification, volume match, area survey and stress identification remain open.

[Calculation](area_action.py) · [Predictions](area_action.json) · [Independent checks](test_area_action.py) · [Contact meter](METER.md) · [Actions and normalizations](../../research/observer_clock/ACTION.md#4-what-a-spacetime-action-would-require)

## Which comparison is stationary?

Use the [Level 1 path](ENTROPY.md#a-preparation-with-a-fixed-outside) in order 0, 16, 12. Start one colour at each holder. Each has charge +1 in thirds. Hold a lower at 3. The outward readings on A = 16–12 and B = 0–16 are −1 and −2. Each observer counts continuing records from release, A first and B second, including waits. Take a fresh copy per measurement. All three names can occur at every position. These are simulated preparations on the verified chart.

Let D project onto the normalized alternating sum of the six permutations of 123. Put P = I − D. Prepare the uniform mixture on P, writing R = P/26. One implementation proposes each sharp triple with probability 1/27, checks the alternating channel coherently and accepts its complement, leaving no record of the permutation inside the accepted component. The admission probability is 26/27. Subsequent frequencies use admitted launches, including every terminal failure. One can equivalently draw uniformly from an orthonormal basis of the 26 allowed directions.

This initial restriction is supplied. It removes just one direction. If one requires a single excluded ray preserved by both exchanges and every common colour rotation, that ray is forced. Diagonal rotations require common colour counts in all its terms. Relabellings then require one of each. Adjacent transpositions must act by the same sign by their braid relation. The positive sign gives the symmetric sum, which a common rotation mixing 1 and 2 takes out of this count sector. The negative sign gives the alternating sum, transformed by the determinant. Nothing here forces an exclusion in the first place. The uniform full mixture I/27 remains stationary too and gives zero first entropy response.

Every registered visit preserves R since the alternating ray is an eigenvector of both swaps and the electric price is common. Let O be the odd projector on an active pair and E = I − O the even one. The two holders can reconstruct every pair entry from local product probabilities. Each uses the three colour directions and, for each pair of colours, their normalized sum and quarter-turn sum. The 81 product settings span all Hermitian comparisons. The reduction ρ of R is shorthand for the resulting pair probabilities on either contact.

Tracing one holder out of D gives O/3. Thus

    W = Tr_outside P = 3 E + (8/3) O,
    ρ = W/26,
    K = −log ρ = ln(26/3) I + ln(9/8) O.

The six even channels each have probability 3/26 and the three odd channels each have probability 8/78. Distinguishing just odd versus even gives an entropy slope ln(9/4) per unit odd probability. Resolving the channels subtracts ln 2. Using the binary entropy alone would assign a different action coefficient.

For the [matched regional comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253), specify one complete outcome register. Take the three channels |ii⟩ and the six channels (|ij⟩ ± |ji⟩)/√2 for i < j, conditional on admission and the chosen setting. At ρ this fixed basis diagonalizes K. Its Shannon entropy equals the pair entropy there, and its first derivative −Σᵢ ln(pᵢ) δpᵢ equals tr(K δσ) even for variations with off-diagonal entries. The two entropies can differ away from the reference. The 81 product settings predict these nine probabilities. Using them as regional measurements requires a joint channel comparison or a proved equivalent reading on the same proper ball.

## A separate test with an outside holder

On a new copy prepare the chosen pair probe and ask the third holder to draw a colour uniformly, without the initial exclusion. Test the allowed weight. For a normalized pair vector y the pass rate is ⟨y|W|y⟩/3. The even and odd rates are 1 and 8/9. **These are weighted completions.** Counting every possible exterior label once gives three in both cases. The weighted result uses the actual interference of the completed words.

One can recover the rates without repeating the launch filter. Compare one, two and three complete free sweeps against holding the same input coherently for matched counts. Set the phase reference with 111. For the sweep V after removing that phase, use plus frequencies (1 + Re zⱼ)/2 and (1 + Im zⱼ)/2 for zⱼ = ⟨Vʲ⟩. This assumes supplied coherent routing and a calibrated reference with no copy of the arm. On all 27 words,

    D = (V − I) [3V + 2i(I − V²)] / 6.

The [exact matrix test](test_area_action.py) verifies this polynomial with the registered order and exchange branch. Subtract its expectation from one to obtain the allowed rate. The receipt gives both contacts for (12 ± 21)/√2. The tests check all 81 product settings on each. This route uses the same source and a separate instrument. The choice of exclusion is common to both calculations.

At absolute error .001 on each plus frequency the coefficient sum bounds the rate error by 2√2 · .001 · (2√13 + 2)/6 < .00435. Even allowing both rates to move adversely gives a log ratio between .10855 and .12702. This is a resolution target. The polynomial assumes the registered angles. Any mismatch in the reference or gates must be charged to the comparison or bounded separately.

## From the two readings to a contact action

The [independent phase comparison](../local_energy/BRANCH.md) gives g = π/4 on its calibrated branch. After removing common scalar phases, the contact generator is 2g O. Divide the log acceptance ratio on A by 2g to get b = .07498300935 nats per radian. The code uses the same b on B. On each contact the action per comparison in phase units has the relative Lagrangian

    Lⱼ = (i/2)(ψ† ψ̇ − ψ̇† ψ) − ψ† [Kⱼ − ln(26/3) I] ψ / b.

Embed the pair operator with identity on the spectator. Varying the conjugate amplitude gives the registered relative propagator over a unit interpolation interval. The modular parameter advances by 1/b in that interval. Time units here are matched comparisons. No proper seconds or absolute generator zero were inferred. The omitted electric part is 5/108 radians on every word. The original bridge work convention multiplies the phase price by six. Neither factor fixes η or a gravitational coupling.

**Test the order.** Set x = 121 and y = 211. Add t times the difference of the projectors onto (x−y)/√2 and (x+y)/√2 to R. These two directions are allowed. Use t = ±1/52, safely within |t| < 1/26. All sharp launch frequencies, charges and electric readings coincide. The derivative of the odd probability on (A,B) is (0,1) at launch, (0,1/2) after A and (3/4,1/2) after B. Holder 0 sees colour 2 at count two with probabilities 1/3 − 1/104 and 1/3 + 1/104. Reversing the order gives 1/3 on both. No later colour frequency entered the gain. The exact order and phase branch were already known.

## What an area reader must establish

For any pair comparison σ the algebraic identity is

    S(σ) + tr(σ log W) = ln 26 − D(σ ∥ ρ).

Here S is the entropy of the reconstructed pair, in nats. At ρ its first derivative in every trace-free direction is tr(K δσ) = ln(9/8) δp_odd = b δ⟨H⟩. The information bound is stationary with the measured weighted term. The distinction between this term and proper area is the physical premise of [the regional theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016) and [its finite check](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40).

Allow all trace-free Hermitian perturbations supported on P. For either pair separately these reach **every** trace-free pair direction, even with the spectator's reduced probabilities held fixed in all bases. To see this, order the pair first. A pair comparison X invisible on those variations would obey P[X ⊗ I₃ + I₉ ⊗ Y]P = 0 for some spectator comparison Y, absorbing the trace constraint into Y. The uncompressed sum has rank at most two since only one row and column can survive in a basis adapted to P. If X is nonscalar, each of the three eigenvalues of Y leaves at least one nonzero eigenvalue of the sum, giving rank at least three. Hence X is scalar. Positivity on the support of R permits both signs of every small supported variation. This argument assumes access to coherent preparations. It establishes neither independent control of the two overlapping pairs together nor coverage of the physical fixed-volume variations.

Suppose the derivatives of independently measured proper area and volume depend only on the pair variation, through tr(A δσ) and tr(V₀ δσ). If every trace-free direction with δV = 0 arises from a physically admitted two-sided path of constant proper volume, [first-order stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L63) is equivalent to

    η A = log W + c I + λ V₀.

When volume is constant on that full family, only the scalar is free. On a smaller family the equality is tested only along its admitted directions. A derivative that vanishes on those directions is undetermined.

If A is invariant under common colour rotations it has one coefficient on each swap sign. Diagonal phases separate the unordered pairs, permutations identify like entries, and a rotation mixing two colours ties their symmetric sum to equal colours. The area derivative is then (A_odd − A_even) δp_odd. **One admitted fixed-volume path with δp_odd ≠ 0 suffices** to require η(A_even − A_odd) = ln(9/8). These coefficients describe the local response at the reference. The displayed variation on B has δp_odd = 1 at launch. If it preserves proper volume, an area reader using only the unchanged wiring, sharp launch frequencies or electric records has zero response and leaves a residual ln(9/8) nats per unit t.

**Counterexample.** Suppose instead that proper volume varies with the odd probability, with V₀ = O in the chosen volume units. Every fixed-volume path then has δp_odd = 0. A constant area satisfies first-order stationarity on every such path, although its two coefficients agree. Colour symmetry and the contact action alone therefore cannot fix the area difference.

The calculation checks a finite material modular relation. The [regional Einstein bound](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159) still requires matched proper balls, a common reference and local frame, an independent ordinary-material calibration of η, and controlled entropy, stress and geometric responses in ten directions. The stress must use the same material dynamics, including the switches, with conservation established. A bulk coefficient η/(4π) for an Einstein–Hilbert action would require the further [regional and action hypotheses](../../research/observer_clock/ACTION.md#4-what-a-spacetime-action-would-require). Neither the weighted register nor the stationary source supplies those hypotheses.

## Replay

Release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The deposited chart suffices.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.area_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_area_action"
~~~
