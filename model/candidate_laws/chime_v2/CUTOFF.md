# 2a · A finite local instrument for the field comparisons

Observer 0 receives signed difference reports and momentum reports from a complete sphere and compares two position probes on the release clock. The following family of finite instruments approximates the ideal thermal-input circuit using the [Chime comparison operators](../chime/FIELD.md) on these comparisons. All probabilities include failures. The result concerns averages of bounded functions of the records. It gives no uniform prediction on a rare selected transcript.

## What is finite

Fix a load history. Write N = 20·4ᴸ, n = N/2 + 2 corners, E = 3N/2 edges and m = (4+L)4ᴸ preparation rounds. Use h = 1/3, s = h/2ᴸ, and any 0 through m complete free rounds. Start with independent thermal oscillators of mean number one (inverse temperature log 2 in oscillator units), variance 3/2 in each quadrature. Apply a local displacement bounded by 4 in each quadrature. The final three load changes telescope to at most two per home in absolute value, giving at most four at any corner. Count one preparation and one displacement per corner, two half edge layers and one momentum layer per round, one weak early read, one independent signed kick and one terminal read per corner. Thus at most T = 2m(2E+n)+5n local operations occur. Fix a legal ordering within each layer since the cut versions can disturb one another.

Keep d Fock levels at every corner. Each local operation acts on at most two corners. Define its matrices by embedding the input block into the ideal space and applying the ideal operation with all real outcomes integrated over each bin. For a bin b the ideal map is

    M_b(ρ) = ∫_b K_y ρ K_y† dy.

Here K is the Chime comparison, including the quadratic phase. Use one outcome for a unitary. Use the binned position measure for the destructive terminal read. The bins of width Δ fill [−R,R) with one additional tail on each side. This integrates the instrument itself. Taking a square root after integrating the effects would give a different operation.

For output σ = M_b(ρ) let P keep the d levels on each operated corner. Return PσP with flag 0. With flag 1 replace the local output by the level-zero product with weight tr((I−P)σ). On an entangled input trace out just the rejected local block on that branch. Retain b in either case and continue the circuit. For the initial input only, prepare the normalized thermal truncation with probabilities 2⁻⁽ʲ⁺¹⁾/(1−2⁻ᵈ) on 0 ≤ j < d. The discarded prior weight is 2⁻ᵈ and the trace norm difference is 2·2⁻ᵈ. This fixed preparation involves no selection on measured outcomes. Apply the projection and flag prescription to the subsequent displacement. Each branch is completely positive. Summing bins and flags preserves trace. A local branch has a positive Choi matrix of size at most d⁴, so its spectral decomposition gives at most d⁴ finite Kraus operators. Appending their index and the outcome gives an isometry since the effects sum to identity. This constructs finite gates without a physical infinite oscillator. Their exact matrix elements are specified as integrals. Numeric compilation accuracy and the cost of programming those gates remain separate.

## A uniform cost bound for the ideal comparison

The [width and release argument](../chime/FIELD.md) uses the area-weighted difference matrix B with K = BᵀB ≤ 9I. One partial edge layer has shear norm at most 1 + 9h/2, since any subset has a smaller positive Gram matrix. A partial momentum layer has norm at most 1+h. A fragment of a round has norm below 9. In a positive mode, a run of j whole rounds has diagonal cos(jθ) and off-diagonals sin(jθ)/ω and −ω sin(jθ), where sin θ = hω and ω² ≤ 9. The bound |sin(jθ)| ≤ j|sin θ| also covers the free common mode by taking the limit. Hence every intervening deterministic propagator has norm at most G = 81(1+6m), allowing two partial ends.

Ignore the records for this energy estimate only. The Gaussian phase-space law adds independent centred recoils. Their total second moment in a preparation round is s(tr K + n)/2 ≤ 5n. The input contributes at most 35n, and the independent signs and early recoil add 1.5n. Therefore at every ideal gate the expected sum of squared quadratures is at most

    B₀ = G² (37+5m)n.

The sum of expected occupation numbers is smaller. Each real report has second moment at most Q = 3B₀ + 3·2ᴸ + 1. An edge row has squared norm at most 12/5 and its imprecision variance is 1/s. Summing the integrated bins leaves this unconditional calculation unchanged.

## Error on the actual recorded comparisons

Let D be the largest allowed multiplier in a calibrated Fourier reading. Put ε = 2⁻⁽ᴸ⁺⁸⁾/D. Choose powers of two satisfying

    d ≥ 16 T² B₀ / ε²
    R² ≥ 2 T Q / ε
    Δ ≤ ε / (T² (1+TQ)).

1. On the ideal prefix, the next projection rejects probability p ≤ B₀/d by the occupation bound. Projecting a purification with success probability 1−p changes the unnormalized density matrix in trace norm by at most 2√p, by splitting the difference of the two outer products. The flagged replacement adds p. Include all prior reports and untouched corners in this estimate. Extend the output projection and replacement to the full space and insert one after every ideal operation. This agrees with the finite gates on their input blocks. Telescope with ideal prefixes and trace-preserving suffixes. The separate input error 2·2⁻ᵈ per corner is also below 3√(B₀/d) and each preparation counts in T. The trace norm difference of the complete classical records, with ideal flags all zero, is ≤ 3T√(B₀/d) ≤ ε. No divide by a success probability enters.
2. On the ideal circuit the probability of any tail is at most TQ/R². Assign a finite representative to every tail. The effect on any complex reading bounded by one is at most ε.
3. Use the bin centres in the same linear predictor as for exact real outcomes. For early and late Fourier weights t,u with combined ℓ¹ norm ≤ T², subtract the known signed response. Let Y collect the preparation reports. Their covariance dominates I because pointer imprecision has variance at least one and is independent of every recoil. For the predicted scalar the regression coefficient β obeys ‖β‖² ≤ Var(β·Y) ≤ T⁴Q. Thus ‖β‖₁ ≤ T²√(TQ). Rounding all reports changes the Fourier phase by at most Δ T²(1+TQ) ≤ ε outside the tails. This is an approximation of the continuous predictor. The exact posterior after binning need not be Gaussian.

The combined absolute error after calibration is at most 3Dε. These bounds include the random signs as exact bits. An error flag remains visible to the observer and no trial is discarded.

## Which continuum reading follows

Let Hᵣ take initial momentum into position at free count r. Subtract the conditional means from the early and late readings and subtract Hᵣ times the recorded signs from the late reading. The characteristic function of the resulting pair at weights t,u is the expectation of the centred Weyl operator exp(i(t·x₀+u·xᵣ)) multiplied by

    exp(−(‖t‖² + ‖Hᵣᵀu‖²)/4).

This follows from independent early imprecision and recoil of variance 1/2. The terminal position read is sharp before binning. Multiply by the reciprocal factor up to D. For the late exponential followed algebraically by the early one, multiply also by exp(i uᵀHᵣt/2) from the canonical commutator. This ordering rule belongs to the ideal comparison. No finite matrix satisfies that commutator exactly.

The calibrated family takes log₂ D = (4+L)2ᴸ. At any fixed rescaled time r = O(2ᴸ), ‖Hᵣ‖ ≤ rh. The screen paper's smooth position averages have squared coefficient norm O(2⁻ᴸ), since each coefficient is O(2⁻³ᴸᐟ²) on O(4ᴸ) sites. Thus the log gain is O(2ᴸ), within the window eventually. Fixed local differences at fixed counts also fit. For each of these tests the error goes to zero. The cutoff theorem transfers any ideal thermal-input limit for the same centred nonconstant smearings, with the flat patch limit preceding the continuum limit. The [pure-input width argument](../chime/FIELD.md) alone does not establish convergence from the thermal input. Where the ideal Gaussian Weyl limit is established, it gives the limiting covariance and ordered kernel. This argument does **not** exchange differentiation and the finite cutoff limit. Raw unbounded second moments, arbitrary conditional histories, a fixed local memory independent of L and an efficient sample count for large D remain outside the result.

## Additional dispersion control

For up to (m+2)n extra position reports, at most one per corner per sampled count with measurement strength in [2⁻⁶⁴⁽ᴸ⁺¹⁾,1], use an imprecision-only coupling with conjugate recoil and no phase. Permit one known momentum impulse of magnitude at most 10,000 at one corner. Set J = (m+2)n. Replace T by T+J+1, B₀ by 2(B₀+G²(J+10⁸)) and Q by three times the enlarged energy plus 2⁶⁴⁽ᴸ⁺¹⁾. This uses the squared triangle inequality for the deterministic impulse. Set D to the next power of two at or above Q·2ᴸ⁺⁸. Clip a single raw reading at ±D. Its ideal mean changes by at most Q/D. The previous probability and rounding estimates bound the error on the normalized clipped mean. Thus the finite clipped mean differs from the ideal mean by at most 4/2ᴸ⁺⁸. For linear combinations sum the component error bounds with absolute weights. This covers each [dispersion trial](dispersion.py) with a single +4096 or −4096 impulse after count zero, strength-one position reads through count 4·2ᴸ ≤ m and either full propagation or no motion. The budgets apply per trial. Costs and joint error bounds add over repetitions. This control does not remove intervening detector disturbance or bound the extra rounding in a saved float32 file.

## Resources

Run `python -m model.candidate_laws.chime_v2.cutoff` for the integer certificates. [cutoff.py](cutoff.py) reports local dimension as its base-two logarithm. At level 3 the calibrated certificate allows 238 qubits per oscillator, 267 bits per pointer and a conservative 1,077,113,976 bits for outcomes and flags across the field experiment. This excludes the load history, extra copies, computation and routing. The numbers are sufficient bounds. No circuit at these dimensions was run. The growing budget and the conditional geometry of the sphere must be assessed separately.
