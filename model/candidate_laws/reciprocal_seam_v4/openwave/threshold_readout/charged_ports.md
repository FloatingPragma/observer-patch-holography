# How much does the charged response change between two measured frequencies?

**The inverse response turns almost to an orthogonal direction.** The distance between its two normalized matrices is .938631, with 1 the largest possible value. This survives a common rotation of the two detector channels. Asking about the upper stock instead of positive charge on the same third holder changes it to .865267. The comparison measures a frequency-dependent effective interaction of these selected channels. Its size still depends on what the receiver keeps.

[Local readings](charged_ports.json) · [Calculation](charged_ports.py) · [Checks](test_charged_ports.py) · [Complete charged action](transfer_action.md) · [Earlier internal beats](beat_pole.md)

## A short comparison

Use the same held ten from 1557806147 to 1557806862, Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated follow-up on the archived contacts. Start before A. Park faces and exchange 8, retain all electric prices, writes, zero exterior and four continuing records per sweep including waits. The ten stay neutral. A transfer to P raises the charge of the first nine from 0 to +1 by moving the lower stock to the companion.

Take x to be the [N reference](../row_15/nine_meter.md). Let S exchange the end pair 1557806850 and 1557806862 including its write. Holder 1557806851 reports an answer i, yes or no to positive charge. Repeat the entire trial asking instead for an upper stock. These exploratory choices split the final P part of Sx into disjoint columns wᵢ. Their squared norms pᵢ are directly the frequencies of that answer and a lower companion after booking S on x. Use their normalized columns as the two ports Y.

Select two calibrated P lines t. One has the smallest folded angle from x, the other the lowest [stationary duration price](sector_clock.md#which-lines-enter). These identities use the full source spectrum. Supply (x + t)/√2 with matched phase, as in the earlier transfer clock. At release or after one sweep, read the end exchange sign on unordered upper/lower, also recording i. Score zero elsewhere. For the other quadrature first apply −i on a lower companion. The score at each i is the positive minus negative frequency, per attempt. Combine the first score and i times the second. For sweep n the result is

    zᵢ(n) = λⁿ wᵢ†t,     λ = exp(−iθ).

For a matching component write a for the lower–upper amplitude of x and b for the upper–lower amplitude of t, before the common 1/√2. In the first quadrature each sign probability is |a ± λⁿb|²/4. The sign projector has a factor 1/2 in amplitude, and both output orders contribute equally. The second quadrature replaces b by −ib. Sum over matching components. Other pair contents score zero with all launches in the denominator.

Thus the ratio of summed contrasts gives λ and zᵢ(0)/√pᵢ gives cᵢ = (Y†t)ᵢ. No extended harmonic drive is needed. The launch and exchange analysers are supplied. In the receipt signs are ordered by stop, quadrature, answer and sign. Probabilities are in trillionths.

## Eliminate the unobserved directions

Let V be the P sweep relative to x. For pulses injected along Y and read back along Y, define the causal response including delay zero and its inverse by

    G(s) = Y† (I − sV)⁻¹ Y,       D(s) = G(s)⁻¹,       |s| < 1.

This is the inverse equation for the complex transfer amplitudes in the [charged action](transfer_action.md), projected onto two channels after free propagation. It includes propagation and exchange. It is not a coefficient of the microscopic generator. A formal drive of both normalized channels need not be implemented to infer the following shape.

Write R = (I − sV)⁻¹. Unitarity gives R + R† = I + (1−|s|²)R†R. Hence G + G† ≥ I and G is invertible. Multiplication by D† and D gives ‖I−D‖ ≤ 1. In particular, the inverse cannot diverge at a charged line.

For a simple line Vt = λt with c ≠ 0, approach s = 1/λ radially. The line contributes cc†/(1−sλ) to G. The other terms have finite limits. On the orthogonal complement of c their Hermitian part tends to I/2, hence their compression is invertible. In the basis along and perpendicular to c, inversion gives zero first row and column in the limit and a nonzero second diagonal entry. For **two ports** this fixes the full shape independent of the other modes,

    M = D / tr D = I − cc† / ‖c‖².

A separate calculation solves (I−sV)b = Yd with Y†b fixed to each coordinate vector, exactly at the calibrated line. It gives the columns d of D in the receipt, real then imaginary parts, in units of 10⁻⁸. The inversion is regular because projecting onto t forces c†d = 0 and the complementary compression is invertible. The test includes an invisible line, where no inverse zero is forced.

| Holder 7 asks for | θ per sweep | Magnitude of M₁₂ | Distance to the other line |
|---|---:|---:|---:|
| Positive | −.001375839 | .032644 | .938631 |
| Positive | +.012760746 | .306740 | .938631 |
| Upper | −.001375839 | .420561 | .865267 |
| Upper | +.012760746 | .364626 | .865267 |

Distance means the operator norm of the difference of M. At fixed ports it is invariant under one common unitary change of coordinates. The frequencies differ by .014136585 radians per sweep. A common companion phase multiplies V and both λ by the same phase. It preserves the distance and frequency difference, while changing the absolute onset. The two questions change the projected space itself and even reverse the trend in the off-diagonal magnitude.

## A held interference test

On fresh copies start only in x, book S and apply phase α at holder 7 to its yes alternative. Compare the whole ten including writes with an independent reference t via the [even exchange outcome](../row_13/history_sign.md). The prediction from the local contrasts is

    Pr(even) = ½ + ½ |exp(−iα) z₁(0) + z₂(0)|².

This time the source uses a **whole booked swap**, with no binary measurement at launch. The P line t is a separate measuring reference. Compare every attempt, including components outside P. For output y, the event is the even answer on the two full copies, with unnormalized probability ‖(y⊗t + t⊗y)/2‖² = (‖y‖² + |t†y|²)/2. Only the overlap selects the P component. Keep the orthogonal components in the half baseline. With a mark, sum this expression on the two unnormalized branches.

Use phases 0, π, π/2 and −π/2. Copying the answer and leaving it unread removes just the cross term, giving the fifth reading. The opposite-phase differences divided by two recover the real and imaginary parts of z₁ z₂* which set the off-diagonal term. For the positive question the coherent minus marked contrasts at zero phase are −.000000710 and −.000028633. These use different calibrated references t. No colour or charge order is read between release and the chosen intervention.

With exact line and settings calibration, allow absolute error ε = 10⁻⁸ on each probability including rounding. Each complex z costs at most 2√2 ε. The sum has modulus above .0026, so the angle costs below .000044 per sweep. Every p exceeds .005 and ‖c‖ exceeds .015. Dividing the z errors by √p costs below .00000057 in vector norm and the normalization factors add relative error below .0000011. The sine of the angular error, equal to the projector error, is below .00005. A distance costs below .0001. Each held even prediction has additional error below 2 × 10⁻⁹ since |z₁| + |z₂| < .019. These are conditional requirements, not bounds on the preparation of a spectral line from an approximate numerical column.

This fixes the direction of an effective inverse equation at two charged transitions. The trace, the material dependence of the projected response and the price of the reference remain separate issues. A transfer of existing stock against a parked companion does not independently identify the lightest free charged excitation or establish intrinsic running for [OW-23](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L127).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.charged_ports"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charged_ports"
~~~
