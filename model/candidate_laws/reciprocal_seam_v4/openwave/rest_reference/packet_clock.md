# Does the launched pair keep the inferred clock?

**One five-count sweep gives a return phase of −1.853113 radians for the compact target and +.009420 for the split control.** Both carry two neutral uppers. The finite pulse width accounts for the offset from the compact stationary phase −1.854590. The return contrast also bounds how long the two addresses stay close.

[Address scores](packet_clock.json) · [Reader](packet_clock.py) · [Independent alternating updates](test_packet_clock.py) · [Native flight](passage.mjs)

## A clock from terminal addresses

Use the [same path](step.md#which-reports-are-compared) from 4174 to 175, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Only the wiring and priorities are archival. The trials are simulated releases. Use vacancies elsewhere and zero field. All 200 holders compare continuing counts from release, including waits. Use the [balanced prefix](../calibration/INVARIANT.md) as in [passage](passage.py), 664 exchanges in 11 layers on each side of the timed sweep. Preparation and readout are supplied separately.

Take v from the **target-only arm** at d = .58, before introducing any probe or order restriction. Use the width .034 compact packet centred at 100 or the actual separated launch centred at 84 and 116. Let u be uniform on all 19,900 ordered address pairs j. Each exchange fixes u. A common exterior or per-stock phase cancels.

For z = 1, −1, i, −i, prepare (u + z v)/√N_z with its own squared normalization N_z. Erase the arm label before release. On fresh copies at zero or five counts, read both addresses after alignment. Every outcome contributes the two real scores given by the real and imaginary parts of

    w_j = conjugate(v_j / u_j) / 27.

Each is bounded by one. Only the preparation templates enter these weights. The terminal measurement needs no coherent projection onto the packet. Let m_z be the complex mean score. For the aligned sweep U,

    A = (27/4) Σ_z conjugate(z) N_z m_z = ⟨v|U|v⟩.

Indeed the phase sum extracts conjugate(u_j) (Uv)_j from the probabilities for each j. At count zero A = 1. Retaining a distinguishable arm mark gives the same address distribution at every phase and A = 0 using the marked source's own N_z = 2. This test requires a calibrated coherent launch, including the relative phase of the two inputs. It uses the registered release without controlled evolution. The two-upper uniform reference fixes only a relative phase modulo 2π.

## Pulse width and the collision inference

| Target | Arg A | Modulus | Probability of separation ≤ 4 at launch |
| --- | ---: | ---: | ---: |
| Compact | −1.85311266 | .99999782 | .99843235 |
| Split | +.00942040 | .99905031 | .00292460 |

For comparison, average the [compact branch multiplier](../../research/strings/study.py) over t = .5 + .034 r, r = −8, −7.8, …, 8 with normalized weights proportional to exp(−r²/2)/q(n,t). The squared envelope contributes the Gaussian. With unit relative norm per cell, conversion from the t integral to cell momentum gives one inverse Jacobian 1/q in the squared norm since |dK/dt| = q. The sum approximates this continuum comparison. The actual measurement above uses the full finite launch and flight.

At n = 2 the complex difference from A is below 10⁻¹² numerically. Using instead the [collision fit](bandwidth.json) of 2.00038637 gives −1.85280424 radians, .00030843 from the measured phase. This is a comparison after seeing the readings. The stationary collision interval concerns a single spectral label. It cannot be applied directly to the packet. Squaring the single-packet average misses the split result by .000932 in complex modulus. The finite separated launch includes ordering and contact. The grid approximation carries no general finite-path error guarantee.

## What follows at later stops?

Let D = √(2−2|A|). This is the RMS chord distance from the return direction in the packet's sweep spectrum. Equivalently, with φ = Arg A,

    ‖Uv − exp(iφ) v‖ = D.

For the compact target D = .00208642. Repeated unitarity and the triangle inequality bound the corresponding distance after k sweeps by kD. Project onto the complement of the close event and use the triangle inequality again. If P is the launch probability of separation ≤ 4, the probability at each chosen complete stop is at least

    max(0, 1 − (√(1−P) + kD)²).

The one-sweep reading thus gives **at least .95905 through sweep 78** at the computed rates. The [direct no-probe control](passage.json) gives .99843235 at 78. Assume each real mean score and P have absolute error ≤ ε = 10⁻⁶ with exact source, weights and alignment. Since Σ N_z = 8, the error in A is at most δ = 54√2 ε. The angle error is at most asin(δ/|A|), below .000077 radians in either trial. Using |A|−δ and P−ε still guarantees .91573 through sweep 20. These are required precisions, without a shot budget.

This is a separate-copy bound at every stated stop for the isolated packet. It supplies neither a monitored trajectory nor an all-time binding proof. The return comparison alone cannot set absolute rest energy, identify a collision product or calibrate seconds.

From the repository root run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.packet_clock`. Set `LDC_ROOT=../large-defect-collider` and append `--mounted` for the Collider coefficients and mounted source check.
