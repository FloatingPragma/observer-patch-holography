# Can receivers test the label on the paid line itself?

**A phase at the root costing .003774 per operation
suffices at both contacts.** The receivers can test the
local two-state response before making a position mark.
The two phases have equal mean cost. They displace the
tip frequency in opposite directions. The mean is below
the [stationary activation price](../joint_price/README.md)
at either contact. Terminal readout and controller reset
remain external.

[Design](REST_PLAN.md) · [Calculation](rest.py) ·
[Tests](test_carrier.py) · [Response bound](BOUNDS.md)

## Keep the reference through activation

Use the [same two sites, source and field](README.md).
At the held root put the label in a Bell pair with a
fresh local reference. Keep this entanglement through
activation by applying the same coherent work switch
in both components in their transported frame. Its
debit and success flag reveal no component. Successful
activation prepares the same spatial line ψ for both
labels. Record refusals before selecting any test.

On a separate group read the Bell weight F beside the
charge at release. Calibrate the receiver axes by
independent pilot copies as in the marked test, with
no root mark and a tip measurement at release.
On the other groups apply exp(±iφP) at the root where
P is the root occupancy and φ = π/32. Wait one matched
count and ask the tip for occupancy. The reference
remains isolated. Use the same signed phases on the
neutral 4 across 1192–1236 in a balanced positive
superposition at both endpoints. One registered
exchange gives second-end probabilities (1∓sin φ)/2.
This requires a shared phase control on the two
preparations with |φ| below π/2 and opposite settings
of equal magnitude.

Divide the difference of the two tip rates (negative
setting first) by the neutral difference. Call the
ratio D. For the charge effect E brought back one
count, subtracting its two phase conjugates kills
the diagonal blocks. Division by sin φ gives the
off-diagonal blocks of 2E−I multiplied by opposite
quarter turns. The [cut inequality](BOUNDS.md)
therefore applies with m = 1. A phase-blind charge
effect acting separately from the label registers
requires 2F−1+D ≤ √3. The settings must reach that
effect only through the specified phase operation.

| Root | Tip at −φ | Tip at +φ | D | Mean phase cost |
| --- | ---: | ---: | ---: | ---: |
| 1207 | .546603 | .449085 | .994905 | .00377374 |
| 1197 | .546035 | .448515 | .994924 | .00377378 |

With perfect frames F = 1. At half the charged
exchange, using the same clock, neutral reference
and phase, D falls below .705 at both contacts.
Even perfect F then fails to exceed the cut bound.
The independent messenger is unresolved by this test
at that rate.

## What does the pulse price measure?

Let pⱼ be the squared projections of Pψ onto the
energy lines of H and δⱼ their gaps above the ground.
Set T = I−P and U = exp(−i(H−E₀)). The outgoing tip
vector up to a common phase is

    Tψ + (exp(±iφ)−1) T U Pψ.

Since ⟨ψ,T U Pψ⟩ = ⟨P⟩ − Σ pⱼ exp(−iδⱼ), the signed
difference and the mean energy increment give

    D = 4 Σ pⱼ sin δⱼ,
    W = 4 sin²(φ/2) Σ pⱼ δⱼ.

The second identity follows by applying H−E₀ to the
perturbed ray and using (H−E₀)ψ = 0. For the real
line on the charged contact only the exchange term
changes. Its independent sign gives W = g⟨X⟩(1−cos φ).
The unperturbed squared overlap after the phase is
1−4⟨P⟩(1−⟨P⟩) sin²(φ/2), at least .99759.
The work and fidelity describe the intervention before
destructive terminal measurement.

There is also a lower bound from the tip records alone
once the phase is calibrated. The weight 4 Σ pⱼ over
positive gaps is at most 4⟨P⟩(1−⟨P⟩) ≤ 1. Complete it
to a probability at zero. The concave function
sin(min(x,π/2)) bounds |sin x| for all x ≥ 0.
Applying Jensen to the gap measure gives

    W ≥ sin²(φ/2) asin(|D|).

The [tests](test_carrier.py) compare both spectral
identities with direct evolution on twelve unrelated
Hamiltonians. A positive D costs work at any finite
setting. Taking a weaker phase reduces the signal
as sin φ and the cost as sin²(φ/2). At fixed precision
of D the count requirement grows as 1/sin² φ.

## Errors and count replay

Reuse the [propagated first branch](FLIGHT.md) solely
to calculate T U Pψ. The two parts of the outgoing
tip have vector error at most √2 η plus the ground
energy interval width plus |exp(iφ)−1| times the
first-branch error. Convert to probability by the same
quadratic bound. On the original rate the displayed
rates have error below .000036 and the phase costs
below 1.3 × 10⁻⁷ including rounding. With exact phase
the truncation error in D is below .00074.

For the synthetic counts use N = 2¹⁸ fresh trials
per setting, seed equal to the root address at the
original rate and the tip address at half rate.
At two contacts and two rates allow 13 statistics
per case, comprising nine pilot entries, two
differences of probabilities, a mean product and
the exchange sign. With r = √(log(2 × 52/.01)/(2N)),
use 2r for each signed mean and √2 r for each
difference of independent frequencies. These
Hoeffding bounds have at least 99% joint coverage.
The same reasoning applies to the held sign test
conditional on any frozen proper pilot frame.

At 1207 and 1197 the count replay puts lower bounds
.138 and .121 on 2F−1+D−√3. Both independent sign
price intervals lie inside [.0033,.0045]. The tip
bound alone puts W above .0023 at both. These
intervals illustrate finite trials on the central
calculated probabilities. The generator and apparatus
are supplied. The pulse probes excitation gaps above
the paid line. An additive rest offset cancels.
