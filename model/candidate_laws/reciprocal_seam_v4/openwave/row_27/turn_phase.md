# A phase at the first return to holder 2

**Two releases with the same readiness and the same first reply probabilities give different phases.** The two echo arms interfere at 2. The phase also changes on controls with fixed neutral exchange profile. This limits its use as a ruler.

[Calculation](turn_phase.py) · [Frequencies](turn_phase.json) · [Independent replay](test_turn_phase.py) · [Sharp replies](tree_reply.md) · [Spatial phase on a uniform guide](phase_flight.md)

## 2a · Two local charge checks

Use the [1235 neutral preparations](../row_26/charge_profile.md) and the sharp reply experiment's tree 123456XY on fresh copies. These are simulated follow-ups to Level 202 r13952, seed 2026120202, shot zero, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Start the one balanced colour at X in the positive port 0 ray, Y vacant, active fluxes zero. Repeat (45,3X,2Y), (56,23), (34,12).

Holder 2 (1370901768) requires positive charge just before its chosen contact. At that contact's end the respondent books a turn **without reading the charge**. At the next such contact's end 2 asks for positive charge of any colour. Count waits in each continuing record. Count failed readiness against every joint rate.

| Respondent | Ready check | Turn | Read at 2 | Via respondent per ready | Stay per ready |
|---|---:|---:|---:|---:|---:|
| 1 (1370901816) | 8 | 9 | 12 | .24999627 | .06250186 |
| 3 (1370899716) | 7 | 8 | 11 | .06250000 | .06250186 |

Supply the appointments, alignment, colour reference and matched booking slots outside the free visits. Use ports 0,3,1,2 in order with angles θ, θ, −θ, −θ, using signed π/6 [pulses](../../charts.py). Each opposite pair has complementary weak projectors, so the complete word is identity on both weak letters and on vacancy. Use the [reversible charge reference](../../GAUGE.md) for intermediate rotations with no retained record of temporary charge draw. Leaving a mark of a path changes the experiment.

The first pair multiplies the incoming colour ray by exp(iθ). That ray has weight 3/5 on the second pair's colour plane. Hence the turned colour's overlap with the launch is 3/5 + (2/5) exp(iθ).

## 1 · Two amplitudes, one fringe

Let A be the amplitude map for going via the respondent and B for staying, including the ready projection and the final home filter, before the colour factor. The tree gives no faster route back. Each other edge fires at most once between the two visits, so a departure on any such edge cannot contribute. The [first route calculation](tree_reply.md) gives branch probabilities per ready of p² or p²(1−p)² for A and (1−p)⁴ for B, where p is the one-hop probability. The code checks both effect identities on the full twenty-word launch space. On separate copies a sharp charge record at the turn, even if unread, leaves their incoherent joint sum D.

With C = tr(ρ B†A) and joint rates r indexed by quarter turns,

    r(θ) = D + 2 Re[(.6 + .4 exp(iθ)) C]
    C = (r₀ − r₂ + i(r₋₁ − r₁))/1.6,       r₀ + r₂ = r₁ + r₋₁.

The last equality checks one held setting. The receipt stores both unnormalized quadratures. Fringe visibility is .8|C|/(D + 1.2 Re C). The phase contrast arg(C₊/C₋) cancels positive gain and a fixed common phase. It is sensitive to setting-dependent gains and drifting references.

| Turn | F | R | V₀ | U |
|---|---:|---:|---:|---:|
| 1 | .007147 | −.002707 | −.006960 | −.004035 |
| 3 | .031283 | −.009383 | .032148 | .077990 |

These are radians for the high versus low preparations, each sign at I/20 ± Dᵢ/4096, except U at I/20 ± U/40. F and R give the same ΔQ = 1/1024 on the **neutral** guide, with different profiles. Both controls give ΔQ = 0 and unchanged profiles.

## 2b · A check with equal launches

Using only the two readiness contrasts, solve for one common lottery over F,R,V₀ with zero mean contrast on both links. The weights are .262174, .676571, .061255 rounded. Keep them fixed across both signs. ΔQ = .000916743. Readiness is .12913459 and .05869512 respectively at either sign. Thus even the **joint** sharp rates agree. The predicted phase contrasts remain −.00038376 and +.00382298 radians. At absolute error ε per joint rate, each C moves by at most √2 ε/.8. Twice the arcsine of that bound divided by the smaller |C| bounds the phase contrast error when the ratio is below one. ε = 2×10⁻⁷ suffices for both signs in this matched comparison. This is a resolution requirement with the lottery and phase settings calibrated separately.

The observable compares coherent return and stay amplitudes, including the neutral exchanges along both branches. The three-write separation is unchanged. These contacts have no independently calibrated travelling wave number or material phase correction. Converting their phases to distances, proper time or a gravitational response still needs that comparison.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.turn_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_turn_phase"
~~~
