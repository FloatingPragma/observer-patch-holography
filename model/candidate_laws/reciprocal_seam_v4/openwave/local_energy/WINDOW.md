# Could the missing work stay on nearby links?

**For the proposed joint action, even all 23 links and three faces incident to the two contacts cannot store a correction to the original field price that balances every four-visit experiment.** Two opposite field pulses give identical local readings at release and at the end. The changes in the full field energy differ by more than 1.20 × 10⁻⁶. Inside the interval the holders can tell the pulses apart.

[Exact inputs](window.py) · [Certificate](window.json) · [Checks](test_travel.py) · [Earlier word-only test](SCHEDULE.md) · [Work during the visit](WORK.md)

Use the [same Level 1 chart, manifest, charges and conventions](WORK.md) with vacancies accompanying the lower and the three compensating colours held fixed. Take A = 10–11 and B = 10–13. The claim concerns an additive correction to χQ on the [joint action](../joint_field/ACTION.md), with no memory of the drive. It allows any fixed observable of the finite words, the listed electric links and face fluxes, even different conventions at the two ends. It assumes the price is defined on both inputs. A field term with greater reach, a different free price or an apparatus that retains a record requires its own test.

## Two pulse pairs

In each experiment apply opposite free displacements ±(p₀,f₀) to copies of one preparation. Here p is an electric shift, f a flux shift with zero sum. Reconstruct them from the exact chart by minimizing the incident Q for a unit signal, then scaling as listed. For each face take its signed boundary column in C. Start with p₀ in the span of the first 26 columns and f₀ = (z,−Σz). Propagate by

    fₜ₊₁ = fₜ − h Cᵀ pₜ,       pₜ₊₁ = pₜ + h C A⁻¹ fₜ₊₁.

Prescribe zero displacement on all chosen links and all three incident faces at counts 0 and 4. On A and B set p₁,p₂,p₃ to zero except for the one entry listed. The table gives the positive arm. The negative arm reverses every sign.

| Links checked at both ends | Signal inside the interval | Constraint rank out of 52 | χQ of displacement | Lower bound on difference of gains |
|---|---|---:|---:|---:|
| A and B | A at 1, 1/1024 | 14 | .002559 | 89/18432000 |
| All links on the three faces | B at 2, 1/4096 | 34 | .006515 | 89/73728000 |

The [solver](window.py) retains independent constraint rows M, solves with Q matrix R by R⁻¹Mᵀ(MR⁻¹Mᵀ)⁻¹ and checks every original equation over the rationals. Positivity follows from the [free spectrum](../influence/ELECTRIC.md). The [checks](test_travel.py) use the second-order recurrence and verify stationarity on the full kernel. Use fresh copies stopped at the interior count for a pulse control. A held reading on A,B at count 5 separates the narrow pair. For the wide pair both remain zero there because all incident electric and flux displacements vanish at 4.

**Narrow preparation.** Start with the lower at 13 and translated field y at the [displaced c5 input](../joint_field/FIRST.md). A sees two vacancies. At the next B visit the shifted A link multiplies an empty tip 11 throughout. The shifted electric term therefore acts only on the field. The other two visits see zero displacement on both contacts.

**Wide preparation.** Supply an inverse A visit on a sharp lower at 11 with that same translated input, then apply the two opposite launch pulses. This ensures the specified comparison at count 1, since both displacements propagate freely through the first A visit. B then sees two vacancies. At count 2 the shifted B multiplies an empty tip 13 throughout the next A visit. The last B has no incident displacement on either contact. Preparing the lower sharply at 11 at count zero would not justify the same argument.

At each of the four steps the word-dependent motion is identical across signs. The linear shift commutes past the electric operation wherever its word term vanishes, and the magnetic step carries it forward by the free shear. The displaced copies therefore agree on the **joint** local observables at each endpoint, including any interference between words. This compares plus with minus at a fixed count. The records at 0 and 4 need not coincide with one another.

## The uncancelled exposure

With pₜ zero at active contact b, the [displacement identity](SCHEDULE.md#where-the-measured-difference-comes-from) for the difference of field gains is

    2χJ [ pₜ₊₁,b ⟨ΔP⟩ − (pₜ₊₁,b − pₜ₋₁,b) ⟨D⟩ ].

Only the two visits adjoining the nonzero displacement can contribute, apart from a possible initial p₋₁. On the narrow input the first visit is empty. On the wide input p₋₁ vanishes at the contacts because p₀ and all incident f₀ vanish. In both cases the earlier adjoining visit is empty and the later one gives 2χJ⟨D⟩ divided by the listed denominator.

For clarity index the three visits starting with the empty pair as i,j,i. At their start the lower is on tip j. Put Y equal to −3 on 10–36 and −1 on 36–39 and 36–74, zero elsewhere. With K = h² C A⁻¹ Cᵀ and eⱼ the j-th link unit vector, write

    m₁ = (I−K)Y − 3K eⱼ,      m₂ = (2I−K)m₁ − Y.

These are the translated means for the held tip. The actual second translated field differs from that propagation by −3K eⱼ times the integrated change in tip occupation during the middle visit, an operator between −1 and 1. The freely propagated c5 variance on either contact stays below 13. Use the [transition bound](SCHEDULE.md#a-bound-from-the-first-comparison) first at unit duration and then integrated. For the probability c of reaching 10 on j and the final exposure,

    c ≥ 1/2 − g² [13+(m₁ⱼ+3/2)²] / (3·36²) > .4978,
    r = √[13+(m₂ᵢ+3/2)²] + 3|Kᵢⱼ|,
    ⟨D⟩ ≥ (1/2−1/π)c − g² r² / (15·36²) > .089.

The final active tip starts empty. The centre projector commutes with the incident detuning. Dropping the projector in the nonnegative squared error and using the triangle inequality avoids any independence assumption. The receipt checks both orientations using rational bounds. Thus a difference in the global energy gain remains where every proposed endpoint correction contributes zero difference. Resolving the wider contrast would require aggregate error below its lower bound, including pulse calibration. No such experimental precision is assumed here.

Run `.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.local_energy.window` from the repository root. Add `--mounted` for the archive comparison.
