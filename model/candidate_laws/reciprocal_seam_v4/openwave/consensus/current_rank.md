# How many ordered readings can one wing supply?

**One signed quadrature pair is accessible in six local writes.**
Even allowing arbitrary linear combinations of single-wing observables,
one wing cannot reproduce six chosen taps of the ordered continuum
current. Some normalized imaginary entry must differ by at least
**0.12909**. Independent repetitions with the same addressing do not
remove this discrepancy.

[Joint rates and addresses](current_rank.json) · [Source](wing_records.py) ·
[Generator and long-guide checks](test_current_rank.py)

## 2a · A positive local calibration

Use the [wing preparations](wing_records.json) on Level 202 r13952 entries
1235, 1544 and 21352, release 20261203-electric-seams-v1, seed 2026120202,
shot 0, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups. After the four source writes the left
three holders keep their upper count. Flag one upper, probability 1/2.
Its positions are spare s and rails 1,2. On 1235 they are 1370901816,
1370901768 and 1370899716. The [decoded marginals](WingRecords.lean)
and the empty spare give ρ = diag(0,1/2,1/2) conditioned on the flag,
both with and without marking the first source turn.

On fresh copies run link 1 (s to 1) or 2 (1 to 2) in the order below.
Pad with waits to six local writes. The right wing waits. Count the
**joint** flag and upper on rail 1, retaining every attempt.

| Program | 11 | 1111 | 1221 | 111221 |
|---|---:|---:|---:|---:|
| Either source | 0 | 1/4 | 3/16 | 3/16 |
| Read and forget spare after first one or three turns | 1/8 | 1/8 | 3/16 | 3/16 |

Let Δ₀ and Δ₂ be first minus second and third minus fourth, respectively,
each divided by the common flag rate. Then 2(Δ₂−Δ₀) is **1**, falling
to zero with the extra reading. Absolute error ε < 1/2 on the four
rates and common flag costs at most 9ε/(1/2−ε) on this score.

Write Xⱼ = |j⟩⟨s| + h.c., Yⱼ = i|j⟩⟨s| + h.c., Q = X₁−X₂ and
P = Y₁−Y₂. The first one or three turns are inverses. Their difference
on ρ is i[Swapₛ₁,ρ] = i[X₁,ρ]. Pulling the rail-1 hit back through
the last turn gives (|s⟩⟨s|+|1⟩⟨1|+Y₁)/2. Two intervening turns
exchange the rails. Thus Δ₀ = −Im⟨Y₁ X₁⟩ and Δ₂ = −Im⟨Y₂ X₁⟩.
Rail symmetry gives 2(Δ₂−Δ₀) = Im⟨P Q⟩. Both variances are one
and one link-2 turn pulls Q back to P. This calibration gives one
oscillator's ordered covariance. Its fourth Q moment is **2**, becoming
3−1/M for the normalized sum over M independent flagged copies.

## 2a → 2b · A six-reading distinction

For any Hermitian single-wing taps Aᵢ, put uᵢ = (⟨s|Aᵢ|1⟩,⟨s|Aᵢ|2⟩).
The trace of the rail-only product is real, so

    Im tr(ρ Aᵢ Aⱼ) = Im(uᵢ† uⱼ)/2.

This real skew matrix has rank at most four, zero without the spare.
It includes arbitrary time-dependent local unitary pullbacks and real
smearings. A sum over independent replicas with the same tap sequence
and common copy weights at every stop preserves the bound. So do limits
of those matrices, by continuity of minors.

The [two-guide current](../row_28/guide_current.md) instead gives
Im Wᵢ₋ⱼ on sweeps 0,1,3,4,6,7 (two continuing writes per sweep).
Only lag ±1 contributes, giving three blocks [[0,1/2],[−1/2,0]].
The same target holds for the [limiting current](../row_28/current_field.md)
on three disjoint smooth real pulses f of unit squared integral, each
paired with g(t) = (t−t₀)f(t)/π. Its imaginary form π∫f g′ equals 1/2.
Every unit vector has image of length 1/2 under this target. A rank-four
competitor kills two orthonormal vectors, costing at least 1/2 in squared
Frobenius error across 30 off-diagonal entries. This proves the floor
1/√60. For an imperfect launch with trace norm error δ and tap norms ≤L,
allow a further δL² per entry.

This tests an identification with one local algebra and a common blank.
The six current labels are separate probe settings, without a physical
clock match to the six analyzer writes. Differently addressed copies,
joint wings, extra memory and longer guides need their own tests.
Neither a shared spacetime nor a continuum field follows from the
single covariance.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -m "$m.current_rank"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_current_rank"
~~~
