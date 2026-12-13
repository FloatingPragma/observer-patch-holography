# A third visit changes the phase comparison

**After sixteen sweeps holder 53 reports a lower with probability .181916
in the simulation.** The three visit distributions and a cyclic comparison
predict .181916. Dropping the cyclic phase predicts .356833 and reverses
the signed frequency difference. A second comparison using one reference
arrangement recovers the same phase without permuting three copies.

[Calculation](orbit_phase.py) · [Recorded ports](orbit_phase.json) · [Independent checks](test_orbit_phase.py) · [Two visits](lapse.md)

## Preparation and clock

Use the [six-holder charge comparison](../threshold_readout/twins.md) on
14 → 32 → 35 → 34 → 73 → 53. Level 1, release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`
supplies contacts and priorities. Keep both lowers, four identical colours,
the two exterior compensators, every reciprocal electric write and the
parked faces. Use no pulse. From release, the holders count matched
continuing records including waits. One sweep visits cuts (3), (2,4),
then (1,5) in three counts.

Take modes 5 and 6 with the same zero-based ordering and phase convention
as the earlier study. **Mode selection uses the computed sweep.** The pure
stationary preparations and coherent superpositions are supplied. Each
terminal setting uses fresh simulated copies. The predicted beat below
uses no eigenvalues from the selection step, delayed calibration beat or
controlled change in elapsed time.

## Which phases do the records determine?

For a single mode put vⱼ = Uⱼvⱼ₋₁ and ρⱼ = |vⱼ⟩⟨vⱼ|. The visit gates
are those of the [registered rule](../../SPEC.md). If vₘ = λv₀, then

    aⱼ = tr(ρⱼ₋₁ Uⱼ) = ⟨vⱼ₋₁|vⱼ⟩
    ∏ aⱼ = λ B,     B = tr(ρ₀ρ₁…ρₘ₋₁).

The last factor closes the chain of overlaps. Two visits give a real
nonnegative B. At three visits the triangle can have a phase. When any
overlap vanishes this division fails. Pure stationary rays are essential
to this inference.

**Visit readings.** Stop just before each visit. Read inactive fields
sharply. At each active cut use the energy eigenbasis on that local
exchange orbit, including the field write. For an unequal pair with its
two possible outward fields f and h, diagonalize

    χ diag(f²,h²) + g [[1,−1],[−1,1]].

Identical colours or identical lowers contribute only the electric term.
The two active pairs at a simultaneous visit are disjoint, and no swap
changes an inactive cut. Thus their basis is a product on each orbit.
Keep the **joint** frequencies pₖ of the complete outcomes, with summed
prices Eₖ including inactive cuts. Then aⱼ = Σ pₖ exp(−i Eₖ). The full distribution retains correlations and all energy
levels in the characteristic function. Use the [prior two-report calibration](../threshold_readout/dressing.md)
of g and χ on its stated branch. The exterior common to this inventory
can contribute only a common phase, which cancels in the beat.

**Cyclic ports.** Stop copies of the same pure mode after zero, one and
two visits. Put X = v₀ ⊗ v₁ ⊗ v₂ and Y = v₁ ⊗ v₂ ⊗ v₀. Compare the
unchanged and cyclically permuted copies. The probabilities
P = ‖X + Y‖²/4 and Q = ‖X − iY‖²/4 give B = 2P − 1 + i(2Q − 1).
This requires a supplied coherent comparator of all six holders and
their fields across copies with aligned registers and no surviving arm
mark. Independent phase choices for the three copies cancel. A list of
their sharp charge outcomes could not implement the permutation.

| Mode | Magnitude of B | arg B | −arg λ | Ignoring arg B |
| --- | ---: | ---: | ---: | ---: |
| 5 | .518532 | −.014551 | 2.834631 | 2.849181 |
| 6 | .322995 | +.112201 | 2.849306 | 2.737104 |

The omitted comparison retains all visit frequencies and takes B to be
positive real. Only relative phases modulo a whole turn enter the test.
These results provide no absolute energy zero, winding number or
conserved separation work.

## An independent route using one sharp arrangement

Use x with lowers at 14 and 73 and the corresponding writes. For the
input ray ρ immediately before a visit, obtain p = ⟨x|ρ|x⟩ and form

    zⱼ = ⟨x|Uⱼρ|x⟩ / p = ⟨x|vⱼ⟩ / ⟨x|vⱼ₋₁⟩.

The product telescopes to λ. The calibrated visit row at x contains
one, two and four alternatives respectively. For each other word y in
that row, measure the projection on (x + t y)/√2 at t = 1, −1, i, −i.
Half the first difference plus i times half the second gives ⟨y|ρ|x⟩.
Keep the required changes of the fields coherent. Every p exceeds .069.
The receipt gives both phase reconstructions, agreeing within 10⁻¹².
This version requires joint selection of the spectator records and
coherent comparisons among active alternatives. It avoids the three-copy
comparator. Neither version is a reading at a single holder alone.

## Held reading and resolution

Call the two initial modes ψ₅ and ψ₆, with respective sweep multipliers
λ₅ and λ₆. At release measure the lower probability at 53 on
(ψ₅ + t ψ₆)/√2 for the same four phases. Denote the answers by A, B₀, C and D. With
ω = −arg(λ₆/λ₅) the predicted probability at sweep n is

    (A+B₀)/2 + Re[ ((A−B₀) + i(D−C))/2 · exp(−inω) ].

The cross term uses D−C because the phase is on the input. The signed
frequency difference is .014674712 radians per sweep. Omitting the cyclic
phase gives −.112077123. On a fresh t = 1 copy after 48 matched counts
the terminal result discriminates these alternatives. This is an
exploratory detector choice. The tests also calculate it in a separate
basis of ordered lower positions.

Allow absolute error ε = 10⁻⁵ per probability, including the final
comparison. Assume the specified preparations, aligned duration,
repeatable comparison phases and the earlier calibration intervals.
The operator error per visit from those intervals is bounded by
δ = 4 |Δg| + 64 |Δχ| < 2.1 × 10⁻⁷. There are at most two active exchanges
and the squared field sum is at most 64. The same bound applies to the
gates by integrating the unitary perturbation. Meter errors relative to
the calibrated bases are included in ε.

* Each visit moment has magnitude above .52 and error at most 15ε + δ.
  Each cyclic product has magnitude above .32 and error at most 2√2 ε.
  Summing six and two corresponding arcsine bounds gives an error under
  .00191 in ω.
* Each conditional numerator has magnitude above .069. Its error is at
  most √7 ε + δ by the unit row norm, one diagonal and up to three complex
  entries. Positive denominators add no phase.
* The cross coefficient has magnitude at most 1/2 by orthogonality and
  the projection norm. Adding (2 + √2)ε and eight times the frequency
  error gives uncertainties below .016 for the cyclic prediction,
  .019 for the conditional comparison and .014 for the omitted phase.

A threshold of .26 separates the readings. With ideal instruments and
independent trials, 2³⁶ attempts per setting would make the union of
137 individual probability error events smaller than .001 by Hoeffding.
This is a sufficient statistical budget. The simulation uses exact-input
Born probabilities and claims no such sampling run.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.orbit_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_orbit_phase"
~~~

Add `--mounted` to the first command to check the local guide.
