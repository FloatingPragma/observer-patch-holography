# What must distinguish a quiet service from a free visit?

**One binary distinction is necessary and sufficient to select these two comparisons on the same input.** The existing release record can supply it. The strict receipt alone does not tell the pair when to make that selection. Even a controller with quantum memory needs at least L+1 retained dimensions to wait exactly L opportunities and then produce its first nonzero transfer probability.

[Source and clocks](README.md) · [Comparison without memory](first.md) · [Calculation](switch.py) · [Predictions](switch.json) · [Independent tests](test_switch.py)

## The same two observable alternatives

Use the thirteen isolated Level 8 pairs in [the source](pair.json), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce`. For example, at A = 187074 and B = 187086 the strict opening leaves a negative lower at A in the electric shot. A = 989000 and B = 988484 give the opposite orientation. Neither example has a booked electric comparison. In the supplied zero reference the two possible joint words are (lower, upper, 0) and (upper, lower, 3), including the outward link in thirds at A. Call the sharp recorded word x and the exchanged word y. The fixed exterior and charge offset are those of the [pair test](README.md#an-observer-comparison-that-resolves-the-delay).

Each comparison uses fresh copies. The [parent write](../../../reciprocal_seam/electric.py) on a double and vacancy gives (x−y)/√2 up to a sign on either collar alternative, provided nobody copies which transfer occurred. A sharp archival reading cannot serve as that coherent input. On a blank service seam the parent quiet comparison fixes x and y separately and preserves the odd alternative. These are three test inputs to the quiet operation. No second primary service is inferred from an archive with only one.

For the [free visit](../../SPEC.md#the-local-comparison) on x, the owners compare transfer probability p and the odd probability O of full exchange, including its electric write. On a separate copy apply a calibrated terminal quarter turn to x before that sign test, giving Q. The [two signs](../consensus/REVIEW04.md#a-check-independent-of-the-chosen-position-mixture) measure

    J = hypot(O−1/2, Q−1/2).

The terminal phase setting on these charged alternatives is supplied. For 187074–187086 the computed values are p = .49969808, O = .47349019, Q = .00070336 and J = .49999991. Reversing the initial charge flips the real contrast. Both have J² = p(1−p) exactly. These are follow-up predictions on the source geometry. No attendance at a subsequent visit is present in the shot.

## How much information must select the operation?

Suppose one fixed processor takes the two-word signal and an independent setting, q for quiet or f for free. Include all accessible controls and retained context in that setting. Represent the processor by an isometry V with any discarded apparatus included at output. The argument applies to pure setting vectors or any purifications of mixed settings. It compares the same operation on a common input space. If two separate devices are used, choosing the device supplies the distinction.

The sharp quiet tests imply V(xq) = xα and V(yq) = yδ for unit apparatus vectors. The quiet odd test gives ‖α+δ‖²/4 = 1, hence α = δ = η. Write V(xf) = xa + yb. Then

    ‖a‖² = 1−p,    ‖b‖² = p,    |⟨a,b⟩| = J,
    ⟨η,b⟩ = 0,    ⟨η,a⟩ = ⟨q,f⟩.

The second line follows by preserving the two input overlaps. Project a perpendicular to b. For p > 0 this gives the sharp bound

    |⟨q,f⟩|² ≤ 1−p−J²/p.

To attain it take b = √p ξ with ξ perpendicular to η. Put the component of a along ξ at magnitude J/√p and the rest along η. The three input and output columns then have identical Gram matrices for the indicated overlap and define an isometry on their span. At the registered contrast the bound is zero. Thus the settings have orthogonal supports, distinguishable in principle. Conversely one ordinary bit can select quiet or free while returning that choice to a record. This counts information, without requiring a separate physical bit or an externally programmed delay.

The [controls](switch.json) reproduce p exactly. Copying the active alternative reduces J to zero. Copying the quiet alternatives instead gives quiet odd probability 1/2 and the correct active J on x. Either control permits overlap √(1−p) = .70732024. The measurements that discriminate these cases require coherence.

**Resolution.** Allow quiet sharp failure and quiet even probability each at most ε. Write the two quiet outputs as xα+yβ and xγ+yδ. Then ‖β‖, ‖γ‖ ≤ √ε and the quiet even port gives ‖α−δ‖ ≤ 4√ε. Orthogonality gives |⟨δ,b⟩| ≤ √((1−p)ε). Splitting a along b as above and using the triangle inequality gives

    |⟨q,f⟩| ≤ √(1−p−J²/p) + [(4+J/p)√(1−p) + √p] √ε.

For error ε = .0001 per active probability the actual p is in [.49,.51] and J is at least its reported value minus √2 ε. Using p+J²/p ≥ 2J and J ≤ 1/2 gives overlap below .060 on all thirteen examples.

## Can a fixed controller wait before releasing?

For this timing test supply matched opportunities counted by the two owners from readiness. No entry in a sealed journal is extended. The controller has d retained dimensions besides the two words. Require the same channel at every opportunity, allowing fresh discarded apparatus each time. A changing clock or sequence of instructions available to the channel must be counted among its inputs. With an uncounted external clock the bound does not apply.

Start sharply at x. At each count n on a fresh copy let pₙ be the terminal probability of y. There is no intermediate measurement. Write Kᵢ for the channel's Kraus operators. Let Wₙ span the initial support and every image of it under at most n successive Kᵢ. A zero probability means every corresponding image lies in x times the memory space, since the probability sums squared norms. If p₁,…,p_L vanish, W_L thus has dimension at most d. Equality Wₙ = Wₙ₊₁ at any stage makes that subspace invariant forever. A positive p_{L+1} therefore requires strict dimension growth on each of the first L steps, hence d ≥ L+1 for a pure start.

The bound is attained. Store L,…,0. Above zero, park the signal and decrement. At zero apply the registered visit and keep zero. The two alternatives append a wait or active mark independent of the word. This example is a timing control, outside the primary archive. At the first three opportunities the predicted changes are

| Timing comparison | 1 | 2 | 3 |
|---|---:|---:|---:|
| Immediate visits | .499698 | .997189 | .495293 |
| One wait, continuing visits | 0 | .499698 | .997189 |
| Two waits, continuing visits | 0 | 0 | .499698 |
| Reversible alternating wait and visit | 0 | .499698 | .499698 |

### Finite resolution with two retained dimensions

For any such stationary channel with d = 2,

    √p₃ ≤ 5√p₁ + 3√p₂,     p₃ ≤ 34(p₁+p₂).

Here is a derivation using auxiliary first-detection probabilities qₜ. Insert a test of x versus y at each opportunity and stop at the first y. This auxiliary experiment generally changes the outcome. In a dilation with fresh apparatus, split the unobserved final amplitude according to the first y by expanding each identity as the two projections. The norms of the projected first-detection terms are bounded by √qₜ because subsequent operations are isometries followed by a final projection. At count two the last term has norm exactly √q₂. Hence q₁ = p₁, √q₂ ≤ √p₂+√p₁ and √p₃ ≤ √q₁+√q₂+√q₃.

Let N be the trace-decreasing map of the memory when the auxiliary test returns x. Set F = I−N*(I), B = N*(F) and λ = ‖F‖. For initial memory ρ and normalized first survivor σ = N(ρ)/(1−q₁),

    Tr Fρ = q₁,   Tr Fσ = q₂/(1−q₁),
    Tr Bρ = q₂,   Tr Bσ = q₃/(1−q₁).

If λ = 0 or q₁ = 1 the bound is immediate. Otherwise take a low eigenvector z of F and its orthogonal high eigenvector. For any memory τ, the high probability is at most Tr(Fτ)/λ. For the effect B/λ the difference of square roots of probabilities on τ and z is at most the square root of this high probability. To see this, purify τ with overlap √⟨z|τ|z⟩ against a purification of z. Splitting into the two measurement outcomes and applying Cauchy bounds that overlap by cos(θ−φ), where the two probabilities are sin²θ and sin²φ with angles in [0,π/2]. Use |sin θ−sin φ| ≤ sin|θ−φ|.

Compare ρ and σ through z and multiply by √(λ(1−q₁)). This gives √q₃ ≤ √q₁ + 2√q₂. Substitution yields the displayed bound. A two-wait response with errors below .00724 per probability requires more than two retained dimensions, since .49969808/69 exceeds .00724.

### Why an exported record matters

Suppose instead that the entire two-word signal and d-dimensional memory evolve by one fixed unitary with nothing discarded or supplied. Each terminal probability is a sum of powers of at most 2d(2d−1)+1 unit phase factors, by expanding in its eigenbasis. The registered response p(t) = (g sin(tw)/w)² has only the constant and two rotating terms. The difference from the one-wait prediction p(n−1), extended backwards as a formula, therefore has at most N = 2d(2d−1)+3 factors including 1.

The monic polynomial with those roots annihilates the difference sequence. Its constant coefficient has modulus one and its coefficient magnitudes sum to at most 2ᴺ. At count zero the actual change is zero while the extended prediction is p(1). Thus at least one discrepancy on counts 1 through N is at least p(1)/2ᴺ. For d = 2 this exceeds .00001524 within fifteen counts. A closed two-level timer cannot reproduce even this finite one-wait trace to better precision. The stationary countdown can, because it exports a record.

The [release specification](../../SPEC.md#which-clock-and-which-order) distinguishes primary and continuing comparisons. The fixed strict receipt can distinguish a formed source from a blank seam. By itself it is unchanged at successive parked opportunities. Access to a release stamp, a changing clock or an exported mark changes the premises above. These tests constrain what a choice of onset would require. They select no start time, establish no spontaneous release and leave the [row 04 persistence result](../row_04/README.md) unchanged.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.onset
.venv/bin/python -B -W error -m "$m.switch"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_switch"
~~~
