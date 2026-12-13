# Can a neutral group move freely and remain identifiable?

**Yes on this finite path, for the prepared four-stock signal.** At any separately chosen stop, all four reports fit in a moving interval of 96 consecutive seats and pass the same signed colour comparison with probability greater than **.996**. The mean of their addresses advances by at least .85 path links after four supplied intervals. The same input under alternating whole transfers passes the size test with probability .032744 after 64 layers.

[Rule and scope](README.md) · [Certificate](quartet.py) · [Integer amplitudes](profile.json) · [Numbers](quartet.json) · [Independent replay](independent.py) · [Lean inequality](Bound.lean) · [Short path](flight.py) · [Direct readings](flight.json)

The status of this result is a finite prediction of a research variant. It uses a different preparation from the [strict pair](OPENING.md). The [selection note](PLAN.md#extension-after-the-first-returns) records why this group was investigated. There is no species assignment, probability of formation in the archive or claim that the same result holds with every other gateway and face active.

## The observer test

Use the [456 enrolled seats](../tie_code/PATH.md) from 1557807087 to 1557806850. The checked release is `20261203-electric-seams-v1`, Level 202, radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [reader](../tie_code/path.py) verifies both ends of each link against the mounted source. Only the contacts come from the archive. Supply a fresh launch, empty collars, zero exterior electric readings, open ends and a fixed set of active links. Include every path contact from release to the common stop. No external compensating charge, moving trap, intermediate measurement, drive or work register is used.

Each holder counts its own matched exposure intervals after release. At an agreed stop the holders report occupancy. In increasing path order, check colour, lower, colour, colour. The outer and inner cuts read charges (+1,−3,+1,+1) in thirds. Compare the alternating combination of the three colour labels with their permutations, keeping the label names private until after the comparison. This joint analyser is supplied. Charged exchanges in its routing must restore their link records. The sign projector can also be evaluated on repeated copies from the six permutation comparisons, since it is their signed sum divided by six. The opening amplitude on colour orders is their alternating sign divided by √6. A mixture of the same six orders gives 1/6 on this test, with the same occupancy and electric readings.

Ask whether the last reported seat minus the first plus one is at most 96. Count every trial. Use fresh copies for the mean of the four addresses X, measured relative to the path endpoint. A fixed home interval, an overlap with the entire initial packet and a test of relative size answer different questions. The probability bound is uniform in the chosen stop. It does not concern a trajectory repeatedly interrupted by measurements.

## Why these four?

[The earlier four-stock comparison](../price/STAR.md#a-missing-weak-index-is-a-physical-four-stock-comparison) identifies the charge combination. A single lower requires three colour thirds for neutrality on this alphabet without a double. No nonempty proper subset of these four is neutral. For arbitrary finite graphs with integer link readings, zero exterior and just these four singles, take the support of nonzero links. Summing divergences forces every connected component to be neutral. All four must therefore lie in one component. Its edge count is at most Σ f². Consequently the mean graph diameter of the four reports is at most 108 times the conserved mean H, since every exchange term is positive. This bound may be weak on a small graph. Fractional flow or exterior sources would require a new argument.

On the path, a vacancy can exchange with any single. No strict column fires on this preparation. Singles cannot pass. Gauss balance fixes each oriented link to the prefix charge. At any positions, all six colour orders have the same prefix readings, and the vacancy action is identical on the six orders. Thus the colour sign is preserved exactly and the load test resolves the joint event. The new strict interaction plays no role in this sector. This result isolates what can already follow from keeping the two-holder tie terms active together.

## A certificate that does not truncate the released dynamics

Write x for the first occupied address and m₁,m₂,m₃ for the numbers of intervening vacancies. Let s be their sum, so the span is s+4. The nonzero cut values are 1,−2,−1. Subtracting the constant 6/108 from H gives

    H′ = g L + V,       g = π/4,      V = (m₁+4m₂+m₃)/108 ≥ s/108.

L is the graph Laplacian on placements related by a single move into a neighbouring vacancy. Its degree is at most eight. Both endpoints of the physical path are included. This is a formula for the full finite generator on the preparation's invariant sector.

The launch amplitude is proportional to

    iˣ max(0,64−|x−216|) z(m₁,m₂,m₃).

The list z contains 969 Gaussian integers in lexicographic gap order for s ≤ 16 and vanishes elsewhere. Holder 1557803651 is at index 216. The packet is a supplied low-energy trial at translation phase π/2. To choose it, compress the relative operator after substituting iˣ, keep its full diagonal, and apply 16I−H′ in that representation 1,024 times to zero gaps, normalizing after each application. Round both parts after scaling by 10⁸. The proof uses the deposited integers and needs no eigenvector assumption. The path endpoints lie beyond the preparation and its first moves.

For a rational certificate set g₀ = 355/452, within 10⁻⁷ of g. Compute e = ⟨H′₀⟩, the second moment and the current i[H′₀,X]. The relative computation uses correlations of the triangular envelope. The [independent computation](independent.py) forms every one of the 123,063 initial amplitudes, accumulates 867,918 directed transfers into the support of H′₀ψ and its diagonal, then squares. This includes all leakage beyond the prepared gaps. The two exact fractions for each quantity agree. Since ‖L‖ ≤ 16 and a move changes X by 1/4, ‖i[L,X]‖ ≤ 2 by the row sum bound. Including rounding of g gives

    e < .4431,    ‖(H′−e)ψ‖ < .01835 = σ,    ⟨i[H′,X]⟩ > .3300.

The residual bound persists for all exposures because H′ is fixed. Removing the common phase e gives ‖ψ(t) exp(iet)−ψ(0)‖ ≤ σ|t|. The velocity operator has norm at most 2g. Its expectation therefore changes by at most 4gσ|t|. Integration gives Δ⟨X⟩ ≥ .3300 t − 2gσt² for t ≥ 0. Conjugating the launch reverses the bound. These comparisons measure motion in path links per supplied exposure. They give no macroscopic speed or global clock.

## From a conserved spread to a terminal size

Let pᵣ = Pr(s ≥ r) and let b rise linearly from zero at r to one at n, staying constant outside. At any stop write z = ‖bψ‖. Then pₙ ≤ z². Expansion of the Laplacian over unordered placement edges gives

    ⟨bψ,(H′−e)bψ⟩ = Re ⟨b²ψ,(H′−e)ψ⟩
        + g Σ_{u~v} (bᵤ−bᵥ)² Re(conj(ψᵤ) ψᵥ).

Only moves of the first or last rank change s, at most four per placement. Each such move changes s by one. The left side is at least ((r+1)/108−e) z² because the potential has that lower bound on the nonzero support of b and L is positive. The first term on the right is at most σz. Bound each product by half the sum of the two probabilities. The remaining term is at most 2g pᵣ/(n−r)². This proves the hypothesis used by [Lean](Bound.lean).

Start with p₅₅ ≤ 1. At n = 64, 72, 79, 86 and 93 the successive upper bounds for z are .6432, .3173, .1636, .0928 and .0628. Thus p₉₃ < .004. The Lean file verifies this scalar implication. The identification of H′, the moment certificate and the ramp identity are separate arguments above. The [receipt](quartet.json) optimizes the intermediate ramp widths by exact upward-rounded arithmetic. It gives lower bounds .96014, .99606 and .99912 within 80, 96 and 128 seats respectively. An aperture of 48 yields no useful guarantee with this estimate.

## Controls that can fail

Under full swaps on alternating even and odd bonds, beginning even, each initially even occupation moves right and each odd occupation moves left. Occupied neighbours need not exchange their identities for this binary permutation. No endpoint is reached in 64 layers. Any mixed-parity launch then spans at least 110 seats since the initial separation is at most 19. Equal parities correspond to three odd gaps and pass. The [direct count](independent.py) gives 3.27436%. The change affects the schedule and interaction together. It does not isolate the effect of the electric price.

The [short replay](flight.json) uses the same contact rule on the 24 seats from 1557803339 to 1557806705. Here use gap cutoff six for the launch, a triangular envelope of half-width five centred at six, and every one of the 10,626 released placements. A separate control drops only the electric phase term.

| Comparison | Mean address at 0 | Mean at 4 | Within 16 seats at 4 | Within 16 at 32 | Within 10 at 32 |
|---|---:|---:|---:|---:|---:|
| Forward | 8.442 | 9.492 | .99709 | .88640 | .75845 |
| Conjugate | 8.442 | 7.280 | .99804 | .95176 | .77727 |
| Forward, electric term off | 8.442 | 9.513 | .99689 | .72547 | .49533 |

The forward probability of the complete initial packet at 32 is only .00001343. The size and sign test still identifies the group on many displaced launches. This smaller comparison checks motion and deformation directly. The uniform 456-seat guarantee uses the original larger preparation.

[Reproduction commands](README.md#reproduce)
