# What changes when one more neighbour can take a signal?

**For five counts the three exchange signs give exactly the old probabilities. At six the old guarantee fails.** The stricter requirement that each pair also occupy adjacent positions loses over two percentage points on every input in the four low lines at the very first count.

[Six terminal comparisons](spare_rank.json) · [Propagation](spare_rank.py) · [Checks](test_spare_rank.py)

## Follow the vacancy

Prepend vacant holder 1557806145 to the [ten occupied holders](steady_pair.md). The contacts come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Supply the same [four lines](steady_floor.md) just before A, zero exterior and parked faces. Keep all writes and waits. Those preparations were selected on ten holders. Eleven holders now evolve freely by the [same rule](../../SPEC.md). On fresh releases stop once at matched counts. Order the positives along the path and test the even signs of pairs 12, 34 and 56 together. Also ask whether the new seat is occupied. Every attempt counts.

At count one the new seat fills with probability between .4999 and .50001. The joint probability of filling it and obtaining all three even signs exceeds .301. The spare actively participates.

## Why the five counts are exact

Number seats 0 to 10 starting with the spare. The four matchings by left endpoint are A (7,3,0), B (8,2,6), C (5,9,1), D (4). The old path omits link 0. For comparison embed the old path with the spare isolated and retain the electric wait on link 0, which stays zero.

Through A and B group the extra exchange on link 0 **followed by** its electric wait at B. Keep that order. Those two operations need not commute. The other factors act on disjoint seats or are electric waits on other cuts. Write Wᵢ for a wait, Gᵢ for the exchange including its electric term, and Rₙ for the new propagator times the adjoint of the embedded control after n counts. Cancellation gives

    R₁ = G₀ W₀†
    R₂ = W₀ R₁ W₀†
    R₃ = (W₀ G₁) R₂ (W₀ G₁)†
    R₄ = (W₀ W₁) R₃ (W₀ W₁)†
    R₅ = (G₀ W₁) R₄ (W₀ W₁)†.

Each cancellation uses the unchanged total inside the affected prefix, so electric terms farther along the guide commute with the relative operation. A vacancy exchange preserves the order of all positives. At C the two experiments may now differ on link 1 as well. Relative to the isolated control the change acts only on seats 0,1,2. It still acts there after D and the next A, since their other exchanges miss these three seats. The exterior fixes the first two cut readings from those seats alone.

This region contains at most two positives because it contains the vacancy. An exchange there preserves positive order or swaps the first two positives. Either operation commutes with the joint even detector. This proves equality for arbitrary initial colour amplitudes and mixtures through count five. The second B couples seats 2 and 3, so this argument ends.

* **Count six.** Each of the four lines alone gives above .606. The normalized coherent input (0,0,1,2) in the receipt convention gives .59427, below the old .598 guarantee. The minimum over inputs is below .586. This refutes transfer of the guarantee to the extra seat.
* **Count one with adjacency.** An outward move can break an adjacent first pair. It cannot create one. The loss equals the old joint adjacent-even rate with seat 1 positive, multiplied by the exchange probability (g sin ω / ω)² with g = π/4 and ω² = g² + (1/216)². This follows from the unit field write and distinguishable final vacancy positions. The fourth line now gives below .098, against the old uniform floor .107.

The test reconstructs each effect from four single lines and the equal sums for every pair with relative phase 1 and i, in billionths. It allows 10⁻⁵ per compressed effect using the [four-column accuracy](low_four.md) and assuming short propagation and reconstruction within the remaining 10⁻⁶. The exact comparison concerns rank signs. These tests neither track individual constituents nor transfer the stationary price bound to eleven holders.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_spare_rank"
~~~
