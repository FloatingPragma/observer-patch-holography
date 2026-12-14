# Can the nine divide across the moving vacancy?

**On the first rightward passage, every successful shifted record excludes a division into two colour singlets across the vacancy at every intervening stop.** The same observers can actually ask that question at all twelve stops. It leaves the success amplitude unchanged. The direction matters. A leftward control can pass through such a division. A broader test allowing a fragment at either end also finds splits on the rightward passage.

[Routing and first-answer amplitudes](through_move.json) · [Calculation](through_move.py) · [Independent checks](test_through_move.py) · [Original launches](mobility_probe.md)

## 2a · A question between the same two records

Keep the [sharp N and P trials](mobility_probe.md) on holders 1557806147 through 1557806862, with 1557806145 parked to the left. Use the same signed colour sector, electric writes, zero exterior, parked faces, matching C,D,A,B and continuing local counts including waits. These are simulated follow-ups to the Level 202 radius 7,904 wiring of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Supply a sharp nine-place word with three even signs and a vacancy on the right. Require the identical word and signs shifted right one place at count 13. In the reflected launch put the vacancy on the left and require the reverse shift at count 21. No subsequent exchange is withheld or inserted.

On separate copies use one of the [binary singlet questions](singlet_cuts.md) after every intermediate visit until the first yes. Record that count and stop asking on that trial. Always test the final word. Preserve every alternative within each binary answer. These are supplied coherent instruments.

* **Gap.** Do the occupied groups on either side of the vacancy form two nonempty singlets?
* **Any cut.** Can the occupied members divide into two nonempty contiguous singlets anywhere, even a colourless member alone at one end?

A cut can qualify with zero or six positives on its left. With three positives on either side it requires the product of the two alternating determinants. Other counts are impossible for a singlet.

## 1 and 2a · Why a gap record cannot occur on a successful rightward shift

The [first-arrival argument](mobility_probe.md) fixes the vacancy at each count on a successful passage. Both instruments preserve its position. Each term of the free evolution either exchanges a pair or leaves it in place, with an amplitude including the electric action. Propagate labels 1,1,2,2,3,3 on the six positive ranks, denoting membership in the three even pairs. Mark all other occupied ranks 4. These labels index a proof of vanishing amplitudes. The observers never measure these routes.

1. Expand all allowed routings from every tagged input. Keep only the required vacancy position after each visit. In the rightward run the incoming tags alone exclude a gap answer from counts 1 through 8.
2. Expand backwards with the same test from every tagged output. The outgoing tags alone exclude a gap answer from counts 12 down to 7.

At each of these tests the enumeration excludes zero or six positives on the left. Whenever three are present, at least two carry the same pair label. Exchanging those two leaves their colour amplitude even, whereas the required determinant is odd. This kills the term regardless of its scalar phase. The [receipt](through_move.json) lists count, required vacancy and number of distinct routings after merging identical labels. Weak flavours can be merged since this enumeration overestimates the admissible routes. The calculation covers every arrangement of the three weak ranks compatible with the tags, including each placement of the minority charge.

For any history containing a yes by count 8, use the earliest such projection. Earlier no projections equal identity on the relevant incoming branches. If all yes answers are later, use the last one backwards. A later no projection equals identity on the outgoing branches. Thus every history with a yes has zero amplitude. Inserting identities as the sum of yes and no shows that the all-no amplitude equals the free amplitude. This holds even if only a subset of stops is tested, or the sign of any yes arm is reversed without recording it. It holds for coherent combinations of the tagged words at either end. Only the [individual matched words](mobility_probe.md) have a guaranteed nonzero first-passage probability here.

## The stronger test can distinguish breakup and reunion

Let b be the amplitude for no yes at any stop, aⱼ the amplitude for first yes at j followed by free evolution and f the original unmonitored success amplitude. Expanding the first binary decision at each stop gives

    f = b + Σⱼ aⱼ.
    With records, success probability = |b|² + Σⱼ |aⱼ|².

For the **any-cut** instrument on the rightward trials, every sharp launch gives more than 10⁻⁹ joint probability of an all-no success and more than 1.7 × 10⁻⁷ of a success with a yes. Among those monitored successes over 10% carry a yes on every launch. N word 141511151 gives over 99.95% yes, whereas N word 115411511 gives over 88% all-no. With the **gap** instrument on the leftward P word 141114151, more than 7/8 of monitored successes carry a yes. This last control shows that the gap detector resolves a division on the same law.

These examples were selected after inspecting the responses.

**It would be wrong to transfer these fractions directly to the free trials.** On N word 151511411 and P word 151411141, rightward with the any-cut question, Re(f* b) is below −2.5 × 10⁻⁶. For an operational check coherently compare the free and monitored arms through a balanced interferometer. On successful final records count the plus and minus ports only with the monitor blank. Their frequencies are |f±b|²/4. Their difference resolves the negative sign at absolute error 10⁻⁶ per frequency. Keep all other launches in the denominator. This requires a supplied common phase with no unmatched controller record on the blank arm. The negative overlap rules out treating the all-no alternative as an orthogonal positive part of the free success with this calibration. It does not rule out every theory of hidden histories.

## Calculation and limits

The [integer basis](whole_sweep.py) has the three-even ray first and the product of determinants second. The first alternating product is orthogonal to the even ray. Its four within-triple adjacent swaps all have sign minus. Thus both projectors select exact coordinates. Forward propagation keeps previous no answers. Backward propagation imposes only the terminal word. Contract these columns on each first yes. The [integer bounds](mobility_probe.md#integer-bounds-and-replay) cost at most 69 factors across both legs of each amplitude. Add the product of the leg errors and 2/2³⁰ for the complex dot rounding. This gives absolute error below .0000111 per complex amplitude. The two entries per guide give the rightward any-cut test and the leftward gap test in that order. Each amplitude is a real and imaginary pair divided by 2³⁰. In each direction the receipt follows the 36 words in the original order, omitting all-zero first-answer rows on the integer grid. The tests still charge every omitted entry its full rounding allowance and compare with independent propagation without any intermediate vacancy restriction. The stated bounds concern probabilities of the specified ideal instruments. No sample precision is claimed.

**2b · Physical scope.** The holders can agree on the two endpoints and the complete intervening gap record. This is protection against a particular division through the discrete stops of one directed passage. It leaves end fragments, other divisions, continuous motion between contacts, calibrated distances, a breakup energy and permanent particle identity unresolved.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.through_move"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_through_move"
~~~
