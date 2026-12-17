# When do two questions at E suffice?

## 2a · Which stocks did the primary supply?

The [five records and their neighbours](fork_archive.json) pass the [seven-view reconstruction and reciprocal checks](fork.py). In A,B,C,D,E order the initial loads are **0,1,0,1,2**. Read each home's own load on entering its first internal contact. The respective order ranks are 15,27,31,28,15 and these loads are **0,0,0,0,2**. B and D have already shed their singles. This is an input condition at each contact, not a simultaneous preparation timestamp. The remaining exterior offers before those entries act on homes disjoint from the earlier internal offers, so one can move them before the internal sequence.

With blank internal links the [strict column](../../SPEC.md#primary) on EA has just two stock outcomes. The zero change at E selects (5,4), whereas +3 selects (4,5). Thus the archive supplies the negative probe and the neutral single. On fresh trials conditional on those entry loads, the zero report has probability 1/2. AB distributes the neutral fairly between sides, then AC or BD distributes it fairly on its side. Distinct placements have orthogonal tapes, even when their private bits are unread. Each has probability 1/8 before the zero-report selection and 1/4 given that selection. Retaining the other endpoints' archived incoming readings would select the B,D side. D's terminal load 1 resolves D. One archived shot does not sample all four placements.

Releasing only the fork with exterior held fixed, choosing mixtures other than the fresh conditional law, and replacing 5 with a positive pilot are supplied follow-ups.

## 2a · A minimum for one clock protocol

E asks only whether the charged single is home. Each miss preserves all alternatives coherently. The EA link is zero for a hit and −q for a miss. Each visit is one more EA comparison. Moving this question to the end of its matched period commutes with everything left in that period. The [two-location calculation](fork_bounds.py) uses the same depth-dependent link price as the [full release](fork.py).

For arbitrary classical weights on A,B,C,D, **(2,4) is the only fixed pair through visit four** giving an invertible four-outcome law. To see why, let

\[
g=\pi/4,\qquad w^2=g^2+(q^2/216)^2,\qquad
p=g^2\sin^2(w)/w^2,\qquad s=1-p.
\]

Each move one depth farther costs an extra \(q^2/108\) in the layer generator. The two-order exponential gives hop probability \(p\) against either a neutral or an empty home. At E the stay block is scalar on all neutral placements. Thus any first question at visit one has a fixed yes margin \(s\). For consecutive questions the row 11 equals \(s\) times the sum of rows 10 and 11. Either equality leaves rank at most three. Every other fixed pair through four has one of these defects. For the same reasons even deterministic answer-dependent timing cannot finish by three. One may ask at two, then three on a miss or four on a hit. The mean final count is below 3.375 for every mixture.

A supplied independent fair choice of **(1,3) or (2,3)** permits completion by three even with the choice discarded. Two is too early even with mixing. The (1,2) rows are constant across placements, since 11 has probability \(s^2\) and 01 has probability \(p^2 s^2\). The latter path must hop out, stay at A through AB and AC, then hop home. The disjoint BD comparison leaves this norm unchanged. Only the visit-two marginal without a first question can vary by then.

The [interval checks](test_fork_audit.py) give simultaneous bounds for the primary negative and supplied positive pilots. With an exact response matrix, multiply each bound on the absolute error of a joint frequency by the last column to bound each recovered weight error.

| Clock protocol | Absolute determinant above | Maximum inverse row sum below |
|---|---:|---:|
| Fixed 2,4 | 0.000150 | 67 |
| Adaptive | 0.000074 | 82 |
| Fair choice | 0.000010 | 437 |

These bounds apply to the stated charge question and arbitrary mixtures. The native uniform mixture is already specified by the guard. A detector resolving neutral occupancy, or additional archived readings, changes the inference.

## The terminal prediction uses matched copies

On the negative uniform release, C and D check for the first charge arrival at every local visit. The probability of D first at count three, including all earlier misses, is 0.066346435143. Adding E's visit-two charge question and discarding its answer changes that probability to 0.089117845293 (both within \(10^{-12}\)). The two clocks can test a common launch law across fresh copies. The E and terminal tables cannot be read as marginals of that combined intervention. The comparison gives no conversion of visits to proper time.
