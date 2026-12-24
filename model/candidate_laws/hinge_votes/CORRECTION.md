# Which first reports can the observers correct?

[Plan](CORRECTION_PLAN.md) · [Decoder](correction.py) · [Witnesses and replay hashes](correction.json) · [Checks](test_correction.py)

**1 and 2b · Hinge Votes.** Count an entire receiver as one fault, even if it gives nine false words. The cooperating homes know the address chart, the first appointment and the signing convention. They have no seed, tree or given fault locations. Compare the full reports separately from their magnitudes. Magnitudes carry initial corner votes. Signs matter to the [phase readers](PHASES.md).

| Levels | Minimum distance in receivers, magnitudes | Correctable | Minimum distance, signed reports | Correctable |
| --- | ---: | ---: | ---: | ---: |
| 0 | 14 | 6 | 4 | 1 |
| 1 through 4 | 16 | 7 | 4 | 1 |

A distance $d$ corrects any $t$ faults if $2t<d$. Two clean books within $t$ of the same observed book could differ in at most $2t$ places. At the even boundary, replacing half the disagreements of a closest pair gives a book equally close to both.

## Magnitudes

Let $R_v$ contain all homes whose first report includes corner $v$. Each of its incident triangles sends a copy to all three neighbours. Count a receiving home once. The set has ten or twelve members on the tested spheres. Two different initial masks differ at an even number of corners. The [tree construction](README.md) realizes every pair of bit changes while holding settled signs fixed. Thus the exact distance is

$$
\min_{v\ne w}|R_v\cup R_w|.
$$

The program enumerates every pair appearing at a common receiver. Disjoint supports cost at least twenty. For decoding, each candidate value of each bit carries the set of receivers contradicting it. Form unions of these sets and discard branches exceeding the budget. Retain all even masks that survive. This includes every possible explanation within the budget, since any contradictory receiver has to be faulty. A word with neither permitted magnitude contradicts both values.

## Signs

With the magnitudes fixed, the sides whose signs change must meet every corner an even number of times. Any nonempty change contains at least three sides, since the corner graph is simple. The graph of adjacent homes has no triangle on these screens. Three sides cannot have all their receiving endpoints in three homes. Thus at least four reports differ. Reversing all sides of one triangle preserves the votes and changes four reports, attaining the bound.

For one arbitrary fault, recover the magnitudes first. Take the sign from one row per contact. Where two ends disagree the faulty home must be one of them. Try each choice and read that home from its neighbours. With no disagreement, each sign has an honest copy. Require valid votes and at most one differing whole report after reconstructing the nine words. This also handles a faulty report that only changes the other two rows.

## Attempts to break the bounds

Use root zero and seeds 14130400 through 14130404 in level order. Run the original opening, a closest two-vote change and the triangle reversal at home zero through settlement and delivery. On Level 4 the closest example changes corners 0 and 642. Give seven of the ten readers of corner zero the false book. Its local majority favours the wrong vote by seven to three. The joint decoder still recovers the original pattern. Replacing an eighth receiver yields exactly two admissible patterns. The same test gives six to four and a tie at seven on Level 0. For the sign change, replacing any one affected home is correctable and replacing two gives a tie.

As a second check, the tests enumerate all 2,047 nonzero even differences on Level 0 and all $2^{19}-1$ nontrivial changes of home signs up to common reversal. These generate all settled sign differences. The connected home graph gives 19 independent switches and the 30 sides have 11 independent corner checks by the tree argument. The tests also replace whole reports by zeros and by malformed words.

This is classical error correction at the first appointment. It supplies neither the comparison channel nor protection of a travelling excitation. Without the chart or with a different fault budget the conclusion can change.
