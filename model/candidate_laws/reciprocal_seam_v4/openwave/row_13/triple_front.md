# Can three charged ranks avoid all active meetings?

**No, even with a delocalized centre on an infinite guide, if their initial span is bounded.** On the registered path, just five holders suffice for an exact finite test. Allow any three places among these five. At a uniformly chosen stop from 1, 2, 6 and 8 the probability of a served pair exceeds **.0246615087**. The first seven visits alone allow zero at every stop.

[Numbers and addresses](triple_front.json) · [Interval calculation](triple_front.py) · [Native checks](test_triple_front.py) · [Two-rank interference](locked_pair.md)

## 2a · Read one meeting, once

Use the CCL arm of [work_order](work_order.md). This is a simulated Level 202 follow-up on mobile places 4…449 of the [same list](front_gap.json), after dropping the companion. Release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Keep both positives and the lower live, entering field −3 in thirds, N or P parking, faces fixed and all seven layers including electric waits. Start before A. Use supplied aligned counts of continuing records from release. Extend the [touching launch](fragment_flight.md) to any mixture or superposition within mobile 219…223, including all charge orders, colours and spectator correlations.

Call 1557806665, 1557806667, 1557806666, 1557806669 and 1557806661 respectively a,b,c,d,e. On a fresh copy after the nominated visit, report whether both seats of any named link are occupied.

| Write | Matching | Links |
|---|---|---|
| 1 | A | bc |
| 2 | B | ab, cd |
| 6 | F | de |
| 8 | A | bc |

Take all attempts. A served pair stays on its link during the visit. Nothing is read in flight. Total absolute error below .012 per averaged rate resolves the lower bound against zero. The schedule was chosen using the calculated responses.

### Exact floor and a short control

At the end of A, separate the sectors by the occupancies of ab, cd and e. B preserves them. If either link is full B gives a certain hit. Otherwise each of ab, cd and e holds one stock. The A reading is diagonal in these sectors. The later two readings also separate the sectors when pulled back to just after B. Indeed b,c are unchanged until A returns. Site d is unchanged until F and e faces a vacancy at E, the only intervening visit to e. Thus F needs d and e occupied after B, followed by a stay at e. The same observation makes the charge orders diagonal in the one-per-group sector.

In this sector take the four post-B positions ac, ad, bc, bd with e understood. Write p,q,r for individual transfer probabilities on ab, cd and the right hop of e. Each is [the native squared transfer](work_cycle.md#one-slope) at the slope set by the preceding charges. The sum of the four hit effects is

    diag(0,1−r,1,1−r) + |v⟩⟨v|,

where v is the B image of bc. Its weights on diagonal values 0, 1, 1−r are p(1−q), (1−p)(1−q), q. The bottom eigenvalue x is the unique root in (0,1−r) of

    1 − p(1−q)/x + (1−p)(1−q)/(1−x) + q/(1−r−x) = 0.

The function increases strictly. Interval bisection gives the sharp minimum of x/4 on LCC between .0246615087 and .0246615088. CCL and CLC give larger values. Every minimizing vector can be prepared by inverting B and A within the five places. The [test](test_triple_front.py) separately exponentiates the native generators on the full reachable interval for all 60 launch columns with two distinct positive colours.

To avoid every meeting through seven, start from ace with order LCC, undo the cd turn of B and then A, including the electric phases. During free B the first rank takes the ab turn and the middle ends at c. No pair can meet through G. At A's return the chance of a meeting is the ab transfer probability above .49. These inverse operations are supplied only at preparation.

## 1 · Why the cancellation cannot extend to a triple

**One visit.** On the three A links starting at mobile 215, 220 and 227, put one charge per link, all on the left or all on the right in any coherent combination. For each order, the probability of retaining the same relative spacings on this visit equals

    (1−p)(1−q)(1−r) + pqr < .250003.

Use the three individual transfer probabilities on these links. In each unitary two-site matrix the cross products of its two columns on left and right outputs have opposite signs. The products across three links therefore cancel when summed over the two accepted outcomes. Both columns have the same accepted norm. This removes all dependence on the relative phase. With two links the interference terms add instead, permitting the [pair cancellation](locked_pair.md).

**Arbitrary spacings and later visits.** Extend the guide without walls, keeping every bond once per period and disjoint visits within a slot. Suppose there is never any amplitude on two ends of a served bond. Then the three ordered ranks move exactly by a product of three single walks, separately in each charge order. The electric price is a constant plus one slope times each position. Two ranks could reverse order or coincide only by sharing an active link. The product therefore stays strictly ordered.

For a single walk from a finite interval, any nonzero launch eventually sends a nonzero front arbitrarily far left. Follow its leftmost nonzero amplitude. If the next gate faces left, its outward output is nonzero. Each new leftmost site next serves its left link, so the front continues forever. If the first gate faces right, any uncancelled output at the old place starts the same outward process on the next gate there. Cancelling that output moves the leftmost place right, increasing its amplitude magnitude by the reciprocal of the transfer magnitude, at least √2 by unitarity and the native transfer formula. This cannot continue forever. Reflection proves the right claim.

For any fixed threshold the maps from this finite launch interval to the strict left tail are injective at all sufficiently late stops. To see why the horizon can be uniform, fix a candidate leftmost starting site. Impose zero inputs farther left and require the first k rightward turns of this front to have zero output on the old site each time. These are nested linear constraints. If the next turn ever faces left, postponement ends then. Otherwise the intersection over all k forces the starting amplitude to vanish by the growth bound. Nested subspaces in finite dimension stabilize, so a finite k already forces that amplitude to vanish. There are only finitely many starting sites. This bounds the time to irreversible outward propagation, after which the threshold is passed in bounded further time. The same proof works on the right.

Fix one middle place y with a nonzero initial slice. The other two coordinates then lie in finite intervals by the initial span bound. Contract the final middle leg with its single-walk column from y. Unitarity recovers exactly that initial slice propagated on the two outside legs. This is algebra, with no intermediate record or conditioning of the experiment. Even for a pattern extended over the centre, the contraction at finite duration uses only finitely many terms. At a sufficiently late stop map the first rank to the strict **right** of y and the third rank to its strict **left**. The tensor product of these two injective maps cannot annihilate the slice. This contradicts strict order.

The argument uses no later span restriction. Unlike the [finite-wall meeting proof](rank_meeting.md) it requires no end to the guide. It gives no useful uniform probability far down an infinite path. It rules out a three-rank extension by avoiding all active encounters. A collective bound by repeated encounters remains possible. The [spread upper](work_order.md) does not contradict this argument since its third place is unrestricted and a served neutral contact can leave the encoded charge comparison unchanged.

**Why there is no isolated pair phase in the extended guide.** The [two-rank construction](locked_pair.md) works for every positive even d. Its physical gap is at least d/2 by the depth inequality. For either nonzero rational b, the phases −exp(−i7bd) are dense on the circle since 7b/π is irrational. Taking d to infinity along a subsequence and the sine length to infinity gives arbitrarily accurate approximate sweep eigenvectors at any requested phase, entirely at large separation. This excludes a binding criterion based solely on a forbidden sweep phase of separated pairs on this infinite extension. It supplies neither their overlap with a particular release nor an unfolded energy. No irreversible escape, binding cost, rest mass or persistence of the full OW-04/13–15 inventory follows.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.triple_front` from the repository root and check the adjacent test module.
