# One extra route can hide an intact exchange sign

**At the third pass the original comparison returns the odd sign on 31/32
of launches. Routing the exchange through 18 restores it on every launch.**
If a separate pointer first copies the 18–28 reading, the recovery falls
to 31/32. After the fourth pass, a reversible terminal operation restores
the sign even when both routes have carried charge.

[Calculation](study.py) · [All stops and controls](result.json) ·
[Exact integer replay](test_study.py) · [Larger charged trial](../tie_sphere/CHARGED.md)

## Which records the holders compare

Use the fresh strict opening at 0–3 from the larger charged trial. At each
chosen stop, on separate launches, observer 0 collects the two occupied
locations without resolving the labels. The two holders compare idle with
a booked exchange of the upper and lower on a specified route. A separate
set of launches reads the signed outward change on 18–28. A third trial
copies that reading to an unread pointer just before the terminal operations.
All reported probabilities include every launch.

Use the mounted Level 1 graph of release `20261203-electric-seams-v1`, seed
`2026120113`, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
Only the enrolled contacts and local order come from the archive. Every
copy has the same three fixed compensating colours at 12, 19 and 45 and
the same [initial links](../tie_sphere/CHARGED.md#matched-comparison).
Offer the funded strict opening before release. Either collar coin gives
the same odd combination, up to a common phase. The even control changes
only the relative sign of those two arms.

The launch path is 0–3–1–25–66–67–64–46. Add two branches 1–18 and
66–28. Finally close **only 18–28**. The resulting bypass is shortest
among alternative enrolled routes with endpoints on the original path
and interior off it. That path has no chord, and no exterior holder has
two neighbours on the path. Keep every common offer in its deposited
order. Each holder counts completed local lists, repeated by assumption.
Stop on an agreed cut after the stated number of lists. Hold all other
contacts fixed and omit face evolution. These are supplied comparisons
on a small part of the sphere. Pass counts do not calibrate elapsed time.

## A circulation reading and three exchange comparisons

Use the tree obtained by cutting 18–28. Relative to the launch with lower
at 0, any branch has three extra thirds along the tree route from 0 to
the lower, plus three times an integer m around 1–18–28–66–25–1.
The difference after subtracting the tree route has zero divergence and
there is just one cycle. Hence **f(18→28) = −1 + 3m**. Here m is measured
relative to a specified tree. A nonzero m can arise from an open route
to a new endpoint, without any individual making a full turn.

For each terminal exchange choose the route on the original tree, the
unique shortest path of the closed five-cycle graph, or the tree omitting
28–66 instead (via 18). Use these same detector options even when flight
visits omit a contact. Move one stock over vacancies, exchange on adjacent
occupied sites, then undo the vacancy routing. The net update carries the
lower's field three thirds along its route and the appropriate reserves.
The reverse subtracts the same three. Erase the routing apparatus. The
charge-and-link exchange S is an involution, giving the odd probability
(1−Re⟨S⟩)/2. It adds the directed crossing number of 18–28 to m.
Copying m before comparison suppresses exactly the cross terms between
different m values. Reading a location alone does not copy m.

Every flight link keeps f²+b=225, including during the correction below.
Four passes from |f|≤3 give |f|≤15. Both detector arms receive the same
terminal top-up to 324 before the exchange, enough for |f|≤18. The
[paid rule](../work/rule.py) checks each change. All three flight choices
use the same work per link, including the held links.

On a tree the dressing is fixed by the lower's endpoint. The exchange
through that tree commutes with every funded free tie, since interchanging
the labels transports both alternatives with identical coefficients.
This proves exact sign persistence on the path and open branches for these
visits. The branch control also shows why a different detector may return
a different sign even when no circulation has been produced.

| Strict opening, odd probability | Original tree | Shortest | Via 18 |
|---|---:|---:|---:|
| Closed loop, pass 3 | 31/32 | 127/128 | 1 |
| Same, unread copy | 31/32 | 247/256 | 31/32 |
| Closed loop, pass 4 | 15/16 | .949341 | 31/32 |
| Same, unread copy | 15/16 | .910034 | 59/64 |

At pass 3, m=+1 occurs with probability 1/32. The lower must start at 3,
move to 1 on the first pass, stay at 1 when offered 25, move to 18 on the
second pass and reach 28 on the third. Each of these five choices has
probability one half. At priority 4 of that third pass neither tag can yet
be at 28 or 66. The 28–66 visit acts trivially, so all effective transport
is on the via-18 tree. This explains the complete recovery without
reversing flight. The even control gives zero via 18, rising to 1/32 with
the unread copy. Errors below 1/64 per setting resolve the copy effect.

## Fourth pass, when the other route can also arrive

By pass 4 the probabilities of m = −1, 0, +1 are respectively
15/2048, 1918/2048 and 115/2048. A different route alone no longer
restores the full sign in the three comparisons. On fresh copies, before
reading locations, undo the following five downstream visits in reverse
order, invert the fourth pass's 28–66 visit, and replay the five forwards.

| Priority | 5 | 8 | 9 | 35 | 36 |
|---|---|---|---|---|---|
| Link | 18–28 | 25–66 | 1–25 | 1–18 | 1–3 |

The other later visits commute past the affected operations. Each inverse
uses three forward ties. This terminal intervention cancels exactly the
first effective use of 28–66 and restores the tree comparison. It changes
the terminal comparison, potentially including the locations. None of
the 31 proper subsets of these five downstream visits achieves perfect
odd recovery in this same reversal protocol.

| Via-18 detector after the intervention | Strict | Even |
|---|---:|---:|
| Correct inverse | 1 | 0 |
| Unread m copy before intervention | 15/16 | 1/16 |
| Forward visit at 28–66 in place of inverse | 15/16 | 1/16 |
| Forward visit and unread m copy | 463/512 | 51/512 |

The middle two controls are indistinguishable on this reading. Absolute
errors below 1/32 per setting separate each from the correct inverse.
The intervention recovers an exchange comparison on a retained set of
links. It establishes neither spatial binding nor spontaneous recovery
on the unrestricted graph. A smaller signal on one route cannot by
itself establish decay. No conclusion about the full gauge response
of the enlarged comparison follows.

From the repository root run

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_route
    .venv/bin/python -B -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_study"

Omit `--mounted` for the pinned deposited archive. The tests also expand
every link and check Gauss balance, the signed readings and both terminal
controls with exact integer amplitudes and rational probabilities.
