# Find the last two units from two door readings

On a whole level-indexed repair sphere, two lists of doors suffice
to locate up to two remaining units and count every later receipt.
The result holds for every sphere level, including the complete
Level 202 construction. The native Level 202 check uses the bounded
patch only. Three units admit an exact ambiguity.

[Plan](PLAN.md) · [First books](first.json.gz) · [Held books](second.json.gz)
· [Acquisition](acquire.py) · [Decoder](read.py).
This tests level-indexed repair v0.1. The final law remains open.

## 2a and 2b · What the reader gets

Use the [ordinary stock-four opening](../../../SPEC.md). At each
station take a prefix of its payment book. Include both ends of a
working transfer together. Such a comparison need not correspond
to a single simulator step. Nobody has given up a last resident.
At a prefix with at most two excess units left in total, every
worker has already issued, since it began with three excess units.

Each station reports the successor of its last paid side at this
cut and again at settlement. The reader also has the three contacts
in cyclic order. Hide starting and ending credits, receipt histories,
payloads and the names of the last collectors. The scope of the
comparison supplies the bound of two. Recover the excesses at the
earlier cut and every station's subsequent issue and receipt counts.
This does not assign individual units to exits at a meeting.

## 1 · The three-edge bound

Every nonempty set of working registers has at least three outgoing
edges, including edges to collectors. Count parallel collector
contacts separately. To see this on the [whole screen](../../../screen.py),
put each collector outside the set before identifying all collectors.

* Mark each triangle with the number of its two lanes in the set.
  Across a side, the two connections are a matching, so at least
  the difference in marks in absolute value crosses the cut.
  If marks vary, choose a threshold separating triangles. Edges
  of the resulting triangular region have even incidence at each
  corner, since membership switches an even number of times on
  a circuit around it. Its nonempty boundary in this simple
  triangulation therefore contains at least three edges.
* For completeness, even without any collector, the only other
  nontrivial case would select one lane at every triangle.
  On each of the twelve five-triangle rings two adjacent choices
  must agree somewhere. Each such side gives two crossing edges
  and belongs to at most two rings. This also suffices.

The [independent check](read.py) uses the actual working contact
table with one collector vertex. For each edge, list the fundamental
cycles of a spanning tree that use it. Every list is nonempty and
no two lists are equal. A cycle crosses a cut evenly, so a cut
of size one or two would contradict these checks. This verifies
the bound separately on the finite charts, including the patch.

## 1 · Invert the readings

At each $u$ count the forward rotation between reported doors,
using a remainder $p_u$ of zero, one or two. Count these issues
against their recipients. Let $b_u$ be issues minus incoming
payments on this partial list. A missing full turn pays each door
once. If $f_u$ turns are missing, the actual excess vector is

$$
 x_u=b_u+3f_u-\sum_{v\sim u} f_v .
$$

Sum over working neighbours. Settlement leaves one resident, so
the total net export at each site is exactly its starting excess.
This also applies to an initially settled, fully occupied system
with the excesses added by grants. In that case the vector is the
total funding by site, irrespective of when it was admitted.

Start with zero turns everywhere. Whenever the inferred excess at
$u$ is negative, add a full turn there and update its neighbours.
No correction can overshoot the actual turns. If the count there
were already exact, adding the remaining incoming payments could
only make the deficit worse. The actual finite record therefore
bounds the iteration.

At termination suppose some turns are still missing. Take all
sites where the missing count is maximal, with zero missing at
the collector. Each outward edge increases the true total excess
on this set above the inferred one by at least one. Interior terms
cancel. The inferred total is nonnegative, so the three-edge
bound would require at least three units. This contradiction proves
the recovery of all full turns. With $p_u+3f_u$ issues in cyclic
order, the count on every door and every receiver clock follows.

This also gives a [conserved reading](../../particle_identification/charge/CLASSIFICATION.md)
interpretation. Distinct placements of at most two units cannot
differ by an integer combination of the grounded full-turn
relations. Apply the same cut argument to a positive maximum
or reverse the two placements if the difference has only a
negative minimum. A register may be distinguished by this
collective reading without carrying a species-specific electric
charge.

## 2a · Direct test and failure at three

On each sphere remove terminal payments from the books in matching
pairs, giving collector issues priority until two have been removed.
Then remove all further terminal working transfers possible without
a third loss. Use both tie orders in the plan. These two cuts
can overlap. Compare all remaining counts at every station.

| Opening | Comparisons of station counts | Correct issues | Correct receipts |
| --- | ---: | ---: | ---: |
| 1477 | 40,020 | 2,021 | 1,997 |
| 1801, priority and traversal reversed | 40,020 | 1,537 | 1,513 |

Each row uses complete Levels 0 through 4 and the installed bounded
Level 202 chart at placement 1. Both locations and all counts matched
in every comparison. The [meeting survey](SURVEY.md) handles the
selection of terminal pairs separately.

On the complete Levels 0 and 1 choose a worker with three working
neighbours. Use the lowest eligible address on the first opening
and the highest on the second. Start from the settled opening.
Three grants at that worker can pay all three neighbours once,
restoring its hand. That leaves exactly the preparation obtained by
granting each neighbour one unit. By
[least action](../../particle_identification/photon/static_response/target_work/paired_releases/LeastAction.lean)
the settled issue counts differ by one full turn there and agree
elsewhere. The doors agree everywhere.

For a positive test after each clearance, grant every worker one
unit together. Read each first payment. Its side still reflects the
door before testing, even if other grants arrived first. All four
three-unit comparisons produced identical door lists and different
payment histories. On the same openings the three single-neighbour
controls, two grants at the worker and grants at its first two
neighbours were all recovered exactly. The decoder cannot certify
the budget from those two readings alone.
