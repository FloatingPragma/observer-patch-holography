# Which contacts must exist?

**Thirty unordered lists of visits force all thirty contacts.**
Each list comes from a return to home 5. The deduction needs neither
the order of visits within a return nor their probabilities. It uses
one geometric restriction on the contact map. Each home can have at
most three distinct neighbours.

[Return flags](flags.json.gz) · [Reader](forced.py) ·
[Thirty deductions](forced.json) · [How the flags were recorded](visits.py)

Use the resulting map to [predict directions and signed work](VISITS.md#exact-finite-prediction-from-the-30-witnesses)
on separate records. The [exact calculation](bridge.py) uses no visit weights.

## 2a · A list for each return

Use the [three spare halves](../energy_clock/PREPARE.md) on Duet L0,
with both the writing and the released pair at A, and one extra half
at 5. All loads are single and the faces are stable. Follow the
[ordinary payments](../energy_clock/landmarks.py) starting with the
next one out of 5. At the recipient, follow its next payment out even
if it has received other halves in the meantime. Stop at the first
return of this chain to 5. Begin again there. The local receipt and
outgoing payment give the order at each home. No comparison between
clocks on disjoint events is needed.

Each participant reports whether it appeared on the chain. A repeated
visit counts once. Constructing these flags requires the participants'
matched local records. The decoder gets only the flags, with 5 known
as sender. It ignores the second field of each archived report, the
statistical weight. The archive reuses the two blocks of 4,096
unsteered returns. A relay through a place with several halves does
not establish which half was passed on.

## 2b · Check each deduction

Assume a fixed simple undirected graph on the twenty named homes. Each
payment links two distinct neighbours. A report lists exactly the
intermediate homes visited, with stable names across reports. Add 5 to
obtain the full set. Every member needs at least one neighbour in this
set, since it participated in a walk. This is the only property of a
walk needed to force the links.

1. Begin with no known links. For each set, take a member with no
   already proven neighbour in the set.
2. Exclude the member itself and every other member whose three links
   are already known. If only one possibility remains, the two must
   be linked. Record the link at both homes.
3. Repeat until a pass gives no new links or every home has three.

For example, reports 6, 14 and 20 give the respective sets
{5, 15}, {5, 19} and {1, 5}. These settle all contacts of 5. Report 9
gives {1, 2, 5}. Home 2 must therefore have a link to 1. Every entry
of `report_vertex_neighbour` in the [certificate](forced.json) gives
the report number starting at one, the member being checked and its
only remaining choice. By induction every compatible graph contains
every link obtained this way. Once all twenty homes have three, there
is no room for any further link.

The first 840 reports force 27 links by this procedure. Report 841
brings the total to 30. Adding a consistent report can only add forced
links. This is the first full result for this procedure. Other
deductions might need fewer reports. Repeating the deduction on just
the thirty cited reports gives the same answer.

The reader also checks that every reported set is possible on the
inferred graph. At least one member other than 5 must be adjacent to
5, and deleting 5 must leave the remaining members connected. These
conditions suffice for a first-return walk. Enter at such a neighbour,
traverse a spanning tree of the remaining members in both directions,
then return from the same neighbour. This check concerns possible
walks only. It does not assign them equal probabilities.

## Controls and scope

* **A competing map.** Replace 8–17 and 11–10 by 8–11 and 17–10.
  This connected graph has three neighbours at every home and admits
  every set in the first 136 reports. Report 137 fails the connectivity
  check on that map.
* **Missing and extra visits.** Omit 1 from report 9 and the remaining
  pair falsely requires 5–2. Add 0 to report 6 and 0 has no neighbour
  in its reported set. A corrupted list can introduce a false
  deduction or contradict the other lists.
* **Leave out reports.** Eight consecutive disjoint blocks of 1,024
  reports yield 30, 30, 27, 30, 30, 30, 30 and 30 links, respectively.
  The seven full maps agree. Even if up to six individual reports in
  this archive were unreliable, at least one complete block would
  remain intact. Its deductions alone force the same map. This bound
  does not cover a systematic labelling error across blocks.

The graph is reconstructed without consulting the simulator's contact
table. Removing the degree bound would allow extra links unused by
these walks. No physical length, travel speed or clock delay follows
from the graph alone. To check the certificate, run
`python -B forced.py` in this directory.
