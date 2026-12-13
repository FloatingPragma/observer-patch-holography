# How far apart can one weak pair be read?

On separate fresh copies, stop at any offered comparison after the [strict opening](flight.py). Have the holders report the two weak addresses, the central readings on the contacts and the credit carried by the weak singles. Select exactly those contacts with odd central reading. Opposite ends agree because reversing the sign modulo six preserves parity.

**The selected contacts form a path of one or two edges between the weak addresses.** This statement assumes one opening on an initially even network, no other weak singles, no subsequent change of inventory and only the [given transfers and relays](rule.py). It applies to any finite contact graph without self-loops. Distance here counts links of that graph.

## Why the premise is preserved

The weak singles have odd central label, while vacancies, colours and doubles have even label. A strict opening changes one initially even link by three and places one unit of credit on a new weak single. The total number of odd links plus the credit on weak singles is then two. Each new weak holder sees one odd incidence. Every other holder sees an even number.

A weak transfer flips exactly one link and the weak occupations of both its ends. Its colour residue is unchanged. The credit on the moving weak single pays for an added odd link or recovers one unit from removing one. A colour transfer cannot change any weak incidence. Relays only redistribute credit within the same block. Refusals and idle alternatives leave the reports unchanged. Each allowed branch therefore has the same budget and incidence parity. A coherent sum of branches supported on these reports cannot produce a terminal outcome outside that support.

## Why the path follows

There are at most two selected edges. Each weak holder must touch exactly one. Start at one weak holder and follow its selected edge. If it ends at the second weak holder, an additional edge would spoil parity at one or both of its ends. Otherwise the middle holder has positive even incidence and must touch both edges. The other edge therefore leads to the second weak holder.

| Terminal weak credit | Selected edges | Shortest distance |
|---:|---:|---|
| 1 | 1 | 1 |
| 0 | 2 | At most 2 |

On a simple graph with no triangles, the second distance is exactly two. With no four-cycles that two-edge route is also unique. On a general graph read the selected edges themselves before inferring which route to use. The proof does not force the pair to move or to keep an internal interference sign.

The [Lean file](Bounds.lean) checks the local price and parity identities and proves the graph implication `weak_path` from incidence parity, distinct holders and the two-unit budget. The correspondence of the reports with the rule, the induction over visits and the coherence argument are given above. Run from the research repository root.

    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/research/centre/Bounds.lean)
