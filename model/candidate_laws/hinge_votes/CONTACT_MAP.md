# Can receivers infer the contacts from the waves alone?

[Hinge Votes](README.md) · [Plan](CONTACT_MAP_PLAN.md) · [Reader](contact_map.py) · [Survey](map_trial.py) · [Records](contact_map.json) · [Tests](test_contact_map.py)

**The readers recovered the partner and return slot of all 4,140 endpoints and predicted all 12,420 missing words exactly.** This is a retrospective comparison on six settled spheres with eight fractional bits in the supplied readings. No home was told its neighbours. Each lost one whole page. The recovered event order leaves the [duration of a flight](TRANSIT.md) open. The final law remains open.

## 2a · What the receivers get

Use a fresh arbitrary name for each home. Rotate the row and slot convention together by a separate cyclic shift at each home. Remove one entire wave per home and shuffle each remaining book independently. Only the nine signed words on each remaining page are available. Round to the nearest multiple of $2^{-b}$ with halves toward positive infinity. Supply the gain, the common row and slot convention, the complete group rule and the fact that the first two receptions survive. Hide the missing position, chart, hands, trees, packet labels, copied reports and seeds. Each comparison pools all homes after settlement.

A short reading has a separate use. **Given that a column belongs to the first three receptions**, a single unsigned column at nine fractional bits determines which one. Compare in order with the eight possible launch triples and the catalogue of [second receptions](RIM.md). Otherwise it is the third. The [check](test_contact_map.py) builds the second catalogue by the journal send and compares all 2,097,152 local third cases. At eight bits four cases collide. This counts local input lists, including lists that may never occur on a sphere. On the two-mark release three later columns imitate launch and sixteen imitate the second reading at nine bits. The short test cannot label an arbitrary page. The following reader uses whole pages instead.

## 2b · From anonymous words to contacts

1. **Find launch.** Exactly one surviving page per tested book has all nine magnitudes equal to two or three. It fixes the three local launch magnitudes on the diagonal and the three incoming signs. Across a proposed contact require each initial column to be the other's signed launch in reversed slot order. Use the opposite sign for the reverse direction.
2. **Check the first reply.** From those same nine integers calculate the retained pair and apply the [reflection](journal.py). Require the predicted reply to occur at the proposed receiving slot on some other page. Require this in both directions. No pairing by page position is possible at this point.
3. **Compare later records.** Let $X_i$ denote the local input column at slot $i$. Undo the sign and orientation on the corresponding reply received by the proposed partner, obtaining $Y_i$. Before detector rounding, $X_i+Y_i$ is the same at all three slots. The 128-bit send preserves this equality since each subtracted input is already on that lattice. Consequently
   $X_i-X_j=Y_j-Y_i$.
   Allow two detector bins per component for the four rounded words. For a proposed partner of $i$, count local pages where no such comparison exists with any remaining partner of $j$, using any pages in those two books.
4. **Allow missing replies.** The last local version equals the largest contact distance from the home. This follows by induction on the spreading first reports. Adjacent maxima differ by at most one. For each pair of recipients at most the last two source pages can therefore lack a reply on account of settlement. The two omitted recipient pages can lose two more comparisons. Reject a proposed contact only after more than four misses for a given other slot. Enforce reciprocal choices, propagate forced assignments and repeat.

Every test is necessary for the actual pairing. Allowing a different comparison partner at each page can leave false options. A singleton at every endpoint forces the whole map on this instrument. If multiple options remain, the reader abstains. The experiment assumes an actual Hinge Votes release with one consistent pairing. It does not certify arbitrary data as legal.

Glue the two incident corners in opposite order on each recovered side. The resulting equivalence classes match the native corners after undoing the secret renaming. From the recovered launch and graph, predict the signed wave sequence by local sends. A page at one home uses the previous pages of its three partners. Reject repeated detector pages or any book inconsistent with exactly one deletion. The unmatched prediction specifies both the omitted position and its nine words on the full execution lattice.

| Level and opening | Endpoints | Unique after launch | Unique after first reply at 8 bits | Unresolved at 8 bits | Unresolved at 4 bits |
|---|---:|---:|---:|---:|---:|
| 0, 14171210 | 60 | 6 | 60 | 0 | 0 |
| 1, 14171211 | 240 | 0 | 216 | 0 | 0 |
| 2, 14171200 | 960 | 0 | 822 | 0 | 0 |
| 2, 14171201 | 960 | 0 | 808 | 0 | 0 |
| 2, 14171202 | 960 | 0 | 822 | 0 | 0 |
| 2, 14171203 with marks 14 and 56 | 960 | 0 | 56 | 0 | 824 |

The pilot used 14171200. The sparse case also informed the implementation. The four-bit failure records the conservative reader's limits. It gives no lower bound for other decoders. Version three was absent on Level 0 and six elsewhere. At eight bits all 28,580 supplied pages were placed correctly and all 1,380 withheld waves agreed. The native chart, the complete books and the [independent integer routing](kernel.py) checked the predictions. This identifies the triangular contacts under the stated law. It does not establish a physical embedding.

## What this tells us about clocks

A receiver can now calculate the sum of incoming signed turns from the inferred first pages in each successive contact shell. With the ordinary [hand](INTERFACE.md), adding the local version predicts its dial. With the free turn disabled, the signed sum alone predicts the control dial. Both predictions held at every position. The stopped control reversed the queue order as well. Every wave word agreed, yet the two dials differed on every missing page. Thus chronology in these waves survives a stopped hand. Their order alone cannot tell whether the hand advanced.

## Replay

The [receipt](contact_map.json) gives the native atlas and full journal hashes for both drive settings. Use the same [journal convention](INTERFACE.md#replay) for each.

~~~sh
python -m model.candidate_laws.hinge_votes.map_trial
python -m pytest -q model/candidate_laws/hinge_votes/test_contact_map.py
~~~
