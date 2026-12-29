# One free flight carries a source bit and bounds the same triangle

On bounded Level 202 opening 1503, observer 47 released 64 unsteered units, one after each previous unit cleared. Its 43rd grant already supplied the [tight perimeter witness on placement 11](../ranging/source_pair/README.md). Following that very unit in the native journals establishes which source comparison can be made within the geometric measurement. Each participant uses its existing local clock. Observer 47 supplies the usual single-unit grants. [Sixteen preparations, including the matched tickets](readings.json)

On every placement, the 43rd grant returned at least three times precisely when the first source grant had gone to 3 instead of 0. This is one source switch. The signed source also depends on the other three grants. Inspect all the enrolled words at the three triangle vertices 13, 47 and 51, their initial local counters and door positions, and the ordered appearances of their dated issue and receipt tickets. **Moving the other grant between 2 and 9 leaves that entire view identical on all eight matched pairs**, while the signed source reverses. Every statistic of this one-grant vertex view therefore has exactly the same mean in the eight even and eight odd preparations. The earlier three-grant reader at 47 still recovers both regional source totals using grants 7, 14 and 43. [Earlier source decoder](../../README.md)

## A single additional observer can distinguish two of the pairs

On placements 5, 7, 9 and 11, observer 47 receives the unit back twice in succession after it visits all three vertices on each excursion. The common window opens at its credit 1921 and ends at 1923. The unit makes 254 paid transfers within that window. Both excursions count one passage on each side. The grant's first contact with 9 inside this window is the same incoming ticket, issued by 2 at door 0 with ordinal 661. On 9's own receipt clock it arrives at 1966. Its next local entry spends the unit.

| Paired placements | Even source | Odd source | What all three triangle vertices see |
|---|---|---|---|
| 5 and 7 | 9 pays 2 | 9 pays 18 | Identical on 5 and 7 |
| 9 and 11 | 9 pays 2 | 9 pays 18 | Identical on 9 and 11 |

The other six pairs lack this double circuit on grant 43. The side traversal counts and the source distinction on these four cases come from the same flight. Joining 9’s ticket to that flight identifies the comparison. This result assigns no physical area to a door choice.

The choice of relay was found on 1503. Applying the unchanged enrollment to all 64 placements on openings 1499–1502 yields two qualifying cases. On 1502/8 (odd) and 1502/9 (even), the **full three-vertex record and both tickets at the relay are identical**. The grant comes from 2 at door 0, ordinal 660, and 9 pays 18 at door 0, ordinal 655. The other 62 placements lack the qualifying window. A dictionary for these records cannot distinguish both source signs there. [Control openings and tickets](controls.json)

## What a physical face ruler would have to resolve

Let the three vertices describe a stationary triangle during the enrolled double return. Suppose the full route length is bounded by c times elapsed time on 47’s clock, and each enrolled credit bin on that clock lasts at most T. This needs a clock-rate comparison along the route when rates differ. The window can occupy three bins including its endpoints. The six traversals give 2P ≤ 3cT, where P is the perimeter. A Euclidean face of that perimeter has area at most √3(cT)²/16. The [entropy prediction](../README.md#how-large-could-the-triangle-be-on-the-same-free-flights) additionally identifies the whole proper face and imposes fixed-proper-volume stationarity. It requires the sum of the eight odd-minus-even differences in η times area to be 4 ln 3.

A ruler depending on the vertex view alone gives zero on all eight pairs. If it can also use the first relay turn on the double circuit, six differences remain zero. Each of the two other odd areas is bounded by the measured perimeter on its own history, and each even area is nonnegative. Hence this particular augmented ruler would require **K = η(cT)² ≥ 32 ln(3)/√3 ≈ 20.30**. More generally, regardless of the ruler, at least one of the remaining six pairs must have normalized difference at least **[4 ln(3) − K√3/8]/6**. At the previously illustrated K = 8√3 ln(3) this is ln(3)/6. [Finite implication](CommonWindow.lean)

This comparison removes the need to identify a timing response across different apparatus. Interpreting the bound as a claim about gravity still needs the proper face, speed and clock calibration, stationarity during the double return, a match of physical volumes and the count-entropy premise. The signed reading at 9 holds on the four registered 1503 histories.

Run `python3 -ISB read.py` and `python3 -ISB read.py --controls` against the original native free-flight books. Check `CommonWindow.lean` in the repository’s Lean toolchain.
