# How many unmarked arrivals can carry the turns of the cell?

**At least eight arrivals for the eight answers and at least 24 for the 120 frames**, if relative arrival times alone carry the answers through reusable passive guides. No fixed finite number implements the two [colour comparisons](COLOUR.md) and their inverses faithfully over unrestricted repetitions. A guide that transmits a single bit can be much smaller. [Two payments suffice](INLET.md).

This calculation concerns level-indexed repair v0.1. The final law remains open. The [stopped chamber](../turns/RELEASE.md) and [three chambers](../turns/THREE.md) use controllers. They supply the permutations to test. No passive guide executing those controllers is presumed.

## 1 · What is allowed

Each answer has one vector of $k$ arrival times, up to a common shift. An entry names a fixed incoming contact and occurrence number there. Each command has its own fixed guide with one resident per worker, fixed initial hands, empty masks and no further inputs. A payment enters by an ordinary contact, at most once per contact per visit. There are no earlier payments in the guide. After finite service all $k$ payments leave through fixed output slots, also named by contact and occurrence. There is no other exit. The output times must encode the new answer by the same rule, up to a common shift and fixed port offsets. A fresh copy of the guide must work again on every answer.

Use service halves to analyse the law. Each contact receives in a fixed lane. No observer has to read a service index. The test allows feedback paths inside a guide. It excludes any retained setting between commands, a choice of input port that carries information, and any extra travelling reference omitted from the $k$ inputs.

### What changes when two payments overtake each other?

A worker starts with one resident and has three incoming contacts. It can forward all incoming payments on the next visit, since it receives at most three and its three successive issues use distinct contacts. This argument repeats at each visit. The list of contacts to which a worker pays is fixed by its hand and the number of receipts.

Each contact is used equally often in any two completed runs of the guide. Indeed, shift one input list earlier by enough whole lane periods to precede the other in every slot. Then every cumulative issue count dominates the other at every cut by the [prefix argument](BOUND.md). Shift the other list earlier instead to get the opposite inequality on final counts. Idle prefixes have no effect.

Compare two runs. Give each contact occurrence the cost $(t-t')^2$ for the two times it occurs. At a worker, match incoming occurrences by contact and ordinal. Outgoing occurrences instead match the **sorted** incoming times in the two runs, with one service half added to both. Sorting cannot increase the sum of costs. If two occurrences change strict order, undoing that inversion saves twice the product of their two positive separations. Ties cost nothing. Summing over workers cancels every internal contact, even along loops. Thus

$$\sum_j (y_j-y'_j)^2\ \le\ \sum_j (x_j-x'_j)^2$$

for input vectors $x,x'$ and output vectors $y,y'$. A strict inversion anywhere makes the inequality strict.

Subtract any real constant from all the differences on both sides. The same sorting argument applies algebraically, with no change to the service. In particular subtract the mean input difference. Removing the mean output difference minimizes the left side. So the distance between mean-centred answers cannot increase. A strict inversion still strictly decreases that distance.

### Why reversibility forces fixed routes

On a finite set a permutation eventually returns every pair of answers to its original distance. On an arbitrary set, a passive inverse on the same code also forces equality. Either way, no two input occurrences at any worker can change strict order between any two answers.

Resolve ties once for the whole family. Each occurrence has a vector of times across answers. At a worker these vectors are pairwise ordered component by component, since a disagreement would be a strict inversion. Use that order, breaking identical vectors arbitrarily. This pairs every arrival with a fixed outgoing occurrence for **all** answers. This pairing is only for the proof. Ties give the same issue times whichever pairing is chosen. Following the pairings gives paths from inputs to outputs. An internal cycle of paired occurrences is impossible since time increases by one at every worker.

Write $v_i$ for the mean-centred vector for answer $i$. For a command $g$ we have proved

$$v_{gi}=P_g v_i + b_g,$$

where $P_g$ permutes the slots and $b_g$ is fixed, accounting for path lengths and port offsets. This is a restriction on timing codes. A detector can retain additional information such as the first payer when the binary report is erased.

## 2a and 2b · Applying the restriction to what both panels read

For a finite family subtract the average of $v_i$ over answers. This cancels $b_g$ since $g$ permutes the answers. Each slot is now a real function on the answer set. Precomposing these functions with either command just permutes them. Their distinct values as functions therefore form a permutation representation of the answer group on at most $k$ points. It is faithful because the functions together distinguish all answers.

The [exact check](timing.py) reads each detector panel separately. It composes the two measured permutations to closure and counts the orders of the elements.

| Preparations | Actions | Element order followed by count | Smallest required orbit |
| --- | ---: | --- | ---: |
| Eight on Level 1 | 24 | 1 × 1, 2 × 1, 3 × 8, 4 × 6, 6 × 8 | 8 |
| 120 on Level 2 | 120 | 1 × 1, 2 × 1, 3 × 20, 4 × 30, 5 × 24, 6 × 20, 10 × 24 | 24 |

Each group has just one involution. Some slot function must move under it. The stabilizer of that function has odd order since an even group contains an involution. For 24 actions its order is at most 3. For 120 it is at most 5. The only larger odd divisor is 15. A group of order 15 is cyclic since its Sylow subgroups of orders 3 and 5 are both normal, and the table excludes an element of order 15. Orbit size is group size divided by stabilizer size. This gives the two bounds.

Both bounds are tight for abstract slot permutations. The eight answers can mark one slot out of eight. For 120 use the action on the 24 cosets of a subgroup of order five, which the check verifies is faithful. Apply each group element to a list of 24 distinct delays. This gives 120 different lists even after centring. Whether the sphere routes these permutations with the required port offsets is a further question.

## Why adding more slots cannot recover the continuous colour action

Suppose fixed passive guides realize both pure colour words and their inverses on a timing code. Allow arbitrarily large delays. Even without a finite list of answers the fixed-route argument applies. Raising each command to the power $k!$ kills its slot permutation. The two resulting translations commute.

On the paper's code **no common positive power** of the two words commutes. Otherwise powers of those powers would commute as well. They are dense in the same two circles by the irrational angle in the [colour calculation](COLOUR.md). The circles would commute by continuity, contradicting their eight independent Lie directions. Thus the guides cannot reproduce that action on a family distinguishing the two orders for every such power, for example the entire triplet with a calibrated bypass.

This rules out one mechanism for carrying the pulse response. It leaves open a finite list of comparisons, responses at finite resolution, stored matter, changing paths selected by the input, additional signals and codes with multiple internal realizations per answer. It assigns no charge, spin, proper duration or mass to the transmitted bit.
