# Which receiver gets the return after five 72° turns? · OW-07

**Two guides make exactly the same five proper turns about pole 0. On the narrow guide the release returns to the other observer at the launch triangle. On the wider guide it returns to the sender.** This holds on four complete spheres and in both directions. A completed circuit reveals the parity of the five-valent corners it encloses.

This comparison follows the [single-guide 720° return](../README.md) and the [earlier test about a second axis](../../../../../../experiments/particle_identification/matter/spin/README.md). [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=same-axis-return)

## The readings (1, 2a and 2b)

There are two local registers per triangle. On a fresh mounted guide, put one resident in each working register on the circuit. Give the sender one extra grant. Each station issues toward the next triangle when it receives the release. Follow the matched payer and recipient tickets until the first receipt back at the launch triangle. Name which of its two observers recorded that credit. The reader verifies every intervening shared edge and the direction at both ends. It repeats the measurement from both starting registers. The clocks here establish event order.

| Complete level | Narrow guide, one five-valent corner inside | Wider guide, six inside |
|---|---|---|
| 0 | 5 contacts, other observer | 10 contacts, sender |
| 1 | 5 contacts, other observer | 20 contacts, sender |
| 2 | 5 contacts, other observer | 40 contacts, sender |
| 3 | 5 contacts, other observer | 80 contacts, sender |

The orientation comes from the supplied oriented icosahedron. Calibrate the 72° operation by where it sends every triangle on the narrow guide. Apply that same permutation of the refined sphere to the wider guide. It sends each triangle to the one reached after 2, 4, 8 or 16 paid contacts respectively, in the measured sense. The matched wide-guide traversal uses the archived forward sense on Levels 0 and 3 and the reverse sense on Levels 1 and 2. The narrow and wide guides have different launch triangles. The five successive arcs of each guide are actual rotated copies. Reversing the route or exchanging the two starting registers preserves the same/other verdict. A vacant first destination keeps the launch there. Switching off the grant leaves every notebook empty.

**Can the same two observers see the change?** Start at register 0 of triangle 0. On Level 0 move the guide across one neighbouring original corner. The extra enclosed corner changes the circuit from five to eight contacts. Observer 1 gets the original return and observer 0 the deformed return. On Levels 1–3 move this section across one ordinary six-valent corner. The circuit length changes from five to nine, and observer 1 gets both returns. This local deformation tests the enclosure prediction separately from the proper-turn calibration.

## Why the enclosure determines the reading

Let a simple closed guide on the triangle adjacency graph delimit a disk of corner cells. Each enclosed vertex of the triangulation supplies its dual face. If the disk encloses a set of corners $S$, its boundary length is

$$
L=\sum_{v\in S}\deg(v)-2E_{\rm int},
$$

where $E_{\rm int}$ counts edges joining two enclosed corners. Each internal edge contributes twice to the sum and each crossed edge once. Original corners have degree five and every other corner has degree six. Hence $L$ is odd exactly when the number of original corners inside is odd. Choosing the complementary disk gives the same parity because the sphere has twelve such corners. Every ordinary payment crosses to the other register. The [paid-walk length theorem](../../../../../../experiments/particle_identification/energy/flight/path_phase/LaneParity.lean) identifies the receiving lane from the number of payments. After a completed circuit the receiving register therefore differs from the sending register exactly in the odd case. A [finite incidence proof](ReturnParity.lean) derives the parity identity for arbitrary edge endpoints and any selected set of corners. This implication applies to every simple guide of this kind whose transfers complete. The archive tests its endpoints on Levels 0–3, with 48 completed circuits, 48 stopped releases and 48 dark trials.

This is a topological reading that the observers can test by moving one section of their guide. For two completed arms with a common start and end triangle, their relative receiving lane is fixed by the parity of the closed walk formed by the two paths. If that walk bounds a simple region, the enclosed-corner rule lets the experimenter match or measure this spatial contribution before attempting a phase comparison. The [finite path-transport theorem](../../../../../../../../../Lean/Screen/HolonomyInterference.lean) expresses an independently specified character’s relative phase as its value on the closed loop. An interferometer would still have to establish that the character controls an output probability. OW-07 asks for a relative phase against a coherent reference. A phase-sensitive experiment would have to resolve that phase while accounting for the measured routing effect and any retained record of which arm was taken. OW-07 remains Conditional.

[Plan](PLAN.md) · [Paired tickets](books.json.gz) · [Independent reader](read.py) · [Native acquisition](acquire.py). Run the reader with Python's isolated and no-site flags. Run the acquisition in the reference-law environment to reproduce the archived books.
