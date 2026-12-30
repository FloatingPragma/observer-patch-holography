# Can a single chamber supply the doublet?

**One final answer cannot. Two answers together suffice under a supplied choice of drives.** The same chamber can implement *every* permutation of its 24 answers. So its ability to reproduce a chosen table of turns gives little evidence for a physical symmetry. The test that matters is which operations preserve the response without the controller selecting that table.

This is level-indexed repair v0.1. The final law remains open. The [plan](CHAMBER_PLAN.md) covers the two commands and the three long checks. The doublet calculation below followed those checks.

[Native acquisition](chamber_acquire.py) · [Books](chamber.json.gz) · [Independent replay](chamber_read.py) · [Two answers](two_rows.py)

## 2a · What the two panels measure

Use the [six workers](../turns/README.md) with one resident each. A single extra grant travels until it leaves the ring. Collect it outside. At workers 0, 1 and 3 ask whether the last payment went outside. X buys further single grants at worker 0 until all three say yes. Y buys them at worker 2. Each command buys at least one grant. The controller reads the three reports after each settlement. It supplies both the grants and the stopping decision.

| Mount | Workers in order | Catchers in order |
| --- | --- | --- |
| Complete Level 1 | 0, 7, 2, 13, 14, 9 | 17, 4, 41, 48, 11, 24 |
| Level 202 patch | 32670721, 33358336, 33363969, 33360896, 32674305, 32676864 | 32670726, 33358343, 33363974, 33360903, 32674310, 32676871 |

Only at the end do the six catchers read two surveys. Each counts local pilot receipts before the worker payment in each survey. One panel uses catchers 0, 2 and 4, the other 1, 3 and 5. Both ignore the entire prefix before the first pilot receipt. The six counts per panel distinguish the same 24 openings on each mount. The pilot counts are local marks. No duration in proper time follows.

## 2b · Predictions and range of agreement

Each panel recovers the predicted X and Y tables. In execution order XY has cycles of lengths 2, 3 and 19. Its 57th power should therefore swap just 8 and 13, and its 114th should fix every answer. Reversing the commands in the first test should swap just 16 and 19. All three checks agree on every opening without any intervening survey.

There are 144 preparations per mount and 917,496 recorded entries on each. Collar 5 with reversed work order agrees with collar 4 at Level 202. The [archive](chamber.json.gz) has SHA-256 `c8a35fe4632a014b610107856771428833a488a9ae76e9aa85ddca48d6a9af41`. The panels share the preparation. Agreement is exact for complete books and gives no error rate for a damaged detector or for openings outside the panel.

## 1 · Why the table composes

The [replay](chamber_read.py) checks every issue and receipt. After collection, each worker has its resident and only the cyclic position of its next issue affects a future single grant. With one surplus there is no choice between competing payers. The command consults only last exits, known at the three queried workers at every stop. Each answer has a distinct vector of six issue counts modulo three. On all starts, X and Y leave exactly the vector of the predicted answer. Both surveys restore it. This verifies reuse under continued grants and collection, with enough room in the books. Issue residues enter this audit alone.

Conjugate the observed exchange of 8 and 13 by the two permutations. Following their action on unordered pairs reaches all 276 pairs. Inverses are positive powers since X has order 3 and Y order 60. Thus all transpositions are available and they generate the full symmetric group. This argument uses feedback. The [fixed-grant bound](FIXED.md) concerns commands paid independently of the reports.

## 2b · Why one answer loses the odd doublet

Consider any action of the [120 lifted turns](../turns/HARMONICS.md) on a set of answers. Ask for a vector determined by one answer which transforms exactly as the two-component odd mode under every turn. That doublet is unitary with determinant one. It is faithful because the induced action on the three traceless Hermitian matrices is faithful on the sixty rotations and the central sign acts by minus the identity.

A determinant-one unitary two by two matrix fixing a nonzero vector has both eigenvalues one and is the identity. Thus an answer giving a nonzero vector has trivial stabilizer. Its orbit must contain 120 answers. This rules out *every* assignment to a single chamber with 24 answers. The argument concerns vectors with their phases. A ray, a history or a reader with an extra reference need not obey that bound. The [24-coordinate timing bound](TIMING.md) counts coordinates in a permutation, a different resource.

### Two answers and a control

For a construction, label the 24 answers in table order by the nonzero pairs modulo five in lexicographic order. Use the [earlier matrices](../turns/cover.py) A and negative B as right actions on row vectors. Apply the same programme to two preparations starting at $(1,0)$ and $(0,1)$. Their ordered answers give both rows of the matrix. Exactly 120 ordered pairs have determinant one. The action is free and transitive on them, so an arbitrary reference doublet can be transported consistently. The [checker](two_rows.py) constructs programmes of 6,246 and 9,111 commands from the measured permutations. These are compositions calculated on the table. The long native trials above go up to 228 commands.

Could two stops per turn already implement this pair under a different labelling? Use the [earlier enumeration](../turns/choose.py). A stop here repeats any fixed block of single grants until the same three workers report exits at a block end. All fixed blocks give 320 translations on the recurrent settings. First returns give 189 permutations, and two successive returns give 34,826 distinct permutations including the shorter cases. Of these, 24 have the cycle lengths of A and 264 those of negative B. The fifth power of the latter must commute with A since it supplies the central sign. None of the candidate pairs passes this necessary test, which survives relabelling. This bound applies to these two target turns with this stop rule.

### What comes from comparing the rows

Use the [earlier Level 2 detector graph](../turns/THREE.md) as a separate calibration. Starting from its empty programme, propagate the two row labels along both measured edges from each vertex. Every path to the same vertex gives the same ordered pair. This identifies the 120 vertices. It supplies a correspondence between experiments.

Apply the earlier [odd filter](../turns/coincidence.py) to the indicator of each individual row answer over those vertices. All 48 results vanish, so every sum of two separate readings vanishes too. Now ask whether the two preparations gave the same pilot count at a particular catcher. In panel order the six filtered comparisons distinguish the following numbers of vertices.

| Panel | First survey | Second survey |
| --- | --- | --- |
| Even | 67, 25, 67 | 71, 67, 82 |
| Odd | 9, 104, 67 | 21, 69, 65 |

On each panel the second and third comparisons of the first survey together distinguish all 120 after filtering. The two raw answers are bits and can distinguish at most four. The filter uses the whole calibrated graph. These numbers describe a calculation across preparations.

**Control.** Apply X alone to both rows. Only 18 of the 120 pairs still have determinant one. For Y only 31 do. No relabelling can make a 120-element subset of distinct ordered pairs invariant under both commands, since their joint action reaches all $24\cdot23=552$ such pairs. The apparatus can select the frame and can break it. A physical identification still needs an independently prepared excitation whose comparisons select and preserve that same response. Neither an electric charge nor a rest energy follows from this construction.
