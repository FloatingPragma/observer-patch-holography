# Two recorded answers after six shared signs

[Hinge](README.md) · [OPH-05](SCORECARD.md) · [Reader](bell.py) · [Tests](test_bell.py) · [All T trials](records/t_questions.json)

**Cells 0 and 1 record a CHSH score of 2.51171875 on four of the nine pairs of terminal questions.** The [signed memory](memory.py) predicts 2.52. The bound for a single setting-independent table of local answers is 2. This distinction holds in every preparation branch. The actual questions are scheduled and written jointly, so a communicating classical account survives.

## 2a · Which records enter

Use the 20-cell signed reference, openings 321 and 881. In the T experiment each cell counts the same eight additional paired posts after a fresh memory reset. Their first six replies $a,b,c,d,e,f$ answer, in order, $Z_0,Y_1,X_0Z_1,X_1,Y_1,X_0Z_1$. The contact uses the two facing axes of link 0–1. The other cells are idle for these questions. Posts seven and eight ask one question per end in either order. Posts measure local record order only.

Either cell can orient its next answer from the six already shared signs. In X, Y, Z order multiply replies by

$$
U=(bcd,\,abcd,\,a),\qquad V=(bcdef,\,e,\,bcdf).
$$

Each triple has product +1. These local conventions require no future question or reply. All 64 prefixes have probability 1/64 under the supplied rule. Running the integer updates gives the same entire oriented table on each prefix. In units of 1/25 the single means are $(0,-12,9)$ and $(0,15,0)$, and the product means in row and column order X, Y, Z are

$$
\begin{pmatrix}0&0&20\\-12&-20&0\\-16&15&0\end{pmatrix}.
$$

For each pair, the two means and product mean fix all four joint probabilities. [Tests](test_bell.py) check every branch, both orders of conditioning, both unread local channels and all nine pairs. Summing either end's answers gives the other marginal. The signed rule represents a sharp terminal check by the two projections $(I\pm A)/2$ on that slot. Their squares sum to identity and they commute with operations on the opposite slot. This verifies the finite channel conditions in [slot_locality_receipts](../../../Lean/EventAlgebra/SlotLocalitySurface.lean#L143) on the supplied two-slot representation. The shared computer that issues these comparisons can see both answers.

## 2b · What both cells can compare

Each of the four pairs below has 384 trials per order per opening. No prefix is discarded. Entries in the middle columns are sums of the oriented products.

| Pair | Predicted mean | 0 first, 768 trials | 1 first, 768 trials | Both orders, 1,536 trials |
|---|---:|---:|---:|---:|
| YX | −12/25 | −356 | −380 | −736 |
| YY | −20/25 | −636 | −614 | −1,250 |
| ZX | −16/25 | −482 | −474 | −956 |
| ZY | +15/25 | +464 | +452 | +916 |

Use $-C_{YX}-C_{YY}-C_{ZX}+C_{ZY}$. The opening scores are 2.43229 and 2.59115. The two orders give 2.5234375 and 2.50000. Ignoring the earlier signs gives 0.00390625. The issued alternative probability table gives −1.08854 using the same reader. These are retrospective comparisons of two seeded records. No independent random-setting significance is assigned.

For any simultaneous local answer list the score is $-Y_0(X_1+Y_1)-Z_0(X_1-Y_1)$, of magnitude two. A common mixture of those lists stays within the [diagonal bound](../../../Lean/EventAlgebra/TsirelsonSaturation.lean#L719). Local changes of sign known before the questions preserve that bound. The prediction exceeds it by 13/25. It remains below the [quantum bound](../../../extra/machine_checked_finite_event_algebras.tex#L1027-L1086).

**A control that fits exactly.** Suppose a shared branch chosen before either setting permits a message on fraction $q$ of trials. Then $63/25\le 2(1-q)+4q$, so $q\ge13/50$. Equality suffices. On that fraction, share a fair sign and send one bit identifying the first setting. Use the sign for the first reply and choose the second to give a negative product except at ZY. On the other trials use deterministic local lists that fail at exactly one pair. Give each such list the unconditional target probability of the two replies at its losing pair. These weights total 37/50. The [test](test_bell.py) checks all sixteen resulting probabilities. The scheduled posts already convey the first setting and reply.

**Remaining test.** Let each end choose privately after post six. Both local answers must be fixed before either end can receive the other setting. Keep every trial and compare the same four products. This requires a physical separation of the two local memories and a justification of setting independence. The present comparison does not derive the signed instrument from the packet repair.

## Reproduce

Run `python -m model.candidate_laws.hinge.bell` from the repository root. The [compact record](records/t_questions.json) holds all nine settings in both orders, both openings and both meters. Each hex byte contains one trial, first post in the high bit, +1 encoded by 1. The last two bits follow the stated order. The extractor in [bell.py](bell.py) checks the decompressed archive SHA-256, both authors, the question port and sign of each T post. The compact record omits unrelated postings. The full signed archive is separate.
