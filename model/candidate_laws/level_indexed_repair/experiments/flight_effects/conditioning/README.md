# OPH-03 · What observer 8 retains after selecting an earlier reading

Observer 8 can keep the runs in which it received a particular clock report and later ask a second question of that same notebook. Across all 75 enrolled histories, this selection gives exact conditioning on the two recorded marks. Two preparations with the same early mark subsequently give different answers. [Observer records](../records.json.gz) · [Record-only check](check.py)

## Two marks from the same notebook

On the settled Level 0 preparation, the laboratory supplies the order and grouping of four grants, enrolls clock 13 as the reporter, then releases one more unit at 21. Observer 8 reads the latest delivered mark from 13 on its own 93rd receipt. This early mark \(X\) arrives from 25 on 51 histories and from 5 on 24. In 73 histories it arrives at entry 188. In the other two it arrives at entry 187, and entry 188 records a debit at the same credit. Observer 8 can retrieve that mark in every notebook. On all 75 trials its 96th receipt, entry 194, carries the later mark \(Y\) from 25 on door 2, ticket 28. [Preparation, route and bilateral ticket check](../README.md#one-common-flight)

| Mark \(X\) at credit 93 | Later \(Y=93\) | Later \(Y=94\) | Later \(Y=95\) |
|---:|---:|---:|---:|
| 90 | 8 | 8 | 10 |
| 92 | 6 | 24 | 6 |
| 93 | 10 | 0 | 3 |

The entries count enrolled grant schedules. They specify the eight observed pairs and impose no distribution on the schedules.

## The finite implication

Let \(w_h\) be any nonnegative normalized enrollment weights. Choose any set \(E\) of early marks and, once both marks arrive, any question \(D\) about their pair. Observer 8 keeps precisely the histories with \(X_h\in E\). The weight of a later yes on this branch before normalization is

\[
\sum_{h:X_h\in E} w_h\,\mathbf 1_D(X_h,Y_h).
\]

This is the weight of the intersection for **every** choice of the weights. If the branch has positive weight, division by that weight gives the conditional probability. A zero-weight branch contributes zero to every joint probability. In the diagonal algebra of the eight pairs, let \(p\) be their weights and \(P_E\) the indicator of the early outcome. This unnormalized update is \(P_E\,\mathrm{diag}(p)\,P_E\). Every distribution already certain of \(E\) is preserved, including mixtures of distinct later readings. The verifier takes all eight early predicates and all 256 predicates on the final pairs. These are passive comparisons of stored records. The later predicate becomes available at the second receipt.

## A control for a fixed reset

In the four matched histories below, 25 makes both payments through door 2. Its ticket 27 arrives at 8’s entry 188 and ticket 28 at entry 194. Enroll both histories of each preparation equally.

| Preparation | Two pairs \((X,Y)\) | Later reading after keeping \(X=93\) |
|---|---|---:|
| A, menus 0 and 31 | (93,95), (92,93) | 95 |
| B, menus 1 and 30 | (93,93), (92,95) | 93 |

Both preparations have identical separate distributions for each mark. A reset that replaces the selected histories with one fixed distribution determined solely by the early mark predicts the same later distribution for A and B. The retained pairs distinguish them. A device that resets an internal register while the surrounding preparation still controls a later message remains compatible with these data.

This closes the passive conditioning step on observer 8’s **commuting journal readings**. The apparatus supplies the grants and clock placement. Proving the general OPH-03 instrument would also require an active sharp measurement to preserve coherent states inside its degenerate outcome space. These notebook comparisons test no such state. [General instrument theorem](../../../../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L430)

Run `python3 -I -S -B check.py` here. It verifies the decompressed archive against SHA-256 `82dc8f5652a98deb4c30e5944504030641749fd422477c60a52104d55600417c`.
