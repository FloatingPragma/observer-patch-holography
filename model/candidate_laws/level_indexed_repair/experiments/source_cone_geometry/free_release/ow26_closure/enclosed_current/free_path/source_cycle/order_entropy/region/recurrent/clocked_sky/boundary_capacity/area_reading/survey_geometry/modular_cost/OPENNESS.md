# A return clock reads the exterior count

**2a and 2b · OPH-15 and OW-26.** How much can observer 0 predict about the two books of 33 and 7 without reading either? After a four-grant experiment, let 0 buy another payment. Just the number of receipts it earns separates every previously repeated joint record. The original equal weights now fill the boundary exactly. After **three** such purchases 0 can infer the number of possible exteriors for the pair. It needs **five** to identify their actual books on every trial.

Two purchases suffice for a different prediction. On a change of funding order that keeps **every one of 141 labelled path frequencies fixed**, one clock frequency at 0 predicts the entropy change at 33 and 7 to first order, with coefficient $\ln(6/5)$. Changing only the correlations can raise their entropy at exactly the same work geometry. The unextended books of 0 and 65, even compared jointly, miss this change.

[Read the experiment](openness.py) · [324 native records through five further purchases](openness.json.gz) · [The initial payments](PULSE.md) · [Inference in the other direction](RECEIVERS.md)

[All order changes and the cost of each inquiry](ORDERS.md) give a stronger test, including a comparison using only the original books.

## Which records fill the boundary?

Use the [endpoint trials](PULSE.md#what-33-will-hear) on fresh Level 2 openings, seed 2026, reversed priority, one resident unit per home. One leaf has the only label and receives three grants. The one grant at 0 comes first or last. Use each of the three source leaves, all 54 recurrent openings and both orders equally often. Allow each purchase to clear to 640 before the next one. The laboratory supplies these choices, including which trial goes with which inquiry and when payment has cleared.

Keep the **original** signed books of 33 and 7 as the inside $X$. Keep the original signed books of 0 and 65 outside. To these exterior records append only 0's counts $g_i$ of incoming payments during successive further grants at 0, with no intervening reset. Each $g_i$ is a difference of two readings of its own receipt clock. No additional payment contributes to the original work survey. No new entry at 33 or 7 enters $X$.

* Without the inquiry the four books have 276 possible values. Exactly 48 occur twice. They have one silent leaf, whose unused door is undetermined. The other 228 occur once.
* Adding $g_1$ separates all 48 pairs. The 324 expanded joint records are equiprobable. Retaining any longer prefix through five counts leaves this number unchanged.
* The 159 values of $X$ have the following exterior completion counts $d_x$ on this expanded menu. Each distinct joint record counts once. Neither the opening nor the source name is attached to the record.

| $d_x$ | 1 | 2 | 3 | 4 | 5 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Number of pairs | 76 | 43 | 16 | 17 | 3 | 1 | 3 |

Thus the equality hypothesis of the [finite record bound](https://github.com/FloatingPragma/observer-patch-holography/blob/main/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) holds at the uniform preparation. For any reweighting on this menu with inside distribution $p$, write $S=H(X)$ and $K=\sum_x p_x\ln d_x$. Then
$$
 S+K=\ln324-D_{\rm KL}(p\Vert p^*),\qquad p_x^*=d_x/324.
$$
There is a strict maximum in the inside distribution. Different preparations can realize the same distribution. The inquiry changes the records being counted. Applying the number 324 to the original four books alone would double-count some records.

## Reading the count without receiving either book

Group trials by **just** the original book of 0 and the ordered list of $n$ clock differences. Mark a group ambiguous if two trials in it give different answers to the specified question. In the last column group by the same book and the *sum* of the differences. All columns test the same expanded $d_x$, including the row with no readings supplied to the predictor.

| $n$ | Groups at 0 | Ambiguous $d_x$ | Ambiguous $X$ | Ambiguous $d_x$ using the sum |
|---:|---:|---:|---:|---:|
| 0 | 141 | 19 | 56 | 19 |
| 1 | 231 | 21 | 44 | 21 |
| 2 | 303 | 7 | 14 | 15 |
| 3 | 321 | 0 | 2 | 4 |
| 4 | 321 | 0 | 2 | 19 |
| 5 | 324 | 0 | 0 | 19 |

This gives a finite decoder. Look up the group on the calibrated menu and use the common count from its members. In particular 0 can predict $K$ for an unknown mixture by averaging the logarithm of that reading. Three purchases are necessary for a guaranteed answer with this instrument. Replacing three intervals by their total loses the guarantee.

## A clock event that prices the missing correlation

Start with equal weights. Change only the trials with source 65 that [give 65 no receipts](PULSE.md#what-33-will-hear). In these trials 0 pays 33 then 7, both pay collection, and 65 pays 0 on its first or second issue. Call that ordinal $d$. Write $i,j$ for the collection outlets at 33 and 7 respectively, 0 for the first and 1 for the second in door order. At each opening call 0 first the early order, and 0 last the late order.

Both 33 and 7 receive once and pay their chosen outlets. The label at 7 is always present. At 33 it is absent for early and present for late. This specifies $X$ completely. Across **all** 324 trials, the early pair has two completions for each $i,j$. The late counts, with rows $i$ and columns $j$, are
$$
 \begin{pmatrix}2&4\\3&5\end{pmatrix}.
$$
The replay counts completions before making any exchanges.

At $d=2$ transfer probability $t$ from early to late on the diagonal and reverse the transfer off the diagonal. Leave the rest alone. Take $|t|<1/324$.

**What stays fixed?** Each original path that changes uses exactly one of the two outlets $i,j$. In early order 0 funds the path to 33 and 65 funds the one through 0 to 7. Late reverses the assignments. The transfer matrix has zero row and column sums, so all [141 frequencies](PULSE.md#which-entropy-does-that-reading-predict) retaining the source, numbered paths and labels stay fixed. Conversely, on these four openings, fixing the frequencies of each route from 65 through 0 to a specified outlet forces those same zero sums. This is the entire remaining direction up to scale.

In particular the directed work table stays fixed, as do the six [squared ranges and work volume](VOLUME.md#which-measurements-enter), $5/9$ on spokes, $2/3$ between leaves and volume $1/18$. All four original receipt totals match trial by trial. Every group of original books omitting either 33 or 7 has unchanged distribution. Even knowing everything in the original books of 0 and 65 and one of the two interior observers fails.

**What 0 can detect.** Let $E$ be the event that 0 used its original grant at credit zero and $g_1+g_2=3$. In the affected trials the first inquiry goes to 65 and collects without a return. In the second, 0 pays 33. If $i=0$ this collects. If $i=1$ it returns, so 0 pays 7. This returns exactly if $j=1$, in which case 0 pays 65, receives a third time and pays 33, which collects. Thus $E$ picks out exactly the early order at $(1,1)$ among the eight changed trials. Its probability is $1/18-t$. A single inquiry leaves the distribution observed at 0 unchanged.

**The prediction.** The early counts cancel in the change of $K$. The late counts give
$$
 \Delta K=t\ln\frac{2\cdot5}{4\cdot3}
         =\ln(6/5)\,\Delta\Pr(E),\qquad
 \Delta S+\ln(6/5)\,\Delta\Pr(E)=-D_{\rm KL}(p\Vert p^*).
$$
Consequently the entropy slope is $\ln(6/5)$ nats per unit $t$. Even the finite comparison with $t=1/6480$ strictly increases $S$. Use 20 copies of each start and move one copy per affected opening. The event count falls from 360 to 359. The product of $m^m$ over inside counts $m$ decreases, checked with integers. The replay verifies all three rotations of the source and receivers.

This settles the count and its response on the stated menu. The reference weights and the permitted comparisons are experimental choices. The clock event is a prediction for this direction. An area obtained only from the original work table would be constant. For these records to describe a physical ball at fixed proper volume, a separately calibrated area must have derivative $-\ln(6/5)/\eta$ for positive entropy per area $\eta$, or the stationarity error must account for the difference. Whether these preparations preserve proper volume and which records describe such a ball remain open.

Run `python3 -IBS openness.py` to verify the recorded books and all comparisons. Use `python3 -IB openness.py --acquire` in the reference environment to repeat the 324 native trials.
