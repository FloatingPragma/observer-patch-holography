# Can the two payees price three gaps in F's clock?

**2a and 2b · An independent test of a timing prescription.** Suppose P and D each give equal times to repeated local words. Suppose further that each directed trip to F takes a fixed time and F assigns a positive duration to each operation code, with a separate price allowed for every code. On both placements these assumptions together force **all three F issue durations to be zero**. They cannot jointly describe the records.

The [checker](intervals.py) uses only release **00f** at each placement in the [one-unit archive](odd.json.gz). All three branch stations P, H and D start at 321, S, X, F and Y at one. There is one extra unit at F after the group containing its 16th P receipt. These are retrospective comparisons. The [independent replay](read.py) checks every recorded payment.

## Which gaps need measuring?

On the second placement F = 1727667, P = 1728332 and D = 1727676. F receives D then P at codes 4 and 5. It pays D, Y and P at codes 0, 1 and 2. In groups 26 and 28 the observed sequences starting at D's payment into F are **45012** and **4520**. In both cases the corresponding issue through receipt at P reads 0123, and at D it reads 234.

Write $g_0,g_1$ for the intervals 0→1 and 1→2 on the first response and $g_2$ for 2→0 on the second. Assume comparable units across the three observers, an unchanged 4→5 duration and an unchanged difference of the two round-trip delivery times. Let $T_P,T_D$ be the issuing observers' durations through receipt of their respective answers. Then

$$
(T_P-T_D)_{26}-(T_P-T_D)_{28}=g_0+g_1+g_2=G.
$$

Indeed P is answered $g_0+g_1$ after D on the first response and $g_2$ before D on the second. The common intake interval and the difference of delivery times cancel. Thus even identical local words need not have identical durations. The comparison below avoids both these responses.

## Five other intervals

Take the kth payment **to F** from the specified sender. Read its word at the sender through just before the next such issue. Read F from the matching kth receipt through just before the next receipt from that sender. The order in each cell is the order of the listed k values. Match by each link's payment ordinal, with no shared origin.

| F | Sender | k | Repeated sender word | F's words |
|---|---|---|---|---|
| 663005 | P | 13, 10, 11 | 01245 | 45201, 4520, 4512 |
| 663005 | D | 36, 38 | 12450 | 51204, 5014 |
| 1727667 | P | 14, 11, 12 | 01235 | 52014, 5204, 5124 |
| 1727667 | D | 54, 51 | 23401 | 45012, 4501 |

At each placement call the five F durations $A,B,C,D',E$ in order. At the first placement define the three standard gaps by the same outgoing code labels locally. A fixed cost per operation, charged to the interval after that code, gives

$$
A-B=g_1,\qquad A-C=g_0,\qquad D'-E=g_2.
$$

Each pair differs in its counts by exactly one issue. For example 52014 and 5204 differ by the single 1. Charging on arrival at a code gives the same span totals because the two endpoint codes coincide. The examples below price all issue codes alike, so this convention also leaves the three consecutive issue gaps unchanged. With fixed delivery the F durations equal the corresponding sender spans. If identical sender words have identical durations then every right side vanishes. Neither equal spacing nor a price shared across observers was assumed.

## How much variation is necessary?

A competing reading may have context-dependent times. For each F span subtract the sum of the relevant $g_i$ over its **issue codes**. Call what remains the residual. This includes receipts, boundary intervals and departures from the proposed issue prices. Suppose the following bounds apply to the three pairs above in the chosen common unit.

* $\epsilon$ bounds the difference of durations at the sender for each repeated word.
* $\eta$ bounds the difference between the two residuals at F in each pair.
* $b$ bounds the range of one-way delays within each incoming link, including any recording wait.

Then

$$
G \le 3(\epsilon+\eta)+5b .
$$

For a span beginning at k the receiver duration equals sender duration plus $\delta_{k+1}-\delta_k$, where $\delta$ is delay. In $2A-B-C$ the shorter spans B and C are consecutive on P's link. Their two delay changes telescope. The doubled A term costs at most $2b$ and the combined short spans at most $b$. The two D spans cost at most $2b$ more. Subtracting the residuals and adding the three comparisons proves the bound. The checker tests all endpoint assignments for these delay terms.

For example if the four-group span is set to 144 and a proposed $G$ is 24 or 36, unchanged delivery requires $\epsilon+\eta$ at least **8 or 12** respectively. With exact word and residual transfer the required delay ranges are at least **4.8 or 7.2**. These are necessary bounds on those proposals. No independent physical duration is inferred from the job bills. A future clock can be tested by measuring the five spans and delays independently and predicting the order-reversal comparison.

The [two explicit assignments](https://github.com/FloatingPragma/observer-patch-holography/blob/6af6b18f9ad6ca3cf16cc472eb948f8cfe1d0dcd/model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/durations/README.md) have fixed transit, with each F issue and receipt priced at 8 and 8 or at 12 and 4. They attain the sender bound exactly on these five spans. Each difference of the repeated sender words must be **8 in the first assignment and 12 in the second**. One independent comparison could distinguish the two. For a periodic clock with a single position per F code, the three forward gaps together cover at least one period T even with unrecorded turns. In that case the same bound gives a necessary condition $3(\epsilon+\eta)+5b\ge T$.

Run `python3 -IBS intervals.py` to check the words and the two numerical bounds.
