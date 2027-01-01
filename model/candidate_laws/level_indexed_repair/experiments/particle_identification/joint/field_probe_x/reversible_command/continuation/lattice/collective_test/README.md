# A four-turn signal from two neighbouring loops

**2a and 2b · Level-indexed repair v0.1.** D sees a squared circulation response that repeats every four turns. An undamped oscillation predicts the measured correlations. So does a classical cycle of payments. A positive Euclidean transfer fails at two turns. The response on D's two loops can be predicted exactly from whether **one neighbour paid D**.

[Comparison fixed after inspecting examples](PLAN.md) · [Payment books](../same_clock/peer/two_returns/orbit/source/books.json.gz) · [Reader](check.py) · [Earlier test of P's intake size](../same_clock/peer/two_returns/orbit/source/area/intake/README.md)

## What the observers compare

Use 16 openings at each of the [two bounded Level 202 placements](../same_clock/peer/two_returns/orbit/source/README.md). Compare the free preparation with two, four or eight extra units at F after F's 22nd P receipt. Use turns 40–79, before the next grant. Each turn ends after a triple of issues and its intake, identified retrospectively by the start of the next triple.

At the first placement D is 663006 and P is 662994. The two oriented loops are

* 662994 → 663005 → 663006 → 663003 → 662996 → 662999 → 662994,
* 663006 → 663003 → 662986 → 662991 → 662988 → 663001 → 663006.

Use the corresponding loops on D 1727676 and P 1728332. The first passes through P, F, D and H. The other shares its first edge with the first loop at D.

Starting at the end of D's turn q, include D's earlier entries. For each receipt include the matching issue by its sender and that sender's earlier entries. Repeat until all included receipts have their issues. Both ends count each contact in order. On each loop sum the issues in its direction and subtract those in reverse. Count an issue at its sender even when its receipt lies outside this history. This is a reconstruction from pooled books. It uses no shared instant or equal duration per turn.

## Which correlation survives?

First square the two circulations and add them on the free copies. At turn 40 the possible totals are **2, 5, 8**. At turn 43 they are **10, 13**. No weights on these openings make those totals stationary between the two cuts.

Now subtract each free circulation from its paired reading **before** squaring. Add the two squares. At D 663006, opening 00, two extra units change the central circulation at turns 40–43 from 2,3,1,2 to 2,2,2,2. The other circulation is unchanged. The response is 0,1,1,0.

| Units at F | Squared response up to rotation | Normalized correlations at lags 1, 2, 3, 4 |
|---:|---|---|
| 2 | 0011 | 0, −1, 0, 1 |
| 4 | 0101 | −1, 1, −1, 1 |
| 8 | 0000 | Zero variance |

Use the four starting turns 40–43 equally on each pair. Eight-reading paths have exactly the same histogram when reversed or started one turn later. Both checks and every correlation repeat at starts 68–71. Repeating the first four answers predicts **1,152 of 1,152** reserved readings at turns 68–79 across the three comparisons. These are overlapping observations from the same records.

With two units, center the response and normalize its variance to one. A stationary reflection-even observable represented by a vector v and one self-adjoint transfer T per turn requires $C(2)=\lVert Tv\rVert^2\geq0$. The measured **−1** excludes that interpretation, even with unobserved memory. Four units fail the stronger requirement $C(1)\geq0$ for a nonnegative spectrum. The cosine with a quarter turn per step fits the first row. But at all **3,840** compared cuts the signed central change equals the change in the F payment bit at D. The adjacent change is zero. Moving the omission by one or two places in a four-turn payment word suffices. These correlations give no independent excitation energy or wave speed.

**Changing the spacing.** The two-unit response has the same lag-one correlation as a fair binary reading redrawn independently at each turn. That memoryless model predicts zero at lag two and misses by one. Positive mixtures of decaying modes also fail. Sampling every odd number of D's turns leaves the negative lag two. Spacing the samples by two modulo four moves the negative answer to lag one. Taking every fourth turn leaves a constant on each path. The reader checks all four spacing classes on the reserved comparisons.

The obstruction extends to any stationary scalar on the four phases alone, provided its period persists. For a self-adjoint transfer, $C(0)=C(4)=C(8)$ gives $\|(T^4-I)v\|^2=0$. With nonnegative spectrum this forces $Tv=v$, so every measured lag is constant. The proof uses only the three equalities and the spectral assumption. It leaves open an observable that retains more history, an irregular sampling rule or a different preparation.

## Does the change reach the other loop?

Repeat from P's own turn q. With two units, the adjacent circulation changes on **336 of 1,280** comparisons. With four it changes on 336, with eight on zero. At P 662994 on opening 00, turn 40, two units change it from −2 to −1. D reads −2 on both copies.

Remove D's incoming F entries. Each observer on the adjacent loop has identical local payment words on both copies through the longer prefix used by either reader. Which earlier entries reach P's comparison can change. The difference at P therefore supplies no evidence of changed traffic around that loop.

Run `python3 -IBS check.py` here. It checks the original archive digest, matches internal tickets and reconstructs the ordered histories for all 128 used releases. The [source replay](../same_clock/peer/two_returns/orbit/source/verify.py) checks the underlying law and grant schedule.
