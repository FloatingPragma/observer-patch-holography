# Two choices after the same payment

**2a · OW-03 · Level-indexed repair v0.1.** On the two Level 202 patches, openings 0 and 3 give the same passive records at all six monitored stations around U and C through U's tenth receipt from S. Both make exactly the same first exchange. One way of continuing leaves U's two books identical. A different choice lets U distinguish them at entry 36 (37 with reversed priority). The choice reveals information missing from the passive readings.

[Reader](joint_choices.py) · [Operations and ticket checks](first_job.py) · [Four appointments](first_job.json.gz) · [Two appointments](mixed_job.json.gz)

## What U does

Use the [96 openings](PASSIVE.md) without the extra launches or source marks. On each mounting take the 37 in which U sees 1010 at $P_5,S_5,P_6,S_6$ on the undisturbed release. $P_i$ is U's $i$th receipt from P, and similarly for S. U writes 1 when C is in the same uninterrupted group of receipts. The passive word is 101010101010 through $S_{10}$. No equal duration is assumed.

Each test begins by offering U one ordinary payment and then C one at $P_5$. Continue with the actual payments and refusals, without extra funding. Use separate releases with the same preparation.

* **X.** Offer U then C again at $S_5,P_6,S_6$. Did C's presence change between the two S groups?
* **Y.** Skip $S_5$. Offer U then S at $P_6$. Is C present at $P_7$?

The reader checks the two tests against the same initial histories of U, C, P and S, and checks both endpoint records for each payment. The following table is a retrospective fit. Columns after the counts give U's C readings from $P_5$ through $S_{10}$. The last column exchanges the partners in Y, offering U then S at $P_5$ and U then C at $P_6$.

| X,Y | Example opening | Count per mounting | X protocol | Y protocol | Exchanged partners |
|---|---:|---:|---|---|---|
| 1,1 | 0 | 14 | 101101010101 | 101010101010 | 101010101010 |
| 1,0 | 3 | 2 | 101101010101 | 101100110011 | 101011001100 |
| 0,1 | 5 | 4 | 101010101010 | 101010101010 | 101010101010 |
| 0,0 | 6 | 17 | 110101010101 | 110001010101 | 101101010101 |

Both priorities on each patch reproduce the entire table. On the complete Level 5 sphere every opening keeps its X,Y answers and all three words through $P_7$. Through $S_{10}$ only 8, 22 and 22 of 37 words respectively still agree per priority. Reversing each offer in X always restores U's passive book across all 96 openings and six mountings. The panels repeat designs.

## What distinguishes the openings

Within each mounting the **entire passive books of U, P and S** match across 0, 3, 5 and 6 through the cut. With equal supplied weights on 0 and 3 versus 5 and 6, Y gives identical half and half odds. X distinguishes the ensembles with certainty. Conversely, weights on 0 and 5 versus 3 and 6 hide the distinction from X and expose it with Y. Even the two marginal odds together lose information. Equal mixtures of 0 and 6 versus 3 and 5 have identical odds for each test, yet on matched repeats the two answers always agree for the first mixture and always disagree for the second. Pairing requires access to the same opening twice.

**Control for C's own history.** In each pair 0 versus 3 and 5 versus 8, even C's passive book matches. Within each pair every protocol has the same job success string across the two openings. Only Y's bit changes in the first pair, only X's in the second. Both distinctions first appear in U's corresponding book at entry 36 or 37. For 5 and 8 the first payment tickets already differ outside the four observers, so the larger apparatus can carry information. For 0 and 3 even those first tickets match. In both pairs C's active book can change.

## Consequence for a microscopic fit

Suppose a model encodes everything that can affect these two tests in a state after the common first exchange. Both tests must act by fixed measurement effects, with no subsequent input depending separately on the opening. Each pair among 0, 3, 5 and 6 differs in a certain answer. Its two supports must then lie in the 0 and 1 eigenspaces of the corresponding effect. Thus **at least four orthogonal directions** are needed even for this one passive rhythm. Four classical labels also suffice for the two bits. A model with continuing input from other stations can put the information there.

This establishes a second physical choice with fixed odds on the first test. A relative quantum phase would require a controlled transformation of the alternatives and a prediction distinguishing it from retained classical information. The weights here are supplied. These driven comparisons establish neither a free material frequency nor its relation to rest energy. A [direct test on the blank](CHOICE_PRICE.md) separates a fifth preparation by a later payment.

Run `python3 -IBS joint_choices.py` here. With the simulation dependencies, `python3 -IB joint_choices.py --native` also regenerates both archives and compares their decompressed bytes.
