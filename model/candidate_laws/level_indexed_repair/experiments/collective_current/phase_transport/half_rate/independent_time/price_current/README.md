# Can three buyers predict the turn of two currents?

**2a and 2b · OW-03 · Level-indexed repair v0.1.** Yes, over a finite interval on two bounded Level 202 patches. Saving **one grant** predicts a quarter turn per marked intake at U. Saving **two** predicts a half turn. The same two loop measurements give all **528 of 528** adjacent turns from P5 through S10. A later intake breaks the relation. The price belongs to a specific job.

This is a retrospective comparison of [purchases](../CAPTURE.md) with [signed currents](../JOINT_CURRENT.md). The measurements use separate copies of each opening. No new trials or change of law enter the result.

[Timing the phase](paired_time/README.md) · [Changing the opening](portable/README.md) · [Play the measured comparison](https://ldc.floatingpragma.ai/?view=openwave&experiment=priced-current)

## What the observers do

Use [opening 3 and the twelve launch instructions](../TURN_PAIR.md). The laboratory gives X (65176) and, where specified, H (65165) early chances to pay from existing funds. After preparation the original runs to settlement with no further command. U (65180) marks the **end of each intake** containing a payment from P (65157) or S (65171). P5 means the fifth payment from P to U. The marks alternate P5, S5, P6, S6 and so on.

* **Work.** At P5 on a copy let X, D (65178) and C (65183) finish the [same job](../CAPTURE.md#why-these-prices-are-minimal). Give one grant after each refusal. Subtract the bill from the reference price of two grants to get the saving $g$. A balance bound and the actual payments establish the minimum. The buyers regain matching holdings and doors. Repeating on separate copies at P6 through P9 gives the same saving on the patches.
* **Phase.** On the untouched original, compare 24 books. At each mark count the signed payments newly in U's recorded past on the [two oriented loops](../JOINT_CURRENT.md#what-the-observers-compare) A and B. Matching uses directed payment ordinals within the enrolled panel. U can date the comparison locally. Reconstructing both currents requires the other books.

The [checker](check.py) matches level, mounting, intake priority and instruction. It verifies **all eleven** common unprobed books byte for byte between the [purchase archive](../capture.json.gz) and the launch records. The [additional nine books](../joint_current.json.gz) complete the current panel. Only the two priorities with both measurements enter the comparison.

## Fix one detector on a reference and a single launch

Use just P5 through P7 on the first patch in ordinary priority. Without a launch the pair $(A,B)$ alternates between $(1,1)$ and $(-1,-1)$. The saving is zero. With X and H triggered at X's twelfth receipt the saving is one. The pairs are

$$
(1,1),\quad (0,1),\quad (-1,0),\quad (0,-1),\quad (1,0).
$$

Represent the four phases of a single launch by successive positive quarter turns. Give $(1,0)$ phase 1. Requiring a constant reference then fixes the following map on **all six** observed inputs. The first pair of the late launch ties its phase to the reference. This includes the [first-mark exception](../JOINT_CURRENT.md#a-prediction-tested-on-new-books) to a literal rotation of the raw vector.

| Current pair | Assigned phase $Z$ |
|---|---|
| $(1,1)$ or $(-1,-1)$ | $1$ |
| $(1,0), (0,1), (-1,0), (0,-1)$ | $1, i, -1, -i$ respectively |

Reject other inputs. The choice of detector and orientation is supplied. The detector uses neither the bill nor the launch instruction. The **test** is that each saved grant contributes the same turn, including on doubles. For every adjacent pair of marks require

$$
Z_{n+1}=i^g Z_n.
$$

| Saving from P5 | Releases on both patches and priorities | Matching turns P5 through S10 |
|---|---:|---:|
| 0 | 12 | 132 / 132 |
| 1 | 24 | 264 / 264 |
| 2 | 12 | 132 / 132 |

No double was needed to fix the table. Its raw pairs alternate $(-1,0),(1,0)$, giving the predicted factor $-1$. Counting attempts would give a wrong bill on the failed second attempts at X's receipts (3,9) and (6,12). The counts include the calibration examples and repeated designs. This was found after examining the records.

**A check without the phase table.** Simply subtract the two currents, $r_n=A_n-B_n$. From S5 through S10 the reference has $r=0$ and the paid signals have $|r|=1$. On all **432** interior triples,

$$
r_n-\tfrac12(r_{n-1}+r_{n+1})=g\,r_n.
$$

For a quarter turn the two neighbours cancel. For a half turn both are the negative of the centre. At the earlier triple P5, S5, P6 this linear test passes only 44 of 48 times. The four misses are the twelfth-receipt single above.

## Where the inference stops

* **Duration.** All 48 patch records continue to match through S11. At P12 the 12 references leave the table with $(1,2)$. At S12 only 12 of 48 adjacent comparisons pass, counting an invalid endpoint as failure. On the complete Level 5 sphere all 24 releases match through S6. At P7 only 18 still match. A clock can outlast this signal.
* **Choice of job.** Restoring all seven buyers costs 29 grants on every arm. In the [later launch test](../LATE_CAPTURE.md) all sixteen eight-mark forecasts passed at preparation radius 25, but four terminal bills missed. A good early phase can coexist with a later work deficit.
* **A real resting purchase.** A resident at Y saves one grant on [Y's own first job](../CAUGHT_SIGNAL.md). Across the [96 occupied openings](../TRANSFER_PRICE.md) per patch and priority, the same detector gives a quarter turn on **5**, a half turn on **54** and a constant on **37** throughout P5 to S10. The first-job price follows from the rule on all 96, with seven directly probed. On opening 3 all 24 books, after removing source marks, match this experiment's no-launch reference. Thus one can measure a saving at Y and zero saving on the three-buyer job on the same preparation. The two jobs cannot be substituted for one another.

**Calibration.** To infer an angular frequency, assume the [repeated exterior passages](../OUTER_PAYERS.md) give a common P interval $T$ and S falls halfway through it. Choose the smallest nonnegative angular increment. The fit then gives $\omega=\pi g/T$. Calling one grant $\epsilon$ sets the action unit to $\epsilon T/\pi$ on the single. Other continuous frequencies can agree at the samples. Uniform time per individual receipt is a [different clock assumption](../loop_dates/). No global dates enter the comparison.

A directed classical cycle can fit these turns. The measurement establishes neither the independent rest energy of this released excitation nor the action scale $\hbar$. OW-03 remains conditional. A discriminating next test would price a separately caught signal with a fixed job and use that price to predict the free turns across a change of preparation, with the same detector and timing.

Run `python3 -IBS check.py` here. It uses only the standard library and the archived books.
