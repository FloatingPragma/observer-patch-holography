# Can a cheaper turn reveal a higher frequency?

**2a and 2b · Level-indexed repair v0.1 · Two bounded Level 202 placements.** The first turn tickets and first double saving predict both reply rhythms and when H hears from X. But **the faster branch saves less work at its recurring mark**. The order of the reported receipts alone forces the opposite ranking for frequency. This excludes a common increasing conversion of these savings into energy proportional to the measured cycle rate, even with nonuniform clocks.

[Native prices](prices.json.gz) · [Acquisition](acquire.py) · [Replay](check.py) · [Free releases](../README.md)

## A second instrument

Use the [same P, H, S, T and X](../README.md#preparation-and-predictions), openings and two initial T hands. Nobody funds or interrupts the free release. The previous experiment priced 360 issues at P. Here S and T each buy **one full turn** on disposable copies. Freeze all other issuers. At each branch add one unit only when needed to make the next of three payments. Every turn restores the door. Compare the charge just before the intake containing a payment from P and just after it, before the branch issues. Label each pair by that branch's own count of receipts from P, from 24 through 95. The native stops locate the cuts. The replay identifies them from the books.

Both copies make identical payments. Before the intake each buyer needs three new units. Afterwards T needs two. S needs two unless X has also paid, when it needs just one. Write $W$ for the number of grants saved on the same job. The full-turn test has room to distinguish savings of zero through three. It reads available work in a particular purchase and has no independent calibration in joules.

## Predictions for P and H

Read the three destinations on each buyer's first test turn. Look for S's first saving of two in the first eight price pairs. With the known branch connections and P able to pay each intake, those readings set both phases. Each branch can spend one unit per intake from P. S can also spend the extra unit each time X replies. The initial double saving puts X immediately after its turn to S. Each third later payment from S to X gives another reply at the following intake. Advance each buyer's door by the number it can spend. Predict a reply to P whenever the paid slots include P. This calculation leaves both reply periods and P's old prices unseen.

In these two mounts each double saving allows S to reach P at once. X learned its newest report from S on the preceding intake, carrying an H reading from one P contact earlier still. S returns X's mark to P and P sends it on to H on the next turn. Thus a double saving at $g$ predicts H first sees the new X report at its own P contact $g+1$, carrying back a reading from contact $g-2$.

Withhold intakes 32 through 95. Across both mounts and both T hands the forecast matches **512/512 branch savings**, **512/512 reply bits at P**, and **256/256 report bits at H** on contacts 33 through 96. The 32 new X reports all carry the predicted three-contact lag. These are exact retrospective checks on overlapping books. The two service traversals agree. Changing T's opening hand leaves all prices and S marks unchanged and moves every T reply. The first turn's destinations matter.

## What survives a change of clocks

Mark S's final credit in each double intake and T's credit whenever T pays P back. The intervals between marks repeat after eight and three P contacts respectively. S saves two grants at each mark and T saves one. Use the [OpenRSI comparison](../../../../../../../../../../../../openRSI/switch/BEATS.md) on both registered branches. If branch A reports credit $j$ at P's receipt $R$ and A had learned P's credit $C$ at $j$, then

$$P_C \prec A_j \prec P_R.$$

Compare only the common books underlying the separate passive registrations. In the width-five opening with T at door zero the first S mark is bracketed by P credits 39 and 40. The next lies between 53 and 54. T credits 25, 28 and 31 lie between P credits 41 and 42, 46 and 47, and 51 and 52 respectively. Two whole T cycles lie strictly inside one S cycle.

| Width | T door | S endpoints in P contacts | T endpoints strictly inside | Complete cycles S, T |
|---|---|---|---|---|
| 5 | 0 | 24–88 | 25–85 | 8, 20 |
| 5 | 1 | 24–88 | 27–87 | 8, 20 |
| 7 | 0 | 30–94 | 32–92 | 8, 20 |
| 7 | 1 | 30–94 | 31–91 | 8, 20 |

For **any** increasing additive dating respecting the arrows, the inside span $D_T$ is strictly shorter than $D_S$. The measured mean rates satisfy

$$\frac{\nu_T}{\nu_S}=\frac{20/D_T}{8/D_S}>\frac52.$$

The work ratio at the marks is $1/2$. Even a nonlinear, nondecreasing common energy function of $W$ with positive values gives a ratio at most one. Averaging the full intake readings with any positive weights still puts S at least as high as T. The bound uses neither a shared time zero nor uniform clock ticks.

This test assumes the proposed energy and rate refer to the same translated readings with one common positive factor. Separate frame shifts, a different energy observable or different mode identifications would need their own measurements. P drives both branches from a finite supply. These records establish a timing prediction and exclude this work interpretation. A free particle's energy remains open.

Run `python3 -IBS check.py` here for the independent replay, including the original registration books. Run `python3 -IBu acquire.py` with the [native dependencies](../../README.md#replay) to reproduce all prices and verify the release through settlement against the archive.
