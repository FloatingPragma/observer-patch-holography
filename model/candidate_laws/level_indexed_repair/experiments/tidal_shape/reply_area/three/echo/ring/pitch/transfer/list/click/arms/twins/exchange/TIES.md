# Five arrival comparisons set the clock ratios

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** In the [eight-observer fit](FIT.md), the two sponsors can start with different unknown rates. With equal flights and equal handling, four changes of receipt order force the same period at both sponsors and set their relative start. A fifth sets the workers’ recovery interval. These are exact results **within a timing model**. They leave a continuous choice of how to split travel from handling.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=five-ties) · [Signed books](three_probes.json.gz) · [Checks](ties.py) · [Chart](fit.py) · [Preparation](THREE_PROBES.md)

## What is assumed

Use the direct opening. Give each worker one unit including the opening grant at 10. Keep the door order, priorities and local purchases of the experiment. In a common comparison chart assume the following.

* Sponsors 19 and 40 each send three payments at once per turn, regularly with positive periods $A$ and $B$. Their first turns have dates 0 and $\delta$. The opening funds cover all 200 turns even without returns.
* Each link takes $f>0$. Each intake can trigger a response after $h>0$. Write $D=f+h$. No worker can issue again within $W>0$ of its last burst. Use the earliest eligible date. A backlog enables a burst as soon as recovery ends. At each burst spend up to three available units above the one kept in reserve. An intake at the burst date is recorded first.
* A priority change reorders only arrivals at exactly the same date. It leaves delays and grants unchanged. A grant is activated when the intake reaching its receipt threshold ends.

Thus a pair of arrivals exchanging order upon priority reversal identifies a coincidence when the same two emissions are compared. The assumed timing rule depends only on total intake and credits, never their ordering within a tie. Coarse detectors that group different dates, or different handling times for different priorities, need a separate argument. A computational visit has no time assigned by this test.

## Four coincidences

Match the first payments by sender and recipient, counting on each receiving book from one. These reversals occur in all 96 matched pairs of direct settings. The 96 pairs repeat one opening through these receipts. Read them before any of the six further grants.

| Receiver | Receipts | Payers in ordinary order | Equality of sending dates |
|---|---|---|---|
| 23 | 2, 3 | 38, 40 | $3D=\delta+B$ |
| 10 | 1, 2 | 3, 23 | $2D+\max(A,W)=x$ |
| 23 | 4, 5 | 10, 40 | $x+D=\delta+2B$ |
| 8 | 4, 5 | 19, 21 | $3A=\max(x+2D,4D+W,2D+W)$ |

Flights to the same receiver cancel. The first payment from 19 to 8 continues through 21 to 38. Each is fresh, so 38 sends at $3D$. At 23, the first issue back to 40 occurs at $\delta+D$. The next burst pays 10 and 38 at $x=\delta+D+\max(B,W)$ by the first coincidence. Meanwhile 8 uses 19’s second payment to pay 3, which pays 10. The coincident intake at 10 lets 10 pay 23 after handling. For the last row trace the other branch from 23 through 38 and 21 to 8. Their previous issues at $3D$ and $2D$ account for the two possible recovery delays.

The first three rows give $\max(A,W)=B$. Hence $W\le B$. Substituting in the third gives $B=2D$. The first then gives $\delta=D$ and $x=4D$. The fourth gives $A=2D$ as well. No initial cross-observer rate equality was needed.

**Why the link assumption matters.** The first four reversals alone also work at unequal periods. Set $A=W=1600$, $B=1610$, $\delta=790$ and all handling times to 400. Flights cost 400 in both directions except 23–10 costs 405, 3–8 costs 402 and 10–3 costs 403. The four arrival comparisons, in table order, are

| Receiver | One path | Other path |
|---|---:|---:|
| 23 | $2400+400$ | $790+1610+400$ |
| 10 | $2400+402+400+403$ | $3200+405$ |
| 23 | $3605+400+405$ | $790+3220+400$ |
| 8 | $4800+400$ | $3200+4(400)+400$ |

Here 23 pays after its first arrival at 1190, then at 3200 after both next arrivals at 2800. This is a control on those four comparisons only. Testing further receipts can distinguish the fits.

## A prediction at 3

Choose units $D=2$. Take shift zero, direct hold, spacing parameter 2 and choices 111. The [reader](ties.py) checks both priority orders. The regular issue dates are now fixed in this chart until a station first has more than three units to spend. Indeed all prior incoming groups needing service occur at least four units apart at each worker, so $W\le4$ gives the same bursts. Each receipt is at the preceding sender date plus $f$. This is an induction from the local grants and opening. The reader uses the existing chart at $f=1$ to check the spacing and absence of carry.

At 23 the intake ending on receipt 120 and the additional grant leave **four** spendable units. At date 312 issues 119 through 121 pay 10, 38 and 40. The surplus enables issue 122 to 10 at $312+W$. Receipt 121 from 40 precedes that issue, requiring $314+f\le312+W$. The remaining comparisons are as follows.

* At 10 issue 62 to the outlet occurs at 314. The next issue, 63 to 3, is at $\max(314+W,312+W+D)=314+W$.
* At 8 issue 122 to 3 occurs at 318. The two arrivals enabling it are from 19 and 21 at $316+f$. No disturbance of 23’s surplus date can reach that issue. Either path from 23 through the ring to an issue at 8 needs at least three more steps of length $D$.

At 3 the payers on receipts 61 and 62 are 8 then 10, reversing with priority. Thus $314+W=318$ and **$W=4$**. As a control, $W=7/2$ with $f=h=1$ meets all four early equalities and the receipt 121 bound. It puts 10 half a unit earlier at 3 and fails the reversal.

## What remains free

The clock ratios are $A=B=W=2(f+h)$ and $\delta=f+h$. For every $0<f<2$ set $h=2-f$. Keep all issue dates of the published chart. Each arrival moves from one unit after issuance to $f$ units after it. This preserves all simultaneous groups. Emission dates are even in these units, so the shifted arrival is still strictly between the same possible emission dates. Every response becomes eligible at the same date as before. Recovery, priority, local purchases and reported counts therefore agree by induction. This also covers the via-3 opening, whose preliminary payment reaches 10 before 19 starts.

Thus the ratio of idle response plus travel to a full turn is one half throughout this family, while the flight fraction alone can be anywhere strictly between zero and one half. An independent comparison inside that interval would be needed to give travel a measured duration. The result concerns the fitted chart clocks, with no independent calibration to proper seconds.

Run `python3 -IBS ties.py` here. The equality argument uses the named payment orders. The archived settings are deterministic repeats on one opening.
