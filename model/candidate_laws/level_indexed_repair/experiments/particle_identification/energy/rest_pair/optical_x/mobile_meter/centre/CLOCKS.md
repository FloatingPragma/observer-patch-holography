# The two clocks miss a difference that the two faces recover

On the same released 1940 flight, three deposits at P and eight at Y both advance observer O’s two repeating words by **24 and 24**. At the two faces the receivers distinguish these purchases. Combining **one** of O’s words with either receiver’s complete word gives a count with **360 distinct positions** and the same increment at both stops. No count with a larger period is possible from all three outputs together under this comparison.

[One uninterrupted experiment](CONTINUOUS.md) lets both receivers keep their loading receipts. The extra counts resolve 217 versus 577 without a reference copy. A third permitted input can still make two grants look like three.

[First prediction](CLOCK_PLAN.md) · [First measurements](clocks.json.gz) · [Held prediction](COMPOSITE_PLAN.md) · [Held measurements](combined.json.gz) · [Preparation](clocks.py) · [Acquisition](clock_acquire.py) · [Reader and finite checks](clock_read.py)

## 2a · What the clocks report

Use level-indexed repair v0.1. The final law remains open. Repeat the [receipt-clock proposal](../receipt_phase/PLAN.md) alongside the [two-face assay](README.md) on matched disposable copies. These are three apparatus settings. We make no claim of simultaneous interrogation. The two clocks are repeating records of one observer under different settings.

At the eighth payment P holds the surplus. At the ninth Y holds it and P has turned its door. At **each** stop, compare a purchase with a copy on which the surplus was parked at that stop. Zero means withholding. A positive purchase includes the actual surplus once and explicitly supplies the remaining units at the same address.

O (32676864) observes T–B–P–Y–R with either five workers or the sixth worker N on P’s side branch. Add one grant to each worker and the pilot. Let only the workers clear. Give T (33363973) one grant per inquiry. After each clearing, three new grants buy a full turn of the pilot (32676871). O records a hit from R (32674305) or no hit before the pilot receipt. The pilot has no worker neighbour. Count 21 warm-up marks and check two full repeats. The line gives one hit in 144, the branch three in 368. An advance by $i$ drops the first $i$ slots and wraps them to the end. Shifts are unique. The reader checks the full cycles and deposit translations from every one of the 243 and 729 resident openings.

| Purchased at the stop | Line advance | Branch advance | Symmetric reading mod 30 | Combined count mod 360 |
| --- | ---: | ---: | ---: | ---: |
| 1 at P | 8 | 8 | 11 | 1 |
| 1 at Y | 21 | 141 | 11 | 1 |
| 3 at P | 24 | 24 | 3 | 3 |
| 8 at Y | 24 | 24 | 28 | 8 |
| 414 at P | 0 | 0 | 24 | 54 |
| 216 at P | 0 | 256 | 6 | 216 |
| 576 at Y | 0 | 256 | 6 | 216 |

Write $p,y$ for the two translations due to one deposit. On the clocks alone $3p=8y$ and $414p=0$. Even a nonlinear function of the two repeating words gaining a constant $a$ for either deposit on the translation orbit must satisfy $5a=414a=0$. This forces $a=0$. Keeping the initial transients, paid grants or other detector words changes the question.

The [independent clock study](../receipt_phase/README.md) also finds the three versus eight and 414 versus zero coincidences. Its [cumulative counts](../receipt_phase/LIFT.md) recover both source totals for mixtures restricted to P and Y. The [four-source panel](../receipt_phase/panel/README.md) handles a wider menu. Here O discards loading totals and transients. The extra information comes from either exterior reader of the two faces.

## 2b · Deriving the common counter

Let $L$ be the line advance relative to the withheld copy. We need a correction to a reading on the two faces that cancels the reported difference between 8 and 21. Work modulo 360. Use the same door potential as in the [symmetric calculation](README.md), but allow the two sides to have different prices. For a correction $-bL$ the near prices must be $1+8b$ and $1+21b$. The correction is well defined when $144b=0$ modulo 360. Propagate the two near prices by the three-door balance down the two faces and check the last pair. One solution has $b=50$.

| Pair in order from the near edge | P side | Y side |
| --- | ---: | ---: |
| Near | 41 | 331 |
| Next | 152 | 232 |
| Shared | 55 | 5 |
| Next | 8 | 88 |
| Far | 329 | 259 |

Let $W$ be the sum of those door offsets, recovered from **either** 384-mark word. The deposits are cleared by the time the word ends and the working reserves are equal. Hence
$W_{\mathrm{purchase}}-W_{\mathrm{withheld}}-50L$ advances by one after either deposit. Neither the location nor the dose is an input to this calculation. The check applies both operations to every one of the 11,880 distinguishable settings. This uses the complete word. The symmetric price alone loses part of it.

**Why 360?** On that same finite set $p$ and $y$ commute. For $d=py^{-1}$ the relative cycles have length 396 and $p^{30}=d^{213}$. Thus $p^{360}=d^{2556}=d^{576}$, giving $p^{216}=y^{576}$. This identity also holds on each clock by the translations in the table. Any common increment $a$ on the joint readings consequently satisfies $360a=0$. The construction reaches the bound. The number refers to the period of a count. It supplies no angular calibration.

**Held prediction.** At the ninth stop P has already paid Y. With 577 inputs there, the unassisted first payment leaves the same preparation for clearing as one P deposit followed by 576 Y additions. With 217 inputs at P the preparation is one P deposit followed by 216 P additions. The identity therefore predicts agreement **without subtracting either reference**. Both exterior words match exactly, as do the repeating portions of both clock words. Reducing either purchase alone by one breaks all those agreements. At 216 and 576 the relative actions agree, while the unsubtracted words differ. The reader checks both senses on collars 5, 6 and 7, with 13 initial and 16 follow-up comparisons per mount. The complete preparation and initial books remain available and distinguish the costs.

This is a portable count for these two stops on matched laboratory copies. The drive, comparison of copies and readable record windows are supplied. A local grant can replace a released unit. Testing the [common reversible turn](../common_turn/README.md) would require a calibrated drive and a coherent comparison. Neither a quarter cycle after 90 deposits nor a full count after 360 establishes those premises. Proper time, electric coupling and rest energy remain open.

Run `python -IBS clock_read.py` to check the records and `python -IB clock_acquire.py` to reacquire both series.
