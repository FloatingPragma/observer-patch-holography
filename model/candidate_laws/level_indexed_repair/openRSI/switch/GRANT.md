# Two observers measure the entropy variation on a single clock question

**2a and 2b · OW-26 calibration · bounded Level 202, opening 1502.** At the uniform four-arm reference, the first variation of the common boundary entropy at depth 3 is exactly $\ln 2$ times the change in the probability that **observer 21 receives at least one payment**. Observer 36 independently gives the same answer. The next four boundaries have zero first variation. This holds for every small redistribution across the four preparations, including changes of correlation. It fixes the record observable in the first law at this reference. The conversion to a gravitational area response is open.

This comparison also distinguishes two uses of entropy. A fixed measurement of motion and light averaged on individual releases **cannot** reproduce the recomputed common entropy slope at three different background mixtures with fixed finite positive conversion and zero residual. It can reproduce the tangent at a single reference. The distinction matters even when both sides agree on all the original payments.

## The four records

Use the [original settled books](../../experiments/cut_variance/nested_sources/annular_balance/books.json.gz) and [funding routine](../../experiments/cut_variance/nested_sources/annular_balance/acquire.py) with stock four, reverse priority. Give one grant to 0 or 3 and the other to 4 or 6. The two bystander masks are 2 and 4. Count only the new issues and receipts. Each observer records them in its own order and advances its own receipt clock. The two observers agree on these increments.

| Source, bystander | 21, fresh word | 36, fresh word | Local receipt increments |
|---|---|---|---:|
| 0, 4 | empty | empty | 0 |
| 3, 4 | fd f8 | fd f8 | 1 |
| 0, 6 | empty | empty | 0 |
| 3, 6 | fd f8 fc f9 | fd f8 fb f9 | 2 |

Words are hexadecimal compact journal bytes. The **complete inner rim** at depth 3 merges just the two empty cases. The outer rim distinguishes all four. Thus exactly three answers can be recovered independently on both sides. One need not identify a unique receiver pair to establish this shared partition.

| Depth | Sufficient inner readers | Sufficient outer readers | Shared classes |
|---|---|---|---:|
| 3 | 21 | 36 | 3 |
| 4 | 6, 36 | 17, 59 | 4 |
| 5 | 17, 59 | 84 | 4 |
| 6 | 84 | 15, 121 | 4 |
| 7 | 15, 121 | 150 | 4 |

[Replay](grant.py) verifies net funding and the partitions from the full boundary words and these smaller sets. Adding one grant at 9 in every arm gives the same readings in the tables. On 1500 with the original two bystanders each side at every cut distinguishes the bystander only. The menu and the witnesses were found retrospectively.

**How can a local reader identify an empty word?** The archive uses a laboratory cut after clearance. Silence alone gives no receipt. Here is a finite follow-up on exactly the same cleared stocks. Take the nine listed readers and every immediate neighbour, 26 distinct working stations. Fund each with three further units together, after the comparison under study. In its first service each sends on all three doors, whether it has received more units or not. Thus on either possible starting lane each listed reader appends three issues then three receipts or vice versa. The [payment rule](../../SPEC.md) and [cleared stock check](../../experiments/cut_variance/acquire.py) suffice.

On the admitted menu a reader can stop as soon as its word matches an allowed original followed by either six-event suffix, checking only the direction in the suffix. The replay verifies that no shorter candidate with a different original can match that prefix. It uses the actual slot bytes in the original. This proves local identification by a comparison on each reader's own book, with a supplied 78-unit closing operation. No observer has to read a global end time. This continuation is a deduction, not a new settlement. Keep the suffix outside the entropy sample and any earlier probe. A preparation without the promised closure would need another end marker.

## A measured first variation

Let $r$ be the four probabilities in table order and $P$ their image on one of the measured shared partitions. With $S=-\sum P_k\log P_k$ and $\sum dr_i=0$, the derivative is the mean change evaluated against the **fixed** scores $-\log P_k$ at the reference. At $r_i=1/4$ the three scores at depth 3 are $\log 2,\log 4,\log 4$, the last two attached to the two nonempty words. At the other cuts every score is $\log 4$. Thus

$$
 dS_3=(\log 2)(dr_2+dr_4),\qquad dS_4=\cdots=dS_7=0 ,
$$

using one-based row numbers. There is no fitted entropy value per site. A single yes/no test suffices to **read the score** at this calibrated reference. Computing the entropy of the yes/no answer instead would give zero slope there.

## What to reserve for the gravity test

Use the [three-band motion and lensing comparison](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/CHORDS.md#the-comparison-four-markers-buy) with its assumptions, normalized weights, survey A at depths 3–6 and B at 4–7. Write $p$ for the probability of source 3 and $t$ for bystander 6, independently. Change $p$ at $p=t=1/2$. With the same identified markers and pilot, positive finite area gains, zero entropy residuals and the weak spherical identity, the prediction is

$$
 Q_A=2D_A(f_L)-D_A(f_M)=\frac{C^A_0\log 2}{4\pi\eta_3\ell^2}<0,\qquad
 Q_B=0 .
$$

In particular the motion reading alone predicts $D_B(f_L)=D_B(f_M)/2$ with **no gain** and a strict upper comparison $D_A(f_L)<D_A(f_M)/2$. The sign follows from $C_0^A<0$ for every ordered set of surveyed radii. In survey A the magnitude needs the conversion. No resolution for either detector is assumed. For errors bounded by $|e_i|\le\epsilon_i$ in the source equation add $\sum |C_i|\epsilon_i/(4\pi\eta_i\ell^2)$ to each Q tolerance, besides errors on clocks, radii, signals and the first-order treatment. A sign requires a nonzero margin after these errors.

The reported depths label cuts. Measuring the pilot, proving marker identity and testing the fixed-volume entropy and field link on those records remain necessary. Averaging records over separate backgrounds is a different experiment from [the original fixed-background comparison](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/CHORDS.md#the-measured-premise).

## Which entropy can a fixed detector follow?

Hold the reference pilot, radii, timing convention, per-trial weights and operations fixed before averaging. The mean of a single-release contrast with conditional means $q_{db}$ by source $d$ and bystander $b$ has donor derivative
$$
 F(t)=(1-t)(q_{34}-q_{04})+t(q_{36}-q_{06}).
$$
This applies to any fixed statistic of the single release with a finite mean, including a calibrated motion and light contrast on a common reference. Changing the operations or normalizing by a newly fitted frequency or radius after pooling need not have this property.

In contrast the shared entropy at depth 3 is $H(p)+pH(t)$ and at the larger cuts it is $H(p)+H(t)$, with $H$ binary entropy in nats. At $p=1/2$ the slopes are therefore $H(t),0,0,0,0$. A can test pure 4, pure 6 and their equal mixture using the very same originals. Write $K=-C^A_0/(4\pi\eta_3\ell^2)>0$. If $Q_A$ is such a fixed average and the conversion transfers, then

$$
 \max_{t=0,1/2,1}|F(t)+K H(t)|\ \ge\ K\log(2)/2 .
$$

Indeed the midpoint of an affine function is the mean of its endpoints. A constant $-K\log(2)/2$ attains the bound. For unequal tolerances the midpoint tolerance plus the mean endpoint tolerance must reach $K\log 2$. Even with a different finite positive gain at each exposure an exact fit would require two zeros at the endpoints and a nonzero midpoint. The same obstruction applies to any three distinct interior exposures at fixed gain by strict concavity, avoiding changes of support.

**A first law at one reference passes this control.** Freeze instead the scores at an interior bystander probability $r_*$ and equal donor weights. Their donor response at $t$ is the cross entropy
$$
 -(1-t)\log(1-r_*)-t\log r_* = H(t)+D_{\rm KL}(t\Vert r_*).
$$
This is affine, agrees in value and first derivative at $r_*$ and is constant $\log2$ at $r_*=1/2$. Thus a fixed reading could follow a fixed reference observable. Recalibrating that observable on a new ensemble is a separate hypothesis.

**Late comparison.** Keep every release fixed and allow the two groups to see the bystander labels read by 6 and 17 respectively. The enlarged depth-3 partition is now discrete and its donor derivative at equal weights is zero, including at $t=1/2$. An earlier sealed probe cannot depend on which of these summaries is formed later. Both record choices therefore cannot govern that same earlier reading under the exact transfer premises. This excludes a simultaneous assignment. It selects neither algebra as the physical one and makes no identification of the boundary entropy with the entropy of the whole agreed history.

Run `python3 -IBS grant.py` in this directory. The source checks use the archived compact journals. The motion and light predictions are conditional on the stated independent comparisons.
