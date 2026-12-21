# Can a charge's return predict the other detector's phase?

**Yes, on sixteen specified preparations.** At the passage from 0
to 1, the new single at 0 gets a phase label. Hide it. From three
later return probabilities and the probe sign, infer the earlier
signed deposit. A calibration on a different contact predicts all
sixteen withheld contrasts, including a sign reversal between one
and two circuits.

[Reader](echo_phase.py) · [Calculated probabilities](echo_phase.json)
· [Return protocol](POWER.md) · [Independent angle](../WORK_PHASE.md)

## 1 · A shared passage, two different readers

Use the [circuit preparation](release.py) at 40 and 48 halves per
home, one or two circuits in either direction and each probe sign.
On the last departure from 1 in writing the circuit, keep phase tag
0 at the new single. On this odd-numbered home it prepares
$(e_0+i e_3)/\sqrt2$. The travelling sign remains in the upper
doublet. At the test passage 0 to 1, retain **every** work and
phase reply. On that exchange the new single at 0 and the sign
arriving at 1 travel in opposite directions.

The phase reader scores $C=P(0)-P(3)$ for the label at 0 over all
successful test passages. The timing reader gets no tag, bill, price
or earlier route. It uses all the same entries, scoring a miss when
the subsequent questions fail to give the specified return.
The two readings describe the same trials. Inference from a later
record to an earlier one is a consistency test.

## 2a · How to infer a signed deposit

Use $M_{00},M_{10},M_{01}$ from the [joint wait test](POWER.md).
The middle reading removes the known exposure $26/250$ for a shared
load question. Let $a$ be the arrival ready rate at 1 and $u$ the rate
on returning to 0. The two probabilities are unchanged by the sharp
tag assigned to the **other** hand. That tag can change the probability
of a return.

In the middle reading 1 waits while 0 can answer either way. Both
replies at 0 must be counted. With its diagonal readiness operator
$P$, the unselected mean at 0 obeys
$K_r^*P K_r + K_w^*P K_w=P$. Indeed the two filters commute with
$P$ and their squared magnitudes sum to identity. This preserves the
mean chance of the immediate reversal even for a superposition at 0.
The code sums both settings, both replies at 0 and every tag of the
test passage. For a common signed deposit $e$ and known sign $t$,

$$
 \frac{M_{00}-M_{01}}{M_{00}-M_{10}}
 = \frac{\sum W u}{\sum W a}= z\exp(\beta te).
$$

Here $z$ and $\beta$ come from the [independent price
comparison](../free_age/PRICE_CALIBRATION.md). This reading is
invariant under changes to the positive return weights $W$ within
a common $te$. Mixing different $te$ can give a biased log average.
The squared estimate agrees with the separate sum of writing bills
at 0–1. No rounding to the nearest integer is used.

## Predict the phase without fitting it on these circuits

A blank comparison goes from 0 to 1 and back on two approved moves,
writing and unwriting the edge. Prepare tag 0 at 1 on the way back.
On separate copies take zero or one extra load question before
the test passage. In the extra question 0 waits and 1 is ready.
Only 1 gains a tick. Use these blank readings at 40 halves for both
launch prices.

Let $b=\log(p_D/p_0)$ from upper and ground calibration at a common
price. The ready filter changes the relative phase by $-b$ and
multiplies the ratio of the two magnitudes by $\exp(b/2)$. With
$k$ extra ticks the cross term is proportional to
$1/\cosh((k+1)b/2)$. The port turn preserves the two groups and
has a fixed response at each setting. The [9–18 experiment](../WORK_PHASE.md)
gives the phase change $\theta=5/18$ radian per unit for a single
travelling in the opposite direction to the probe. This coefficient
is a declared property of the link in [Duet](../../candidate.py).

With blank readings $C_0,C_1$, put

$$
 Y=\frac{C_1\cosh b/\cosh(b/2)-C_0\cos b}{\sin b},\qquad
 C(e)=C_0\cos(\theta e)-Y\sin(\theta e).
$$

| Probe | Blank | Extra tick | $e=-2$ | $e=-1$ | $e=+1$ | $e=+2$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Double | .301453 | .401773 | .607014 | .472339 | .107455 | −.094781 |
| Vacancy | −.071592 | .047301 | .322556 | .130484 | −.268180 | −.444207 |

The calculated probabilities at both prices give these contrasts
within $3\,10^{-12}$ before rounding. As a cross-check, using the
two single circuits with a double at 40 recovers the angle modulo
a full turn. These are native conditional probabilities. Exact
preparation words including the final moving comparison have
probabilities between $6.1\,10^{-37}$ and $3.5\,10^{-20}$.
The tolerance describes arithmetic, with no sampled precision claim.

## What breaks the prediction?

* **Change the reference.** On the two-circuit vacancy comparison at
  48 with $e=2$, preparation tag 3 in place of 0 reverses the
  contrast from −.444207 to +.444207 at unchanged timing. Tag 4
  erases the contrast and the timing reader still gives 2.
* **Select the partner.** Keeping only ready answers at 0 during
  the prefixed wait and restoring just its total occurrence rate
  biases the inferred signal by as much as .24344.
* **Select successful returns.** This biases $P(0)-P(3)$. For
  the double with $e=-2$ at 48 it changes .607014 to .605224.
  Tags 0 and 3 have the same populations, so normalizing the contrast
  by their combined probability removes that selection effect.

**2b · Limits.** This establishes agreement of a signed local
response with a second detector on the same histories. The timing
records alone cannot choose the reference phase. The [surviving
sign](../CARRIED_CURRENT.md) alone cannot observe the relative
link phase between the two groups. The experiment therefore leaves
a spatial matter wave and a transverse Maxwell wave open. The
[earlier release](../face_signal/GAUSS.md) also admits a longitudinal
description. Identifying the charge unit with the electron and
calibrating independent range and strength remain open.
