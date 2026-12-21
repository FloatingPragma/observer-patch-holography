# Observer 1 reads a settled dipole through repeated refusals

**2a · On the native strict detector, signed work predicts a phase
even after summing every refusal on the guided probe.** On the retained
preparation, the reading at 1 resolves the sign of the last crossing
and a blank. A neutral pulse chooses the measurement routes. Averaging
the decoded signs gives $-1/12$. This is a finite prediction for a
displaced writer. Physical distance, strength and free propagation
remain open.

[Calculation](phase.py) · [Results](phase.json) · [Duet](../../SPEC.md)
· [Path weights](../writer/README.md).
Run from the repository root of reverse-engineering-reality.

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.settled.phase
~~~

## Preparation, clock and receipt

On the full 20-home sphere start with blank contacts, price 19,
singles and upper hands $e_4$ except as follows.

* At 2 and 0 prepare signs $s,-s$ and at 8 and 1 prepare $t,-t$,
  where each sign is ±1 relative to a single. At 8 prepare
  $(e_0+u e_3)/\sqrt2$ for $u=1,i$ in separate trials.
* Repeat each directed writer setting through approval, following
  2–3–4–0 to cancellation. Retain trials with phase 4 on the new
  singles at 2, 3, 0 and 4. Every earlier writer hand is upper.
  Readiness then acts by a scalar. Each noisy work filter is also
  scalar there. Summing refusals and work leaves the probability
  .8805649 for this preparation for both writer orientations.
* Ask face 0 until approval with 0 receiving the release. This
  changes the writing to $e_{01}=e_{12}=s$, all else zero, with every
  face at absolute circulation at most two. No applied force or
  extra clearing step holds that value. A booked acknowledgement
  carries one reserve half on 0–4–3–8 before launch. Its arrival
  at 8 changes the travelling price to 19.5. This is a separate
  preparation from an all-face sweep.
* Repeat each moving setting through approval on a simple path
  from 8 to 1. Keep every work and phase answer after preparation.
  Each participant counts its own ready answers, including ticks on
  a partner refusal. The last approval at 1 cancels the probe. Record
  its native phase labels 0 and 3 with scores +1 and −1, all others
  zero. The writer, face, acknowledgement and transfers form a chain
  of shared receipt events. No duration is assigned to their global
  order.

This is a guided experiment with supplied initial phases, schedule
and sign comparisons. Repeated attempts have success chance bounded
away from zero on this finite price range. At most 18 blank crossings
cost the probe half a unit each before the final strict transfer.
The traveller and the still unused partners have ample price. Intermediate
single detections act only on the outgoing other hand. A simple route
never interrogates that hand again. After strict cancellation all
loads are single. A sequence of face sweeps can finish any remaining
releases because each decreases the nonnegative integer sum of squared
edge readings. Later delivery preserves the earlier local records.
The calculation uses native conditional probabilities. No observed
sample frequencies or delivery simulation are claimed.

## A signed reading from either work or phase

Write $\sigma=1$ for travel in increasing label order and −1 for
the opposite. Put $I_s=\sum_{\rm path}\sigma e$ using the deposited
values before the probe. A simple path first reaches 1 at its end.
Consequently the only possibly written contact is the last one.
For $\ell$ crossings let $\Delta$ be the combined loss of both
partners' prices summed in half-units. An ordinary move contributes
$2-4t\sigma e$ and the final move contributes $-2-4t\sigma e$.
Thus $I_s=(2\ell-4-\Delta)/(4t)$. Equivalently the traveller's
own loss in half-units is $\Delta/2$.

From the two phase score means at 1 form $Z_s=X_1-iX_i$. Hold
the probe sign, settings and route fixed. All incoming prices
before every comparison are identical across writer reversal.
The strict partner is in the upper doublet, so its joint sign
flips the carrier doublet. Native port turns and readiness filters
preserve the two blocks. The final link rotates the doublet relative
to the triplet by $-\theta I_s$, where $\theta=5/18$ radians from
the [separate calibration](../RETURN_CALIBRATION.md).
The work filters attenuate the cross term equally in both trials.
The two launch quadratures therefore give

$$
Z_+/Z_-=\exp(-2i\theta I_+),\qquad
I_+=-\operatorname{Im}(Z_+/Z_-)/\sin(2\theta).
$$

The last equality uses $I_+\in\{-1,0,1\}$. Pooling outcome 0 with
3 erases the contrast. Only the final contact has changed. A model
with a local phase mark at each paid contact is compatible with the
data. No long-range propagation is inferred from an intervening
probe that crosses the writer.

| Probe route | Half-unit losses for ± writer, $t=+1$ | Ratio angle for either $t$ | $I_+$ | Last approach weight |
|---|---:|---:|---:|---:|
| 8–3–2–1 | 6, −2 | +5/9 | −1 | 24/60 |
| 8–3–4–0–1 | 0, 8 | −5/9 | +1 | 19/60 |
| 8–18–9–19–5–1 | 6, 6 | 0 | 0 | 17/60 |

The table gives one path per approach. The route lottery erases loops
of a separate free upper half from 8 to its first hit of 1. The 716
simple routes have 200, 250 and 266 possibilities in these three groups,
weighted by 2,073,600, 1,641,600 and 1,468,800 spanning trees out of
5,184,000. The mean of $I_+$ is therefore $-1/12$. Decode each route
before averaging. A ratio of pooled phase means need not have this
interpretation.

## Summing every wait

At one comparison write $r_i$ for the carrier-ready probability
at level $i$, $A_i=\sqrt{r_i}\exp[i\beta(Q-E_i)]$ for the ready
amplitude at price $Q$, $W_i=\sqrt{1-r_i}$, and $q$ for the other
home's ready probability. Each fresh partner has an upper hand, so
$q$ is constant throughout a retry sequence. At 3–8 the carrier
is the hand at 8 and the acknowledgement sender is 3. The three
ways to fail multiply a carrier matrix entry $ij$, in sum, by
$W_i W_j+(1-q)A_i\overline{A_j}$. Approval has factor
$q A_i\overline{A_j}$. The complete ready factor through approval is

$$
\frac{q A_i\overline{A_j}}
 {1-W_i W_j-(1-q)A_i\overline{A_j}} .
$$

It has unit diagonal. Apply this factor at 3–8 before the first
move and then at every crossing before the port turn. Even when
the carrier goes to the lower home its turn in its own frame is
the port pulse at angle $-t\pi/6$. Sum the final work filters and
use 1's native analyser. Both probe signs give nonzero predicted
visibility on all 716 routes, with a numerical minimum .0061797.
The smallest of the six representative visibilities is .36533.
Absolute errors of .01 per raw contrast on those six give at most
$2\arcsin(\sqrt2\cdot .01/.365)<.078$ radians on a quotient angle,
below half the separation $5/18$ at exact calibration. The longest
routes could require much finer resolution.

An independent implementation check calls the native comparison
on 25 spanning inputs at each of the six representative settings,
for each writer sign. Those computational inputs are diagnostic.
The observable predictions concern only the two launch quadratures.
Build rows $X$ for the input operators, $F$ for all failed answers
times the conditional output, and $A$ for approval times its output.
At the stop $A$ gives the phase distribution at 1 summed over
the three noisy work answers. The opposite output factors and
can be marginalized. The repeated comparison obeys $(X-F)G=A$.
Composing these maps reproduces every one of the 120 terminal
probabilities predicted from work to within $10^{-11}$.

The final-link condition is essential to the cancellation in the
phase quotient. If the writer changes the price earlier, wait
filters can change the later phase contrast even at a fixed
number of probe crossings. For such paths recompute the price
and refusal response separately. This calculation does not
license a common blank normalization for arbitrary dipoles.
