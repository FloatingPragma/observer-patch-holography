# Two local clocks read a signed payment

**Observer 15 can receive three units or zero even when every
edge stores the same energy in both preparations.** Five probe
comparisons predict which. Each compares the next reply after a
move with the next reply after a hold. The comparison works for
an arbitrary incoming hand, including one with unknown phase.

[Native check and conditional draws](bill.py) · [Receipt](bill.json)
· [Pooling and uniqueness](Bill.lean) · [Archive check](BILL_ARCHIVE.md)
· [Full moving clock](TRANSIT.md)

## 2a · The shortest comparison

Follow a double or vacancy on [Duet L0](../../SPEC.md). Choose a
pool of comparisons with a single **before** reading the fair
setting. Require both ready and both alternatives funded. These
tests have identical probabilities under the two settings. Require
one common unknown moving cost $C$ in the pool.

* For a move, record the new holder's ready probability $m$ on
  its very next question.
* For a hold, use the old holder's corresponding probability $h$.

Count all questions, even a wait by a partner, a cancellation or
another move. The reply is given before the action. Every holder
is asked with probability $165/1200$ per independent draw. No
delivery selection is needed in an unlimited run. A cutoff requires
its own treatment. Discard neither slow responses nor unfavourable
work or tag answers. Compare the two arms using the same earlier
history distribution.

Use the [independent price calibration](SPENDING.md) $\beta=1/16$.
In probabilities the nearest **odd** integer to

$$
 \widehat C=\frac{2}{\beta}\log(m/h)
$$

is exactly $C$. Negative bills are refunds. A single reply does
not establish a probability. The premise of an odd bill comes from
the integer seam and the unit change in an odd transfer. This
comparison cannot establish charge quantization by assuming it.

## Why even a coherent turn cannot hide one bill inside another

The accepted hand receives opposite port turns in the two arms.
The sign keeps its price on a hold. On a move its price drops by
$C/2$. The work and tag measurements act on the other hand. The
seam phase commutes with readiness. After factoring out the price,
the only difference in the next reply comes from conjugating

$$
 D=\operatorname{diag}(1,e^\beta,e^\beta,e^{\beta\gamma},e^{\beta\gamma})
$$

by the two turns. On the upper pair this effect is scalar. On
the triplet each effect has the form $dI+(1-d)P$ with $d=e^\beta$
and $P$ the corresponding rank-one ground projector. The relative
turn angle is $\pi/3$. In the [geometric frame](../flight/certificate.py)
the ground weight on the turning projector is zero or $2/5$.
Thus the squared overlap of the two ground lines is $1$ or
$|1+(2/5)(e^{i\pi/3}-1)|^2=19/25$. The three port types exhaust
the 30 contacts.

On the plane of distinct ground lines write the two effects as
$A,B$. Their determinants are equal. Expanding
$B^{-1}=d^{-1}I+(1-d^{-1})P_B$ gives

$$
 \det(B^{-1}A)=1,\quad
 \operatorname{tr}(B^{-1}A)=2+4(6/25)\sinh^2(\beta/2).
$$

The eigenvalues of $B^{-1/2}AB^{-1/2}$ are $e^{\pm\eta}$.
Every other direction gives ratio one. The Rayleigh quotient
bound, applied after the common ready filter, therefore gives

$$
 |\log(m/h)-\beta C/2|\le
 \eta=2\operatorname{asinh}\!\left(\sqrt{6/25}\sinh(\beta/2)\right)
 =0.03062240903\ldots <\beta/2.
$$

The resulting error is at most 0.979918 work units. The
[Lean proof](Bill.lean) starts from the exponential inequalities,
proves closure under common nonnegative weights, then the log
bound and uniqueness among odd integers. Integration gives the
same inequalities for a distribution of earlier histories. Different
prices, signs and phases can mix if the bill is common. Pooling
different bills or selecting the two arms differently breaks this
inference. The turn calculation uses 160-bit enclosures and native
replay. The declared price response and pulse angle remain inputs.

**Tight control.** Undo the invertible first ready filter on
extremal generalized eigenvectors to prepare physical hands at 0.
With a true blank-edge bill of one the native replies give estimates
.020083 and 1.979917. Changing only the mathematical turn comparison
to $\pi/5$ instead of $\pi/6$ permits 1.151944 units of error,
enough to give the wrong odd integer. This tests the inequality.
The larger turn is outside Duet.

## 1 and 2a · Predict a different detector

Use independent copies of each source preparation, keeping its two
signs fixed within a panel. All edges start blank. Give every home
19 units and upper hand 4 except 11, which gets 11.5 and Duet's
standard opening hand. Put signs at 4 and 14 with their opposites
at 7 and 13 respectively. The probe at 11 is a double, repeated
separately as a vacancy. Every other home is single.

On matched successful questions make two laps per source on
4–0–1–2–3–4 and 14–19–5–15–10–14. Cancel at 4–7 and 14–13
respectively. Keep phase tag 4 for each new single, including
both singles after each cancellation. The program replays a positive
work branch. These are supplied, rare preparations. Flipping the
source signs on **fixed paths** leaves all loads for a given probe,
all reserves, all hand rays and every squared edge value equal.
Reversing the paths themselves can change the final reserves.
Earlier records and signed edge reports can distinguish the
preparations. Hide them from the predictor.

On separate copies follow the probe along each path below. Match
approved moves up to the last edge, then compare both approved
settings there. No earlier move on this path touches that edge.
The single left behind at each step is never needed again.
All moves clear the floor. For the final edge let $g=\pm1$ be the
change at its lower numbered home on a move. Solve
$C=(e+g)^2-e^2=1+2eg$ for the prior signed reading. Multiply by
the orientation of face 5 and sum the five contributions to obtain $F$.

| Probe path | Edge tested | Double's inferred cost |
| --- | --- | --- |
| 11–16–6–0–1 | 0→1 | 5 or −3 according to the sign at 4 |
| 11–16–6–0–1–5 | 1→5 | 1 |
| 11–16–6–0–1–5–15 | 5→15 | 5 or −3 according to the sign at 14 |
| 11–16–6–15 | 6→15 | 1 |
| 11–16–6–0 | 6→0 | 1 |

Changing the probe sign interchanges 5 and −3. Both probes give
the same $F$. The face operation predicts $W=\max(0,2|F|-5)$
units for its recipient on approval.

### Observer 15, before any probing

Use the untouched copy after cancellation. Require face 5 to be
the first subsequent question on all five lists at 0, 1, 5, 6 and
15. Other questions may occur away from them. With 25 entries
in 450 touching this set the address exposure is $1/18$. This
identifies the relevant face. A later arbitrary payment to 15 could
come from a different face.

On the matched question the initial ready probability at 15 is
$r=.419948634$ and the joint approval probability is $a=.010172021$.
Keep every refusal and recipient. The upper hand stays upper, so
on the very next question the prediction is
$r[1+a(e^{-\beta W}-1)/5]$. The replay sums all 32 answer masks
and five recipients. The last column includes address misses as zero.

| Source signs | $F$ | Units if approved for 15 | Next ready at 15 | Joint with address |
| --- | ---: | ---: | ---: | ---: |
| + + | −4 | 3 | .419802566 | .023322365 |
| + − | 0 | 0 | .419948634 | .023330480 |
| − + | 0 | 0 | .419948634 | .023330480 |
| − − | 4 | 3 | .419802566 | .023322365 |

### Resolution and scope

The four double-probe panels have a separate resolution experiment.
Draw 131,072 independent replies per approved setting from the
calculated conditional probabilities using aggregate binomial draws.
Propagate exact two-sided binomial intervals with total error .01
divided across the 40 rates. Include the worst possible turn at
each contact. All 20 intervals select one odd bill each and all
four payout sets are singletons. The calibration is treated as exact.
No long free histories were sampled in this experiment. The neutral
clock shift itself is a calculated prediction. The [earlier free
samples](BILL_ARCHIVE.md) lack the precision to pin down individual
bills by this comparison.

Unsigned energy alone misses a local conversion to spendable work.
Payment explains the clock shift completely. A causal gravitational
inference still needs independent clock and range calibration and
the same source in the gravity implication. This experiment supplies
neither the far-field law and strength of OW-20 nor gravitational
delay for OW-27.
