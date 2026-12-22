# Why does a moving sign turn back?

**The last crossing predicts which directions the traveller may lose.**
When Duet has just charged for the crossing and no face has since
rewritten the edge, turning back is always affordable. In 336 free
launches, all 925 funding refusals under those conditions were on
the other two contacts. On the complete record the two participants'
balance changes and any intervening face repairs predict all 82
backward refusals in 7,060 jointly ready comparisons.

There is a return preference in the movements. It also shows up
among accepted holds. Once a contact is funded and both answer ready,
a rule that gives the last direction a further say in whether the
traveller moves has little room in these records.

[Reader](heading.py) · [Results](heading.json) · [Checks](test_heading.py)
· [Reverse bill and affordability proofs](Comparison.lean)
· [Earlier one-tick comparison](../RECOIL.md)
· [First launch and later positions](../radar/KICK.md)
· [Cost versus hold](../impulse/BIAS.md)

## 2a · Which way can the traveller go?

This is a retrospective comparison on the [ordinary Duet lottery](../../candidate.py).
Use the complete L0 sphere. A double starts at 0 and a vacancy at 13,
or the reverse on alternate launches. All other loads are single.
Start each hand at $e_4$, each price at 8.5 units and all writing
at zero. The [first 96 and next 48 launches](../frames/FREE.md)
and the [later 192](../radar/fresh.py) run freely through cancellation
and face settlement. The two lists from the same launch can be
dependent. No new sample was generated.

Follow each sign separately. If the last movement was from $i$ to
$j$, count every ready reply at $j$ from the next question, including
face and reserve contacts and a waiting partner. Count a movement on
the departing list and resume at its recipient after the shared
entry. Keep the previous direction through all holds and waits. Stop
on the common cancellation, including that reply. No sign or
displacement is assigned to later records.

Across both lists the homes recorded 87,492 personal questions,
68,787 approvals and 10,359 moves. Of the 672 signs, 670 moved
before cancellation. A previous direction is available for 64,792
ready replies and 9,689 actual moves. One shared question can
supply a reply to each sign.

Let the heading score $g$ at $j$ be $-1$ toward $i$ and $+1/2$
toward either of the other two neighbours. This is a centred
comparison of contact names. It also coincides with a projection
on three equally spaced tangent directions. Onward here means
either of those other contacts, even if it shortens some other
measured distance.

On a load offer call the setting that would move this sign to a
single neighbour the **move setting**. Use that designation before
knowing whether the neighbour answers ready or the expense is
affordable. The other setting is the **hold setting**. If the
neighbour has the opposite sign, an affordable joint decision
cancels under either setting.

| Outcome on a ready reply | Move setting, back / onward | Signed sum | Hold setting, back / onward | Signed sum |
|---|---:|---:|---:|---:|
| Funded with a single | 3,441 / 6,248 | −317 | 3,457 / 6,231 | −341.5 |
| Peer waits | 1,550 / 3,087 | −6.5 | 1,563 / 3,296 | +85 |
| Cancellation | 38 / 304 | +114 | 42 / 286 | +101 |
| Funding refused | 46 / 525 | +216.5 | 36 / 538 | +233 |
| Total | 5,075 / 10,164 | +7 | 5,098 / 10,351 | +77.5 |

For example, the movement sum of −317 plus the three missing
contributions of −6.5, 114 and 216.5 is +7. The dominant missing
contributions are onward contacts lost to funding and cancellation.
This calculation keeps both short and long delays. A pattern of
different wait durations alone cannot supply those missing contacts.

## 1 · Predict the missing directions

A question at the holder has 165 slots in a lottery of weight 1,200.
There are three edges with two load settings of weight 13 each
and two reserve settings of weight 2 each, plus three faces with
five payees of weight 5 each. The holder answers ready with the
same probability across slots given its preceding records. Until
it answers ready, no move, cancellation or price change can occur
at the holder. On its next ready reply each specified load setting
therefore has probability $13/165$, even when other homes have
changed in the meantime.

On each live ready reply score $g$ for a move setting and zero
otherwise. Before the address and answers are read, its conditional
mean and second moment given the preceding history are

$$
 \frac{13}{165}(-1+1/2+1/2)=0,\qquad
 \frac{13}{165}(1+1/4+1/4)=\frac{13}{110}.
$$

The same holds separately for hold settings. The sum of scores
for each setting accumulates zero conditional drift. A fixed
number of previous replies or a previously read crossing cost can
select a comparison before the next reply. Conditioning on the
entire future journey would not preserve this argument.

### Which return will be refused?

The rule below needs only the two balances going into the **last**
crossing, its orientation, subsequent changes reported at the two
ends, and whether an opposite sign is now present. It does not
require the original cost. Use spare halves above the three-unit
floor for prices. Work on edges is measured in whole units.

Write $e$ for the incoming integer in the fixed orientation of the
contact and $f=\pm1$ for its increment in the transfer $i\to j$.
It increases when the lower numbered home gains one load. A step
costs $C=1+2ef$ and leaves spare halves $a_j-C,a_i-C$ at $i,j$
respectively if their original balances were $a_i,a_j$.
Each endpoint pays $C$ halves after exchanging prices.

Until the sign moves again, only a face repair can change this
writing. Let $\Delta e$ be their net change on this contact.
Record the accumulated balance changes $D_i,D_j$ separately on
each home list **after** the crossing, up to the incoming return
request. The sign is still at $j$. A reverse transfer costs

$$
 (e+\Delta e)^2-(e+f+\Delta e)^2=-C-2f\Delta e.
$$

When $i$ holds the opposite sign put $s=1$, otherwise $s=0$.
Cancellation releases two more halves to each end. An ordinary
hold leaves both balances unchanged, and both settings require a
funded move. The original cost cancels from the comparison.
**At joint approval the request is refused for funding exactly when**

$$
 \min(a_j+D_i,\ a_i+D_j)<-2f\Delta e-2s .
$$

Thus with an intact writing after a positive charge, the reverse
bill is a refund. Even if both reserves have since fallen to the
floor the return is funded. After a refund, both balances initially
cover the reverse expense. Absent any rewriting, a later refusal
requires a decrease in at least one balance.

| Last crossing | Ready replies | Actual moves, back / onward | Refusals, writing untouched | Refusals, face intervened |
|---|---:|---:|---:|---:|
| Cost positive | 43,817 | 2,366 / 4,110 | 0 / 925 | 45 / 54 |
| Refund | 20,975 | 1,075 / 2,138 | 37 / 78 | 0 / 6 |

These refusal columns include both settings. The 45 and 37 backward
refusals establish that the reader can see a failed return. The
corresponding signed movement sums are −311 and −6. Grouping by
cost also selects earlier histories. The crossing costs arise from
the observed paths and were never assigned randomly in this test.

The [decoder](heading.py) reconstructs balance and writing changes
from the announced opening, the addresses, settings, ready masks and
recorded actions. Each settled account retains the opening total.
For every joint return it checks the prediction against the recorded
decision and recomputes the direct cost at the then-current price.
A face pays the named recipient and can separately change the link.
The following controls omit one or both **terms in the forecast**
while scoring the same reports.

| Forecast | False refusal | Missed refusal |
|---|---:|---:|
| Both changes | 0 | 0 |
| Set $\Delta e=0$ | 4 | 45 |
| Set both $D$ to zero | 15 | 45 |
| Omit both | 0 | 82 |

## 2a · Is a move more likely than a hold in a given heading?

Among the funded odd contacts, test the conditional rival

$$
 P(\text{move}\mid g,\text{history, funded, both ready})
    =(1+\beta g)/2,\qquad -1<\beta<1 .
$$

For $\beta>0$ the traveller favours continuing over turning back.
The native lottery has $\beta=0$. The log likelihood relative to
the fair rule, from the first line of the table, is

$$
 3441\log(1-\beta)+3457\log(1+\beta)
 +6248\log(1+\beta/2)+6231\log(1-\beta/2).
$$

The numerical region retaining at least one hundredth of the fair
likelihood is $[-.027971,.032860]$, rounded outwards. The fair
rule gains 13.76 natural log units over $\beta=-.05$ and 11.31 over
$\beta=+.05$. The [reader](heading.py) uses concavity and separately
bisects for the two crossings of $-\log(100)$.

For any fixed rival the successive ratios of fair to rival setting
probabilities have conditional mean one under that rival. At each
step eligibility and the heading precede revelation of the setting
in the probability calculation. No funded odd comparison belongs to
both signs. This gives a nonnegative likelihood martingale even
with history-dependent opportunities and stopping. A prespecified
ratio crossing 100 would have probability at most .01 under that
rival. The choice of comparison here is retrospective. The reported
region describes support within this model family on reused records.

| Launches or signs | Mean $g$ on funded contacts, both settings | Cluster SE |
|---|---:|---:|
| First 144 launches | −.02803 | .00727 |
| Later 192 launches | −.03906 | .00755 |
| Doubles | −.03379 | .00775 |
| Vacancies | −.03417 | .00718 |
| Both signs, all launches | −.03398 | .00530 |

For signed sum $N_i$ and count $D_i$ within launch $i$, the mean
is $u=\sum_i N_i/\sum_i D_i$. The descriptive standard error is
$\sqrt n\,\mathrm{sd}(N_i-uD_i)/\sum_i D_i$ with sample standard
deviation across $n$ independent launch streams. This keeps the
two signs, shared meetings and repeated opportunities together.

## 2b · Limit of the inference

The two homes identify a crossing by their shared entry. Later
observations belong to the new holder's clock. An ordering of
unrelated questions has no role in the comparisons. The checks
use the [archived settled runs](../frames/launch.py), with no
physical duration assigned to delivery.

At this resolution a traveller can favour returning even when the
lottery has zero heading bias. The result discriminates a direct
bias between accepted settings from the loss of available headings.
It leaves motion caused by a trail, changing partner readiness,
and longer correlations possible. Independent physical separation,
mechanical momentum and the [mass shell](../../../../../Lean/Geometry/MassShellKinematics.lean)
remain open. Counting backward transfers alone cannot calibrate
inertial rest energy or matter-wave dispersion.

~~~sh
python -B -m model.candidate_laws.duet.openwave.velocity.heading
python -B -m pytest -q model/candidate_laws/duet/openwave/velocity/test_heading.py
~~~
