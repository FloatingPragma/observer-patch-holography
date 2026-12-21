# When a sign goes forward and net work goes back

**A sign moves from 6 to 15. The net work entering the region
of 15 and 10 can be −1, zero or +1 on that same move.** Three
other homes check the amounts by collecting the reserves after
the sign meets its opposite. The traveller gives the same work
detector probabilities in all three cases. Adding four ready
ticks changes those probabilities while leaving the payments fixed.

[Calculation](cut_current.py) · [Receipt](cut_current.json) ·
[Calibration](PAIR_ENERGY.md). From the repository root run
`python -B -m model.candidate_laws.duet.openwave.cut_current`.
These are predictions on rare selected records in Duet work units.

## 1 · The cut prediction

Write $s_i=a_i-1$ for a departure from single load. Use the
separate 0–6 calibration of one unit per sign from a pair release,
one unit for writing a blank edge to magnitude one and the price
slope $\beta=1/16$. Count half of each incident edge at a home.
The inventory above the reserve floor is

$$
 E_i=Q_i-3+s_i^2+\tfrac12\sum_{j\sim i} e_{ij}^2.
$$

When a load comparison moves a sign or cancels a pair, the two
carried reserves exchange ends. The arrival pays the change in
its load cost and half the change in squared edge reading. Thus
the new reserve plus load cost plus half *that* edge at $j$ equals
the old such sum at $i$. Other incident edges are unchanged.
The energy change at $j$ is therefore

$$
 J_{ij}=Q_i-Q_j+s_i^2-s_j^2,\qquad J_{ji}=-J_{ij}.
$$

Read the reserves **before** the contact. Use zero current on a
hold or skipped question. A reserve payment has its own separate
current of half a unit. The present histories have no face releases.
A releasing face would need its own balance among five homes.

## 2a · Move and stop on one set of records

Use the [stop experiment](STOP_ENERGY.md) with a sharp ground
hand at 0, every other hand $e_4$, a sign at 0, its opposite at
10 and blank edges. Repeat for both signs. Let $x$ take the values
$-1/2,0,1/2$. Open the four homes at

$$
 (Q_0,Q_6,Q_{15},Q_{10})=(4.5+x,3.5,5-x,3).
$$

All other homes have reserve 3. The total bill is fixed at 66.
Match the two successful moves 0→6→15, then a strict encounter
at 10–15 on setting 0. Keep work 3 and phase 4 at each new single
on the way. All participants are ready. On a second timing,
immediately after arrival at 6 insert four 0–6 questions on which
0 waits and 6 is ready. There is no turn on these questions.
Through the stop, 0 and 10 each have one ready mark and 15 has
two. Home 6 has two or six. Home 0 records each inserted wait.

Each of the regions $\{6,15,10\}$, $\{15,10\}$ and $\{10\}$ has
one incoming load contact on this route. At the middle crossing
the reserves are $4+x$ and $5-x$, so the incoming work is $2x$.
The boundary event at 10 is a cancellation. Both signs cost one
there and the incident current is just the reserve difference.

| Opening at 0 | Into 6, 15, 10 | Into 15, 10 | Into 10 | Halves to 14, 5, 16 |
|---:|---:|---:|---:|---|
| 4 | 1.5 | −1 | 0 | 1, 1, 4 |
| 4.5 | 2 | 0 | .5 | 2, 1, 3 |
| 5 | 2.5 | 1 | 1 | 3, 1, 2 |

### Three collectors

After the stop keep work answers 1, 3 and phase answers 1, 4 at
10, 15 respectively. Ask for four payments from 10 to 14, two
from 15 to 5 and five from 6 to 16. Count empty attempts. Between
these lists ask for 10→15 and then 15→6 respectively. Both are
empty. Consecutive contacts now share a participant. Require both
ends ready throughout. Each collector checks the number of halves
$n$ through its own payments, a final empty attempt and the
predicted ready probability $\exp[(\gamma-3-n/2)/16]$ on that
last question. The receipt retains all three rates.

For a region $F$ in the table, let $N_F$ count the halves its
homes pay to the collectors. Let $S_F$ be the opening reserve
above the floor and $B_F$ the final sum of half-incident edge
costs in that region. Each region started with the opposite sign
and ends with none. All its donors have paid down to the floor.
Thus the prediction from the incoming contact is

$$N_F=2(J+S_F+1-B_F).$$

Subtract successive nested totals to predict each collector.
Conversely their records recover all three currents without the
reserves measured at the crossings. In the first arm the assigned
sign alone would carry +1 through the middle cut and predict six
halves for 14 and 5 together. They receive two. Four halves go
to 16 on the other side. The calculation repeats all twelve
comparisons of sign, timing and opening.

### Can selection or the work detector explain the reversal?

Keep every opening attempt in the denominator. Match each
participant's list through its last required contact. Use the
[pending participants](CURRENT.md#matching-the-local-records) at
each step. Even through the stop the address test protects the
future collectors. These rates refer to that protocol. Every
unmatched trial scores zero.

Before selecting the stop tags or later collection, the chance
of work 0 at 10 given the stop is .63948427 for an incoming double
on all three immediate transits. After the four additional marks
it is .64443148. For the vacancy the corresponding readings are
.62746163 and .63026944. Changing price rescales the whole ready
operator by a scalar. All the waits here are at one fixed price.
Thus changing $x$ leaves the normalized tag distributions
unchanged. Extra ticks at 6 change the score weights and relative phase.

Even the complete immediate records through collection have the
same probability across $x$, namely $2.907\,10^{-38}$ for the
double and $2.986\,10^{-38}$ for the vacancy. Sum the coefficients
of $x$ in the prices at the required ready answers.

* The first move contributes 1, the second 0 and the stop 1.
* The four 10–14 questions each contribute 1 across both ends.
* The 15→6 empty attempt and five 6–16 questions each contribute −1.
  All other payment questions contribute zero.

With $m=0$ or 4 extra ready marks at 6, the ratio to $x=0$ is
$\exp[-(2+m)\beta x]$ through arrival at the stop, and
$\exp[-m\beta x]$ through collection. The verification checks both
ratios within $2\,10^{-12}$. These are branch probabilities.
No direct sample of such rare histories is claimed.

## 2b · Which direction survives a change of convention?

If the fraction of the new 6–15 edge cost assigned to the region is
$u\in[0,1]$, the central current shifts by $u-1/2$. Assigning
$1+cs$ per sign instead of one would also shift it by $cs$. The
pair release alone cannot distinguish that offset. Average over the
two signs at each $x$. Even allowing a different edge fraction in
each arm, the two extreme currents remain opposite. The zero in
the middle uses the equal split.

Use the [three slow directions](../geometry/ball.py#L17) reconstructed
from a separate contact archive. Let $X_i$ denote the unit bearing
of home $i$. For arbitrary weights $f_i$ the balance from opening
through the stop gives

$$
 \sum_i f_i\Delta E_i
 =\sum_{i\to j\ {\rm along\ route}} (f_j-f_i)J_{ij}.
$$

Take the four local records at the end of the transit, before
the payouts. Home 0's last reported reserve is already at the floor.
The collectors determine the other three surpluses. The left side
uses their amounts, the two lost signs and the three written edges.
The right side uses the incoming prices on the three moves. Other
homes are excluded from this four-home comparison. Its records
can be joined without assigning distant events equal times.

The first moment $f_i=X_i$ agrees in all three components. Along
the unit vector $n$ from bearing 6 to bearing 15 its projection is
−.382852, .551320 or 1.485493 in order of increasing $x$.
Uniformly spreading each edge cost on its straight chord would
give the same first moment.

For $f_i=(n\cdot X_i)^2$ all three endpoint balances give
−.309017. Assign each new unit uniformly along its chord instead.
Integrating the quadratic reduces the left side by
$[n\cdot(X_j-X_i)]^2/6$ per edge. The three reductions are
.008105, .084881 and .008105, giving −.410109. A description
using uniform lines therefore needs an additional internal
transport term to agree with the measured endpoint transfers.

**Extraction control.** In a separate match undo the second
passage before the stop. On the written edge each carried price
recovers exactly half a unit. This measures where the refund is
paid. A distributed store that moves work to the ends on withdrawal
still fits. No interior probe measures a spatial second moment.

**G3, OW-02, OW-08 and OW-30.** A fixed positive momentum parallel
to the sign's motion cannot explain this *total* current under
a common positive conversion. An opposing flow is measured.
A body momentum after separating all other flows remains possible.
The [mass shell](../../../../Lean/Geometry/MassShellKinematics.lean#L52)
needs calibrated frames and a mass. A physical range, a shared
proper time, stress on proper balls and an independent momentum
measurement remain open. See also [paired departures](PAIRED_EXITS.md).
