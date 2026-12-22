# A moving unit and a stationary memory

## 2a · What reaches the next observer?

On the [20-home sphere](../SPEC.md) put one extra unit at tab 6 of
home 0. Call this address 0:6. A holder is one tab of one home.
Start all payment counts at zero. Leave every question, refusal and
choice of direction to the existing service. Supply no later offers.
Use the following opening balances, with all others zero.

| Opening | 0:6 | 0:10, the target | 0:2, compensation |
|---|---:|---:|---:|
| Opposite | +1 | −1 | 0 |
| Vacant | +1 | 0 | −1 |
| Like | +1 | +1 | −2 |

Use streams 202612220000 through 202612220255 on each arm.
The opposite and like arms were selected first. The vacant arm
is a follow-up using the same draws. These are matched controls.
An all-zero opening sends nothing.

After settlement, observers 0 and 19 each receive every page.
[Check both copies](../readings.py) of each payment using its two
addresses, incident versions and balances. Start at the funded
holder and follow that holder's next outgoing payment to the named
recipient. Include every refused attempt. No observer needs a
scheduler timestamp. These are records of earlier activity available
at delivery. Neither witness has real-time access to the other pages.

The [reader](release.py) uses each holder's own words and joins each
receipt to the subsequent departure. It counts local attempts $W$,
first-pair approvals $Y$ and first-column yeses on the first attempt
of a visit $X$. When combining these clocks, sum over successive
holders of the unit. This is a specified chain of local observations.
A physical time unit and a conversion between resting and moving
clocks remain open.

## 1 · Survival and a perturbation that breaks the trace

In the opposite opening, one holder is positive and one negative.
A refusal preserves both. An approved payment debits the only
positive holder. A vacant receiver becomes the sole positive holder.
At the deficit both deviations disappear. These exhaust the outcomes
by the [payment rule](../candidate.py). Induction proves a unique
trace with exactly one mobile unit, no division and no residual
positive amount anywhere else, until the first encounter. The
negative address never sends. The same induction applies if the
address tie rule is reversed. On a finite connected graph with
independent draws, the encounter occurs almost surely.

For a quantitative check, count paths avoiding 0:10. Start with one
path at 0:6. At each payment replace the count at each address by the
sum over its twelve neighbours and set the count at 0:10 to zero.
Divide the sum by $12^n$ after $n$ steps. Each finite visit eventually
pays and the destination choice is independent of refusals. This gives
the survival probability without any fitted lifetime.

| Paid transfers $n$ | Probability still moving | Moving among 256 |
|---:|---:|---:|
| 3 | 1 | 256 |
| 12 | .98779 | 256 |
| 32 | .93510 | 240 |
| 64 | .84132 | 218 |
| 128 | .67653 | 175 |
| 256 | .43714 | 111 |
| 512 | .18251 | 41 |

The trials give 79,348 transfers in total, including the final ones.
These windows are nested. The exact prediction is the count above,
and the finite frequencies have sampling variation. For example,
the predicted standard deviation at 32 transfers is about four
survivors. Reaching the deficit always ends this trace.

The like preparation introduces a second positive holder. Until any
marked tab receives the moving unit, the other positive holder cannot
send because the ordinary holder has priority. At the target the two
units can merge. No assignment of ancestry to their later payments is
assumed.

## 2a · Three responses to the same arrival

In all 256 coupled triples the route and clock words through the first
arrival on any tab 2 or 10 agree. The hidden preparation differs and
the destination balance can differ on that receipt. Five triples
arrive first at the exact target 0:10. The first of them, stream
202612220042, takes 39 transfers. It accumulates 39 first-column
ticks, 40 first-pair approvals and 40 attempts.

| Receiver's comparison at 0:10 | Opposite | Vacant | Like |
|---|---:|---:|---:|
| Incoming balance before credit | −1 | 0 | +1 |
| Balance just after credit | 0 | 1 | 2 |
| Balance on its next send | No send | 1 | 2 |

All five give the same three responses. Inspect both participants'
copies and the receiver's next version in
[the full first example](contact.json.gz), a compressed JSON array
in table order. Each arm runs through settlement. In the opposite
arm the last payment exhausts every positive account. No later
attempt can carry a radiation measurement. The observers do receive
copies of the event during delivery. Simple absorption predicts
all these results. No energy calibration, matter–antimatter symmetry
or radiative identification follows from signed arithmetic.

## 2a · Does a traveller bring its age?

Count the first attempt of each visit in the opposite arm *before*
using the replay check that requires a fresh holder to pay immediately.
The [second reader](control.py) accepts a first refusal.
It sees 32,352 first visits without a single delay. Of 18,883 second
visits, 519 start with a refusal. A local previous payment count
$k$ gives a delay probability $1-(144/(144+k))^4$. For second visits
this predicts 515.55 delayed starts on the observed routes. A full
reset on each visit would give zero.

Now attach this same slowdown to the unit's total prior transfers
$m$ and keep the uniform routing. Conditional on all paid routes, at
the $j$th newly visited sender (numbering from zero) $m\ge j$.
The chance of no fresh delay is at most

$$
\prod_{\rm trials}\prod_{j=0}^{F-1}
      \left(\frac{144}{144+j}\right)^4 < 10^{-22908},
$$

where $F$ counts distinct senders in that trial. This compares a
particular portable clock to the observations. Other carried
information remains possible. A unit moving between accounts with
their own memories fits. The result establishes no persistent
internal phase of the unit.
