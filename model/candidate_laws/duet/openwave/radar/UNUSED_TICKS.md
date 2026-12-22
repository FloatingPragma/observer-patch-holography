# How long was the half unit away?

**22 of the 26 released trials have an identifiable return through
eligible homes.** On the withheld clock setting the senders counted 63
ready replies. Relays counted 56 while they held the payment. Occupation
slows those clocks. After calibration the excess is 5.22 sender ticks
over all 22 trips, consistent with zero. Under the free lottery the
**mean** excess on these clocks is exactly zero for each selected route.

[Reader](unused_ticks.py) · [Releases](order_clock.json.gz) ·
[Opening and stopping rule](ORDER_CLOCK.md) · [Individual legs](FLIGHT_LEGS.md)

## 2a · The same payment at successive observers

Replay both controlled orders, all retries, the undo meeting at 3–4 and
all subsequent free questions through home 3's stopping record.
Restrict the *route* to the 17 homes outside 2, 3 and 4. Call them G.
Use this rule before looking at either clock setting.

1. A sends its only spare half to an empty neighbour, then stays empty
   until that same half returns. Each relay also receives into an empty
   reserve and pays its single half forward at its next change of price.
   Empty means at the floor. Use the two participants' matched transfer
   records. A second deposit, including a face payment, breaks the trace.
2. Select at most one round trip per release. Prefer the greatest
   contact distance reached from A, then the most transfers, then the
   lexicographically first route, then the earliest departure on A's
   own outgoing transfer list. Use all contacts to define graph distance.
   No assignment of hours or lengths enters this choice.
3. At A take the load contact with its lowest numbered G neighbour.
   At each relay do the same, skipping A's chosen contact. Every G home
   has at least two G neighbours. Count A's questions on this contact
   strictly from departure to return. Count the relay's questions on its
   contact strictly from receipt to payment on each visit. Also count
   each observer's own ready replies, including those when a partner
   waits. Add the visit counts. Retain zeros. Read setting 0 as a
   reference and reserve setting 1 for comparison, with no fit to 0.

There are 55 transfers. Eighteen trips reached distance one, three
reached two and one reached three. Releases 8, 11, 18 and 20 had no
eligible return (numbering from zero). In release 25 the route was
17→7→16→11→10→11→12→17. On setting 1, observer 17 counted 12 ticks
and the six relay visits contributed 7. A long route alone cannot
establish a flight time.

## 1 · Why the choice of return leaves a fresh clock

On this [opening](MATCHED_ORDER.md) only homes 2, 3 and 4 can have
triplet support after cancellation. In particular the move to 4 undoes
the displaced single's net turn there, giving tag 4 at 0. Every G hand
remains in the upper doublet D. At price $Q$ its ready probability is
$\exp((\gamma-Q)/16)$ with $\gamma=(3+\sqrt{5})/2$.

Every load is single now. A G–G load comparison can rotate an upper
hand, but preserves its sector and changes no price, load or link.
All later passive probabilities at that hand are independent of its
upper orientation. These questions cannot touch 3 or change its stopping
decision. A fresh phase analyser would require a new proof.

Delete the 23 G–G load contacts in both settings from the list of
questions after the meeting. Marginalizing their replies leaves the
lottery renormalized on the other questions. Retain their complement
including the decision at 3. This shorter record determines the route.
Do not condition on the original row numbers, omitted outcomes or
version gaps. The number of insertions before each retained question
is geometric on the nonnegative integers with success probability
$1-46(13/1200)$. Conditional on this shorter record, the inserted
labels in each gap are uniform, independent draws from 46 choices.
Their answers still depend on the prices. This use of the lottery in
the proof assigns no elapsed time to a row index.

In every gap inside the trip there is one current relay. For either
fixed setting the two selected contacts are distinct with equal weight.
At A the price is 3. At the relay it is 3.5. The ready probabilities
are therefore $d$ and $dz$, with $d=\exp((\gamma-3)/16)$ and
$z=\exp(-1/32)$. Both stay fixed throughout each relevant gap.
Conditional on one of the two selected ready replies occurring, its
sender probability is $1/(1+z)$ regardless of the gap or relay.
This also holds across repeated visits and copies.

Let $A,B$ count the sender and pooled relay replies. Conditional on
their total $n$, $A$ is binomial with parameters $n,1/(1+z)$.
In particular $E[A-B/z\mid n]=0$, even after selection on the
retained records. For questions alone replace $z$ by one and condition
on the question total instead. The two tests share records.

## 2b · Which delays could the instrument detect?

| Setting and count | Sender | Relays | Expected sender given total | Two-sided p |
|---|---:|---:|---:|---:|
| 0 questions | 40 | 56 | 48.00 | .1253 |
| 0 ready | 38 | 55 | 47.23 | .0699 |
| 1 questions | 65 | 56 | 60.50 | .4672 |
| 1 ready | 63 | 56 | 60.43 | .7047 |

For a sensitivity check let the relative sender exposure be $r$,
so the conditional sender probability is $r/(r+z)$. Inverting the
two inclusive binomial tails at .025 each gives a 95% interval
**[.748, 1.592]** on the held-out ready count, rounded outwards.
Equal exposure fits. Double exposure gives $p=.00150$.
As a positive control, count **both** settings at A and only 1 at
the relay. The same archive gives 101 against 56. This time the
interval is [1.248, 2.469], with $p=.000842$ at equal exposure and
$p=.4665$ at double. This is a change of instrument on existing data.
The interval describes constant relative exposure on that sampling
model. It is neither a speed measurement nor a bound on all delays.

If these calibrated elapsed counts were unbiased on the selected trips
for additive times in a common frame, a strictly positive mean flight
time left over after residence would contradict the exact identity.
The archive alone lacks the precision to resolve small excesses. Other
calibrations, signals involving many payments and travel defined by
independent wave arrivals remain open. This comparison supplies no
mass, common light speed, spatial dimension or gravitational response.

From the repository root run

```
python -m model.candidate_laws.duet.openwave.radar.unused_ticks
```
