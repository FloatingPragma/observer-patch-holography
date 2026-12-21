# How much of a route survives a shared record?

**Three circuits each way in different orders leave ten independently
readable real components in the probabilities of later records.**
At the comparison all five homes agree on the same loads, signed
edges and prices. The vacancy has taken the same number of ready
ticks and has the same sequence of bills. Counting turns or net
winding cannot reproduce the later probabilities.

[Calculation](circuit_memory.py) · [Table and prediction](circuit_memory.json) ·
[Paths and notation](CIRCUIT_CLOCK.md). Run
`python -B -m model.candidate_laws.duet.openwave.circuit_memory` from
the repository root.

## 1 · Preparation and matched records

Use the [circuit opening](CIRCUIT_CLOCK.md) with **different hands**.
Give the vacancy at 3 Duet's opening hand, the equal superposition
of the first and fourth original axes expressed in the score frame.
The triplet part $t$ has squared norm $1/2$. Give every other home
$e_4$. For a calibration replace the hand at 3 by $e_4$ too.
There is no final transfer to 8.

Keep the strict 0–1 repair at setting 0, then concatenate two
six-circuit words $x,y$. Each contains three positive and three
negative circuits, so there are 20 choices per half. Keep **every**
required ready tick, work tag 3 and phase tag 4 at each newly
received single, including both at the strict repair. All those
conditions enter the probabilities. The spectator singles return
to $e_4$ on the selected tags. At each stable face marker the
ledger is restored and the vacancy is again at 3. This statement
concerns the response to continuing the matched lists. An observer
given the past journal separately could just read the earlier word.

## 2b · Which probabilities can be compared?

At the sixth stable marker all five lists share an event. All
operations of the first word precede it or end there. The next
word starts on those same lists after the marker. The traveller
has counted 72 ready ticks in each half. These are local records
and supply no duration in physical units.

Write $P(x,y)$ for the **joint probability of these lists**,
including the prefix. For the $e_4$ control write $P_D(x,y)$.
No outcome in the second half is imposed as a normalization
condition. Unobserved disjoint questions sum out because the
outside has no transferable reserve or signed edges and cannot
move the other sign. Through each stable question, every member
of the ring has a pending record. The next setting weight is
therefore its proposal probability divided by $3/8$.

The [order calculation](ring_locality.py) finds six compatible
orders for a positive circuit and two for a negative one. Only
disjoint operations may be interchanged and these commute.
The initial strict repair precedes both routes. Thus the setting
weights multiply over the cut. All selected detector answers on
the other hands also factor across the cut. An upper-only
traveller has a readiness probability independent of orientation
at fixed price. Accordingly $P_D(x,y)$ is a strictly positive
row factor times a strictly positive column factor. Forming
$H_{xy}=P(x,y)/P_D(x,y)$ preserves rank. Dividing by an arbitrary
joint success probability would not have this property.

## 2a · A finite bound on the memory

Use $B_w$ for the triplet block of $A_w$ in the
[clock calculation](CIRCUIT_CLOCK.md). After division by the upper
amplitude the doublet evolution is unitary. Link phases are scalar
on each block. The ratio is

$$
H_{xy}=\tfrac12+\|B_y B_x t\|^2
      =\tfrac12+\operatorname{tr}(E_y v_x v_x^\dagger),
\qquad
v_x=B_x t,\quad E_y=B_y^\dagger B_y .
$$

A Hermitian three by three matrix has three diagonal entries and
three complex off-diagonal entries. Pair their nine real coordinates
by the trace, doubling the off-diagonal terms. Add the doublet weight
$1/2$ in the first factor and the scalar 1 in the second. This
proves rank at most ten. The program uses the [port frame](current.py)
with 45-decimal interval arithmetic. It eliminates columns separately
on the prefix rows and on ten selected suffix rows, accepting each
pivot only if its enclosure excludes zero. Both factors span all ten
coordinates. Thus the product has **rank exactly ten**. In the
upper-only control the normalized table consists of ones and has
rank one.

A model that passes *all* information about the earlier word through
a quantum system of dimension $d$ must factor these joint
probabilities through $d^2$ real Hermitian coordinates. Thus $d\ge4$.
Three triplet levels and one scalar upper level suffice at this
cut. Discard the unseen inter-block coherence and retain the trace
of the upper block. Every tested continuation has the same
probability after that compression. A classical account through
finitely many mutually exclusive memory states needs at least ten
states by the same rank argument. These bounds require counting
any stored flag, correlated side information or forwarded records
available to the continuation. A three-level device with a
separate classical flag is a different accounting. The result
does not imply a microscopic four-level particle or exclude a
continuous classical account.

## A prediction from ten other readings

For $x=$ `+++---` withhold the suffix `++--+-`. Express its effect
in ten independent suffix effects, chosen by the effects alone.
The program replays those ten native joint comparisons with their
controls and applies the same coefficients to the observed ratios.
It predicts **0.50000005728602**. Direct replay gives
**0.50000005728592**. These values agree to rounding. The replay
computes branch probabilities and sums the compatible orders.
The base-ten logarithm of the actual matched probability in this
last comparison is about **−477.061**. The rank certificate uses
interval pivots independently of this numerical check. No feasible
frequency estimate at that precision is assumed.

This recovers the [ten components of a surviving sign](CARRIED_CURRENT.md)
with a fixed preparation and balanced paths around a recurring
source. The [25-component comparison](CURRENT.md) uses a different
preparation and a final cancellation. Here cancellation is unavailable.
Faithful reversible control of all port responses, a physical rest
frequency and a magnetic or radiative interpretation remain open.
