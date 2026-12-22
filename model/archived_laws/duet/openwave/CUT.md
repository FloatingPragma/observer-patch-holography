# How far can the two load signs move?

**On the standard 20-home opening every balanced load preparation
settles almost surely.** Each vacancy and double disappears in a
shared comparison. After the last release the signed edge readings
also settle. Observers can keep exchanging reserve and turning
their hands. There is no final tick in this statement.

With less reserve the distinction is sharp. For a single opposite
pair initially $d$ contacts apart with zero edge readings, exactly
$d-1$ spare work units suffice for a path to cancellation. Below
that value there is no such path.

[Executable check](cut.py) · [Record](cut.json) · [Local instrument](../quantum/INSTRUMENT.md).
Run `python -m model.candidate_laws.duet.openwave.cut`.
All rates, fields and distances here are in the units of the finite
comparison.

## 2a · The cut reading and controls

Take homes 0 and 4 as a region. Home 0 starts vacant and home 1
double. The remaining homes start single. Put 19 units of reserve
at every home, with blank edges and the usual hand preparation.
Write $q_i=a_i-1$ for a local deviation. Read the change of the
signed edge label on each crossing, with the incidence sign of the
inside home. Given the opening, the observers can reconstruct the
current regional total on a consistent cut by

$$
q_R=q_R^{\rm opening}+\sum_{i\in R}(De)_i .
$$

Here $D$ is the signed incidence matrix. A moving deviation has
one sign until cancellation. An internal exchange cancels from the
sum. A face release adds a circulation and leaves the sum unchanged.
This is the finite [continuity identity](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L181)
with the initial offset retained. The [absolute rim reading](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L350)
needs the appropriate initial flux.

Follow a positive branch on face 0–1–2–3–4. A vacancy moves 0 to 4
and a double moves 1 to 2. The vacancy then moves 4 to 3 and meets
the double on 2–3. The regional total begins at −1. On 4's second
tick the vacancy crosses out, the total becomes zero and the net
outward-oriented incidence reading is +1. Cancellation outside
the region leaves it unchanged. A subsequent face release reduces
the edge cost from four to one and preserves that flux. Reversing
the two load signs reverses the flux. With all singles it stays zero.
Reading the late flux alone as a surviving particle would misidentify
a record of the opening.

**2b · Event matching.** The first two transfers are independent.
The observers use each contact's two ticks and compare the five
incoming edges on their shared face question. They need no order
between those first transfers. The like controls put two equal
deviations on 0 and 1. Both settings keep both loads. Interchanging
unobserved identity labels gives the same load records. The opposite
pair can be followed by sign up to cancellation. An assignment of
individual identities to two equal signs needs more information.

## 1 · Exact threshold for a single pair

Before the first strict repair the load cost stays two. Thus the
spare work above the reserve floor must cover $\sum e^2$. Let $\phi$
be distance from the initial vacancy. Its difference on an edge has
magnitude at most one. When the two deviations become adjacent,

$$
\sum e^2\ge\sum |e|\ge|\phi^\mathsf T De|\ge d-1 .
$$

The last inequality compares the initial distance $d$ with a final
difference of at most one. Integrality is essential. For sufficiency
send the vacancy along a shortest path until adjacent. Give the
travelling vacancy $d-1$ spare halves and each intermediate single
one half. An odd exchange on a new edge consumes one half from each
participant. The vacancy carries its remaining budget to the next
contact. On the last edge strict repair is affordable even at the
floor. Directed reserve transfers can first assemble this allocation
from any distribution of the same surplus. The executable checks
both signs and all 19 destinations from 0. The argument holds for
every starting home. Reachability at the threshold gives a positive
path. The [encounter proof](ENCOUNTER.md) establishes almost-sure
settlement at that threshold for every pair on L0.

## 1 · Why every standard balanced opening settles

Start with total load 20, zero signed edges, $Q=19$ at each home and
arbitrary allowed hands. Let $C$ contain the 12 oriented face cycles.
Whenever a face can release, give it an all-ready comparison. Each
release lowers a nonnegative integer edge cost. At stability
$|(C^\mathsf T e)_f|\le2$ on every pentagon.

The checker orients the face columns consistently, verifies $DC=0$
and uses exact positive pivots to show the nonconstant eigenvalues
of $DD^\mathsf T$ and $C^\mathsf T C$ exceed $3/4$. The constant
directions are null, so the two orthogonal edge spaces have dimensions
19 and 11. They exhaust the 30 edges. Since $De=a-a^{\rm opening}$
and each load changes by at most two, a stable field satisfies

$$
\tfrac34\|e\|^2\le\|De\|^2+\|C^\mathsf T e\|^2
\le 80+48 .
$$

Thus the integral edge cost is at most 170 and each edge magnitude
at most 13. Load cost never increases. Of 320 initial spare units,
at least 150 are available after stabilization. A comparison changing
one label by one can increase the edge cost by at most 27. Funding
both ends with 13.5 units each above the floor permits either choice.
Reserve offers can do this along any connected routes without moving
the loads or the field.

Choose a closest opposite pair. Every interior home of a shortest
path between them is single, or there would be a closer opposite
pair. A funded move towards the partner reduces minimum separation.
An adjacent strict repair reduces the number of pairs. Stabilize
faces again whenever needed. Repeating these two decreases gives
a finite path to all singles from every reachable classical record.
No spanning tree restricts the chosen path.

There are only finitely many classical configurations at the fixed
budget. Path lengths therefore have a uniform finite bound. Every
required proposal has positive fixed weight. A ready answer has
probability at least $\exp(-Q_{\max}/16)>0$ with $Q_{\max}$ bounded
by total price. This bound holds for every prior hand history and
one can sum every subsequent detector outcome. Thus each bounded
block has a uniform positive chance of completion. The probability
of never completing is zero. The [delivery proof](HISTORIES.md)
applies to each finite journal after a specified cut. Neither a
deterministic deadline nor a native completion signal follows.

**Scope for OW-01 and OW-08.** These are conjugate readings in the
signed-load dictionary. The alphabet itself sets their integer
values. To identify electric charge, compare the cut with an
independent electric response, including a test sensitive to a
fractional alternative. The [outgoing work](OUTGOING.md) still
needs a radiation comparison before it can identify annihilation.

The [two-gate test](SPLIT.md) now measures the transported unit
from probe motion, payments and a phase comparison on a closed cut.
Its half-strength control changes the input of the detector.
An absolute electric reference still needs independent evidence.
