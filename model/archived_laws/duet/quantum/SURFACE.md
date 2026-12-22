# Can the neighbours recover observer 0's missing journal?

**Yes, for the cut containing just home 0.** Hide all five versions
at 0. Supply the neighbouring reports of 6, 1 and 4 through version
3. They determine every entry, local tick and first arrival through
version 4 at 0. A missing report from 1 can leave two different
answers at version 3, even with identical opening loads.

[H1](../../../candidate_laws/REQUIREMENTS.md#surface-records-and-three-dimensional-reconstruction)
· [Calculation](surface.py) · [Receipt](surface.json). Run
`python -m model.candidate_laws.duet.quantum.surface` from the
repository root. This checks finite positive branches of [Duet](../SPEC.md)
and reconstructs deliveries by its previous-version copy rule.

## 2a · A hidden particle history

Use the [outgoing payment preparation](../openwave/OUTGOING.md).
Home 0 begins empty, home 1 double, all others single. All prices are
six half-units, the signed edges are blank and all hands start at
$e_4$. Retain an ordinary strict 0–1 comparison with setting 1, work
3 and phase 4 at both homes. Home 0 next waits at a question on face
0, then pays 6. The other released half goes from 1 to 2 to 9 to 19.
Include a quiet 13–18 load comparison. All other readiness answers
in this example are ready. These are conditional outcomes of the free
law. The decoder is given neither the proposal sequence nor its length.

| Version at 0 | Newly recovered reports | All entries |
| ---: | --- | ---: |
| 0 | 0–1 strict, face 0 wait, 0–6 payment | 3 |
| 1 | 1–2 payment via 1 | 4 |
| 2 | 2–9 payment via 1 | 5 |
| 3 | 9–19 payment via 1 | 6 |
| 4 | 13–18 load via both 1 and 4 | 7 |

The recovered local tick labels are **1, 1, 2**. Predecessor references
put the wait after cancellation even though the clock has not advanced.
The version of delivery supplies no elapsed time at 0.

## 2b · What crosses the cut

The panel knows the opening, the contact addresses and the ordered
neighbours of 0. It records all three occupied import slots, including
empty pages. Each slot carries the neighbour's immutable prior version,
so a packet's earliest exit towards 0 is visible. Every packet names
its address, occurrence, setting, all participants, incoming and outgoing
loads, prices and signed edges, their predecessor keys, ticks, readiness
answers and any work and phase readings. This includes both ends even
when a comparison is refused and all five homes for a face. There are
no private random draws or simulated probability vectors in the input.

Let $J_i^r$ denote the packet set at $i$ after $r$ delivery steps.
Write $N=\{6,1,4\}$. Version zero holds the participant's own stopped
list. For **any finite activity history** on this L0 interface,

$$
J_0^0=\{e\in\bigcup_{j\in N}J_j^0:0\text{ participates in }e\},
\qquad
J_0^{r+1}=J_0^r\cup\bigcup_{j\in N}J_j^r .
$$

Every edge through 0 includes a neighbour and every face through 0
includes two. Thus the first equality recovers the complete original
list from outside witnesses. Consecutive questions at 0 are chained in
the predecessor references, so its local order is unique. The second
equality gives uniqueness at every subsequent version by induction.
The reader checks all 30 possible edge and 12 face witness sets and
compares every recovered packet to the withheld versions. It does
not order independent remote events. See the [separate shared-order
test](../openwave/HISTORIES.md).

## 1 · How the surface theorem applies

[The surface-interface theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L887)
concerns first versions and ordered suppliers of **origins**. In
[`Proofs.Interface`](../../unison/proofs/receivers/interface/Interface.lean#L149)
trace routes outwards from receiver 0. Use the other 19 homes as
the domain $U$. Its rim consists of 6, 1 and 4. On the supplied
symmetric delivery graph the root mark is $(0,3)$ and each rim
home has mark $(1,\mathrm{slot})$. The reader orders the slots
by the incident port labels 0, 1 and 5. Propagating the earliest
version and then least slot inside $U$ reproduces all 19 shortest
origin marks. Exactly the three seeds lack a predecessor attaining
their mark. This is the `Covers` condition for `necessary` and
`sufficient`. It uses the declared graph and an ordered panel.

Duet starts with shared packets. The first version for a packet is
the minimum over its participating origins. The code retains **all**
suppliers attaining that minimum. At version 4 either 1 or 4 can
supply the 13–18 packet. An ordered panel can choose 1. Duet's
union alone selects no unique physical winner. The packet proof
above also needs actual contents and attendance, beyond the routing
marks of the Lean result.

## What can be hidden?

Hold the opening and questions fixed. Change just the second home's
answer to wait at the indicated comparison. The checker compares
every retained packet and slot in both branches.

| Version being read at 0 | Available neighbours through the preceding version | Ambiguous answer |
| ---: | --- | --- |
| 1 | 1 and 4 | 0 paid 6 or 6 waited |
| 3 | 6 and 4 | 19 received the half from 9 or waited |
| 4 | 6 alone | 13–18 turned or 18 waited |

In the middle test, home 1 has the 9–19 packet at version 2. The
other two neighbours first get it at 3. Waiting another version
removes that ambiguity. In fact **any two** complete neighbour pages
at version 3 suffice for the terminal packet set. For every allowed
witness set at least two neighbours lie within three hops. The
three-seed necessity for origin marks does not imply three copies
are necessary for a final union of shared packets.

A larger cut can hide a comparison entirely. Hide 0 and 1 together
and expose every active report with any outside participant. Change
0's strict phase answer from 4 to 0. All exposed active reports can
stay identical, including the later payments and wait. The internal
phase differs. This control withholds later journal imports, which
could reveal it. Extending recovery to other cuts requires naming
their internal witnesses or exit records. The result assumes complete
neighbour pages at a specified horizon and provides no local test
that the experiment has stopped.
