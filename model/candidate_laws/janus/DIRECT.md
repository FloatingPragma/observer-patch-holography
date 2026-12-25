# Can the opening determine every repair directly?

**Yes for Janus with its fixed questions and private probes.** Three
comparison signs per author suffice to calculate every decision. Keep
one further sign per comparison and the questions to reconstruct every
public page. An observer can do the inverse once the pages arrive.

[Rule](SPEC.md) · [Direct calculation](direct.py) · [Five replays and controls](records/direct.txt) · [Consensus order](FIELDS.md#consensus-order)

## A direct calculation

Write $s(a,u)=\operatorname{sign}(a\cdot u)$. Fix one home, its opening
$p_0$, the ordered questions $q_1,q_2,q_3$ and poles $u_1,u_2,u_3$.
Put $q_0=p_0$ and $w_0=1$. Compute these quantities independently for
each slot from the opening tape, before any answers arrive.

$$
y_k=s(q_k,u_k),\qquad c_k=s(q_{k-1},u_k)y_k.
$$

The actual incoming direction is $w_{k-1}q_{k-1}$. Reversing it reverses
its sign against any pole. Hence $w_k=w_{k-1}c_k$, giving

$$
(w_1,w_2,w_3)=(c_1,c_1c_2,c_1c_2c_3),\qquad
(x_k,q_k,y_k,w_k)=(w_k y_k,q_k,y_k,w_k).
$$

A negative $c_k$ means the **two successive requested directions**
disagree at the new pole, using the opening direction for the first
pair. A negative $w_k$ means the **actual reports** disagree. The latter
occurs when an odd number of factors through slot $k$ are negative.
For example, $(-,-,+)$ produces $(-,+,+)$.

The [Lean calculation](Certificate.lean) verifies the antipodal sign
and both directions of this one-step identity. This is a direct solution
for every legal tape. All authors can be
evaluated independently. At fixed contacts, copy the indicated prefixes
to build seals. Select the seals in the appropriate contact ball to
answer a later delivery query. The [settlement proof](SPEC.md#settlement)
establishes that local execution gives exactly these answers. The
formula saves a search over schedules. It does not remove the cost of
obtaining the inputs, finding the ball or delivering and storing records.

## What an observer can recover

From an ordered triple of signed pages the observer can recover
$c_k=w_{k-1}w_k$ and read $q_k,y_k$ directly. Thus there is an exact
inverse on the public data. It needs neither a total order of authors
nor a list of scheduler steps. Distinct private poles or openings may
give the same page. In [96 launches](records/results.json), only four
complete histories occur when the rest of the preparation is held fixed.

The [direct check](direct.py) compared every computed seal with the final
book of every receiver, including the receipts containing earlier replies.
It also inverted every author's pages. For seeds 321 and 881 the books
contain 27 and 26 disagreements out of 60 on 20 homes, and 110 and 114
out of 240 on 80 homes. At seed 20261224 observer 79 receives 120 out
of 240 at v15. All are exact finite counts.

**How much information does the journal need?** Fix the opening 0
and the questions $(1,0,1)$. Consecutive directions are oblique. Each
slot then permits all four choices of $(c_k,y_k)$ by the
[page law](MEASUREMENTS.md#the-full-page). The probes are chosen
independently. The inverse gives exactly 64 possible triples of pages
and eight possible decision strings. [Enumerating all 1,728 pole triples](test_direct.py)
checks both counts. A lossless fixed-length index needs six bits per
author in this example, three for the decisions alone. This bound is
for arbitrary permitted probes at fixed settings. It excludes storage
of the questions, addresses and copies. A shared seed restricts the
set of tapes and changes the storage question.

## Two controls on the same contacts

**2a · Observer 19 at v9.** Use the 20-home seed 321 and override
only home 0. Set $p_0=0$, questions $(1,0,0)$ and poles $(0,0,0)$.
Change only the second pole to 10. Comparing each question independently
against the *opening* gives $(+,+)$ in all three slots for both tapes.
The delivered decisions are $(+,+,+)$ and $(+,-,-)$. Even those six
initial reports miss a distinction that the successive comparisons keep.

Instead reverse the first pole from 0 to 3 on the original tape. Every
decision is unchanged. The first reported pair flips from $(+,+)$ to
$(-,-)$. Thus even the entire ordered decision string loses information
about the public journal. Keeping $y_k$ restores it.

## Which claims transfer?

[Johnny Greavu's settlement note](https://github.com/KromeMint/OPH_Repair_Assist_Answer/blob/aff0b642ca1bf7f4ae9d4d44038c5d76851d5f8d/OPH_Simultaneous_Settlement_and_Navigability.md)
suggests reading history directly from local journals. Janus realizes
this for a receiver with the relevant seals and identified contacts.
Its fixed slot order, immutable copies and delivery rule are essential
to the proof. A bare graph supplies contacts. Determining who read which
version requires the records and their interpretation.

Uniqueness of a final working value alone says little about histories.
For example, allow either of two pending transfers to a common recipient
to finish first. Both orders clear the same debts. If the recipient
records arrival order, its journals differ. Janus instead reserves a
distinct slot for each receipt. Its [decreasing move budget](SPEC.md#settlement)
proves termination. The sign identity above supplies the additional
information that predicts the pages.

This result uses Janus's specific sign update. It neither identifies a
direct solver for a load exchange nor derives a refined journal from a
coarser one.
