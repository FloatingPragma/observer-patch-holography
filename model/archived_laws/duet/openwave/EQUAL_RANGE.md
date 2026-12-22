# Which way does the second sign move?

**2a · A signed response at equal contact distance.** Observer 0
can send the next load deviation to 1 or 4. Both steps go from
five to four contacts from the first sign's recorded destination
at 13. When the first sign took the route through 1, the work
for the second sign on 0–1 is **3 for like signs and −1 for
opposites**. On 0–4 it is 1. Switch the first route and the two
readings exchange places. The incoming prices and clock counts
agree in both experiments.

At low reserve this changes which motion the observers see. At
higher reserve both directions are equally probable, and the
receiver's **next ready answer** still distinguishes them.

[Calculation](equal_range.py) · [Receipt](equal_range.json) ·
[Duet](../SPEC.md). Run

~~~sh
python -m model.candidate_laws.duet.openwave.equal_range
~~~

## 1 · Two histories with the same endpoints

Use the 20-home graph with blank edges. Start a source of sign
$s=\pm1$ at 0 and a probe of sign $t=\pm1$ at 6. A sign means
the load minus one. Other loads are single. Every hand starts in
$e_4$. Set the reserve of 0 to 9, of 13 to 6.5, of 18 to 6 and
of 6 to $q+0.5$. Use $q=3,3.5,4.5$ in separate runs. Set the
first three interior reserves along each route to 4.5, 5, 5.5
respectively, and all remaining reserves to 3.

* Route A runs 0–1–2–9–18–13.
* Route B runs 0–4–3–8–18–13.

Match the following local records of the ordinary lottery.

1. The source moves along one route. The next joint question of
   13 and 18 holds it at 13. Questions on the other route from
   18 back to 0 meet only singles, using setting 0.
2. The probe moves from 6 to 0. A stable face comparison of
   0, 1, 2, 3 and 4 with payee setting 0 marks the end of the
   preparation. Every pentagon is stable on this cut.
3. All participants answer ready on those questions. At each
   receiving single retain work answer 3 and phase answer 4.
   These keep the hands in the upper doublet. With no source,
   replace the outward moves and hold by quiet comparisons with
   setting 0. Start 0 at reserve 4 in this control, removing the
   five units the source otherwise deposits on its route.

Each home matches exactly its listed questions through its last
participation. Consecutive questions share a home. Thus the marker
has the whole specified sequence in its causal past. Other activity
outside the homes still awaiting listed questions is unrestricted.
The code divides each setting weight by the probability of touching
one of those remaining homes, then multiplies by the detector
probabilities. Across 36 preparations the match probabilities range
from $6.28\times10^{-25}$ to $1.43\times10^{-23}$. These are rare
conditional predictions, calculated without sampling trajectories.

On the marker's causal cut the routes give the same loads, reserves
and local ticks. The no-source control matches every reserve and tick.
Home 0 has tick 4 and reserve $q$. Both 1 and 4 have tick 3 and
reserve 4.5. Moving the source before the probe leaves a signed
reading $e=-s$ on the first edge it crossed and zero on the other.
With no source both readings are zero.

## 2b · A comparison with all misses retained

Let $k$ be 1 or 4. A hit requires **the first question after the
marker at each of 0 and $k$** to be their shared comparison moving
the probe to $k$. Any other first question, wait, refusal or hold
scores zero. On a hit they read ticks 5 and 4. The two hit events
are disjoint because 0 can have only one next question. Each uses
only the relevant pair's records. A later exchange of reports can
compare them without placing unshared questions on one time axis.

The moving setting changes the edge by $f=-t$. Its price in the
[work ledger](FIELD.md) is

$$
C=(e+f)^2-e^2=1+2ef.
$$

It costs $1+2st$ on the source route. Each endpoint pays half
after exchanging carried reserves. Reversing a paid move immediately
restores the loads, seam and prices. The code checks the actual
reserve changes and this refund. The holding alternative costs zero.
Both alternatives must be affordable.

Write $d(Q)=\exp[(\gamma-Q)/16]$. A particular moving setting
has probability $0.65/60$ per proposal. Touching at least one
endpoint has probability $5/24$. Summing the intervening proposals
gives the hit probability

$$
P_k=\frac{0.65/60}{5/24}\,d(q)d(4.5)
\ \mathbf{1}\{\min(q,4.5)-C/2\ge3\}.
$$

| Probe reserve | Opposite on written edge | Like on written edge | Unwritten edge or absent source |
| ---: | ---: | ---: | ---: |
| 3 | .045139 | 0 | 0 |
| 3.5 | .043750 | 0 | .043750 |
| 4.5 | .041100 | .041100 | .041100 |

At 3 only a refund permits motion on either tested edge. At 3.5
the ordinary price is affordable and the like-sign price still
blocks motion. The difference $P_1-P_4$ reverses when the source
takes the other path.

## The independent clock reading

On a hit the receiving home records whether its **following**
question adds a tick, with no selection on that question's setting.
The arrival tick used its old hand. Its next question reads the
probe's hand at reserve $q-C/2$. This readiness measurement precedes
any action. The work and phase readings on the newly received single
at 0 act on the other hand, so all those outcomes can be summed.

At $q=4.5$ the tick probabilities given a hit are .861679 for an
opposite sign on the written edge, .917252 on the blank edge and
.976410 for a like sign on the written edge. Write $J_k$ for the
probability of a hit **and** this tick, counting misses as zero.
For route A,

$$
\log(J_1/J_4)=st/16.
$$

Route B reverses the contrast. Either sign reversal also reverses
it. With no source it vanishes. The rate uses the same
[neutral price calibration](PAIR_ENERGY.md) for both receivers.

**Scope for [E4 and OW-01, 20, 22](../../../candidate_laws/REQUIREMENTS.md).** The
first sign writes an edge record that selects the second sign's
possible steps and predicts an independent local detector response.
The source's destination and contact separation alone give two
different predictions. The cut identifies a recorded location of
the source, with no assumption that it waits there during later
questions. A physical impulse needs a momentum and clock calibration.
An electric unit, independent ranges, a static far-field law and a
colour-dependent separating work remain open.
