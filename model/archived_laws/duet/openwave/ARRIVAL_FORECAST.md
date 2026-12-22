# Two outside listeners predict an arrival at a third

**Observers 6 and 7 can use contacts at which nothing moves to
predict whether a vacancy will reach observer 8.** After 300
qualifying contacts each, the probability of arrival on 8's first
qualifying ready contact is **above 94.6%** when both report D
and **below 85.6%** when both report T. A different setting at
the same prices gives zero arrivals. The forecast also separates
the two cases when 8 keeps its waits.

[Calculation](arrival_forecast.py) · [Bounds and native contacts](arrival_forecast.json)
· [Duet](../SPEC.md) · [Earlier free-motion test](row_04/MOBILE.md).
Run `python -B -m model.candidate_laws.duet.openwave.arrival_forecast`
from the repository root. These are finite bounds on the law's
record probabilities and direct checks of individual contacts.
The study has no sampled set of completed 300-contact histories.

## 2a · The observers' test

Use the twenty-home sphere, vacancies 0 and 3, doubles 1 and 10,
singles elsewhere, edges blank. Put price 4 at 3 and 3 elsewhere.
Give 3 the law's opening hand. Other hands may be any fixed
product preparation. Require the first question touching the
five homes of face 0 to be a ready strict 0–1 repair at setting 0.
Keep all its detector answers. Then let proposals run freely.

1. On each load question with 0, listener 6 checks that 0 has a
   vacancy at price 3, that 6 is single and that the edge is
   blank. Count the question if 6 itself answers ready, regardless
   of the answer at 0. Listener 7 uses the same test with 4.
   Either load setting qualifies. Keep a separate count of
   questions passed over because the listener waited.
2. In its first $n$ qualifying questions each listener counts
   **insufficient reserve** answers. Report D if the count is
   at least $k$ and T otherwise. The primary comparison uses
   $(n,k)=(1000,941)$. A shorter follow-up uses $(300,283)$.
   Keep disagreements as a separate outcome.
3. Mark the first face-0 question following both final contacts
   on the lists of 0 and 4. On 3's list after that marker take
   the first setting-1 load question with 8, vacancy at 3,
   single at 8, both prices 3.5, blank edge and **8 ready**.
   Predict whether 8 reports a vacancy after that question.
   Keep waits at 3. Never condition on its answer.

The first two listeners need only their own ready bit and the
incoming and outgoing shared records. At price 3 the vacancy
cannot pay the half required to cross a blank edge. A ready
listener sees an insufficient-reserve refusal exactly when the
vacancy answers ready. Otherwise the shared answer is waiting.
Thus even a thousand positive readings here would leave the
vacancy in place on all those questions.

On the later funded test both ready answers move the vacancy
from 3 to 8. Prices drop to 3 at both, the edge reads $+1$,
and 3 receives a work and a phase answer. At setting 0 with the
same inputs both ready answers leave the vacancy at 3. The code
checks both settings and all four combinations of ready and wait
at each of the three contacts. It reads the change of loads
directly because both funded outcomes can carry the same
`odd` label. The follow-up tags at 3 are unrestricted.

## 1 · Why an earlier label can predict motion

The [remaining pair calculation](REMAINING_PAIR.md) excludes a
second cancellation for this opening. The first strict comparison
does not touch 3. Thereafter the measured single in each move
is the other hand. The vacancy's turns and filters preserve
the triplet T and doublet D through every wait, hold, payment
and move. This is the [carried response](RING_LOCALITY.md)
on this same pair. The argument addresses persistence in the
[particle test](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L133).

Consequently the probabilities of **all** these histories equal a
half-and-half mixture of the two normalized projections of the
opening hand. Each history has vanishing interference between
the blocks. An unmeasured relative phase or a classical choice
between these two preparations gives the same forecast.

Write $\gamma=(3+\sqrt5)/2$. At price $Q$ the conditional ready
probabilities after any previous history obey

$$
 e^{-Q/16}\le p_T\le e^{(1-Q)/16},\qquad
 p_D=e^{(\gamma-Q)/16}.
$$

The two current readiness answers factor given the full past
in each sector. Selecting the listener's own readiness leaves
the vacancy bound intact. The listener's readiness can have
different frequencies across pasts. At the *first* qualifying
contact these same uniform bounds still hold by averaging over
those pasts. This uses eventual occurrence in each sector,
proved below. A fixed deadline could change the sector weights.

## 2b · Why the records can be matched without censoring

Each question advances the participating home lists. A ready
answer advances its local ready count. The common face question
after both counts is identified retrospectively on the five
lists, which include 3. No report has to travel ahead of that
question. The prediction concerns comparisons of these active
records. There is no common elapsed time or physical range.

* The [repeated release bound](REPEATED_RELEASE.md) gives infinitely
  many releases in both directions almost surely, for either
  sector. Each direction has positive probability to pay 3. At
  such a release the vacancy is at 0 or 4 respectively, prices
  at the two relevant homes are 3, and the outside edge is
  blank. The next proposal can be the load question with 6 or
  7 and the listener has a uniform positive chance to be ready.
  Repeating disjoint attempts gives every finite count almost
  surely. Face 0 also recurs after the last counted question.
* After a subsequent positive release to 3, take the tail of
  the [positive route](CIRCUIT_CLOCK.md). Its ten events restore
  the post-repair ledger. Pay a half from 3 to 8, then ask the
  funded 3–8 question. This is one supported continuation with
  probability bounded away from zero for every incoming hand.
  Each prescribed address has positive lottery weight and all
  required ready answers have a common positive lower bound.
  Sum over the tags. Repeated disjoint attempts again suffice.
  Other paths reaching the question count too.

Thus **both** D/D and T/T have probability one of eventually
seeing an eligible question at 8, conditional on the label pair.
These are statements about observation opportunities. The chance
of an actual transfer at the first opportunity is the subject of
the forecast.

## The forecast and its uncertainty

At price 3, $p_T<.883$ and $p_D>.976$. Bound the chance of a
false D by $\alpha=P[\mathrm{Bin}(n,.883)\ge k]$ and a false T
by $\beta=P[\mathrm{Bin}(n,.976)< k]$. These are stochastic bounds.
Couple each next indicator to a fresh uniform variable with the
appropriate conditional threshold. The comparisons themselves
need no independence. For the same reason use union bounds
across listeners and never multiply their errors. The chance of
disagreement is at most $\alpha+\beta$ under the equal mixture.
Bayes' rule gives

$$
P(T\mid DD)\le\frac{\alpha}{1-2\beta+\alpha},\qquad
P(D\mid TT)\le\frac{\beta}{1-2\alpha+\beta}.
$$

Insert these bounds in the price-3.5 reading above. The executable
uses [integer binomial tails](sectors.py) and outward Taylor bounds
for the exponentials. All limits below are rounded outwards.

| Questions per listener | Threshold | Disagreement below | Arrival given D/D above | Arrival given T/T below |
|---:|---:|---:|---:|---:|
| 1,000 | 941 | $6\,10^{-10}$ | .94636 | .85535 |
| 300 | 283 | .000709 | .94632 | .85541 |

On one supported path in each sector the native contacts give
arrival probabilities .946369 and .853156. Those individual
path checks illustrate the detector. The table follows from
the uniform inequalities over all qualifying histories.

### Accounting for waits

Count every candidate load contact before filtering by 6's or
7's own readiness. After the first cancellation at most three
units are available above the reserve floors, including work on
edges. Hence every price is at most 6 and every listener has
ready probability at least $e^{-6/16}>.68$. If a listener needs
more than $m$ raw contacts, it waited at least $m-n+1$ times in
the first $m$. Bound that tail by $\mathrm{Bin}(m,.32)$, sum
over both listeners, then divide by the lower probability
$(1-2\max(\alpha,\beta))/2$ of either specified agreement.
Conditional on D/D or T/T, the chance that either count exceeds
1,700 for the primary test is below $3.3\,10^{-15}$. For the
shorter test the chance of exceeding 510 is below .000022.
These counts stop at each listener's decision. The bounds give
no deadline in total home questions.

At 8, the probability of waiting on the first twelve otherwise
eligible contacts is below $.2^{12}$ in either class. An additional
comparison counts the **first funded question even if 8 waits**.
Compute

$$
S=\mathbf{1}\{\text{arrival}\}-.9\,\mathbf{1}\{\text{8 ready}\}.
$$

Its conditional mean for that question is $r_8(p_3-.9)$ given
the past within a sector, where $e^{-3.5/16}\le r_8\le1$.
Apply the same posterior bounds before the question. For either
panel size $E[S\mid DD]>.036$ and $E[S\mid TT]<-.035$.
A wait at 8 contributes zero and stays in the average. This
comparison tests a difference even if listener availability
is correlated with earlier reports.

## What this adds to OW-04

A measurement at a blocked contact predicts a later transfer at
a different price to a third observer. A charge sign alone
would give the same prediction for both reports. The persistent
label and a local admission rule suffice. Neither coherent
propagation of an unknown phase nor a massive particle in
reconstructed space follows from this test. The opening, price
law and exchange rule remain specified. A [separate comparison](CIRCUIT_RETURN.md)
studies a route-dependent response after repeated returns on the
same surviving pair.
