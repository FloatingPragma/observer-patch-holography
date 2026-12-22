# Which placements of stored work can a pair detect?

On the [source experiment](SOURCE.md) there are 25 contacts disjoint
from homes 0 and 1. Put one unit of work on any one, in either
orientation. **42 of the 50 placements give the same probe records
in distribution as a blank opening.** Each of the other eight permits
a distinctive refund. The distinction is local to a contact a sign
can use. It does not establish a gravitational response.

The [check](placements.py) applies separately to ordinary Duet and
Counterturn on L0. The two laws need not agree on phase outcomes.

## 2a · Reading the refund

Start with a double at 0, a vacancy at 1, one spare half each at
1, 4 and 6 and all hands along the fifth axis. Record the contact
packets of the [original experiment](METHOD.md#replay) from release
to cancellation. Omit the preparation and direct readings of the
writing. Those extra records could identify the source.

For each row, follow the listed launch with a request to move the
sign from the receiver to one specified neighbour. Count every
question at the receiver from release. The sign in parentheses is
the old writing on that edge, measured as gain at its smaller endpoint.

| Launch | Receiver | Neighbour and required writing | Question at receiver |
| --- | --- | --- | ---: |
| 0 | 4 | 3 (−1) or 7 (+1) | 2 |
| 0 | 6 | 15 (+1) or 16 (+1) | 2 |
| 1 | 2 | 3 (−1) or 9 (−1) | 3 |
| 1 | 5 | 15 (−1) or 19 (−1) | 3 |

For launch from 0, first send a half from 1 to 0. For launch from
1, send one from 4 to the receiver along a shortest route avoiding
0 and 1. In both cases take approvals, then move the sign to the
receiver with work 3 and phase 4 on the displaced single. The
reported prefix agrees across all 51 openings including blank.

On the outward request both prices are 3. Both hands are upper.
Given this prefix and request, both answer ready with probability
$\exp((\gamma-3)/8)=0.953376\ldots$ in every arm, where
$\gamma=(3+\sqrt5)/2$. Only the named orientation allows that
move and refunds one half at each end. Every other opening gives
zero chance of the refund. A wait on either side leaves both prices
unchanged. At the next shared reserve question the two homes can
compare the prices, 3.5 versus 3, even when both wait.

The check follows each approved branch through reversal of any
moves and cancellation of the pair. It also checks all three ways
of waiting at the outward request. All eight requests have positive
support under free offers. These are conditional probabilities on
specified prefixes. The 816 comparisons cover eight requests on
51 openings under two laws. They are not estimates of how often
those prefixes occur.

## 1 · Why the other 42 placements agree on every prefix

On blank there are three spendable halves at home. Any excursion
buys a unit edge and leaves just one half. A further blank move
needs two. There is no triangle allowing the other sign to meet
the traveller. Only reversal can move a sign until it returns.
It refunds both halves. At home the 0–1 cancellation is affordable.
The calculation checks every load setting on all 1,540 unordered
three-half placements plus 80 excursions, four arms with 20 places
for the remaining half. Reserve transfers only move halves.

Compare each prefix with the same prefix plus an old writing.
Before the first use of that writing, at most two unit edges
contribute to a face. Its absolute contrast cannot exceed two,
so all faces stay stable. A quiet turn ignores the writing and the
link phase acts only on transfer.

* On 17 contacts neither end can host a sign. Both orientations
  therefore agree with blank.
* On eight more contacts one end can host the traveller. An outward
  move increasing the magnitude of the writing from one to two
  costs three units. This and a blank move both fail with one
  half remaining. Duet tests affordability of both settings, so
  asking to hold cannot distinguish the two failures. Reducing the
  writing to zero refunds one unit. Exactly one orientation per
  contact permits this, for all 20 positions of the spare half.

For the 34 plus eight invisible placements, matching the offers
therefore matches all reply probabilities and updates, including
the transported direction on each sign in Counterturn. This gives
the induction through the final tags. The eight distinct refunds
above separate the other cases by their possible records.

## 2b · Comparing preparations

Use the [earlier source preparation](SOURCE.md) with the following
routes. For endpoints $a<b$ and writing $e$, start those loads at
$1-e,1+e$ with only one spare half at 1. At setting zero take
the strict repair, work 3 at both ends and phase 4 at both ends.
Send the resulting halves from $a$ to 4 and $b$ to 6 along shortest
paths avoiding 0 and 1, taking the smaller neighbour first on ties.
Include empty reserve requests so every placement uses the same
multiset of 40 contacts, taking each contact's maximum multiplicity
across preparations. The pre-release histories can still differ.
All branches have positive support. The 20 homes can exchange the
resulting local records after settlement. The comparison uses no
clock shared between disjoint events.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_counterturn.placements
~~~
