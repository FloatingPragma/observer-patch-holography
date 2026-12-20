# How much can one reported sign add to appointment order?

**Two of sixteen ordinary L1 spheres produced the required pair.**
On each, home 0 at seal can use the delivered appointment lists,
ballots, one initial count and one reported sign to locate both signed
exceptions at 21 closes. On those closes the independently recorded
opening averages favor the predicted longitudinal variation over zero.
On the remaining closes this reader retains multiple possibilities.

[Plan](PLAN.md) · [All receipts](receipts.json) · [All results](result.json)
· [Generation](packet.py) · [Reader](read.py) · [Independent checks](test_read.py)

## 1 · Preparation and eligibility

The [frozen plan](PLAN.md) covers the consecutive starts 1981001 through
1981016. Every history ran through consent with the pinned Collider
forward kernel and matched a separate native late service run. Both
active deliveries at homes 0 and 79 agree. Both eligible spheres have
71 active writes and seal at 83 at both receivers. Each origin counts
one local reference interval per active write. The comparison uses
labels and matched events without a common physical time.

The starting certificate supplies the first positive close with one
double and one vacancy and a further active write. A pair of singles
stays single. The two exceptions can move or cancel. Cancellation
leaves no further active write. Thus the initial count and subsequent
active appointments suffice to establish the count through the
penultimate close. On 1981001–2, 1981004–7 and 1981009–16 the initial
numbers of doubles and vacancies differ. Repair conserves their
difference, so these fourteen starts are ineligible. They remain in
the archive and each has a separate result.

## 2b · Locating the exceptions at seal

| L1 start | Closes | Unique unordered from inversions | Unique unordered after filtering | Anchor from smaller address | Unique signed forward | Unique signed both directions | Still ambiguous |
|---|---:|---:|---:|---|---:|---:|---:|
| 1981003 | 24–70 | 37/47 | 40/47 | home 38, double at 24 | 20 | 21 | 26 |
| 1981008 | 18–70 | 36/53 | 45/53 | home 19, vacancy at 18 | 21 | 21 | 32 |

An inversion against ballot order at the next write rules out three
singles at the shared home and its two partners. Their two priorities
would both be zero. The [order reader](../seat_flux/order.py) retains
every two-address set meeting all such triples, then both orientations.
The next ordered contacts permit each sign to wait or cross, ignoring
possible conflicts between the routes. This overestimates the possibilities.
Full filtering removes paths without a continuation in either direction.
[The finite implication](../seat_flux/Order.lean) requires the actual
moves to lie in the allowed relation and actual inversions to obey
priority. It does not establish the provenance of a delivery.

Order alone leaves exact sign reversal throughout. At the first
inversion-only unique unordered pair the smaller address supplies the
sign from its own close. With this one bit, rerun the path filter.
No further words, meter values, offer outcomes or initial positions
enter the location calculation. All stages retain the actual pair at
every eligible close when checked against the withheld words. This
uses other homes' reports in the sealed delivery. Neither live access
at home 0 nor a physical trajectory through ambiguous intervals follows.

## 2a · Opening variation on the forced signed subset

| L1 start | Scored closes | Gain ± conditional standard error | Signed z vs zero | Reversed z | Unit gain log likelihood ratio vs zero |
|---|---:|---:|---:|---:|---:|
| 1981003 | 21 | 1.103 ± 0.370 | 2.980 | −2.980 | 4.401 |
| 1981008 | 21 | 1.246 ± 0.331 | 3.763 | −3.763 | 6.805 |

Form the home graph Laplacian L from delivered incidence and its
mean-zero inverse G. Each forced pair gives a vector q with +1 at
the double and −1 at the vacancy. Predict the potential Gq at unit
gain. Measure y as the oriented divergence of the next write's
opening averages. Subtract the mean over the forced closes separately
at each home from both prediction and measurement. This removes static
offsets including the contribution of the unknown initial loads.

For centered potential x the weight is $W=\sum x^T Lx$. The measured
gain is $\sum x^T y/W$, with conditional standard error $\sqrt{3/W}$.
The [opening calibration](../../unison_shuttle/law.py) gives independent
offer errors of variance six per side. Their mean has variance three
and is independent of their difference under the Gaussian model.
The winner and [turn](../../unison_loom/law.py) use the difference,
and order uses separate closing readings. The predicted divergence
variation and gain use this calibration. The reversed z changes sign
algebraically. It controls for orientation and adds no observation.

These are comparisons of withheld readings after seal, conditional on
the graph, count and calibration. They leave the other fourteen
histories, transfer to larger levels and richer field interpretations
open. The detector does not distinguish the Thread hand trigger from
a [matched Shuttle history](../SOURCE.md). It gives no distance, force
on a second body or independent evidence for a spatial dimension.

## Reproduction

From the repository root use the [Thread environment](../REPLAY.md).
The first command requires the pinned Collider Git object, Node and a
numerically compatible NumPy 2.3.5 environment. It repeats both orders
and checks every saved array and receipt. The last two commands read
the compact archive directly.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.unison_thread.seat_order_check
python -m "$p.packet" ../large-defect-collider
python -m "$p.read"
python -m pytest -q model/candidate_laws/unison_thread/seat_order_check
~~~

[The archive](deliveries.npz) retains each start's opening loads,
ballots, incident edges, all ordered labels, every local contact word
and measured opening divergences. Its hash is in the receipts. During
generation the divergence is checked independently against shared face
sides. The tests enumerate every unordered pair, propagate possible
origins by reciprocal contact, reverse the anchor bit and recompute the
gain by grounding a single potential instead of using G.
