# Move a unit of work while holding both cancellations fixed

**The same four homes cancel at the same two contacts on the same
ticks in every arm.** Their signed contact changes, prices, work
answers and phase tags agree. An earlier move leaves one additional
unit of edge work in a different place. The final prices and hand
rays match home by home.

[Native replay](fixed.py) · [Four receipts](fixed.json)

## Preparation and readings

Start with blank edges and hands $e_4$. Place doubles at 4 and 11.
Give 0,1,6,12,13,17 seven halves each, and every other home six.
Each preparation has two vacancies and one of them moves once.

| Arm | Opening vacancies | Move | Extra signed reading |
|---|---|---|---|
| A | 1,12 | 1→0 | $e_{0,1}=-1$ |
| C | 6,12 | 6→0 | $e_{0,6}=-1$ |
| B | 0,13 | 13→12 | $e_{12,13}=-1$ |
| B′ | 0,17 | 17→12 | $e_{12,17}=-1$ |

The first fifteen questions in the specified word are reserve offers
except for the first occurrence of the chosen moving contact.
Replace that one offer by the vacancy move in the table. Use this
order and these reserve directions.

| Contact | 1→0 | 13→12 | 0→6 | 12→17 | 6→16 | 16→7 | 17→7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Questions | 1 | 1 | 2 | 2 | 3 | 3 | 3 |

The vacancy move costs two halves on its shared bill. Home 7
receives the other four. Empty offers are retained. The last two
questions are the same strict comparisons at setting 0.

| Homes in report order | Ready ticks | Incoming loads | Prices in halves | Signed edge |
|---|---|---|---|---|
| 0,4 | 4,1 | 0,2 | 6,6 → 7,7 | 0 → 1 |
| 11,12 | 1,4 | 2,0 | 6,6 → 7,7 | 0 → −1 |

Keep all ready answers and work label 3 and phase tag 4 on every
new single. The checker replays these positive branches, each with
probability between $3.08$ and $4.18$ times $10^{-47}$ as an exact
free word. Equal contact lists alone would not force equal detector
probabilities. The arriving vacancy's hand and earlier participant
histories can differ. The measured tags and unchanged spectator
hands leave all final rays $e_4$.

All faces stay stable. The same four units lost from the loads
account for two written strict edges and four released halves.
Together with the earlier paid move the squared edge cost is three.
The numbered offer sequence specifies the preparation, while the
records at each cancellation give its own participants' clock marks.

## Two regions and a four-arm mixture

Use the [nested groups and readers](NESTED.md). Give the four
completed preparations equal weight and shift probability $t$ to A
from B or B′. Only the additional edge changes location. Both
groups' mean internal edge cost increases at rate one. The other
strict edges have fixed contributions.

| Reader | 0,1 | 0,1,2,4,5,6 |
|---|---:|---:|
| Internal entropy slope in nats | $\ln3$ | $\ln2$ |
| Including all incident edges | $\ln2$ | $\ln2$ |
| Including all edges in directly witnessed faces | $\ln2$ | $\ln2$ |

The smaller internal reader distinguishes A from three other arms.
All other readers distinguish A and C separately, and pool B and
B′. Both compensators remain hidden even from the larger group's
direct face questions. The [passive clock argument](THEORY.md)
holds immediately because the final prices and rays match. No
stationary distribution is needed. Under a concentric flat
doubling interpretation with the same positive local stress and
exterior compensation, even the constant slope requires an
error of at least $\ln(2)/3$ at one radius by the
[doubling test](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean#L56).

## Four larger cuts with identical fresh crossings

Compare A to B or B′. Place all homes witnessing either face of
0–1 inside the cut, namely 0,1,2,3,4,5,6,15. Place the homes on
either compensator's faces outside. Homes 9 and 19 are free choices.
Each of the four cuts retains a unit of internal edge contrast.
Every edge question straddling the cut and every face question
with participants on both sides gives matching signed edges,
including all five separate edge readings on such a face.
The checker verifies these lists. Couple the future offers and
answers as for the passive clocks. All loads stay single, the
faces remain stable, and the changing prices and hand rays
continue to agree. Thus the fresh crossing reports agree in law
to every finite duration, excluding imports and earlier references.

This restricts any proposed momentum-transfer reader using only
these fresh crossings. Identifying that reader with the full
stress, including support forces and a calibrated spatial frame,
would require a separate comparison. No claim of inferred gravity
follows from the cancellation bills alone.
