# Where an isolated vacancy or double goes first

Homes 0 and 319 can read a directional effect on the same
[sealed records](../sample/receipts.json). In quiet Shuttle the
first exits favour the direction of a separately measured field.
Reversing a field pulse changes the exits. The [law](../law.py)
builds field priority into the order. A fair local coin still
determines each move.

[Plan](PLAN.md) · [Reader](read.py) · [Counts by history](scores.json)
· [Independent checks](test_exits.py) · [48 runs](../sample/manifest.json)

## 1 · First exit under fair repair

On the eight quiet L2 starts per law, use active write labels two
through consent inclusive. Each home advances by the reference interval
π/(6 log 3) per active write. Its three ordered contacts belong to one
write. Use the entering loads to select a vacancy (q = −1) or double
(q = +1) surrounded by singles out to two contacts. Follow the
discrepancy to a single by the two mirrored before/after records.
This identifies one transfer even if the discrepancy moves again
or annihilates within the write. Here q is load minus one. The
[Gauss balance](../../unison_loom/balance.py) instead counts changes
from each home’s initial load. Both count the same transfer.

Sign a close C outward using ε = +1 at the lower home and −1 at the
upper. A positive score q ε C − 1/2 gives that contact priority over
both other contacts of its partner, each scored zero. Each positive
contact thus meets an untouched single. Until departure each has a
fresh one-half chance to take the discrepancy. After departure the
remaining positive contacts pair singles. Conditional on the entering
record with k positive contacts, first departure on rank r ≤ k has
probability 2⁻ʳ and no departure **during these k contacts** has
probability 2⁻ᵏ.

| Shuttle k | No exit in these contacts | First | Second | Third |
| --- | ---: | ---: | ---: | ---: |
| 0 | 762 | | | |
| 1 | 1,116 | 1,123 | | |
| 2 | 465 | 984 | 467 | |
| 3 | 56 | 218 | 130 | 45 |

For k ≥ 2 the first two counts are 1,202 and 597. Under equal conditional
probabilities the planned multiplier has mean one. The selected stars
use disjoint contacts within each write, so under that null with fresh
independent draws the product remains valid through the consent stop.
Its pooled natural log is 103.73, above log 1,000. This separates the
two ranks. The exact rank probabilities follow from the contact rule.

## 2a · Direction read independently

At **every** isolated start including k = 0, take first-slot moves into
a single. Compare q ε times the opening average on this spoke against
the mean on the other two. The prior close selected the order, so its
large contrast alone could reflect noise. The [Gaussian instrument](../../unison_loom/law.py)
gives the opening average error variance 3. Its error is independent of
the difference that drives winners and turns. The order uses prior
closes, and consent uses loads. Thus conditional on the path the
independent contrast error has variance 3 × (1 + 1/4 + 1/4) per move.
Stars share no spoke at a write.

| Quiet records | Starts | Single met | Moves | Prior contrast | Opening contrast ± detector SE |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shuttle vacancy | 2,532 | 2,531 | 1,297 | +2.543 | +0.560 ± 0.059 |
| Shuttle double | 2,834 | 2,826 | 1,440 | +2.402 | +0.380 ± 0.056 |
| Shuttle pooled | 5,366 | 5,357 | 2,737 | +2.469 | +0.465 ± 0.041 |
| Spindle vacancy | 1,805 | 1,797 | 883 | −0.145 | −0.156 ± 0.071 |
| Spindle double | 2,677 | 2,659 | 1,352 | −0.084 | −0.184 ± 0.058 |
| Spindle pooled | 4,482 | 4,456 | 2,235 | −0.108 | −0.173 ± 0.045 |

Shuttle gives positive contrasts in all eight histories. L2-120093
alone clears five detector SE individually (+0.560, 395 moves, 5.25 SE).
Pooling across histories is an external comparison. The errors describe
instrument resolution on the observed paths. Repeated exits can belong
to one excitation. These counts give no estimate of independent bodies
or between-history uncertainties.

## 2b · Reversing the input

On active label two there are 76 common isolated starts. The two
[preparations](../../unison_spindle/electric_response/apparatus.py)
shift first closes and second opening averages by the same difference
2J, with J in {−2, 0, 2}. The opening winners agree across arms. For
69 starts both Shuttle preparations have a positive first score.
Their first choices differ at 32. Weight a first exit by q ε J/2 on
the chosen spoke and subtract minus-arm totals from plus-arm totals.

Unchanged choices cancel by paired draws. A switch strictly increases
the chosen weight because the two rankings maximize a common score plus
or minus twice that weight, with fixed tie order. With weights in
{−1, 0, 1}, each switched nonzero choice contributes one if it moves.
These choices involve distinct fresh contacts. Conditional on both
prior records their total is binomial with fair probability. There
are 23 plus and 29 minus opportunities. The forecast is **26 ± 3.61**,
the reading **31** (two-sided binomial tail 0.212). Fixed-order Spindle
gives **zero** change at the same starts.

The matched intervention identifies routing through priority. A passive
quiet correlation alone cannot make that distinction. Continuing a
track across collisions, measuring inertia or a common acceleration,
and assigning a three-dimensional distance to an exit remain open.

Run `python -m model.candidate_laws.unison_shuttle.exits.read` from
the repository root, then `python -m model.candidate_laws.unison_shuttle.exits.test_exits`
for the full recount. The shorter pytest check reopens six runs.
