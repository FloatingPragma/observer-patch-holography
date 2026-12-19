# Can either receiver resolve the mismatch on one sphere?

**Yes, under the tested interpretation.** On L2-741175,
homes 0 and 319 can each use their own copy of the shared
reports to reject the proposed single-write entropy balance
at the inherited action. L2-806093 leaves both comparisons
unresolved. No predicted field trajectory selects the weights
or provides a measured value here.

[Plan](HISTORY_PLAN.md) · [Full reader](history.py) ·
[Results](history.json) · [Independent calculation](test_history.py)
· [Action dependence](SCALE.md)

## 1 · Preparation and delivery

L2-741175 has the most terminal encounters among the first
137 spheres. It was chosen for this count after earlier
investigations. The [manifest](../wall_balance/fresh/spindle/manifest.json)
has SHA-256 `d8e4e47415ddb7027f316b901c6c3793da80dee05be96cf9b97e47ffe25c14a1`.
It records 701 active writes and the same active payload,
SHA-256 `5053bbc0a80864a0af6b7376291237f4d71a2747f5bf9f7417ff393870d0e435`,
at both homes. Home 0 receives the last repair by its
write 724 and seals at 725. Home 319 does so by 722
and seals at 723.

The [additional 32 bookings](../regular_ball/receiver/manifest.json)
were previously screened on settings for an energy experiment.
We reran every one from initialization to its own stop on
the [standalone Collider](../wall_clock/REPLAY.md), verified
a second execution, checked both deliveries and matched
the manifest byte for byte. Their 2,455 active writes
include the 55 on L2-788093 already counted. L2-806093
has the longest active history among the additional 31.
It has 229 writes. Both primary selections use settings
or lengths. These are follow-ups, with no claim of an
untouched research sample.

## 2a · Keep the weights independent of the target errors

Use every eligible cut from the second through the penultimate
active write on the [same clocks](FIELD.md). At the opening,
add the midpoint transfer to the opening average and project
onto the two angular bands. Call this vector $p_0$. Let
$\delta$ be the electric translation $2dP_m$. Write $D$ for
the Hessian of $J_s$, ordered by electric and then loop
coordinates. Use $b=D_{PP}\delta$ and
$w=p_0^Tb/\|b\|^2$. The weight can be poor if the incoming
force is large. It need not estimate the true gap accurately
for the bound to hold.

Reserve the closing alone for the electric outcome, with
variance 3. At the next opening use only the four trace
components. Construct the two loop projections with the
[full joint covariance](CAPACITY.md). No opening average
enters the outcomes. Thus adjacent cuts do not reuse an
error as a weight and an outcome. Conditional on all opening
differences and averages the target noises retain the stated
Gaussian law. The active stop depends on comparisons and
loads alone. A second calculation reads the other endpoint,
uses the singular vectors of the incidence matrix and
expands both trace rotations into sines and cosines.

## 2b · Weighted cost comparisons

Use the [concentration bound](CAPACITY.md#simultaneous-uncertainty-without-knowing-the-means)
with $\tau=\log(5\times4/0.01)$ for the two named histories
and two area choices. In each row compare the uncertainty
interval for the weighted sum with both signs of the hand
limit. Units are those of the weighted $J_s$ statistic.
A nonzero comparison constrains the proposed response on at
least one eligible cut. It does not give a time derivative
or a direct reading of area.

| Sphere | Eligible cuts | Area | Interval | Absolute hand limit |
|---|---:|---|---:|---:|
| L2-741175 | 493 | Ordinary | 237.65 to 1,330.01 | 1.726 |
| L2-741175 | 493 | Corrected | 388.26 to 1,254.60 | 0.943 |
| L2-806093 | 183 | Ordinary | −266.03 to 431.79 | 0.719 |
| L2-806093 | 183 | Corrected | −166.73 to 382.13 | 0.394 |

Changing the action alone at fixed weighted costs would
need at least 411 times its inherited value on the
L2-741175 corrected comparison. That is a necessary
condition on the proposed normalization. It motivates
the [separate check against the field noise](SCALE.md).

## What would another register need to do?

Keep the inherited action and the same geometry and suppose
a further record with at most $2^b$ alternatives per encounter
is to supply the entire missing entropy. Even allowing arbitrary
correlations, it adds at most $b\log 2$ to the absolute
conditional entropy difference. Each contributing encounter
already allows at least two hands. Therefore the new weighted
capacity is at most $1+b/2$ times the old one. The corrected
lower bound divided by the old capacity exceeds 411.9 on
L2-741175. The [finite implication](Diamond.lean) excludes
any such addition of at most 821 bits per encounter.
Even one whole extra layer of 320 three-way answers
(plus, minus or no read) has fewer than 508 bits.
This is a necessary size for this proposed addition.
It says nothing about which records would actually supply
the required difference or whether a larger record boundary
would still have the same geometry.

## Simultaneous check through settlement

Use a separate 1% allowance over both comparisons on 168
spheres and two groups, giving $\tau=\log(5\times340/0.01)$.
On 14,311 eligible cuts, three individual histories resolve
the ordinary mismatch and six resolve the corrected one.
L2-741175, L2-493093 and L2-456093 resolve both.
L2-730100, L2-741171 and L2-465093 also resolve the
corrected mismatch. Other individual results are inconclusive.

| Group | Cuts | Ordinary lower limit | Hand limit | Corrected lower limit | Hand limit |
|---|---:|---:|---:|---:|---:|
| Earlier 136 | 12,099 | 14,447.58 | 59.25 | 15,850.28 | 32.45 |
| Additional 31 | 2,159 | 1,447.91 | 11.41 | 1,878.34 | 6.21 |

The remaining 53 cuts are from the separately selected
L2-788093. The two groups each resolve a failure of the
proposed balance. No individual receiver pools across
different spheres.
