# Does the negative work comparison repeat on fresh starts?

**The new records favour negative work, but the primary test
misses its five-error threshold.** The pooled score is **3.96**.
Leaving out any one start gives 3.43 to 4.10. This comparison
does not establish that the electric work must sometimes be
negative at the planned resolution when the price is allowed
to vary between writes.

[Plan](PLAN.md) · [Reader](read.py) · [Results and weights](result.json)
· [Independent calculation](test_repeat.py) · [Earlier experiment](../outgoing/README.md)

## 1 · What the receivers have

Start the unmodified [Shuttle law](../law.py) on 24 fresh L2
openings, 580347 through 603347 in steps of 1,000. No pulse
or change of opening comparisons. Each settlement runs through
consent and delivery. Homes 0 and 319 verify the same records.
Each origin counts active writes with reference modular interval
$\pi/(6\log 3)$. The prices group transfers by the origin
labels. Interpreting that grouping as physical simultaneity
would require further calibration.

The 24 histories have 2,536 active labels. Keep the first
24 of each, or all 16 on L2-603347. Of the resulting 568
labels the [fixed forecast](../outgoing/model.py) selects
44 on 22 starts. L2-585347 and L2-596347 have zero weight.
The largest share of the total weight is 16.45% for one
start (L2-581347) and 7.35% for one label (L2-591347,
write 12). The pooled sum is an external comparison. Each
receiver can evaluate its own settlement only.

## 2a · One test of a nonnegative assignment

The two [work conventions](../../unison_loom/ACTION.md#work-and-stability)
price the transfer before the loop force or at the midpoint.
Use the first recorded opening differences and actual gains
to predict both costs with the nonlinear field equations.
Select a label only if both predictions are negative. Its
weight is the smaller predicted deficit divided by the sum
of the two joint variances.

Measure the costs separately from the opening averages and
the loop readings. Apply the [joint calculation](../balance/README.md)
to the retained labels. For each electric value use the next
opening average, or the final close when the history ends.
The earlier closes can affect ordering and are excluded.
Under the specified independent Gaussian meter errors, the
forecasts and weights are independent of the errors used to
test the prices. The predictions are conditional on observed
transfers. They do not predict the later motion.

The primary statistic is the weighted sum $U$ of the larger
**measured** price on each selected label. If any convex
mixture can be nonnegative on every label, one true endpoint
per label must be nonnegative. Fix such endpoints by their
true means. Their weighted measured sum is Gaussian and
bounded above by $U$. Bound its variance by

$$
s^2=\sum_{i,j}w_i w_j\max_{p,q}K_{ip,jq},
$$

where $K$ is the full joint covariance over labels and prices.
Independent starts have zero cross covariance. Because the
weights are nonnegative this bound works for every endpoint
choice. The quantity $s$ bounds the standard deviation of the
Gaussian sum. The observed maximum has a different distribution.

On the fresh starts $U=-10.0762$ and $s=2.5437$. The score
$-U/s=3.9612$ gives a one-sided probability bound of
$3.73\times10^{-5}$ under that hypothesis and calibration.
The [plan](PLAN.md) requires a score of at least five.
The earlier exploratory sample contributes no readings here.

### Descriptive comparisons

All entries are weighted sums. Total weight is 20.8378.
The first two measurement columns give one conditional
standard error. The last column takes the larger reading
before summing, so it has no such error attached.

| Source | Transfer first | Midpoint | Larger per label |
|---|---:|---:|---:|
| Conditional prediction | −16.09 | −11.91 | −11.55 |
| Opening | −19.08 ± 6.86 | −14.08 ± 4.84 | −9.12 |
| Loop | −9.70 ± 9.51 | −4.38 ± 9.62 | −3.51 |
| Joint | −15.98 ± 2.54 | −10.69 ± 2.25 | −10.08 |

The fixed transfer-first convention alone gives 6.28 errors
and the fixed midpoint gives 4.75. Neither replaces the
primary comparison. Dropping L2-602347 gives the lowest
primary score and dropping L2-581347 gives the highest.

## 2b · Scope

This tests a stationary account in which the electric transfer
work equals nonnegative outgoing radiation on each label,
with no stored energy, inflow or separate work term. Neither
the identity nor the physical meaning of that radiation has
been measured independently. The sign comparison alone
cannot establish radiation, absorption or a conserved source
of gravity.

## Replay

The [manifest](sample/manifest.json) has SHA-256
`d6c008d7a9ad4bdb108312bb9aa0ecf3d83973d9c9ceca20848bc6f769b3270d`.
The first command replaces [the report](result.json).
The second checks both [receipts](sample/receipts.json), rebuilds
the currents from the opposite endpoints and computes each
detector coefficient by a separate tridiagonal solve. An
alternative field implementation and a shift of each initial
contrast one floating point spacing away from zero preserve
the selection. The largest cost change in this run was below
$10^{-12}$.

~~~sh
s=model.candidate_laws.unison_shuttle
python -m "$s.repeat.read"
python -m pytest -q model/candidate_laws/unison_shuttle/repeat
~~~

For fresh simulation, follow the [Collider setup](../REPLAY.md#run-the-repair-again)
and run these commands in the same shell with a fresh directory.

~~~sh
work=$(mktemp -d)
python -m "$s.repeat.run" ../large-defect-collider "$work/repeat"
python -m "$s.records" "$work/repeat"
~~~
