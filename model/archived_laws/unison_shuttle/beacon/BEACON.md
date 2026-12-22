# Can the meters distinguish one early charge transfer?

**On all four settlements, a single transfer at write 2
helps predict later readings on both instruments.** Keeping
all other transfers fixed, the loop measurements distinguish
omitting, advancing, delaying and reversing that contribution
in the 17–32 write window. The electric openings do so at
33–64 writes. The same test of a departure at write 562 fails
the numerical agreement check.

[Early plan](EARLY_PLAN.md) · [Early reader](early.py)
· [All early comparisons](early.json) · [Late plan](BEACON_PLAN.md)
· [Late reader](beacon.py) · [All late comparisons](beacon.json)
· [Predictors](drive.py) · [Tests](test_beacon.py)

## 1 · Whose readings?

Use the [four complete neutral L3 Shuttle settlements](../transit/README.md)
without further interventions. Home 0 reads the delivered
survey at its seal. Home 1279 checks the same records. Each
origin counts $\pi/(6\log 3)$ on its reference clock per active
write. Aligning their labels is a choice for this comparison.
The observers receive other homes' histories after repair.

The late test came first. It used the previously studied
[passage G](../transit/CARRIERS.md) on 1020040. At write 562
the double left 0 for 3 on edge 964 and reached 2 before the
close. That passage had already been studied with some of
the same electric readings. The [numerical failure](PRECISION.md)
motivated the early test on these familiar histories.

For the early test choose the first label from 2 onwards with
a move at a contact of odd entering sum that was last at both
homes. Take the least eligible edge in delivered side order.
All four labels are 2. Both homes' transaction words identify
the moving sign. Loads are in ascending home order.

| L3 start | Edge | Homes | Entering → leaving | Moving sign | Second edge for control |
|---|---:|---|---|---|---:|
| 717002 | 8 | 592, 1248 | (1, 2) → (2, 1) | Double to 592 | 327 |
| 818010 | 16 | 640, 704 | (2, 1) → (1, 2) | Double to 704 | 26 |
| 919006 | 30 | 800, 1088 | (1, 2) → (2, 1) | Double to 800 | 55 |
| 1020040 | 38 | 576, 1184 | (1, 0) → (0, 1) | Vacancy to 576 | 126 |

## 2a · What a single transfer predicts

Use the delivered geometry, the differences between the two
offers on each edge at the first opening and the signed gains
$f$ from the recorded contacts. Initialize the links with the
prescribed first turns and the electric reading with zero.
To predict the meters at label $j$, use the nonlinear update
with gains through $j-1$. Withhold the target opening averages
and loop readings. No seed, simulator buffer, closing meter or
later opening reading enters the forecast.

In [Shuttle](../law.py) the opening average measures the
electric component entering the write. The four loop columns
measure the real and imaginary parts of the three-level and
two-level block traces on the incoming links. A gain at $t$
can first change its own opening mean and the two incident
loops at $t+1$. For signed circulation $c$ of that contribution
the two ideal complex traces then acquire factors
$\exp(ic/9)$ and $\exp(-ic/6)$ by the [central turn](../transit/PHASE.md).
The [loop kick](TRANSFER.md) at $t+1$ can change an opening
at another edge at $t+2$.

The primary calculation uses the [original update](../../unison_loom/connection.py)
at receiver 0. A [separate calculation](../../unison_loom/reader.py)
at 1279 evaluates the first turns, loop derivatives and matrix
exponentials independently. Both read out the same central
trace component. The readers check the source inputs and held
measurements against each other. The [shorter archived
control](test_beacon.py) checks timing, signs and balance
and verifies that changing the held meter values leaves the
forecast inputs unchanged.

**Alternatives.** Omit the selected gain from the field
update or move it one write earlier or later. In the early
test also reverse its sign. Keep every other contribution.
These are alternative predictors evaluated on the measured
history. The test supplies the actual later transfers as each
preceding write becomes available. Changing a winner in a
fresh execution could also change later traffic.

### How each comparison is scored

For readings $y$, recorded-drive prediction $p$ and alternative
$q$, set $d=(p-q)/\sqrt3$. The two projections are

$$
z_p=\frac{d\cdot(y-p)}{\sqrt3\|d\|},\qquad
z_q=z_p+\|d\|.
$$

A positive $z_q$ favours the recorded drive. A zero direction
cannot distinguish the alternatives. Also check the two tails
of $\|y-p\|^2/3$ against chi-square with one degree of freedom
per measured scalar. Conditional on the offer differences and
steering errors, the [calibrated instrument](../cycles/METHOD.md)
gives independent Gaussian errors of variance 3 on the opening
means and real loop components. These tests use conditional
detector uncertainty. They give no project-wide guarantee
across previous uses of the data.

For each instrument separately require the recorded forecast
to pass power and projection checks and the alternatives to
fail in the measured direction under **both** implementations.
The early rule requires all four primary alternatives. Require
agreement of the two forecasts for the recorded drive and
each primary alternative to within 0.1 in Euclidean norm
divided by $\sqrt3$. The early family reserves 10,400 tests
at 1% total error, giving a two-sided cutoff of 4.89935.
The late family has 1,372 tests at 1%, cutoff 4.48508.

## 2b · Where and when the contrast is resolved

Count the shortest path in corner steps from either corner
of the chosen source edge. Assign each electric meter the
smaller distance of its two corners. Use groups 0, 1, 2–3,
4–7, 8–11 and 12 or more. For fixed other currents, at distance
$r$ the earliest possible loop change due to the gain is
$r+1$ writes later and the earliest electric change off the
source edge is $r+2$. Advancing the drive moves these bounds
one write earlier. Both implementations check all preceding
positions for exact equality between predictions. The [finite
proof](Support.lean) derives these bounds when each update
reads its edge, the gain there and incoming links on the
two incident rings. The bounds apply even if the meters
cannot resolve a change.

### Early departures

Use delays 1–4, 5–8, 9–16, 17–32 and 33–64. For each meter,
also test the three sensors at home 0 together and each
separately. Across all 400 groups and windows the largest
paired numerical gap is below $2.526\times10^{-6}$. Every
recorded-drive power check passes and every defined baseline
projection has magnitude below 3.117.

The table gives the **smallest** $z_q$ across the four primary
alternatives and both methods. The first column of scores
uses 1,856 real loop readings. The next two use 29,504
opening means and 41,216 real loop readings. The last two
use the same distant groups and two alternatives changing
the second edge only.

| Start | Loops 2–3, delays 17–32 | Openings 12+, delays 33–64 | Loops 12+, delays 33–64 | Second edge, openings | Second edge, loops |
|---|---:|---:|---:|---:|---:|
| 717002 | 8.04 | 12.80 | 27.24 | 55.42 | 93.05 |
| 818010 | 10.45 | 12.02 | 27.44 | 40.58 | 72.12 |
| 919006 | 9.98 | 14.54 | 29.19 | 41.81 | 70.96 |
| 1020040 | 10.42 | 13.93 | 29.21 | 43.86 | 70.80 |

No group resolves all primary alternatives through delay 16.
Loops at 2–3 and 4–7 steps qualify at 17–32 on every history.
On 1020040 the first two groups qualify then too. The first
window where both instruments qualify together is 33–64.
All six distance groups do so on every start except group 0
on 717002, where only the loop qualifies.

For the 12+ group, pick the first other eligible move at the
source label with both incident corners at least 12 steps
from the primary source. Keep the primary move and omit or
reverse that second contribution. The distant meters also
reject both changes on every history at 33–64. The group
depends on multiple drives and includes meters near the
second edge. These scores establish dependence on a specified
contribution given the others. They do not locate a unique
emitter from the readings alone.

**At home 0 alone**, the three loop sensors together on 717002
resolve the four primary alternatives at delays 33–64, with
weakest $z_q=5.99$. On 1020040 the delayed alternative gives
4.83, below the cutoff. No other home 0 group qualifies,
including any individual sensor or any of the four sets of
local electric openings. Even the successful comparison
needs the other homes' gains from the delivered survey.

### Late departure on 1020040

Add windows 65–128 and 129–188 and use the six distance
groups and joint home 0 group for each instrument. The native
predictions pass all recorded-drive checks. Alone they
distinguish all three alternatives in 24 of 49 electric and
25 of 49 loop comparisons. The independent predictions fail
the power check in 36 electric and 37 loop comparisons.
Even the smallest recorded-drive gap between implementations
exceeds 1.21 detector errors. **None of the 98 comparisons
passes the numerical requirement.** The [precision study](PRECISION.md)
finds disagreement already before departure. The late
calculation cannot establish a reproducible field response
for passage G.

A first resolvable window depends on meter noise, grouping
and sensitivity. The experiment measures no echo, physical
range, speed, expansion or gravitational response. The
distances used here count steps on the screen.

## Replay

Run from the repository root with the original deliveries.
The late numerical scores can depend on the implementation.

~~~sh
p=model.candidate_laws.unison_shuttle.beacon
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.beacon" "$4"
python -m "$p.early" "$@"
python -m pytest -q model/candidate_laws/unison_shuttle/beacon/test_beacon.py
~~~
