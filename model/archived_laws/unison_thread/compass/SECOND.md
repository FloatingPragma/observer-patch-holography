# Does a second set of meters see the change?

**Yes on two of the three histories, with a restriction on which
directions are measured.** On those histories the closing readings
alone distinguish higher from lower cost on their available modes.
The full three-mode comparison also survives replacing most of the
openings with closing measurements. This replacement reuses some
opening readings.

[Plan](SECOND_PLAN.md) · [Reader](second.py) · [Results](second.json)
· [Extracts](second_view/hashes.json) · [Checks](test_second.py)
· [Full replay](REPLAY.md)

## 2a · Which readings remain independent?

Use the **same groups of closes** as the [earlier test](LATE.md).
In each history observer 0 reads the reports at seal, with 1279
checking the same measurements. The origin clock advances
$\pi/(6\log 3)$ per active write. Compare a closing report to
the opening on the very next local write. No evolution of the
electric field occurs between this pair of meters.

The [priority](../../unison_shuttle/law.py) on a lower-to-upper
oriented edge uses the previous closing meter $C$ through
$\Delta C-|\Delta|/2$, where $\Delta$ is the final lower load
minus the final upper load. A closing error can thus change later
contacts and the selection of quartiles. Let $M$ select just the
edges with $\Delta=0$ separately on each close. Their errors
never enter the appointment decision. A new closing meter replaces
them at the next step. They affect journal contents and hashes.

Condition on the trajectories through the contact choices, opening
contrasts and priority inputs that can affect the choices. Do not
condition on the unused meter values, seed or journal digests.
Under the calibrated independent Gaussian draw model the selected
closing errors therefore retain variance three and are independent
of the next opening average errors. This is fresh noise on the
same underlying field. The [control](test_second.py) changes
scores on the two types of edges separately. A large change on
an eligible edge leaves priority fixed. Changing the other scores
can change the appointments.

The [priority replay](priority_check.py) covers [2,031 transitions](priority.json).
Replacing 3,848,026 eligible readings by extreme values preserves
every next order. Reversing the excluded readings as a group
changes the local visits on every transition. Testing equality
immediately after contact instead of at the end of the entire
write would admit 20,874 readings that can affect priority.
These interventions test the appointment function only.
A [separate calculation](second_check.py) checks both deliveries
via divergence, orthogonalization and Poisson-mixture tails.

## Two distinct comparisons

Let $G$ contain the three orthonormal gradient columns. With
$J=G^\top M G$, project a closing meter vector $C$ to
$J^{-1/2}G^\top M C$. The same formula gives the restricted
opening reading from the next average $Y$. Each has covariance
$3I$. The minimum eigenvalue of $J$ across the three histories
exceeds 0.902. The mask varies. Other angular and circulating
components can contribute to this **restricted** reading.

For the full projection use $G^\top(MC+(I-M)Y)$. This restores
the original dipole mean and covariance $3I$. The shared noise
fraction with the original reading is the temporal average of
$\mathrm{tr}(I-J)/3$. It is a fraction of projected variance.
Apply the same noncentrality inversion as in the [first
comparison](LATE.md), with the same calibrated zero.

| L3 start | Eligible edges, mean | Closing only, difference interval | Opening restricted, difference interval | Full replacement, difference interval | Shared noise |
|---|---:|---:|---:|---:|---:|
| 1573001 | 98.15% | [0.674, 1.992] | [0.671, 2.002] | [0.663, 1.984] | 1.82% |
| 1573002 | 92.85% | [−0.709, 2.917] | [−1.385, 2.591] | [−0.769, 3.280] | 7.15% |
| 1573003 | 99.13% | [1.088, 2.439] | [0.967, 2.336] | [1.037, 2.399] | 0.87% |

The restricted difference between meters has variance six in
each coordinate. Summing its squares divided by six across
the entire window gives smaller chi-square tails of 0.491,
0.156 and 0.452. The full replacement with temporal means
removed gives varying cost floors of 0.1629, 0 and 0.1586.
The two group endpoints for each instrument, complement bounds,
varying test and agreement check use 20 tails per history at
0.0001 each. A union bound is 0.006 across these comparisons.

## 2b · What transfers to the small-ball calculation?

Only the full replacement reads the original three modes directly.
In the [specified harmonic continuation](LATE.md) the positive
contrast survives a worst-case higher-mode contribution below
radius fractions 0.08857 and 0.11276 on 1573001 and 1573003.
The short history is inconclusive. Repeated measurements of the
same electrical projection do not identify a physical radius,
entropy response, area or gravity.
