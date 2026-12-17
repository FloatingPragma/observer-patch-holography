# What can six observers say about the seventh?

[Experiment](PLAN.md) · [Reader](journals.py) · [Contact calibration](pairs.py) · [Receipt](replay.json)

## Opening

The seven receivers share an origin. Withhold one column of first
counts and supplying slots. The other six report their own counts and
slots. They know the [49 panel exchanges](../receivers/README.md) for
calibration, the order along each enrolled pair or path and the chart
class. The [pairs](../../../openwave/row_04/PAIR_SITES.md) and
[paths](../../../openwave/row_04/FIELD_SITES.md) are selected using
all records before masking. This tests prediction within those
cohorts. Discovering the cohorts from six reports is a separate task.

For visible count t and calibrated panel distance d, the missing count
lies between |t−d| and t+d by the triangle inequality. Exclude home
origins. On the registered class each of the five adjacent panel
differences has magnitude one. A supplier must be one count earlier.
The lowest eligible slot wins. If a visible neighbour can supply, an
unseen neighbour can win only through a lower free slot. Apply these
tests to all visible slots as well. Along an enrolled component
adjacent origins have counts within one step. Propagate that bound
both ways. Induction from each endpoint leaves exactly the choices
extendible to the path under these local constraints. Global
enrollment can add constraints.

| Receiver | Address | Pair counts / 704 | Path counts / 38 | Display counts / 9,333 |
|---|---:|---:|---:|---:|
| C, observer 0 | 1597151118 | 704 | 38 | 9,333 |
| A₀ | 1597151106 | 704 | 38 | 9,333 |
| A₁ | 1597151119 | 0 | 0 | 3,261 |
| A₂ | 1597151113 | 0 | 0 | 702 |
| B | 1565594273 | 704 | 38 | 9,333 |
| B− | 1565594284 | 704 | 38 | 9,333 |
| B+ | 1565594275 | 0 | 0 | 37 |

Entries count unique forecasts. Every retained set contains the actual
reading. On the components, C and B also have unique supplier slots
throughout. Only B has unique counts from triangle bounds alone.
Cyclic displacement of the withheld column preserves at most two
unique count matches per fold. The display sample omits the seven
panel homes and tests one origin at a time. It includes guide sites
and examples and supplies no random population estimate.

For each unique count on the components, compute the four spatial
triples from the seven counts. Decode the B signs by subtracting
each neighbour's count from B's. Compare with the [independent reconstruction](../../../openwave/world/lens_archive.py)
using actual supplier slots. All agree. These are coordinates of a
receipt. They do not measure range to a particle. With a full
enrollment graph, the [Collider](https://github.com/muellerberndt/large-defect-collider/blob/bdc6d678ede93b2f9f143dc8f764bf515510fa3f/science/reciprocal_seam_v5/WORLD.md#2b--seven-withheld-first-reports)
can ask a stronger question. The folds above grant no such graph.

## After release

On each isolated pair D₀ and D₁ begin with two different single
charges and a blank link. Each counts its own contacts with the other
after release. Let p and y be D₀'s reversal rates at visits 1 and 2.
On the [short two-level branch](../../../openwave/row_04/PAIR_WINDOW.md)
the reversal probability is f(n) = A sin²(nω/2). Hence

    cos ω = y/(2p) − 1,      A = 2p/(1 − cos ω).

Use only these two frequencies to predict D₁ at 103 and 257. If an
unread copy records the answer at 1, the 257 probability becomes
p + f(256) − 2p f(256). The two orders at the copy give exclusive
histories. This expression changes by at most the sum of the input
errors on the unit square.

Use 2⁴⁸ simulated trials per setting. The simultaneous half width for
m frequencies is √(log(2m/0.001)/(2·2⁴⁸)) + 10⁻¹⁰. Use m = 5·352
and propagate extremes through the inverse cosine and amplitude.
For a forecast at n include n times half the angular error and the
terminal counting error. The 257 bound covers 256. All **1,056**
D₁ rates pass, with largest residual 0.00002526 and largest fraction
of an allowance below 0.395. All 352 interrupted rates reject
the continuous forecast at 257. Shifting the D₁ records cyclically
leaves 139 matches across all three settings.

Group overlapping angular intervals and require a common intersection
within every group. D₁ supplies another calibration from a fresh
one-visit rate h and two two-visit rates P± with opposite quarter
turns between visits. Use m = 3·352. On the positive short branch
of the [pulse experiment](https://github.com/muellerberndt/large-defect-collider/blob/bdc6d678ede93b2f9f143dc8f764bf515510fa3f/science/reciprocal_seam_v5/WORLD.md#2a-and-2b--transfer-a-calibration-from-one-contact),

    u = √(P+/(2h)),    v = √(P−/(2h)),    r = acos((u+v)/2),
    g = √h r/sin r,    Δ = (u−v) r/sin r.

Here g is the exchange angle and Δ the relative electric phase per
contact. These follow from the two amplitudes cos r ± i Δ sin(r)/(2r)
and transfer amplitude i g sin(r)/r after a common phase is removed.
Group the Δ intervals independently. Every group agrees in membership
with D₀. Reveal the charges only to check the assignment.

| Pairs | Common ω interval in radians per visit | Δ divided by the first group's Δ | Absolute charge difference in thirds |
|---:|---|---|---:|
| 146 | 1.57082332 to 1.57082395 | reference | 1 |
| 60 | 1.57300492 to 1.57300555 | 8.99936 to 9.00064 | 3 |
| 146 | 1.57776672 to 1.57776744 | 15.99891 to 16.00108 | 4 |

The ratio bounds use the full outer envelopes. Each group includes
both orders of the charges. A common intersection permits one frequency
within a group. It leaves equality of the exact frequencies undecided.

## Transfer to three neighbours

Carry any of the second-end calibration intervals in each family to
the [ordinary contrast test](EXCHANGE.md). Hold the contact law fixed.
After subtracting an identity term, the difference between layer
generators has norm at most e = |δg| + |δΔ|/2 relative to π/4 and
q²/108. Integrating the difference of the two unitary evolutions
bounds the one-layer change by e. Telescoping gives 3ne at return n,
also for an input with a reference. A probability difference is
bounded by the trace distance, at most this vector distance after
purification. Thus the changes of X and Y are bounded by 339e and
87e. The largest limits over the calibrations are below 0.000204 and
0.000053. Both leave the thresholds separated. This calibration
check concerns the three ordinary frequencies. The five-setting
inverse uses the specified generator.
