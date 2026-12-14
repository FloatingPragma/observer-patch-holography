# Can the observers build one clock from their separate histories?

**They can assign a common time coordinate on the measured seven-history order.** They use their own ticks and agree where their records overlap. The comparison says nothing about an absolute origin of time. At the resolution of the records, it cannot choose between [flat and weakly curved spacetime](resolution.md).

[Calculation](common_time.py) · [Coverage](common_time.json) · [Checks](test_common_time.py) · [Clock conventions](../../../reciprocal_seam/CLOCKS.md) · [v4 specification](../../SPEC.md#which-clock-and-which-order)

## What is already supplied

The inherited c6 clock counts one Planck time for each committed record, starting at each observer's own home. Take this literally as the local proper duration for this test. One may work entirely in ticks. No second clock or external time standard is needed. A separately prepared phase hand can improve resolution if its exposure per record is known. There is no such phase trace in these journals.

## How the charts meet

Use [the seven certified histories](../slice202/ranges.md) of the Level 202 primary, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Write Dᵢⱼ for the measured first receipt at j of i's home record. For j's event n, observer i finds two entries of its own clock,

* the last one in that event's dependency past, n−Dᵢⱼ,
* the first one in its dependency future, n+Dⱼᵢ.

These follow from the [previous-version order](../../../../../Lean/Geometry/ObserverReceiptShells.lean) when both entries exist. Take the midpoint. It reads n+(Dⱼᵢ−Dᵢⱼ)/2. This is a time assignment based on dependencies. The procedure requires neither a dispatch timestamp nor a pulse travelling through physical space. Calling the half-width a radar distance requires a further signal calibration.

Each pair has identical thresholds in both directions. Thus every available midpoint is n. Starting a local clock with a different additive offset shifts its coordinate on the overlaps by that same offset. Differences of offsets cancel around every triangle, so one common assignment remains after choosing an origin. An asymmetric three-station control obeys all directed distance triangles but misses closure by half a tick. A single change of origins cannot repair it.

Of the 86,526 events, 86,515 have both brackets at one or more other stations. There are 340,196 such midpoint comparisons. All six peers can check 30,625 events. From count **3,729 through 6,510** every station can check every other one. For example the peers can assign a time to observer 0's entry 4000 even though B needs entries 272 and 7728 to do so. The eleven unbracketed events are the seven homes, C(13951) and C(13952), and the last two entries at 1565594275. Each retains its own local clock label. The midpoint agreement is a consequence of the order and its reciprocal thresholds. These are not independent samples of a gravitational rate.

Assign each entry its local index in the aligned charts. This assignment is strictly increasing along each causal relation in the selected order since every distinct-station threshold is positive. Equal assigned times describe a convention for comparing records. They do not order unrelated events or imply identical proper duration per unit of a smoother common coordinate.

## What follows from the order itself?

Count the greatest number of strict precedence steps on a chain ending at a given event in this seven-history order. Every step increases the index by at least one. The receiving station's own chain reaches its nth entry in n steps. Hence the height is exactly n. A separate dynamic calculation checks all 86,526 events. This gives 13,953 distinct coordinate values. It is the pointwise earliest nonnegative integer labelling increasing by at least one along every precedence. The unit choice, the sample of worldlines and the use of record height matter. The argument derives a convenient label. It supplies no physical duration for an arbitrary causal interval.

The midpoint gives a finer statement under an extra hypothesis. Take a receiving clock with equal proper intervals in a static chart and set its rate to one. Assume exact optical accessibility with reciprocal time d. For a bracketed event whose assigned time is n, write its smooth time as n+σ. The two affirmative comparisons and their neighbouring misses give

    D−1 + |σ| < d ≤ D − |σ|.

Thus |σ| < ½ tick in this receiving observer’s chart for this event. With slack ε per inequality the bound increases to ½ + ε. A shift can remain completely invisible to all integer midpoints. In a time-dependent geometry or with nonreciprocal delays the same estimate requires a new proof. Neither the ordered records nor this estimate fixes a unique global clock in a general spacetime.

## What is still missing

In a static interpretation the ratio of equal local proper ticks is q = 1. The unknown is how far apart those ticks fall in the same smooth optical time. Even if an exact clock mapping has a small drift, rounding the two bracket edges to entries can give the very same midpoint every time. [The threshold calculation](threshold_clock.md) bounds that drift. [The release comparison](../row_26/path_clock.md) translates it into a signed acceleration integral. The absolute Planck conversion cancels from both tests.

For a stronger measurement let B record two labelled emissions and C record both receptions, with known elapsed ticks at B and a repeatable delay law. A resolvable fractional interval or a long enough continuing trace at C would decide a clock-rate contrast. A [volume survey](../row_26/volume_mass.md) offers a different comparison under the vacuum premises. The experiments must still establish which signals and clocks implement the shared optical geometry, how three spatial directions and their scales are reconstructed, and which source change predicts the result.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.common_time"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_common_time"
~~~
