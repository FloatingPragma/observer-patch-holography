# Could the hands be clocks travelling between fixed homes?

**Giving every hand the same proper frequency as a resting
hand forces observer 0 and home 208 to coincide** on each
of the four larger Loom histories, if the travelling clocks
must reproduce the exact calibrated sign probabilities at the
recorded settings. This conclusion allows arbitrary paths and
different clock offsets. It needs the hypotheses below.

The [recorded signs](EXCHANGE_METER.md) have less resolving
power. Their comparison bounds a count of nearby pairs.
A [separate test using loads](EXCHANGE_RANGE.md) bounds the
separation of repeated partners without interpreting a sign
as a moving clock.

[Plan](EXCHANGE_PLAN.md) · [Reader](exchange.py) · [Paths and sign indices](exchange.json)
· [Independent tests](test_exchange.py) · [Finite consequences](Exchange.lean)

## 1 · Which events supply the comparison?

Keep the four complete [320-home deliveries](EXCHANGE_RANGE.md#1--what-changed-a-received-load).
Trace [each hand](TRAVEL.md) from reset to sign using the
paired load tuples. At a nonzero transfer on an odd total
the hands exchange. Every hand that moves is read by the
end of that write. The origin i and the final analyser j
can differ. Use sign labels through 52 or the earlier active
end, where the two transport readers agree. There are 7,425
readings. Of these, 3,102 form reciprocal pairs in the same
write. The graph below also uses longer cycles and different
writes.

## 2a · Could a younger hand give the same probability?

For an exposure of a writes at the origin the [calibrated analyser](CLOCK_FIT.md)
predicts the probability of plus as
\[
 p(u)=A+\Re(Ce^{-i\theta u}),\qquad u=a .
\]
A and C come from the measured comparisons and the
calibrated port and transport rules. Fix those operations.
They cannot absorb an additional clock rotation.
The link and hand recurrences evaluate conditional detector
probabilities from first contrasts, later port settings
and recorded transfers. No sign value selects an arc.

The [ball calculation](exchange_calibration.py) repeats
the recurrences at 704 bits, with the exact binary settings
and ideal generators. It [encloses](exchange_calibration.json)
every offset and complex coefficient within a combined
error of \(5\times10^{-11}\) of the floating-point
reader. This checks the specified mathematical response.
It cannot verify the physical meaning of the phase.

Use the common angle \(\theta\) anywhere from 0.50 to
0.55 radians per period T, covering the declared \(\pi/6\)
and the [L1 fit](MODULAR_CLOCK.md). In each history two
one-period hands that never exchange have independent
analysers. Their row vectors \((\Re C,\Im C)\) have
absolute determinant above 0.18. If they rest at their
homes for T and sample the same proper frequency as all
other hands, their two probabilities determine both cosine
and sine of the rest phase. On the branch with no extra
winding this fixes the frequency to \(\theta/T\).
Each actual sign is a single draw. These two signs alone
could never determine that frequency.

For a proposed shorter duration \(u=a-v\) the difference is
\[
 p(a-v)-p(a)=-2\sin(\theta v/2)
                  \Im\big(Ce^{-i\theta(a-v/2)}\big).
\]
Keep an arc from i to j when this cannot vanish for
\(0<v\le a\). A sufficient test for \(0<v\le b\) uses
\(0.55 b<2\pi\) and the argument interval
\([0.5(a-b/2),0.55a]\) of width less than \(\pi\).
Check that the imaginary part has the same strict sign
at both ends, with margin \(10^{-6}\) by ball arithmetic.
Consecutive zeros are \(\pi\) apart. Use b equal to a
for the full test. A second test uses b equal to one if
the hand was at rest until the last write. The [control](test_exchange.py)
finds other settings where a shorter exposure really can
give the same probability.

## 2b · Add times around a directed cycle

Take fixed comoving homes and cosmic proper time in
units of T. Let the end of write n at home i have time
\(n+\delta_i\). The offsets are arbitrary and stay fixed.
Take the clock to run continuously from the origin's
reset at \(n-a\) to the holder's sign at n. A path and
duration are specified conditional on the settings. There
is no averaging over hidden alternative phases.

On a retained arc equality of the two probabilities
requires a proper duration \(u\ge a\).
The causal path has available time
\(t=a+\delta_j-\delta_i\). Its proper duration satisfies
\(u\le t\). Hence \(\delta_j\ge\delta_i\). Any directed
path back forces equality. This is a cycle of inequalities
on offsets. The hands need never return in chronological
order on that cycle.

For the flat slicing \(ds^2=-dt^2+S(t)^2|dX|^2\)
with light speed one, let r be the coordinate separation
times the smallest scale during flight, in light periods.
If v is peculiar speed, then \(r\le\int v\,dt\) and
\(u=\int\sqrt{1-v^2}\,dt\). The Euclidean triangle
inequality for the integral of these two components gives
\(u^2+r^2\le t^2\). Waiting and changes of direction are
allowed. At equal offsets \(u=t=a\) and r vanishes.
This applies to any positive continuous scale on the
interval. It also applies directly to any pair of paths
with an independently justified time and distance inequality
of this form.

| History | Retained arcs | Homes forced to coincide with 0 | With rest before final write | Using only age one | Arcs from 0 to 208 and back |
| --- | ---: | ---: | ---: | ---: | ---: |
| L2-6093 | 1127 | 282 | 296 | 216 | 15 and 14 |
| L2-7093 | 1241 | 281 | 297 | 248 | 15 and 13 |
| L2-8093 | 1312 | 294 | 302 | 255 | 13 and 13 |
| L2-9093 | 1248 | 283 | 292 | 229 | 14 and 16 |

The first two numbers and paths use the full test.
Counts include 0. The [certificates](exchange.json) index
each sign from zero in write order then analyser order.
Each row lists origin, analyser, write, age, plus bit and
membership in the full and terminal tests. Home 208 is
the [assigned opposite](CUTOFF.md) of 0. Across histories
the full test would identify 510 of 640 opposite pairs.
This contradicts a positive opposite separation under
the joint clock hypotheses. [Lean](Exchange.lean) checks
the two-row implication, path monotonicity and the
zero-separation inference. The phase selection, archive
graphs and physical correspondence are separate.

### Which alternative remains?

The earlier [turning paths](TRAVEL_CLOCK.md) run at
speed 24/25 even between appointments with no exchange.
The intrinsic clock is faster by 25/7 to compensate.
In that construction the two hands used to fix the rate
do not rest. The example evades the present result.
Keeping the phase at the origin before reading the hand
elsewhere also changes the comparison. Thus a travelling
clock that ages like a resting clock cannot at the same
time supply positive ranges between these fixed sites
under the given assumptions. This leaves open an effective
field interpretation with different physical endpoints.
