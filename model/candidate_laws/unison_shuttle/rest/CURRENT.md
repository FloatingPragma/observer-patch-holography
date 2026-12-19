# Can one delivered history distinguish each moving sign?

**Three single histories distinguish the motion of each sign.**
In two of them the same receivers also resolve positive work
between rests at both prices. This is evidence for a moving
signed pair in one effective reading. A discrete network on
the same contacts predicts the same measurements.

[Reader](current.py) · [Tracks and scores](current.json)
· [Independent tests](test_current.py) · [Deliveries](sample/receipts.json)

## Scope fixed before reading these contrasts

This follow-up was chosen **after** the [rest comparison](PLAN.md).
Keep its 27 single-pair windows on the 32 fresh L1 settlements.
Recheck the selection from delivered slots and words alone. For
each selected interval $[i,j]$ use cuts $i$ through $j$, including
both endpoints. Compare signed positions with the divergence of
the immediately following opening means. The schedule uses earlier
closing meters. No closing or loop meter or sign enters the flux test.
The same histories and some of the same measurements enter the work
analysis. This is exploratory.

Use fixed charge gain and noise. Compare with both signs held at
their locations at $i$ and both delayed one write starting from
those same locations. Also test for motion against arbitrary
static home offsets, then for each sign against those offsets and
the other sign's path with arbitrary amplitude at each cut. Include
a two-sided residual test. Use a nominal family error of 1% across
these six comparisons per start and one pooled comparison of each
kind, reserving slots even for empty histories. For the five
contrasts use simultaneous two-sided Gaussian limits. Pool by
summing independent log likelihoods or matched projections.

Use the [earlier supplied chart](../current/README.md) at radius
$1/32$ in reference writes, unit light speed and equal duration for
each of the latest legal layers of a write. Check the two actual
tracks for timelike travel. A receiver can translate the coordinates
to its own home. No source depth, physical flux, clock synchronization
or gravitational response is implied by the construction alone.

## 1 · Paths from the recorded contacts

On every [complete settlement](sample/manifest.json) homes 0 and
79 compare the same packets. Count each shared reading once.
The [selection](result.json) depends only on slots, transfers
and charge counts. Five histories have no eligible interval.
The others each retain one positive and one negative discrepancy,
where charge is load minus one. Both move in all 27 windows.
The two endpoints of each transfer agree. Neither sign meets a
second discrepancy in these windows. The full histories eventually
lose all discrepancies.

[Each case](current.json) includes positions at the integer cuts,
the layer counts and every arrival as a triple of write label,
layer and destination home. Labels and layers start at one,
homes at zero. `visits` counts the starting position and each
new arrival at each of the 80 homes. For example, at cut 15 on
L1-910326 the positive sign is at home 45 and the negative at
19. In layer 8 of the next write they move to 42 and 18.
There are 1,740 positive and 1,671 negative transfers altogether.
The flux detector tests cut positions. It cannot distinguish
different routes between the same cuts.

## 2a · Can a receiver see motion in the opening meters?

Let $D$ have one column per contact, positive at the lower
numbered home and negative at the other. Charge conservation
gives $q_t-q_{t-1}=D f_t$ for the lower home's signed gains $f_t$.
The [electric balance](../../unison_loom/BALANCE.md) predicts
a loop contribution of zero divergence. Starting at zero field,
the opening average $Y_t$ on write $t+1$ therefore gives

$$
D Y_t+q_0 \sim N(q_t,3 D D^\top).
$$

Here $q_0$ is the charge at initialization, including all pairs.
Condition on the starts, contrasts of opening readings and
closing errors that can affect the priorities. Under the
calibrated Gaussian instrument, opening mean errors remain
independent across edges and cuts. The means are held out of
the path prediction. The weighted fluxes in this comparison
use the same data as the opening-only work calculation. The
[joint estimate](../balance/work.py) uses opening errors only
in the span of the ring columns $U$. We check $DU=0$, so that
part has independent Gaussian noise conditional on the records
used to select the paths. The monitors share the same apparatus,
paths and model assumptions.

Whiten the 79 nonconstant spatial components. Denote the result
by $Y$ and the predicted signed occupancy by $X$. For each fixed
alternative $B$ use $A=X-B$ and $S=\langle A,Y-B\rangle$.
For an unknown static pattern subtract each home's time mean
from $X$ to get $A$. To isolate one sign, project its whitened
occupancy perpendicular to **both** arbitrary static patterns
and a separate multiple of the other sign's known position at
every cut. Spatial constants drop out, so this permits even a
uniform compensating background. In both fitted tests take
$S=\langle A,Y\rangle$. Thus the result for a sign cannot be
generated by changing just the strength of the other track
or by a fixed spatial offset. An unknown additional moving
pattern can still imitate it.

For $I=\lVert A\rVert^2$, the score has variance $I$, mean
zero under the control and mean $I$ under the forecast.
Report $S/I$ with standard error $1/\sqrt I$. The log advantage
$S-I/2$ compares fixed predictions or the two predictions
after projecting out the nuisance terms. Pooled columns sum
scores and information over independent starts. Longer histories
can carry more information. Each single history has its own test.

| Control | Single histories above 4.0533 errors | Pooled contrast gain ± SE | Pooled log advantage |
|---|---:|---:|---:|
| Frozen at the first cut | 17/27 | 1.034 ± 0.032 | 537.23 |
| Delayed by one write | 11/27 | 1.057 ± 0.043 | 300.60 |
| Any static home pattern | 13/27 | 1.038 ± 0.046 | 255.96 |
| No positive motion, negative path allowed | 3/27 | 1.103 ± 0.067 | 134.13 |
| No negative motion, positive path allowed | 4/27 | 1.002 ± 0.067 | 112.60 |

At fixed unit gain, the squared residual over 1,130 cuts is
88,404.58 on 89,270 degrees of freedom. The two-sided tail is
0.0401. The smallest individual tail is 0.00309 on L1-910041.
Neither reaches the adjusted cutoff $0.01/198$. These small
unadjusted tails warrant retaining the noise calibration as
an assumption.

| L1 start | Cuts | Positive score in SE | Negative score in SE |
|---|---:|---:|---:|
| 910082 | 37–185 | 8.67 | 4.97 |
| 910134 | 17–112 | 3.40 | 5.90 |
| 910326 | 15–154 | 6.94 | 5.91 |
| 910332 | 17–160 | 5.06 | 4.61 |

The other 23 histories resolve neither sign separately at
this precision. As an additional check after seeing the results,
include all 64 individual work prices alongside the 198 tests
at a combined nominal 1% level. The Gaussian threshold becomes
4.1183. Two histories clear all five flux comparisons and both
work lower limits. On 910326 the transfer-first and midpoint
work lower limits exceed 9.22 and 8.53. On 910332 they exceed
5.99 and 5.49. The [rest implication](REST.md) applies only
with its stationary units, rest and payment assumptions.

## 2b · An observer-centred point current

For receiver $a$ set $X_h=\rho(n_h-n_a)$, where $n_h$ is the
normalized sum of the three [corner directions](../../unison/round_screen/geometry.py).
Changing the receiver translates every position together.
Align active labels, each with modular interval $\pi/(6\log 3)$,
and express time in these writes. Use straight segments for moves
and waits elsewhere. There are 7 to 15 layers per write.
At the stated radius all segment speeds are below 0.166.
The two tracks remain at least $0.345\rho$ apart even inside
layers. Fifty of the 54 tracks span three affine dimensions in
this chart. The directions and dimensions are supplied by the
chart. A measured radial coordinate remains open.

With $x_s(t)$ the resulting continuous paths, use

$$
J^\mu(t,x)=e\sum_{s=\pm1}s(1,\dot x_s(t))^\mu
\delta^3(x-x_s(t)).
$$

On the open time interval this current is conserved distributionally
by the chain rule along each path. The cut charges supply its boundary
terms. Spatial smoothing inside $0.005\rho$ preserves conservation.
Station centres are separated by at least $0.345\rho$ so closed
apertures of radius $0.02\rho$ isolate each home at the cuts.
If electric flux obeys Maxwell's Gauss law in these units, its
change through those apertures gives exactly the predicted
charge differences. The sign tracks alone determine neither
the radiation nor the forces that would turn the paths.

As a timing diagnostic, compare the nominal hand with shortening
its free turn by the proper time lost during each straight trip.
Accumulate every loss on the travelling hand **before** squaring.
All 5,314 moved hands have end-of-write readings. On this prescribed
phase branch the [unitary bound](../../unison_spindle/wall_clock/DEPTH.md#from-all-recorded-moves-to-a-bound-on-any-sign-test)
limits the change of any sign decision probability to 0.02038
per history or 0.04938 across the independent histories. This
leaves the short journeys hard to distinguish by this clock.
Neither timelike motion in a supplied chart nor an opening-flux
fit establishes rest mass, free inertial motion or the coupling
of this source to gravity.

~~~sh
python -m model.candidate_laws.unison_shuttle.rest.current
python -m pytest -q model/candidate_laws/unison_shuttle/rest/test_current.py
~~~
