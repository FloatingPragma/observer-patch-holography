# A clock that returns before the phase is sent

**One curved 3+1D interpretation fits the measured clock tests
and permits all 7,663 recorded visit lists.** A second, flat
interpretation permits them too after one change to the apparatus
motion. Both use an assumed physical realization of a free turn.
The comparison identifies what the records constrain.

[Plan](RETURN_PLAN.md) · [Calculation](radial.py) · [Results](radial.json)
· [Extended comparison](orders.json) · [Checks](test_radial.py)
· [Observer 8's chart](SKY.md)

## 2a · What the new observers read

Use six new complete L1 Latch spheres 202612925–930. All 80
receivers agree on each of the [ordinary tapes](fresh.npz).
These are 74 active writes and 480 sealed deliveries. The
[collector](fresh.py) runs through consent, checks alternate order
and verifies delivery. The tests also reproduce the unmodified
simulator output. [Receipts](fresh.json.gz)

* [First signs](NATIVE.md). The full free phase scores better
  than zero or a fifth of a period on all six openings. The
  gain across 157 signs is 15.16 and 11.60 nats respectively.
  These are joint predictions after accounting for the strict pairs.
* [Earlier field rule](../windows/SINGLE.md). At home 8, use
  opening offers and earlier transfers to predict the four hidden
  loop channels at 12 separately on each history. 280 of 296
  readings land inside nominal 95% intervals. Using the currents
  improves the score by 34.95 nats over suppressing them. A one
  period extra delay loses only 0.127 nats. Across all 42 meters,
  11,803 of 12,432 readings lie inside the intervals.
* The [reciprocal thresholds](README.md) use a controlled earlier
  opening. They constrain placement much more tightly than these
  ordinary signs. A full period of phase **before** the first
  operation gives their predictions exactly at the stated precision.

The two descriptions below give identical forecasts. They use
the same measured transfers and calibrated finite field response.
This is a reconstruction after delivery. The detector model and
the field equation are inputs.

## 2b · A common clock and signal schedule

In units $c=T=1$, put the sites on a stationary sphere of areal
radius $R=0.995/6$. Let each free clock make one radial excursion
with proper duration 1 and return to **its own** home. Then relay
its completed phase through the actual appointments. At waiting
sites assume phase-preserving storage. Assume negligible operation
times and ideal compensation of any additional propagation phase.
The port and link pulses still act at the assigned contacts.
This separates the free clock from the information it sends.

Use a static de Sitter patch only as an example of a gravitational
clock difference. For the usual hyperboloid coordinates see
[Spradlin, Strominger and Volovich, section 2](https://arxiv.org/pdf/hep-th/0110007#page=7).
For the supplied $\beta=\sqrt{1-H^2 R^2}=1/8$, write the metric
using the stations' proper time $t$,

$$
 ds^2=-\frac{1-H^2r^2}{\beta^2}dt^2+
 \frac{dr^2}{1-H^2r^2}+r^2 d\Omega^2 .
$$

The normalized embedding inner product between station events at
separation $\theta$ is
$Z=\beta^2\cosh(H\Delta t/\beta)+H^2R^2\cos\theta$.
For a same-home timelike geodesic of unit duration take
$Z=\cosh H$. For a light signal take $Z=1$. Hence

$$
 B=\frac{2\beta}{H}\operatorname{asinh}\frac{\sinh(H/2)}{\beta},
 \qquad
 L(\theta)=\frac{2\beta}{H}\operatorname{asinh}
 \frac{HR\sin(\theta/2)}{\beta}.
$$

The radial geodesic has $r(\sigma)=r_{\min}\cosh(H\sigma)$ with
proper time $\sigma$ measured from its inward turning point and
$r_{\min}=R/\cosh(H/2)$. It takes **0.211788** on the home clock.
Its initial local speed is **0.992078** inward. This requires
a launch and recapture. The home must maintain a fixed radius.
The reference returns at roughly 4.72 times the elapsed home
duration on its own clock. Its motion and this ratio are supplied
predictions of the geometry. Neither has been read independently.

Use the [earliest joint schedule](../windows/SCHEDULE.md) on
each actual list, paying $L$ on every initial, intermediate and
return leg. Priority inputs from a neighbour take at most 0.047584,
within the free interval. Use surface propagation at 0.105 for
the slower loop channel. This keeps all 5,040 input masks. The
[earlier direct-flight bound](../windows/BOUNDS.md) has different
propagation assumptions. This example does not treat every loop
change as the first arrival of light.

## Two descriptions can agree

The [surface and bulk comparison](DICTIONARY.md) gives the
same measured predictions in two spatial dimensions. That is
compatible with an effective third dimension. Isolating a
difference matters for identifying a geometry or travel mechanism.

For a separate flat control, leave a free reference at rest in
Minkowski space for unit inertial time while its home makes 2,048
synchronized radial excursions. Use speed $\sqrt{1-B^2}$ with
instant reversals and end at rest at radius $R$. Its proper time
is $B$. The largest relative change in radius is 0.001439.
Even the extremes of this variation give the same integer loop
bins. Signals along the surface have angular speed $0.105/r$
in home proper time. Neighbour signals can reach a moving home
within the free interval, even allowing the maximum excursion
in addition to the initial chord. Thereafter all homes are
stationary and relay along flat chords. These extreme accelerations
are supplied, with no account of their stress or energy.

| Choice fixed before the six fresh runs | Earlier writes fitting | Fresh writes fitting | Worst fresh duration |
| --- | ---: | ---: | ---: |
| Static patch, $\beta=1/8$ | 266/266 | 74/74 | 0.828 |
| Static patch, $\beta=1/2$ | 0/266 | 0/74 | 1.350 |
| Flat, stationary homes | 0/266 | 0/74 | 1.726 |
| Flat, moving homes | 266/266 | 74/74 | 0.937 |

Here each write is the full set of 120 visits. Failure means
the particular free return and relay cannot both fit in one
period. In the stationary flat control the full period is already
spent before the first signal.

## Stress test on all eight panels

After this comparison check every timed visit list in the
[six earlier archives](../windows/README.md), the new unaltered
histories and the paired scans. These include the preceding table.
There are 7,663 active writes with 3,240 distinct orders. The
[reader](orders.py) uses one calculation per distinct order.
It counts repetitions separately for the audit.

The patch with $\beta=1/8$ fits all, taking at most **0.954041**
per period. The fixed moving control misses two. On 914, exchange
98 on write two in the stream panel, then inspect write 15.
Exchange 106 on write four in the addressed panel, then inspect
write 14. The minimum times for the flat relay alone are
0.874265 and 0.824802, both over the available 0.788212.
The [critical paths](orders.json) include unchanged encounters.
The test assumes each one needs a physical rendezvous. These
are two actual visit lists. No causal effect of the exchanges
is inferred from differences between coupled random streams.

A **retrospective change** of flat speed to leave 0.125 elapsed
at home in the first interval restores every fit. It leaves all
5,040 response bins unchanged and the worst total is 0.999265.
The example says nothing about whether accelerations of that
magnitude are physically sustainable.

## What an independent echo would settle

If a new prompt light channel were identified, send a flash at
reunion and require two immediate round trips to the antipode
before the end of that period. In the chosen patch this takes
0.462766 periods. In the flat examples it needs 1.326667 periods
of stationary travel, exceeding the available interval. These
times are conditional predictions. No such pulse has been read.
Even one round trip to the antipodal group was unavailable on
the [earlier appointment test](../windows/ECHO.md).

The full period on a geodesic, storage, acceleration, timing of
the sites, interactions at negligible duration and phase transport
all need calibration outside these fits. So do the internal steps
of consent, joint sampling and delivery. Allowing the visits does
not prove that every physically possible message is a recorded
dependency. The [six-event comparison](SKY.md) explains why.

For the constant-curvature example, $G(n,n)=3H^2$ is fixed by
the supplied geometry. The readings constrain which schedules
work given the choices. No measured change of energy or entropy
has been shown to produce that tensor. Static patch clocks give
no evidence of cosmological expansion.
