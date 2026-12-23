# Can comparing two records supply the missing power of time?

**A first arrival count passes the longer 24-gap comparison at all 320 homes. It fails at 300 homes at 32 gaps and at every distant tip in two shells.** A continuum calculation shows why the count was worth trying. It also exposes a missing step between a shortest import and a physical light signal. The final law remains open.

[Design and prior exposure](PAIR_PLAN.md) · [Reader](pairs.py) · [Exact results](pairs.json) · [Input records](measured.json) · [Checks](test_counted.py)

## 1 · Substrate

Use the [same delivered parent intervals](README.md) on four Level 2 Unison Spindle histories and the matched Loom histories. Enter a pair only when **both** events lie in the open interval. A pair straddling a cut can contribute to the long interval and neither half. The [single-event bound](README.md) therefore need not apply.

* **Local pairs.** At each home with $n$ events inside, count $n(n-1)/2$ comparisons.
* **First arrivals.** For each event count its first import by each other home. Give equal weight to all recipients at the same minimum lag from that sender, normalized to one across the whole shell before restricting the interval. Use ancestry, regardless of how many paths realize it.

For tips at $i,j$ separated by $k$ labels, write $d$ for graph distance and $b=\max(1,d)$ for the minimum positive import lag. For a local pair use $n=[k+1-b(i,x)-b(x,j)]_+$. For a first arrival from $x$ to $y\ne x$ there are
$$
 [k+1-b(i,x)-d(x,y)-b(y,j)]_+
$$
possible send labels. Both formulas follow by counting the inclusive integer range from the earliest send to the latest send. The reader accumulates integer counts by shell size and divides with exact fractions. A second implementation follows the import waves and checks individual pairs at selected tips.

## 2a · Observer measurements

Receivers 0 and 319 can each evaluate both rules. They agree because the measured parent layout is common. Their two copies and the repeated layouts count once. The pair weights are proposed ways to read the intervals. No elapsed time or physical measure is supplied by the packets.

For returns to the starting home the trial assumes equal duration per gap. Calibrate one target at 8 gaps for each rule by the [fixed midpoint procedure](PAIR_PLAN.md) on 8 and 16 gaps. Multiply that target by $(k/8)^4$ at length $k$. The local counts were explored before the plan. First arrival results were held out. The published records are available to everyone.

| Gaps | Local pairs within one sixth | First arrivals within one sixth | First arrivals divided by prediction |
| ---: | ---: | ---: | ---: |
| 8 | 320 | 320 | 1.068–1.101 |
| 16 | 320 | 320 | 0.899–0.983 |
| 24 | 260 | 320 | 0.838–0.908 |
| 32 | 0 | 20 | 0.773–0.847 |

## 2b · Shared evidence

Start at home 0, at the first active version. Move the other tip to a different home at version 17. For this comparison only, align the first versions, assign one common time per gap and take minimum import lag as light range in the same units. The flat prediction relative to the 16-gap return at home 0 is $(1-d^2/16^2)^2$. Keep the tolerance of one sixth at every destination. No new scale is fitted.

| Lag | Destinations | Local pairs passing | First arrivals passing | First arrivals divided by prediction |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 11 | 11 | 11 | 1.052–1.097 |
| 8 | 21 | 19 | 6 | 1.052–1.272 |
| 12 | 21 | 15 | 0 | 1.371–1.862 |
| 15 | 21 | 4 | 0 | 3.320–6.277 |

Both rules fail the required transfer. Even at fixed lag the different tips can give quite different readings. The test does not distinguish finite resolution, an incorrect range or clock, curvature and an incorrect volume rule.

## Why first arrivals have a special continuum limit to test

This is an exact calculation in a **supplied** flat 2+1 dimensional chart, independent of the measurements. Take a causal diamond $D$ with tips $0,b$, timelike separation $\tau$ and speed one. Count future null pairs by
$$
 F(D)=\int_D d^3x\int_0^\infty dr\int_0^{2\pi}\frac{d\theta}{2\pi}
 \mathbf1_D(x+u),\qquad u=(r,r\cos\theta,r\sin\theta).
$$
The offset measure is Lorentz invariant under transformations preserving the future cone. In polar coordinates $\mathbf1_{u^0>0}\delta((u^0)^2-|\mathbf u|^2)d^3u$ gives $dr\,d\theta/2$ after integrating the positive time root. Thus the chosen measure differs only by a constant. For fixed $u$, the allowed $x$ form the diamond with tips $0,b-u$, since $u$ is future directed. In the rest frame of $b$ its squared duration is $\tau^2-2\tau r$, nonnegative up to $r=\tau/2$. Integrating the disk cross sections of a flat 2+1 diamond of height $s$ gives $\pi s^3/12$. Consequently
$$
 F(D)=\frac{\pi}{12}\int_0^{\tau/2}(\tau^2-2\tau r)^{3/2}\,dr
     =\frac{\pi\tau^4}{60}.
$$

Local pairs also give a fourth power at rest. In a chosen rest chart the integral of the squared time span divided by two over the disk gives $\pi\tau^4/48$. Requiring both events at the same spatial address chooses a frame. The null offset calculation removes that choice in the ideal chart.

Even a perfect fourth power would therefore leave a lower-dimensional explanation. It would take independent measurements to identify a third spatial direction. In particular, the calculation does not prove that the discrete first import shells converge to uniform physical null directions or that the label increments have a common proper duration.

## Replay

~~~sh
python -B -m model.candidate_laws.unison_spindle.counted_time.pairs
python -B -m pytest -q model/candidate_laws/unison_spindle/counted_time
~~~
