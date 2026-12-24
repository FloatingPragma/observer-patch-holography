# Through the same relay twice

**Observer 0 has an early and a late comparison through home 264.**
On Spindle L2-6093 it records minus at write 1. This result enters
264's commitment at 9. That commitment enters 0's history at 17.
On another minus the labels are 127, 135 and 143. Both returns take
16 local writes. With the proposed optical period ratio 0.999,
treating those writes as direct light arrivals fails even with
one write of timing uncertainty.

[All launches and root digests](echo.json) · [Return reader](echo.py)
· [Checks](test_echo.py) · [Chart assumptions](RADAR.md)

## 2b · What travels?

Use the same four complete 320-home [Spindle histories](manifest.json).
From each [radar comparison](radar.json) keep the same target.
Take every actual sign at home 0 whose commitment can go through
the target and back by the active stop. Use both end receivers to
check the archive. The reader packs the local fields into bytes and
rebuilds every intermediate commitment. A mark follows a root to
its next users. A second mark starts only when the target first
inherits the original one.

A separate control changes the single sign byte in the first
commitment and rebuilds the subsequent hashes. At the target's
first dependence restore every parallel path to its recorded
root and propagate only the change through that target. The first
different commitment at 0 has exactly the predicted return label.
This tests a computation on the archived payloads. It makes no
second measured sign, mirror or reply. The original sign can also
reach 0 through shorter routes. Its local copy is available
immediately. This comparison asks about a particular relay.

## 2a · How much delay is needed?

Take a common proper period P at observer 0 and a fixed comoving
relay. Both light rays start at the recorded launch boundaries.
Let R be the recorded return lag, g the separation of the first
and last eligible launches, and $q=\exp(-HP)$ for expansion.
Allow the earlier direct return anywhere after R−1 and through R.
Allow the later relay as much time as the whole R periods. In units
of the first optical period the required round-trip length must
be greater than the first sum and no larger than the second.

$$
\sum_{j=0}^{R-2}q^j < q^g\sum_{j=0}^{R-1}q^j .
$$

The ratio of right to left increases with q. It is $q^g$
times one plus the last term divided by all previous terms,
in the sense $q^g(1+q^{R-1}/\sum_{j=0}^{R-2}q^j)$.
The positive limiting value of HP is unique. The latest possible
early direct return in proper periods is

$$
u_{\max}=-\frac{\log[1-q^g(1-q^R)]}{HP}.
$$

| History | Relay | First and last launches | R | Upper limit on HP for direct echoes | Latest early echo at q = 0.999 |
|---|---:|---:|---:|---:|---:|
| L2-6093 | 264 | 1, 127 | 16 | 0.00051019 | 14.092 |
| L2-7093 | 40 | 2, 49 | 16 | 0.00135876 | 15.260 |
| L2-8093 | 85 | 1, 41 | 20 | 0.00126657 | 19.208 |
| L2-9093 | 40 | 1, 10 | 16 | 0.00679982 | 15.856 |

At q equal to 0.999 the first history needs at least
$15-14.091523>0.908$ additional periods before the early
receipt window. Each other history permits a direct echo in
this two-launch comparison. Equal lags also permit a steady
distance. Scheduled waiting, a longer route, changing comoving
positions or a different clock calibration can all change the
interpretation. The proposed expanding chart explicitly permits
waiting. Its growth rate remains supplied.

## Replay from the centre

From the repository root run

~~~sh
python -B -m model.candidate_laws.unison_spindle.echo
python -B -m model.candidate_laws.unison_spindle.echo_view spindle-radar.html
~~~

Open the output locally. The [viewer](echo_viewer.html) places
observer 0 at the centre. A home at parent lag d contributes
its active reports through label $n-d$ to local version n during
repair. A parent commitment can depend on signs whose individual
values have yet to reach the receiver. The [delivery reader](echo_view.py)
separates this ancestry, computed in hindsight, from the local
signs and the complete packets arriving after active repair.

| Local label on L2-6093 | Signs in active ancestry | Active signs readable by 0 |
|---|---:|---:|
| 17 | 548 | 6 |
| 165, active stop | 2,683 | 7 |
| 188, final packet | 2,683 | 2,829 |
| 189, private seal | 2,683 | 2,829 |

This corrects the earlier replay label which counted ancestry
as receipt. The final private minus sign at 0 is separate.
The modular scale uses the ordinary branch of the supplied
clock. The [proposed distances](RADAR.md) freeze at active stop.
Changing the expansion setting preserves the actual reports.
The [continuous clock test](COAST.md) asks whether those settings
can also predict the signs of a clock carried along the routes.
