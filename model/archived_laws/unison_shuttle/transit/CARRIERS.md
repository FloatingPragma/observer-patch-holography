# Can home 0 follow a moving sign with a second instrument?

**Yes, on three of eight passages the electric readings distinguish
the recorded path from both controls.** This uses the planned
16 comparisons on four settled L3 histories. Only one passage
clears both tests if we also include the earlier station tests
in the same error budget. No tracked sign connects any of the
37 routes that opened early in the growing chart.

[Station plan](CARRIERS_PLAN.md) · [Reader](carriers.py)
· [Station observations](carriers.json) · [Check](audit_carriers.py)

[Path plan](TRAIL_PLAN.md) · [Reader](trail.py) · [Every visited
home and contrast](trail.json) · [Check](audit_trail.py)

## 1 · Which sign did the observers follow?

Take the [same deliveries](WAIT.md) at home 0, after the seal
of each ordinary neutral settlement. Use local closes 1–900 on
717002, 919006 and 1020040 and 1–500 on 818010. Each active
write counts $\pi/(6\log 3)$ on the originating reference clock.
The five stations are 0, 654, 572, 1204 and 1019. The arrival
tables and chart scores were known before this follow-up.
The path test followed the station results on these same surveys.

Read the signed discrepancy $q$ as load minus one. At each
appointment use the two recorded words in local order to follow
a single nonzero sign through a stay or exchange. End both
identities whenever two nonzero signs meet. Opposites disappear.
Equal signs start fresh segments. Check the occupation at each
close. A passage runs from the last station close of a segment
to its next station close at a different home. Visits to the
same station update the departure. Two passages can belong
to one segment.

On 1020040, for example, a positive sign leaves the observation
at **0@561** and next reaches a station at **1019@750**. Here
$h@n$ means home $h$ at its own close $n$. The sequence starts
0, 2, 65, 3, 3, 3, 2 and ends 1018, 1021, 1018, 997, 1019.
It covers 190 closes at 93 distinct homes. The available route
reaches 1019 at 568. The static and growing charts put the
first ideal arrival at 566 and 567 respectively. The sign's
actual arrival at 750 is a different observable.

| ID | L3 start | Sign | Departure → arrival | Label difference | First route lag | Static / growing minimum lag |
|---|---|---|---|---:|---:|---:|
| A | 717002 | − | 572@204 → 1204@273 | 69 | 2 | 2 / 2 |
| B | 818010 | − | 1204@33 → 572@80 | 47 | 2 | 1 / 1 |
| C | 818010 | − | 572@81 → 1204@121 | 40 | 2 | 1 / 1 |
| D | 919006 | + | 0@570 → 572@745 | 175 | 7 | 5 / 5 |
| E | 919006 | − | 1019@542 → 654@813 | 271 | 7 | 5 / 5 |
| F | 1020040 | − | 1204@499 → 572@557 | 58 | 2 | 2 / 2 |
| G | 1020040 | + | 0@561 → 1019@750 | 189 | 7 | 5 / 6 |
| H | 1020040 | − | 654@705 → 1204@815 | 110 | 9 | 7 / 8 |

## 2a · Do the electric readings agree?

At each home take the signed sum $g$ of its three **next
opening means**, positive at the lower endpoint of each edge.
Use only closes with a following opening inside the window.
[Electric balance](../../unison_loom/BALANCE.md) predicts
$g$ with mean $q$ up to a fixed home offset. The recorded
transactions choose the path. Conditional on the steering
contrasts and closing errors, the [Gaussian instrument](../current/README.md)
leaves independent errors of variance 3 in those opening means.
This tests a unit response already predicted by the law.
It cannot distinguish a network with the same balance.

### At the five stations

Centre $q$ separately at each station and fit one common gain.
Also fit the positive indicator and the negative of the negative
indicator jointly, centring both in the same way. The stations
use 15 distinct edges, giving error variance 9 per divergence.
Intervals use $z=3.341479$ for 12 two-sided comparisons at
1% total error. The occupation counts include the last close.

| Start | Positive / negative closes | Common gain [interval] | Positive gain [interval] | Negative gain [interval] |
|---|---:|---|---|---|
| 717002 | 30 / 52 | 0.81 [−0.31, 1.93] | −0.18 [−2.04, 1.67] | 1.38 [−0.03, 2.79] |
| 818010 | 21 / 10 | 1.06 [−0.75, 2.87] | 0.90 [−1.30, 3.10] | 1.40 [−1.78, 4.59] |
| 919006 | 24 / 23 | 0.44 [−1.03, 1.91] | 1.15 [−0.91, 3.20] | −0.31 [−2.41, 1.80] |
| 1020040 | 42 / 35 | 0.83 [−0.33, 1.98] | 0.80 [−0.77, 2.37] | 0.85 [−0.86, 2.56] |

All 12 intervals include zero and unit gain. Only the common
interval on 919006 also includes reversed unit gain. The
five stations alone yield zero lower bounds on focusing.

### Along each path

Use every visit, including both endpoints. Multiply by the
travel sign and sum the difference between the actual reading
and each of two controls.

* **Quiet.** Subtract the mean on all uncharged closes at
  that home with a following opening in the window. Every
  visited home had this baseline. Unit gain predicts the
  number of visits.
* **Reverse.** At the same close subtract the reading of the
  home visited in reverse sequence. Compute the unit prediction
  using the actual occupations at both homes, including other
  signs. A fixed pattern at each home cancels in either test.

For weights $w_{ht}$ on $g_{ht}$ form the contrast $C=\sum w g$
and prediction $P=\sum w q$. Combine the coefficients of each
distinct edge opening first. For edge $i<j$ take
$b_{ijt}=w_{it}-w_{jt}$ and $B=\sum b_{ijt}^2$. The standard
error is $\sqrt{3B}$. This counts shared meters once. The
table shows $P$ and $C$ with **one standard error**. For the
16 simultaneous two-sided intervals multiply that error by
$z=3.420527$ at 1% total error.

| ID | Quiet $P$ | Quiet $C$ ± SE | Reverse $P$ | Reverse $C$ ± SE | Both exclude zero |
|---|---:|---:|---:|---:|---|
| A | 70 | 132.13 ± 25.18 | 65 | 137.93 ± 35.67 | Yes |
| B | 48 | 56.54 ± 20.85 | 48 | 40.77 ± 29.39 | No |
| C | 41 | 48.61 ± 19.30 | 39 | 50.25 ± 27.06 | No |
| D | 176 | 129.44 ± 39.90 | 167 | 40.87 ± 55.21 | No |
| E | 272 | 247.61 ± 49.61 | 264 | 238.10 ± 69.28 | Yes |
| F | 59 | 77.00 ± 23.09 | 55 | 93.66 ± 31.94 | No |
| G | 190 | 216.71 ± 41.47 | 191 | 207.26 ± 58.58 | Yes |
| H | 111 | 107.24 ± 31.68 | 110 | 79.52 ± 44.50 | No |

All 16 intervals include the unit prediction. For B, C, D,
F and H both intervals also include zero. The reverse scores
for E and G are close to the cutoff at 3.437 and 3.538 standard
errors. As a sensitivity check, combining the 12 station and
16 path comparisons at 1% gives $z=3.569881$. A, E and G
still clear the quiet comparison. Only A also clears reversal.
These error budgets concern meter noise in the stated families.
Shared openings and repeated visits preclude treating the
passages as independent replications. The contrasts test known
paths in aggregate. They cannot locate the sign at every close
from the electric readings alone.

## 2b · What can the observers say about space and gravity?

All eight passages respect both chart minima at the endpoints.
Every early route under the growing conversion, three on 717002
and 34 on 1020040, has unit load at **both** endpoint closes.
Those early routes still contradict the predicted route bounds.
The sign data give no example here of a carrier travelling too
fast. Comparing labels as durations assumes equal rates and
aligned origins. The charts assign positions to five stations.
They give no intermediate physical radius, physical travel
speed, or independent test of three spatial dimensions.

The [six-beam implication](../propagation/FOCUS.md#2b--which-light-readings-follow-conditionally)
applies to each contrast separately. Let $L=\max(0,|C|-z\sqrt{3B})$.
For ideal readings $\mu_i$ on the sampled openings the meter
bound gives $\sum_i\mu_i^2\ge L^2/B$ on the coverage event.
Suppose each aperture has positive area $a_i$, physical flux
$e\mu_i$, energy integral $E_i\ge(e\mu_i)^2/(2a_i)$ and mean
focusing integral $F_i\ge4\kappa E_i/3$ with $e,\kappa>0$.
The last step assumes the calibrated null balance and optical
conditions in the linked argument. Then
[Shuttle.Focus.fixed](../propagation/Focus.lean) gives

$$
\frac{\sum_i a_iF_i}{\kappa e^2}\ge\frac{2L^2}{3B}.
$$

With the planned 16 path comparisons, the positive lower bounds
rounded down are 6.669 and 0.399 for A, 4.932 and 0.00051 for E,
and 6.520 and 0.0275 for G, quiet then reverse. Every other
passage gives zero. The sampled openings include controls.
Never add overlapping bounds or assign their energy to one
carrier. The flux map, physical aperture calibration, stress
interpretation and coupling remain open. There is no direct
measurement of gravitational focusing or particle mass here.

## Independent replay

Receiver 1279 traced the station visits backwards through the
paired words, matched the arrival tables and verified the
station fits. All eight sequences matched by digest. Computing
path variances via the graph Laplacian at 1279 reproduced
the reported path quantities within $3.05\times10^{-13}$
in absolute value. This checks the same delivered events.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
set -- ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010 ../runs/shuttle-L3-919006 ../runs/shuttle-L3-1020040
python -m "$p.carriers" "$@"
python -m "$p.audit_carriers" "$@"
python -m "$p.trail" "$@"
python -m "$p.audit_trail" "$@"
~~~
