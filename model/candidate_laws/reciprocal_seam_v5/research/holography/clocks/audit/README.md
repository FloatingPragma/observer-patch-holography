# Four exact comparisons and a clock test

**2b · Observer perspective and consensus.** Four real comparison coordinates
suffice for the seven first-delivery tables. Every normed real space
realizing the tables needs at least four dimensions. Even with fixed signs
for both groups of observers, the readings allow two labelled reports to
have the same three contrasts or different contrasts. A separate test rules
out interpreting the four coordinates as independent affine light phases
under the reciprocal flight and clock assumptions below.

## Records

Use [the law](../../../../SPEC.md), release 20261216-recorded-seam-v5,
job 20261216-v5-r13952-02, seed 2026120202, shot 0.
[Level 202](../../../../cloud/receipts/level202-r13952/manifest.json)
has manifest SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
In order \(C,A_0,A_1,A_2,B,B_-,B_+\), the receivers are
1597151118, 1597151106, 1597151119, 1597151113, 1565594273,
1565594284, 1565594275. C is observer 0. Each starts at its own home
entry. The [exchanges](../../../../cloud/receipts/level202-r13952/journals/exchanges.json)
give 42 off-diagonal arrival versions and seven home zeros. Each other
shared origin has one first-delivery version at each receiver.
[The join](../../receivers/stream.py) supplies 152,773,440 rows including
the receivers, with SHA-256
~~~text
3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387
~~~
The checks below read this join independently. They give exact statements
about the recorded integers. The table supplies no distances between
two nonreceivers. The [receipt-shell theorem](../../../../../../../Lean/Geometry/ObserverReceiptShells.lean)
identifies versions with dependency depths on the protected domain.
Elapsed proper time and prompt propagation require further calibration.

## Dimension lower bound

Set \(C=0,\ D=3728\). All \(A_i\) have norm 1, pair distances 2,
and distance \(D-1\) to \(B\) of norm \(D\). Two other origins suffice.

| Origin | C | A0 | A1 | A2 | B |
|---|---:|---:|---:|---:|---:|
| X = 1426063360 | 9131 | 9130 | 9132 | 9132 | 7395 |
| Y = 1378093056 | 11901 | 11902 | 11900 | 11900 | 10237 |

A norm-one supporting functional \(f\) for \(B\) has \(f(A_i)=1\).
One for \(Y-A_0\), called \(g\), has \(g(Y)=11901\),
\(g(A_0)=-1,\ g(A_1)=g(A_2)=1,\ g(B)\ge1664\).
Thus the three \(A_i\) are independent. If
\(B=\sum_i\beta_i A_i\), then \(\sum_i\beta_i=D\) and
\(D-2\beta_0\ge1664\), so \(\beta_0\le1032\).
Choose the larger of \(\beta_1,\beta_2\), say \(\beta_i\). Since
their sum is positive, \(\beta_i\ge|\beta_j|\) for the other \(j\).
A norm-one supporting functional for \(X-A_i\) takes \(X\) to 9131,
\(A_0\) to 1 and \(A_i\) to \(-1\). Its value on \(B\) is at least
1736 and at most \(\beta_0-\beta_i+|\beta_j|\le1032\).
This contradiction proves affine independence of the five receivers.
See [FourReadings.fourIndependent](../../receivers/FourReadings.lean).
The gap of 704 here uses exact supporting equalities. It gives no tolerance
for rounding the inputs.

## Counting all feasible faces independently

Give \(A_i\) four entries equal to 1 except for \(-1\) at zero-based
slot \(i+1\). Write
\[
 B_h=(D+h,D-a+h,D-4-|h|,D-b+\sigma h),\quad h=0,-1,1 .
\]
For each receiver at \(p_j\) require
\(\max_i|x_i-p_{ji}|=r_j\). The signed tests additionally require
\(\max_i(x_i-p_{ji})=r_j\) at the first four receivers and
\(\max_i(p_{ji}-x_i)=r_j\) at the other three.

Intersect the seven closed boxes. For each coordinate of the intersection
choose its lower endpoint, upper endpoint or strict interior. Retain only
the lower choice for zero width. An interior coordinate cannot attain a
box boundary. Thus each of the at most 81 choices either works throughout
or fails throughout. [The integer scanner](faces.cpp) computes one bit per
choice and intersects the seven sets of successful choices.
[The Python checks](audit.py) use direct distances at endpoints and exact
midpoints on examples from each realized dimension and all isolated rows.

Every table below has zero infeasible rows. Counts give the **largest**
number of free coordinates on any feasible face for that row.

| \(a,b,\sigma\) | Signs required | 0 | 1 | 2 | 3 |
|---|---|---:|---:|---:|---:|
| 2, 4, + | No | 19 | 55,690,028 | 97,083,336 | 57 |
| 3, 4, + | No | 7 | 55,690,038 | 96,560,829 | 522,566 |
| 3, 4, − | Yes | 8 | 55,690,112 | 97,083,320 | 0 |
| 3, 5, − | Yes | 7 | 55,690,098 | 96,560,824 | 522,511 |

The first placement forces keys 1597150344 and 1597150346 to coincide
at \((8,6,8,8)\), and 1597150392 and 1597150393 at \((9,7,9,9)\).
The signed third placement forces origin 1597151115 to
\((2,2,2,0)=A_2+\mathbf1\) by its readings
\((2,3,3,1,3726,3725,3727)\). Its three contrasts
\((x_i-x_0)_{i=1}^3\) equal those of \(A_2\).
The fourth placement permits \((2,2,2,t)\) for every \(-1\le t\le0\)
on exactly those readings. The quotient distance to \(A_2\), half
the spread of their four differences, can take every value from 0 to
\(1/2\).

In the fourth placement only the seven receivers are isolated. Take
one free coordinate per other origin, fixing the rest at endpoints
by continuity. Give it the lower endpoint plus
\((\mathrm{key}+1)/2^{34}\). All endpoints are integers. If the free
coordinate is slot zero, each contrast has fractional part at least \(3/4\).
Otherwise one contrast has fractional part in \((0,1/4]\) and the other
two are integers. The seven receiver contrast triples are distinct
integers. This gives an injective realization even in the three contrasts.
The label fraction proves available capacity. It supplies no measurement
of location.

**Control.** In the second placement replace \(B_+\) by \(B+\mathbf1\).
This keeps every panel distance. Origin 1565594281 has measured distances
4, 3, 3 to \(B,B_-,B_+\). With the changed placement a coordinate
attaining 4 at \(B\) gives at least 5 at one neighbor. This comparison
discriminates placements using data outside the panel.

## What reciprocal affine clocks would predict

Grant a clock \(T_i(v)=\tau_i+s_i v\) with \(s_i>0\) at each receiver.
Grant also that each home entry launches a prompt signal and its arrival
version gives the exact arrival instant. Suppose the two directions
between each pair have equal elapsed flight time. For the measured
symmetric entry \(d_{ij}\) this requires
\[
 2(\tau_j-\tau_i)=d_{ij}(s_i-s_j).
\]
No common starting mark is imposed. Set \(C\)'s origin and unit for
calculation. Use the six pairs among \(C,A_0,B_-,B_+\).
Let \(w=s_{A_0}-s_C,\ p=D-1,\ q=D+1\). The two triangles through
\(C,A_0\) give \(s_{B_-}-s_C=(2-p)w\) and
\(2(\tau_{B_-}-\tau_C)=p(p-2)w\), with \(q\) replacing \(p\) for
\(B_+\). The last pair gives \(2(p-1)(q-p)w=0\).
Thus all four starts and rates coincide. Attach \(A_1,A_2\) to
\(C,A_0\), and \(B\) to \(A_0,B_-\). Two different distances to
synchronized receivers force each added start and rate to coincide.

Twelve pairs fix all relative starts and rates. On each unused pair
the reverse entry predicts the forward entry. All nine match, including
3,728 for C to B. Changing the latter to 3,729 fails. Unequal synthetic
starts and rates are recovered exactly in a separate control.
The held reversals check the equations. Reciprocity of the versions also
follows from the dependency graph and cannot establish optical reciprocity.

Consequently **no nonconstant affine function of the four coordinates
can be the time of these seven launches under the granted assumptions**.
The five affinely independent anchors would be simultaneous. This excludes
four independent flat affine null phases as a complete assignment of these
events under those assumptions. The classification as three contrasts
plus a local receipt in [the signed chart](../../receivers/glue.py) uses
no such assignment.

## How large a failure of reciprocity would repair the timing?

For a specified diagnostic take equally normalized null phases with
tetrahedral unit directions summing to zero. This sets
\(\tau_i=\sum_k e_k p_{ik}/4\), with possible sign reversals \(e_k=\pm1\).
Use one fixed phase unit. For each pair let \(\epsilon\) bound the absolute
difference of its two inferred flight times. Every cycle \(K\) gives
\[
 \epsilon\ \ge\
 \frac{2|\sum_{ij\in K}(\tau_j-\tau_i)/d_{ij}|}
      {\sum_{ij\in K}1/d_{ij}} .
\]
The maximum is sharp. The two oriented inequalities per edge are
\(s_j\le s_i+(\epsilon-2(\tau_j-\tau_i))/d_{ij}\). The cycle bound
ensures no negative cycle. Shortest path distances from a zero-cost
auxiliary source satisfy all inequalities. Adding a common constant to
all rates gives positive rates and positive flight times. The
[certificate](results.json) provides an attaining cycle and rates for
every sign choice up to overall reversal.

For the fourth placement with all phases forward, triangle
\(A_2,B_-,B_+\) forces \(\epsilon\ge3478217/3476359\).
Optimizing the phase signs gives \(13894262/13909169\) on \(C,B,B_+\).
These bounds concern one supplied phase normalization and only the
reciprocity equations. Unknown phase gains, nonlinear clock rates,
latency, moving receivers, curved optical geometry and discretization
are separate questions. No physical distance, acceleration or de Sitter
rate follows from this test.

## Replay

From this directory use Python 3.11 or later, a C++17 compiler supporting
128-bit unsigned integers, and the local [joined file](../../receivers/stream.py).
The scanner reads the file once per placement. The small tests read
only the receipt and panel.

~~~sh
python -B audit.py /path/to/v5-matched.bin
python -B -m pytest -q -p no:cacheprovider test_audit.py
~~~
