# A timing change and a collision can be distinguished

**2a · The result.** Two counts of coincident arrivals at H and Y
predict the ratio of two independently refreshed angular tallies.
No observer needs the source flag or the arrival time to form the
prediction. Moving activity between equal-radius programs changes the
eventual coincidence probability by at least .001625. Even a random
change of timestamps, preserving the ordered checks and their marks,
cannot produce that change. A separate angular clock really can change
the rate per comparison.

**2b · Limit.** This separates a material response from a choice of
clock on the official World records. Both angular tallies are measured
on supplied copies. They have no established correspondence to proper
times at two areal stations.

## What to record

Use fork 204 of v5 Level 202, job `20261216-v5-r13952-02`, shot 0.
The [receipt](angular_ticks.json) pins the manifest and 111-home
extract. Add 1600534000 to DBACXZUTHY = 782,777,730,731,728,776,729,550,556,559.
Use the [station preparation](../../research/holography/common/settled/stationprobe/README.md)
but choose the [plus and minus directions](../../research/holography/common/settled/scatter/RADII.md)
equally. These are simulated follow-ups, conditional on completed stock
assembly and encoding. Each direction gets its 54-visit word and both
shutters. Choose activation with probabilities
$p_+=1/2+u+t$, $p_-=1/2+u-t$, splitting active offers equally between
the DB and AC differences. The blank is the XZ sum. Mean delivered
action above the electric term is $(12+14u)\pi/4$ including transport.
Stock, probe, interrogation and analysis are additional costs.

1. Split the second neutral once on HY. On every subsequent HY
   appointment ask H alone if occupied. On its first yes also check Y
   and record whether **both** are occupied. Stop after 256 checks,
   retaining unresolved runs. Let $B$ be the fraction of all starts
   with this double report. Use complete lists UT/BA, CU/TH/BD, CX/HY,
   XZ/AC, as in the [single-station test](material_rate.md). The last
   layer commutes with the check. Asking Y on earlier misses would
   disturb the experiment.
2. On separate copies switch the roles to get $A$. A double at first
   Y occupation requires a double at check one. After any Y miss only
   HY can fill Y, and doing so empties H. One joint check therefore
   measures $A$ exactly.
3. For each attempted appointment in step 1, including the last, match
   one fresh eight-home X report and one fresh Z report by ordinal
   number. Both resample the **whole** launch independently at the
   same settings. Apply the [angular analyzer](../../research/holography/common/settled/scatter/path.py)
   and tick if the neutral is on DBAC, retaining XZUT as no tick.
   Include the blanks. These pilot copies do not visit the probe.
   Match tapes after the experiment, with no assumption of simultaneous
   arrivals. Include all matched pilots in the cost.

## Prediction without reading the source

For columns plus DB, AC, blank, then minus DB, AC, blank, the first
double probabilities are $(1,0,0,1,0,0)/16$. The X tick probabilities
are $(3,3,1,1,1,1)/4$ and all six Z probabilities are $1/2$. In
particular the blank is **not** a fair X report. The [integer test](test_angular_ticks.py)
replays the exchanges with both neutrals and checks every retained
column at every age. The [native calculation](angular_ticks.py)
uses the registered generators. Including the deadline gives
$$
 A=1/64+u/32,\qquad B=.064062314+.049785596u-.013614238t.
$$
Use the unrounded coefficients and invert those two equations.
The largest unresolved probability in any column is below $1/45000$.
Even assigning every residual outcome against the transfer keeps
$\partial_t B_\infty<-.013$ for the eventual report. This is an
order-only distinction between interventions, independent of how long
the wait lasts.

For $T$ attempted checks, conditional tick counts have means
$Tq_X,Tq_Z$ with $q_X=3/8+(u+t)/4$ and $q_Z=1/2$. Thus the predicted
ratio of total rates is $R=.75+(u+t)/2$ even for a disturbed probe.
Loading and transfer alone give the **same** angular rate at the
same signed strength. The material records distinguish them.

| $16u$ | $16t$ | A | B | Predicted X per Z | Held X per Z |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | .017580 | .067186 | .780905 | .781270 |
| −1 | 0 | .013667 | .060935 | .718979 | .718753 |
| 0 | 1 | .015625 | .063202 | .781609 | .781220 |
| 0 | −1 | .015614 | .064905 | .718204 | .718774 |

Each bank uses $2^{30}$ starts and aggregate draws. Conditional on the
H durations, the independent pilots have the displayed probabilities.
For A, B, both pilot proportions and the two-tick control below,
Hoeffding and a union bound over 20 proportions give error $e=.00011$
at joint failure below $10^{-6}$, reporting the control only with
at least $.85\cdot2^{30}$ pairs. The prediction error is bounded by
$e(1+32|B_u-B_t|)/(2|B_t|)$ and the held ratio error by
$e(1+R)/(.5-e)$, together below .0127. The forecast uses the
256-check law. This bound assumes the stated preparations and
detection efficiencies.

## Why a fresh comparison matters

For unlimited waits let $L$ count ticks until the first H hit, including
that appointment. For independent signs with tick probability $q$,
$$
 E[z^L]=E[(1-q+qz)^T].
$$
The [material exponent](material_rate.md) $\gamma$ is positive and
fixed through this family. The same miss operator acts on the six new
launch columns, all with positive weights in the interior. The
convergence threshold of $E[z^T]$ is $e^\gamma$, hence that of
$E[z^L]$ is $1+(e^\gamma-1)/q$. Consequently the ratio of Z to X
thresholds **after subtracting one from each** is exactly $R$.
Dividing logarithms instead misses a discrete correction. The
threshold statement is a prediction for the continuation.

Reusing one random sign for the entire wait preserves the mean tick
count but gives threshold $e^\gamma$ for either axis. A two-report
control suffices. Among starts with a second appointment the first
two X answers differ with probability $2q_X(1-q_X)$, observed
.46044–.47609. A copied answer gives zero. This checks a specific
failure of independence. It cannot certify every later renewal.

At reference both transfer and loading have $\partial\log R=2/3$.
The [static exterior](exterior_clocks.md) instead uses
$-64M/35+\Delta W$ at its proposed stations, with a spherical source
and an independent pressure condition. The angular counter responds
even to an opposite-bearing transfer invisible in centred activation.
A directional transfer need not be spherical. Neither that symmetry
nor a physical lapse or bending follows from these clocks.

From RER run

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.angular_ticks"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_angular_ticks"
```
