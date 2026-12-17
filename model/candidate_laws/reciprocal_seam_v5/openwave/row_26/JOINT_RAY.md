# Can U and T distinguish a source from its probe?

**2a · Yes, on this calibrated release.** Even when the separate
distributions of source and probe stay fixed, reversing their correlation
changes T's chance of finding a neutral by **1/64** at the second stop.
More generally, U and T predict all 780 reserved H,Y frequencies
across five preparations. The largest discrepancy is below .000051.

**2b · Scope.** This recovers launch comparisons by undoing the known
scattering statistically. It gives neither a light trajectory nor a
proper duration. See [the direction test](RAY_TRANSPORT.md) and the
[one-home clock comparison](ONE_HOME.md).

## What was asked

Use [the ten homes](../row_27/probe_geometry.md) on v5 World fork 204,
Level 202 job `20261216-v5-r13952-02`, shot 0. Add 1600534000 to
U,T,H,Y = 729,550,556,559. The [receipt](joint_ray.json) pins the
manifest, extract and [angular preparation record](ray_transport.json).
The archive identifies the homes. These simulated follow-ups use
supplied enrollment, launches and terminal analyzers.
The [plan](RECOVERY_PLAN.md) followed a pilot rank calculation.

Use fresh copies at each stop. U and T count CU and TH immediately
following UT. H and Y count HY. Start from release and leave earlier
visits unmarked. Remaining layers miss the respective pair, so the
questions give the same answers as at the end of that four-layer list.
For each axis X,Y,Z record plus, minus,
both occupied or neither. The [apparatus](ray_transport.py) uses
terminal swaps to bring the U,T comparison to the H,Y analyzer.
Only the U,T results enter the forecast. Direct H,Y observations
on other copies are withheld.

Choose the centre or plus 54-visit program with equal probability.
Launch an active DB or AC difference with probability $p/2$ each,
otherwise the even XZ blank. Include both complementary exposures.
The active indicator $A$ projects onto the four odd exchange modes
on DB, AC, XZ, UT after delivery. The detector receives no
program or launch labels. Preserve the chosen settings
through preparation retries.

* For $p=9/16,7/16$ give the H,Y probe an independent equal mixture
  of the three positive or three negative axis poles respectively.
  U,T recover $p$ as .56257 and .43749. The signed product
  $E[(2A-1)Y]$ is $1/24$ for both, with zero covariance.
* For $p=1/2$ set the Y sign to $2A-1$, draw it independently and
  fairly, or reverse $2A-1$. All three preparations have fair Y.
  Write $c=E[(2A-1)Y]$. Here $c=2\operatorname{Cov}(A,Y)$.

| Balanced launch | Inferred $c$ | T occupied at stop two |
|---|---:|---:|
| Aligned | 1.000044 | .406261 |
| Independent | −.000102 | .398447 |
| Reversed | −.999919 | .390619 |

Estimates are unclipped. This is classical correlation. For just these
three launches, [integer exchange propagation](test_joint_ray.py)
gives T occupancy $9/32$ at stop one and $(51+c)/128$ at stop two.
Count T-only plus both. U stays insensitive, at $1/8$ then $13/64$.

## Why the forecast works

The [delivery span](HELD_PHASE.md) has dimension five. Including both
probe positions gives dimension ten and 100 real Hermitian coordinates.
Each stop contributes at most five beyond normalization from the
three signed contrasts and two independent occupancy totals.
[Exact ranks modulo 1009](test_ray_transport.py) reach 96 after 19
stops and 100 after 20, saturating the bounds. Thus 20 stops suffice and are necessary
for complete recovery in this measurement class, even allowing
arbitrary correlations on that support. Disconnecting TH leaves U,T
insensitive to the probe with at most 25 independent comparisons.

For precision use 24 stops. The [decoder](joint_ray.py) computes a
row of $D$ for each U,T outcome by propagating the ten input basis
vectors. Rows of $B$ ask for the three initial probe means, activity,
signed product and 156 H,Y outcome probabilities at stops 1–9 and 25–28.
Full column rank gives $D^+D=I$. Applying $BD^+$ to observed
frequencies therefore recovers those targets in expectation.

For each forecast row sum squared weight ranges over stop-axis
questions to get $V$. With $N=2^{32}$ independent starts per question,
the simultaneous Hoeffding allowance is
$\sqrt{V\log(4\cdot5\cdot161/10^{-6})/(2N)}+10^{-10}$.
Add one to $V$ for comparison to independent H,Y counts.
The $10^{-10}$ term covers the numerically checked operator residual.
At total failure probability at most $10^{-6}$ the half-widths
for activity and signed product are below .000573 and .000831.
Every reserved frequency passes its own bound.

Replay from RER, including the independent six-letter check.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.joint_ray"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_joint_ray" "$p.test_ray_transport"
~~~
