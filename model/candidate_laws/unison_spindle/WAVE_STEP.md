# Can a different source strength rescue the radial wave?

**All twelve Level 4–6 surveys still exclude every constant
step.** In this particular ball model, allow the current transfer
and the preceding transfer to enter with two independent gains.
Give each survey its own step and gains, including either sign.
One Level 3 survey also excludes them. The other three Level 3
surveys admit explicit settings on the published contrasts.

The [original wave test](https://github.com/muellerberndt/universes/blob/4d7f9cb3c7194d64eaf129aea01391a0e02d1438/WAVE.md)
fixed the two gains at one and zero. The [surface turn](https://github.com/muellerberndt/universes/blob/4d7f9cb3c7194d64eaf129aea01391a0e02d1438/FIELD.md)
is a different measurement. It survives the reported Level 6 tests.

[Source reader](wave_records.py) · [Exact check](wave_step.py)
· [Elimination proof](WaveStep.lean) · [Independent controls](test_wave_step.py)

## 1 · What is held fixed?

Use the sixteen published paired surveys on Levels 3 through 6.
At level L the seeds are 1801, 2801, 3801 and 41001 plus L.
The [Spindle](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/spindle/manifest.json)
and [Loom](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1/loom/manifest.json)
manifests bind identical transactions and field reports within
each pair. Count the electric history once. Home 0 and the last
home, numbered 1,279, 5,119, 20,479 or 81,919 respectively, have
matching active history digests within each law.

This is an audit of published measurements. It reads the transfer
journals and both sets of receipts. For the electric readings
it uses the published projections with their numerical allowances.
It does not repeat those large electric reductions. The reader
pins both manifest SHA-256 digests and all four survey tables.
The earlier manifests cited for Levels 3–5 precede the Level 6
release. Each listed file digest and size agrees with the later
inventory. The latest manifest digests are

* Spindle `2e5993c450b0fe3d861177b4992964e2c9023c7af82fb331f8b653e8235db46a`
* Loom `05c3cd77a8f4f4060208e38d824f693c764ef03990442e6cdf31e28b18e8497f`

## 2a · What the receivers test

Keep the unit round survey with one common centre, radial Whitney
edges, lowest order Raviart–Thomas fluxes, zero exterior traces
and vacuum response. Let \(K=CM^{-1}C^\top N\) be that construction's
operator. Align local origin report labels by convention. Use
the next mean opening as the electric meter Y, with the last
close on the terminal cut. Let \(f_t\) be the lower endpoint's
signed load gain at each contact. For the conditional mean E
of Y the proposed recurrence is

\[
 E_{t+1}-2E_t+E_{t-1}+g K E_t
 =u(f_{t+1}-f_t)+v(f_t-f_{t-1}).
\]

The step parameter \(g\ge 0\) includes the radius conversion.
The gains u and v are common to all contacts and times within
one survey. No initial values need fitting. Every term uses an
available report. The first interior test uses the first three
reports. The weighted tests below remove any static meter offset.

### Recovering the extra source terms

For each of the 300 published frequencies k use the original
antisymmetric weight h. With T reports, set \(x=i/(T-1)\) for
\(1\le i\le T-2\). Round \(\sin^2(\pi x)\sin(2\pi kx)\)
to a multiple of \(2^{-24}\). The reader uses interval arithmetic
and requires a unique rounded integer. Use zero endpoints.
Antisymmetry gives zero sum, removing the offset even from
the term containing K.
Write F and H for the h-weighted sums of the two differences
of f in the displayed order.

Take \(w=CC^\top F\). The two numbers needed to vary the gains are

\[
 S=w^\top F=\|C^\top F\|^2,\qquad
 J=w^\top H=(C^\top F)^\top(C^\top H).
\]

At a side the two homes have opposite orientations and opposite
gains. Each adds its own signed gain to the first corner in its
oriented boundary. Their sum implements the two incidence entries
of that side. Compute the integer corner sums before taking dot
products. As a check on orientations and time weights, recover
the published squared detector norm \(\|w\|^2\|D^\top h\|^2\)
for the centred second difference D, within the reported error
on every contrast. A second calculation using only the lower
end of each side and then only the upper gave the same integers.

### Why all steps can be tested at once

The published pair of readings A and B gives residual \(A+gB\)
at unit present gain and zero past gain. With the new gains it
becomes

\[
 A+(1-u)S-vJ+gB .
\]

Use the same conditional calibration as the published test.
On the unpulsed schedule the opening differences fix the
allocations and stopping once the preparation is fixed.
The opening means and terminal closing retain independent
Gaussian errors of variance three. If the detector weights of
A and B are P and Q, a compatible reading requires

\[
 |A+(1-u)S-vJ+gB|\le 4.17529\sqrt{3}\,\|P+gQ\|.
\]

The original one percent family allowance covers these same
directions. The response coefficients change only the proposed
mean. No direction or detector error is added. This follow-up
uses previously inspected records.

Enlarge the right side by the triangle inequality. Let a and b
denote the separate allowances on A and B, including their
reported numerical errors and upper bounds on squared norms.
Every S is positive. Thus

\[
 \frac{S+A-a+g(B-b)}S \le u+\frac JS v \le
 \frac{S+A+a+g(B+b)}S .
\]

Take a lower bound from one frequency and an upper bound from
another to eliminate u. This gives \(a_1+b_1g+c_1v\le0\).
Choose a second pair giving the same inequality with subscript
2 and \(c_1>0>c_2\). Weight the first by \(-c_2\) and the
second by \(c_1\). The previous gain cancels. In each exclusion
the resulting intercept is strictly positive and the slope is
nonnegative, which is impossible for any \(g\ge0\). The
checker rounds square roots upwards and compares rationals.
One witness suffices because the uncertainty bounds apply to
all the original directions together.

### Outcomes

For example, on L6-1807 take the lower bound at frequency 121
and upper bounds at 1 and 2970. After weighting and dividing
by the sum of the weights, compatibility requires a quantity
at least \(0.13578+84209475g\) to be nonpositive.

| Level | Excluded, unit current gain | Excluded, both gains free |
|---|---:|---:|
| 3 | 4/4 | 1/4 |
| 4 | 4/4 | 4/4 |
| 5 | 4/4 | 4/4 |
| 6 | 4/4 | 4/4 |

For the other three starts, use the full covariance, taking
the variance down and residual up by their numerical allowances.
The table reports an upper bound on the largest absolute score
in detector standard errors. These settings were chosen using
the same measurements. Passing the inequalities shows only
that those contrasts leave the settings possible.

| Survey | g | u | v | Largest score at most |
|---|---:|---:|---:|---:|
| L3-2804 | 0.00123 | 2.73 | −2.79 | 3.256 |
| L3-3804 | 0.0000001 | 0.1708 | 0 | 4.076 |
| L3-41004 | 0.00010975 | 3.58925 | −3.55762 | 3.681 |

## 2b · What remains open?

The receivers can rule out this recurrence on thirteen shared
histories. Retuning the step and those two gains cannot repair
it. A different filling, boundary condition, constitutive law,
longer memory or varying clock changes the prediction. The
test supplies no measured radial distance, proper duration or
gravitational response. It leaves other 3+1D descriptions open.

## Replay

The first command downloads missing pinned projections, manifests,
receipts and transaction journals, about 180 MB. Omit the fetch
option to use a populated directory offline. The output gives
the two frequency pairs and lower bounds on the normalized
intercept and slope, or a passing point and score bound.

~~~sh
python -B -m model.candidate_laws.unison_spindle.wave_step temp/wave --fetch
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/test_wave_step.py
lean model/candidate_laws/unison_spindle/WaveStep.lean
~~~
