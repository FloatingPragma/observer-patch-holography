# Can a loop time a recorded transfer?

**2a · The next loop distinguishes an immediate electric turn
from a full write of delay.** Across 57,996 successive pairs
of loop reports on four 320-home Unison Loom spheres, the
measured electric readings suffice. The calculation allows a
different signed amplitude at every ring and write. It uses
neither the predicted first kick nor a replay of the field.
With a free scale in the range below, the delayed fraction
is at most 0.422 in a joint comparison with two other meters.

**2b · A limit on local interpretations.** Three homes on
each sphere have a timing pattern that the proposed field
speed cannot serve if the receiving comparisons take place
inside their own triangles. This test uses positive responses.
It leaves the missing comparisons in the
[dimension test](DIMENSION.md) free. Giving the detector
access to the partner's triangle removes the distance bound.
The speed comparison is inconclusive without the longest run.

[Readings](drift_clock.json) · [Drift estimator](drift_clock.py)
· [Three homes](clock_routes.py) · [Checks](test_drift_clock.py)
· [Period arithmetic](ClockRoutes.lean)

## Which records?

Use [all eight settled openings](manifest.json). On level 1
the receivers are 0 and 79. On level 2 they are 0 and 319.
They compare the same active records after delivery. Use each
paired contact once, each ring once and the local write labels
of the reports. Count two successive loop readings whenever
the second is present. The load comparisons determine the stop.
The four level 2 runs provide 164, 86, 65 and 43 transitions
per ring, with 162 rings each. Treat each run as a separate
preparation. Loom is a candidate. The final law remains open.

The [two-write test](DRIFT_TEST.md) found little power using
only electric readings for the impulse. Here the two successive
traces cancel the unknown initial phase. Accumulating pairs
also brings in later impulses. The
[force delay test](REPLIES.md) asks the reverse question,
how the loop reading predicts an electric change.

The [phase step comparison](PHASE_STEP.md) uses the same
57,996 L2 pairs. It splits the reports by parity, tests
delayed response at fixed total drift and also considers
large and reversed drifts. Here we keep the whole history
of each ring together and vary the immediate and delayed
coefficients jointly in the triangle below. Both analyses
use the same evidence. Neither supplies a second sample.

## The electric turn

Use the orientation of [electric balance](BALANCE.md). At ring f,
let \(r_t\) denote the oriented sum of the mean electric readings
after the kick in write t. Two separate noisy reports measure it.
Use the sum of the closings in t for C and the sum of the
two-meter averages at the next opening for O. Set \(r_0=0\)
at preparation. Let B be the measured complex doublet trace,
with the ring index suppressed.

The [determinant identity](SWEEP.md) gives the signal
\[
  \mathbb E B_t = a_t e^{-i\phi_t/2},\qquad a_t\in[-2,2].
\]
The real factor can vanish or change sign. The [action](ACTION.md)
advances the triplet determinant phase by the electric sum
times the drift coefficient. Allow a contribution from the
preceding reading as well. Test the family
\[
 \phi_{t+1}-\phi_t=xr_t+yr_{t-1},\qquad
 x,y\ge0,\quad d=x+y\le 2/3 .
\]
A full delay has \(x=0\). The specified drift has \(x=1/3,y=0\).
The range covers zero through twice the setting. Larger rates,
other memory kernels and rates that vary from ring to ring
remain outside this comparison.

Condition on the appointment lists, load preparation and
opening differences, hence on the load choices and the
admitted reports. Use the independent Gaussian meter model.
The common opening errors are independent of the differences.
Assume the conditional means are fixed and there is no feedback
from the meter errors into later means. For each trace its two
errors are independent with the same variance. These properties
follow in the specified noise model. No conclusion about
arbitrary measurement noise follows.

## Keep the shared errors

Take C as the test meter and hold O fixed. Form
\[
 P_t=B_{t+1}\overline{B_t},\qquad
 R_t=\Im\{P_t\exp[i(x C_t+y C_{t-1})/2]\},
\]
with \(C_0=0\). For any one ring, reflect the entire sequence
of trace errors by conjugation in their local phase frames.
Reflect each incident closing error about zero at every write.
Under the hypothesis this preserves their joint law and takes
every R on that ring to its negative. Indeed the transformed
trace is \(e^{-i\phi_t}\overline{B_t}\). Substitution cancels
the two mean electric terms. Every \(|P_t|\) is unchanged.
The reflection works even for overlapping pairs of readings.

To weight the comparisons, smooth O with weights
\((1,2,3,2,1)/9\) repeated at the nearest endpoint to get M.
Use \(M_0=0\). Let J be the measured signed gain summed round
the ring. Use two weights
\[
 w_1=M_t+J_t/2,\qquad w_2=M_t-M_{t-1}+J_t .
\]
They select a level and a change. The smoothing and gain
weights are analysis choices. For each w compute one number
per ring over the full history,
\[
 U(w)=0.2\frac{\sum_t w_t R_t}
                   {\sqrt{\sum_t |w_t P_t|^2/2}},
\]
using zero in a zero denominator. Write \(U_i=U(w_i)\).
For each of \(u=U_1,-U_1,-U_2,U_1-U_2\), the nonnegative
factor \(F=\exp(u)/\cosh(u)\) has expectation one, since
the two reflected values sum to two.

Neighbouring rings share seam errors. Use the **square root**
of each factor before multiplying across rings. To see the
bound, integrate over one seam's independent error sequence
with everything else held fixed. It occurs in only two ring
factors. Cauchy–Schwarz bounds the integral of the product
of their roots by the product of the roots of their integrals.
Continue with each independent sequence, including the trace
errors that occur in one factor only. The product expectation
is at most one. Counting the two copies as independent can
violate that bound. The [test](test_drift_clock.py) gives a
two-factor counterexample.

Exchange C and O and repeat. Average the eight products, four
directions in each role. They may be dependent. Each has
expectation at most one, so the log of the average L exceeds
\(\log(1/\alpha)\) with probability at most \(\alpha\) at a
fixed true pair. Retaining all pairs below the cutoff gives
an outer confidence set without selecting a rate in advance.
The histories were explored in choosing the weights and
statistics. The nominal coverage is for the stated fixed
procedure. It has no correction for that exploration.

## What survives?

| Drift test, log of average | Level 1 | Level 2 | Level 2 without 6093 |
|---|---:|---:|---:|
| Zero turn | 2.23 | 32.38 | 21.70 |
| Half the specified turn | 0.22 | 14.36 | 9.55 |
| Specified immediate turn | −0.36 | −3.89 | −3.14 |
| Twice the turn | 0.36 | 6.56 | 4.51 |
| Specified turn split equally | 0.67 | 7.73 | 5.42 |
| Specified turn one write late | 1.73 | 17.60 | 12.24 |

Reserve error 0.05/3 for this instrument. The cutoff is
\(\log60=4.0943\). On level 2 the projections for x and y
are [0.2013, 0.5278] and [0, 0.1667] with outward rounding.
The total d lies in [0.2430, 0.5348].
**For every rate in the allowed range**, assigning at least
half the drift to the preceding reading gives L at least
6.05. Omitting 6093 the certified lower bound is 3.92,
insufficient at the joint cutoff. A separate 5% drift test
alone bounds the delayed fraction by 0.369 on all four
settlements and 0.458 without 6093. Each bound refers to
a coefficient in the phase reading. It gives no fraction
of a light travel time.

### Covering the continuous rates

Use a square mesh of width \((2/3)/96\) in x and y. For
each of the eight products, the log is a sum over rings
of \((u-\log\cosh u)/2\). Its second derivative along
one axis is bounded above by \(\sum_f |u_f''|\).
The term in the squared first derivative is nonpositive.
Write u as a sum of imaginary parts with complex weights
A multiplying the phase rotations. Along x a bound is
\(\sum_{ft}|A_{ft}|C_{ft}^2/4\). Along y use the preceding
C. Exchange the meters for the other role.
Sequential linear interpolation lowers each log by at most
the sum of the two bounds times squared mesh width over
eight relative to its bilinear interpolant. Use the smallest
of the four vertex values for each log, subtract its allowance,
then combine the eight. The largest allowance is below 0.093
on level 2. Subtract another \(10^{-6}\) in floating point.
Include the entire cell if the lower bound is below the
cutoff and intersect with the triangle. On the immediate
axis use the one-dimensional version. A separate scalar
implementation checks the sums at nodes and inside cells.

## Can the same meters distinguish reversed drift?

**2a · A sharper test on the same reports.** For immediate
drift in [−1, 1], the full L2 outer set with the four-panel
allowance is [0.285, 0.490]. The [original test](PHASE_STEP.md) left a
negative interval and another at high positive drift. The
new calculation uses both electric readings for the test
and borrows its weights from neighbouring labels.
Leaving out the longest settlement still admits negative
drift. This test assumes zero lag and a constant common
coefficient. The [joint lag test](#the-electric-turn)
addresses a different family.

[Calculation](phase_neighbors.py) · [Checks](test_phase_neighbors.py)

Use the same orientation as [the phase reader](phase_records.py).
Each [opening instrument](law.py) has error variance
\(2/s\) per seam. The two independent readings average to
variance \(1/s\), the same as the closing. Use
\(m_t=(C_t+O_t)/2\). For consecutive pairs form
\(n_t=(m_{t-1}+m_{t+1})/2\), using zero beyond the ends
of each settlement. Let J denote the signed circulation
of current gains. For each of
\(w=n_t,n_t+J_t/2,m_{t-1}+J_t\) and
\(a=0.15,0.30,0.45,0.60\) compute
\[
 Y_t(d)=\sum_f \sin(a w_{ft})\,
  \Im\{B_{f,t+1}\overline{B_{ft}}\exp(i d m_{ft}/2)\}.
\]

Separate even and odd starts **within each settlement**.
For one parity hold the other parity's electric readings
fixed. This fixes the weights given the load and contrast
records. Test labels now use disjoint pairs of trace errors
and independent electric errors. Within a label reflect
all the trace and seam errors together as in the
[phase test](PHASE_STEP.md). At the true d this negates
Y, so conditional on magnitudes the signs are independent
and fair, ignoring zeros. Combining both parities as if
independent would invalidate this argument.

Use the [same interval calculation](phase_step.py) with
2,400 cells. For each channel bound the conditional
two-sided sign tail by \(2\exp[-(\sum Y)^2/(2\sum Y^2)]\).
Take the union bound across 12 weights and two parities,
then across the four L2 panels. The simultaneous cutoff is
0.05/96. A true d occupies one cell. This inversion requires
no search penalty across d. Both this design and earlier
variants were explored on the same records. The nominal
allowance covers the listed comparisons for a fixed procedure.
It does not cover the history of developing that procedure.

| L2 panel | Pairs | Outer set with 24 channels and 5% per panel |
|---|---:|---|
| All | 57,996 | [0.2975, 0.4709] |
| Without 6093 | 31,428 | [−1, −0.9775] or [0.2433, 0.4859] |
| Pairs ending by 24 | 14,904 | [−1, −0.7900] or [0.1891, 0.6417] |
| Later pairs | 43,092 | [0.2791, 0.5225] |

On L1 the full panel leaves the whole range.

**Weight control.** The earlier \(m_t=(C_t+2O_t)/3\)
overweighted the opening. This keeps the reflection symmetry
but raises the per-seam variance from \(1/(2s)\) to \(5/(9s)\).
It gives [0.2808, 0.5234] after the following calculation.
The control reuses the data and has its own four-panel allowance.
For this control the exponential bound alone still
leaves [−1, −0.9825] on the full panel. To check those 21
cells use the same sign tail for \(w=n_t+J_t/2,\ a=0.15\)
at starts 1, 3, 5 and so on. This channel is included in
the 96 above.

Write v for the vector of cell-centre sums and e for the
componentwise absolute interpolation errors. Put
\(b=1024/\|v\|_2,\ q_i=\operatorname{round}(b|v_i|)\).
For a fair-sign draw to match or exceed the observed
absolute sum anywhere in the cell, its rounded absolute
sum must reach
\[
 b\left(\left|\sum_i v_i\right|-2\sum_i e_i\right)
 -\sum_i\big|q_i-b|v_i|\big|-10^{-6}.
\]
One error allowance applies to the observation and the
other to the sign draw. A zero norm or nonpositive threshold
retains the cell. Count the subsets with signed sum at
least the threshold by the coefficients of
\(\prod_i(1+X^{q_i})\). A subset of weight k gives
\(2k-\sum_i q_i\). Double the upper count for symmetry
and divide by the number of sign words. The largest upper
tail is below 0.000100 across those cells, below 0.05/96.
This tightens the bound on the same conditional tail.
The exclusions concern the direction of a recorded turn.
They do not calibrate a proper second.

~~~sh
python -B -m model.candidate_laws.unison_loom.phase_neighbors
python -B -m pytest -q model/candidate_laws/unison_loom/test_phase_neighbors.py
~~~

## Put three readings on one scale

For the instantaneous comparison use the complete histories
in the [electric kick test](STEP.md). Let g be the coefficient
of the measured loop force. The drift and kick enter different
equations. In a linear mode of spatial frequency k their
product gives the squared step \(h^2=gd\). Use only opening
hands or hands with no crossing in their last write for the
[phase test](CLOCK_FIT.md). Those signs require no evolved
link. Freeze their reference on level 1. The three tests each
receive error 0.05/3. A union bound allows shared records.

| Level 2, immediate drift | All four | Without 6093 |
|---|---:|---:|
| Electric kick g | 0.3020–0.3738 | 0.2890–0.3811 |
| Drift d | 0.2500–0.5278 | 0.2291–0.6181 |
| Geometric mean h | 0.2748–0.4442 | 0.2573–0.4854 |
| Independent sign count | 750 | 559 |
| Turn per write on the principal branch | 0.3713–0.7335 | 0.3233–0.7475 |
| Radians per unit h | 0.8360–2.6691 | 0.6662–2.9044 |

These comparisons admit the specified common field step
and a hand turning by \(\pi/2\) per unit h. The coefficient
ratio depends on the field units. The hand has a winding
ambiguity. Agreement with a supplied conversion gives no
absolute proper period.

## 1 · What actually reaches another home?

In L2-6093, write 2, the split of homes 150 and 151 on
seam 264 influences what 24 reads at its contact with 36
on seam 5. On the recorded branch **24 reads an incoming
load of 1**. Exchanging the winner predicts 2. A second
split at 24 and 27 on seam 255 influences what 37 reads
on seam 263. There too the observed value is 1 and the
reversal predicts 2. Finally 37 and 150 have a shared
appointment in this write.

Call these homes A, B and C in that order. Each comparison
changes just one fresh winner with the rest of the signs
fixed. The two comparisons may depend on one another.
For example, the following are all four predictions when
withholding both winners. A one gives the extra unit to
the lower address.

| Winner on 264 | Winner on 255 | B reads | C reads |
|---:|---:|---:|---:|
| 0 | 0 | 2 | 2 |
| 0 | 1 | 2 | 2 |
| 1 | 0 | 1 | 1 |
| 1 | 1 | 1 | 2 |

Only the third line was recorded. With a zero on 264
the second choice cannot be recovered from these readings.
The same loss of distinction occurs in all four examples.

| Settlement | Local write | A, B, C | First split → B's contact | Second split → C's contact |
|---|---:|---|---|---|
| L2-6093 | 2 | 150, 24, 37 | 264 → 5 | 255 → 263 |
| L2-7093 | 2 | 166, 227, 233 | 166 → 299 | 295 → 167 |
| L2-8093 | 1 | 46, 18, 34 | 423 → 60 | 62 → 248 |
| L2-9093 | 3 | 264, 109, 267 | 57 → 185 | 184 → 414 |

To find examples, trace a reversed odd split through
subsequent contacts in appointment order. At a listener's
first possible contact with any affected home, compare the
incoming load. Keep changes where the listener's triangle
has no vertex on either source triangle. Seek two such
comparisons A to B and B to C in the same write, with A and
C neighbours. These are selected examples. No frequency of
success is inferred. The [reader](clock_routes.py) verifies
each certificate from the earlier loads and the other split
signs. Both choices are legal at both source seams on all
four branches. A [second implementation](test_drift_clock.py)
runs the native disjoint layers on those input words.
Admission to this write precedes both choices. No requirement
is imposed on the later stop of an alternative.

## 2b · A distance check without synchronizing the clocks

Test the following physical interpretation on a static
polyhedral surface of equilateral triangles with side
\(\Delta\). Each source choice first becomes available in
the union of the two source triangles after its named
sender opens that write. The receiving home reads the
influence inside its own closed triangle by the end of its
write. Require causal transmission between these events
at or below a speed v measured in small edges per chart
period. At the final shared appointment A closes after C
opens. The same chart period bounds the mean of the three
write durations from above. The homes can have different
offsets and need no fixed position within their triangles.

At every vertex of the source triangles put zero and at
every other vertex put the altitude \(\sqrt3\Delta/2\).
Extend linearly on each triangle. Its gradient has norm
at most one. The receiver's triangle has three high vertices.
Each permitted path therefore has length at least the altitude.
Write \(a,b,c\) for the starts and \(A',B',C'\) for the
ends in the proposed chart. With \(q=\sqrt3/(2v)\), the
three comparisons give
\[
 B'\ge a+q,\qquad C'\ge b+q,\qquad A'\ge c .
\]
Adding cancels the starts. The sum of the three durations
is at least \(2q\), so **\(v\ge1/\sqrt3=0.577350\ldots\)**.
This argument needs no claim that a missing message proves
spacelike separation and no assumption that one object
made the two trips. [Lean](ClockRoutes.lean) checks the
period arithmetic for rational bounds.

## What speed do the two field bands permit?

This part tests an additional physical dictionary. Use the
linear response and principal frequency prescription of the
[two angular bands](RELATIVITY.md) and its subdivision-5
[polyhedral calibration](facets.json). Ask whether the speed
inferred there also limits the comparisons above.
Use an instantaneous kick of strength g. For a mode k
the free linear step for displacement and electric component
has matrix
\[
 \begin{pmatrix}1-xgk^2 & x+y\\-gk^2 & 1\end{pmatrix}.
\]
It first changes the electric component by the restoring
force, then advances the displacement using the two weights.
Put \(z=gdk^2,\ \rho=y/d\). The determinant is
\(1+\rho z\). A positive lag amplifies the linear oscillation.
For that case compare only the angle of the complex eigenvalue.
The formula for the angle is
\[
 \cos\omega=\frac{1-(1-\rho)z/2}{\sqrt{1+\rho z}} .
\]
At zero lag this gives \(\omega_0=2\arcsin(\sqrt z/2)\).
For \(0<z<4\), the negative derivative of the cosine with
respect to z is
\[
 \frac{1+\rho(1-\rho)z/2}{2(1+\rho z)^{3/2}}\le 1/2.
\]
Thus \(0<\omega\le\omega_0<\pi\). Since \(\omega/\sin\omega\)
increases on that interval, the derivative of \(\omega^2\)
is at most that of \(\omega_0^2\). Integration between the
two bands bounds their squared frequency difference by
the zero-lag difference at the same d. That upper bound
increases with gd, since the derivative of \(\omega_0^2\)
is positive and increasing.

The two measured incidence bands are \(k=0.517496,0.884981\)
to six decimals. Hold the polyhedral eigenvalue difference
5.76779747 fixed. In units of small edges per period the
proposed speed is
\[
 v=4\sqrt{(\omega_2^2-\omega_1^2)/5.76779747}.
\]

| Level 2 | Nominal | Immediate upper | Upper allowing drift delay | Required |
|---|---:|---:|---:|---:|
| All four | 0.40053 | 0.53572 | 0.53930 | 0.57735 |
| Without 6093 | 0.40053 | 0.58643 | 0.58978 | 0.57735 |

The full comparison requires at least 1.0705 times the
allowed mean period even at the upper speed. This rules
out the conjunction of the timing, location and speed
assumptions on the specified panel at the nominal level.
A two-band fit by itself imposes no speed limit on every
microscopic comparison.

**Control.** Allow the reading anywhere in the partner's
triangle too. Each extended detector then touches a source
triangle and the lower bound becomes zero. A contact confined
to the common edge remains inside the receiver's triangle.
Earlier shared instructions, a different field calibration
or transmission through another channel can also change the
inference. Physical clock calibration requires an independent
detector with measured location and response delay.

## Reproduce

~~~sh
p=model.candidate_laws.unison_loom
python -B -m "$p.drift_clock"
python -B -m pytest -q model/candidate_laws/unison_loom/test_drift_clock.py
~~~

The [manifest](manifest.json) has SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`
with LF line endings.
