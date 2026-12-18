# What can the hands tell if launch speeds stay fixed?

**On Loom's four 320-home histories, the measured signs
distinguish an expanding example from its steady counterpart
when each edge keeps its launch speed.** The steady example
gains 28.75 natural log units. Allow a common change of
launch calibration and the gain remains above 13.19.
Slower expansion, steady scale and contraction survive
the continuous rate comparison.

[Setup and alternatives](APPOINTMENT_CHART.md) · [Reader](appointment_flight.py)
· [Measured scores](appointment_flight.json) · [Rate calculation](appointment_growth.py)
· [Limits](appointment_growth.json) · [Checks](test_appointment.py)

## 1 · Which clock is being tested?

Use the [active records](APPOINTMENT.md) delivered to 0
and 319 through write 52 or earlier settlement. Keep all
7,425 signs with independently checked transport, including
187 on hands that stay home. The other 7,238 hands make
9,210 crossings. Some hands return to their own home.
The receivers identify the origin, reset and ordered swaps
by replaying the paired load tuples. No sign sets a route,
a bearing or a launch speed.

## 2b · What determines an individual flight?

Keep the [four-revolution windows](APPOINTMENT_CHART.md),
offsets, bearings and common clock period $\lambda=12/937$.
Let h be the constant log growth per active period.
The proposed chart supplies comoving stations at scale
$e^{ht}$ and free, radial flights along each edge. Use
a local speed v at departure, rapidity $\eta$ and
$z=\tanh(\eta/2)=v/(1+\sqrt{1-v^2})$.
Write d for the comoving length and $R=d e^{ht}$ for the
physical length at launch t.

In a steady chart, the proper duration lost by a hand
during a flight is $dz$. To lose one clock revolution
set $dz=\lambda$, so $v=2r/(1+r^2)$ for $r=d/\lambda$.
[Lean](Appointment.lean) checks this speed and the
steady duration. Now keep this launch speed at every
visit, including in the expanding chart. Also test a
common multiplier c by setting $dz=c\lambda$.

At elapsed time u from launch the peculiar momentum per
unit rest mass is $p e^{-hu}$, where $p=\sinh\eta$.
Put $\gamma(u)=\sqrt{1+p^2 e^{-2hu}}$. Integrating the
coordinate speed up to arrival at b gives
$R=(\gamma(0)-\gamma(b))/(hp)$. Hence

$$
\frac{1-e^{-2hb}}{2h}=\frac{R}{v}-\frac{hR^2}{2}.
$$

The proper rate is $1/\gamma(u)$. Integrating the lost
time gives

$$
L=\frac1h\log\frac{1+\gamma(0)}{1+\gamma(b)}
 =-\frac1h\log(1-hRz)
 =-\frac1h\log(1-h\lambda c e^{ht}).
$$

At zero growth use $L=\lambda c$. At a common t this
loss is independent of the edge length for this speed
law. For $c=1$ the tests [integrate both rates](test_appointment.py)
on all edges and writes at $h=-0.001,0,0.001$. All three
reach their destinations within the reserved two
revolutions. Fitting c uses the larger range 0.25–1.30
in the phase formula. It includes values that can miss
the assigned window or exceed the allowed z on some
edges. Including them weakens an exclusion. A surviving
value still needs the trajectory check.

The adjusted-speed control instead takes
$Rz=(1-e^{-h\lambda})/h$ at each departure. It gives
$L=\lambda$ identically. A physical inference of
expansion therefore requires an independently established
launch rule.

## 2a · What signs do those flights predict?

For age a and actual crossings at the assigned times t,
the [phase cancellation](APPOINTMENT_CHART.md) now gives
a net angle modulo a full turn of

$$
u=a\pi/6-2\pi\sum_t L(t)/\lambda .
$$

Use it in $P=A+\Re(Ce^{-iu})$. The [coefficients](EXCHANGE.md)
come from measured contrasts and the calibrated response.
The score is the log likelihood of the recorded signs
under the steady case at $c=1$ minus their log likelihood
under $h=0.001$. The expectation column
is calculated under the steady case. The last column
gives lower bounds after allowing c to vary.

| History | Signs | Measured gain | Expected gain | With c free |
|---|---:|---:|---:|---:|
| 6093 | 1,729 | 7.295 | 5.188 | 2.602 |
| 7093 | 1,841 | 2.886 | 5.894 | 1.034 |
| 8093 | 1,994 | 10.897 | 9.471 | 6.138 |
| 9093 | 1,861 | 7.677 | 5.675 | 2.922 |
| All with common c | 7,425 | 28.755 | 26.228 | 13.193 |

Independent values of c per history still leave a total
gain above 12.69. Both charts use the same declared
apparatus. The steady prediction equals the nominal
Loom sign law by construction. Agreement cannot establish
a physical clock rate or zero expansion.

### Continuous test

For $-0.001\le h\le0.001$ and a common c, the nominal
95 percent outer interval is

$$
-0.000549\le h\le0.000463 .
$$

This uses only the specified chart, clock branch and
launch family. It is a bound on the projection of a set.
There is no claim that every interior rate fits. Use the
[likelihood ratio rule](SEAL.md) with the fixed reference
forecast and independent conditional signs. Bound the
alternative throughout each rectangle in h and c. Reject
only when the lower log gain exceeds $\log 20$. Keep
unresolved rectangles. The interval is rounded outwards.
The panels and rate tests reuse inspected records.

For a numerical check put $x=c e^{ht}$ and $y=h\lambda x$.
Then $L/\lambda=x\sum_{j\ge0} y^j/(j+1)$. With
$0\le t\le60$, $\lambda<0.013$ and $|y|<0.000018$,
its first derivatives in c and h have absolute bounds
1.08 and 85. The second derivatives in cc, ch and hh have
bounds 0.0001, 68 and 5400. For example
$f_c=e^{ht}/(1-y)$ and
$f_h=tx/(1-y)+\lambda x^2\sum_{j\ge1} j y^{j-1}/(j+1)$.
Bounding the latter series and its derivative by
$1/(1-|y|)$ and $1/(1-|y|)^2$ gives the stated margins.
The derivative computation keeps three terms of this
series, with error below $10^{-15}$ per crossing.

Multiply by $2\pi$ and the crossing count. For maximum
phase displacement D and linearization remainder E,
increase the probability at the centre by
$|C|(D^2/2+E)+10^{-8}$. Use the tangent of log at that
upper reference and maximize the summed linear terms
over the rectangle. The [calculation](appointment_growth.py)
retains both edge limits and interior samples. The tests
check the envelope at separate parameter values. These are
floating point bounds, separate from the symbolic timing
implications.

## Reproduce the tables

From the repository root run

~~~sh
for name in clock chart flight growth
do
  python -B -m "model.candidate_laws.unison_loom.appointment_$name"
done
python -m pytest -q model/candidate_laws/unison_loom/test_appointment.py
cd Lean && lake env lean ../model/candidate_laws/unison_loom/Appointment.lean
~~~

The clock and chart results come first. The last two
calculations use the saved chart. The [interactive
replay](APPOINTMENT.md#replay-an-exchange) keeps measured
signs and hypothetical fractional readings separate.
