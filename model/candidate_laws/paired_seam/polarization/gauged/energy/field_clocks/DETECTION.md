# Does the rate predict a later detector outcome?

On the Level 1 [settled pentagon](README.md), prepare the
positive superposition of circulation labels 0 and 4. Read
the two Pauli signs $X,Y$ in that pair on separate copies.
The other eleven labels and a failed check score zero.
Use every trial in the denominator. Observer 0 books 4096
ticks on the changed preparation at the stronger interaction.
The calculated intervals for the first sign are

| Comparison | Original ticks used | Lower | Upper |
| --- | ---: | ---: | ---: |
| Five matter hands | 3980.5625 | −1 | −0.931 |
| Gear at 0 alone | 3984.2890625 | 0.860 | 0.956 |
| Changed field, withheld | | −1 | −0.938 |

The [experiment](experiment.py) uses 32768 ticks at the weaker
interaction. The five hands predict a negative sign there too.
These choices of launch and delay use exploratory comparisons
of model signals. They are design inputs. The detector
calculation uses the changed block only after the appointment
and predicted intervals are fixed.

## Book the comparison from matter alone

Given the matter ratio interval $R$ and later count $k$, ask
for the original preparation at the midpoint of $kR$, rounded
to the nearest $1/256$ tick. Subdividing a local tick is a
supplied operation. Call the booked number $s$. Use the
original frequencies for the two signs. Add an error
$4\max_{u\in kR}|u-s|$ per sign, plus the two finite check
errors below. Repeat with the ratio $R_0$ of the host alone.

The [reader](motion.py) uses no field generator in this
comparison. Its bound follows because the projected generator
per tick after subtracting entry $(0,0)$ has norm below 2.
In the [face formula](README.md), $f<9$, $L\le6$,
$\|D_\Gamma\|\le55$, $a\le2.125$ and the largest tick is
0.0125. The diagonal subtraction from $D_\Gamma^2$ is $1/2$.
The derivative of a unit sign has norm at most twice the
generator bound. The table uses the appointment chosen from
the calculated matter envelopes. For actual frequencies use
the appointment and error computed from those frequencies.

At each of the three appointments use 38917 independent
trials per sign. The [count reader](motion.py) takes positive,
negative, other and failed counts. Hoeffding's inequality
with range two gives simultaneous error 0.02 at risk 0.005
over six signs. Forecasts for possible reported intervals
allow twice this error, once for the frequencies and once
for the reader. The calibration risk is separate.

## A second forecast using every loop entry

One instrument keeps the diagonal generator in a specified
basis during calibration. Read the [cosine and sine](../settling/CLOCKS.md)
of the phase at each doubling through $2^{30}$ ticks. Use
a local parity pair for matter. For the loop compare labels
1 through 12 to 0. Also compare the symmetric and antisymmetric
superpositions of each pair separated by one or two steps
modulo 13. Their energy difference is twice the real entry.
The projected loop matrix is real and has no longer jumps
by the declared interaction. These 38 settings determine it
up to a scalar. All first phases are checked against wrapping.

For the settled pentagon, 11532 signed means include both
preparations. At 76722 independent repetitions per mean, the
joint risk for absolute error 0.02 is at most 0.005. This
budget applies per comparison. The [calculation](apparatus.py)
propagates intervals covering every compatible fit. It
separately runs the phase reader on the exact ideal means.

Scale the earlier interval matrix by $R$ to predict every
changed entry. Evolve with the centre of that prediction.
The largest row sum of the radius bounds the norm error.
Integration of the difference of the unitary evolutions
costs at most $k$ times that bound in amplitude. The numerical
check requires Frobenius errors below $10^{-12}$ for the
eigenvector Gram matrix and residual, with eigenvalues below
2 in magnitude. Replacing the vectors by their polar factor
costs at most $10^{-12}$ in norm and adds at most
$4\cdot10^{-12}$ to the residual. Allow $10^{-6}$ in
amplitude through 65536 ticks. This is a floating point
check. The [tests](test_clocks.py) compare a separate
matrix exponential.

Two diagonal ratios provide a sharper test of the full
square. Compare the changes at labels 1 and 6 relative
to label 0. Their ratios differ by over $10^{-7}$ even
at the weaker coupling. The signed detector alone leaves
that case tied. Projecting out the quadratic coefficient
also hides the difference. With $H=cD_\Gamma-hD_\Gamma^2$
in tick units, $m=-2H_{10}=c-hLf(1)$ and $-4H_{20}=h$.
Then $(H_{11}-H_{00})/m=Lf(1)$ recovers $c$ after adding
the quadratic correction to $m$. That coefficient alone
scales correctly for both the matched and full square rules.

## What the two releases require

With uniform counters the [norm estimate](../settling/CLOCKS.md)
bounds the matter, field and interaction per home by

$$
 160+14+\lambda(160^2+320^2+2\cdot160\cdot14+14^2)<800 .
$$

Here $\sum_y |K_{xy}|\le2$ covers the added term. Common
constants are omitted. Use $900n$ for $n$ homes in the
detector calculation.

* For a calibration without diagonal control, take the ten
  forward shifts of the initial signed slope with subdivisions
  $3000n$ per tick. The commutator angle per subdivision is
  at most $2(900n)0.0125/(3000n)<0.008$. For any orthogonal
  pair the initial slope gives the difference of the two
  diagonal means in that basis. This includes the rotated
  superpositions. The [interpolation bound](../settling/phase.py)
  propagates through the same prediction. The score precision
  $10^{-20}$ would require over $10^{41}$ trials per mean.
  These are calculated envelopes for an impractical calibration.
* During the later detector motion leave the loop free and
  check all spectators at $J=2^{72}$ equal intervals. By the
  [contraction bound](../settling/TRANSFER.md), at $k$ ticks
  the amplitude error is at most $(0.0125 k\,900n)^2/(2J)$.
  Double the amplitude error for either sign. Keep all failed
  checks. The term applies to **both** calibration methods.
  The large check count is a sufficient bound. Free motion
  without these checks can give a different result.
