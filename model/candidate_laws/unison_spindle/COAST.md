# Can a traveling clock predict the signs?

**A proposed map of the contacts fails a clock test.** In the
Spindle settlement L2-6093, home 259 records plus at its write 28.
Both 0 and 319 can read that result after delivery. The ordinary
hand gives plus probability 0.2950. A continuously running hand
traveling through the proposed contacts gives at most 0.1297
even with arbitrary causal detours under the assumptions below.
One plus alone decides little. The joint comparison uses every
eligible sign once.

**Scale changes the answer.** An expanding three-dimensional
map with shorter distances can account for the signs to arbitrary
accuracy. A steady map, a contracting map and even a line have
the same freedom. This is an existence result for the specified
measurements. The records have yet to select a spatial dimension,
expansion or a gravitational response.

[Clock predictions](coast.json) · [Detour bounds by address](detours.json)
· [Whole histories](compress.json) · [Independent tests](test_coast.py)
· [Lean inequalities](Fringes.lean)

## 2a · One clock and two ways of timing it

Use the [delivered records](manifest.json) of each fully settled
320-home sphere. The receivers verify matching active commitments.
They reconstruct the opening contrasts, load changes, port order,
exchanges and detector settings. Condition on those settings, which
do not depend on the sign draws. The journal hashes authenticate
the results and stay out of the predictions. Each trigger gives
one binary outcome, with a fresh draw and a reset on either sign.

The [ordinary prediction](CLOCK.md) advances the hand once before
the three contacts of a local write. Use one comoving home period
as the time unit. The free angular rates are zero, $x=\pi/6$ and
$\rho x$ with $\rho=(3+\sqrt 5)/2$. The corresponding modular
increment uses [the supplied reference](README.md). Keep this
calibration, the measured kicks, the instantaneous exchange rule,
the detector frames and the resets fixed. Test continuous free
evolution in proper time along the connected path from reset to
readout. An exchange changes which segment follows a contact.
There is no additional rotation on changing velocity.

The [three charts](RADAR.md) prescribe locations and times. The
observer translates the coordinates to its own origin. The charts
supply the relative placement, the aligned boundaries and the
duration assigned to a home write. A home clock need not be a
clock carried through these contacts. That identification is the
hypothesis at issue.

### Fixed placements

The table gives the natural log likelihood advantage of the
ordinary clock over continuous motion on the timelike geodesic
between each pair of appointments. Each alternative receives
an extra $10^{-7}$ probability per observed sign as a numerical
allowance. The timing control retains the expanding chart's
appointment times and gives the hand the full comoving duration
on each leg. The last column compresses the expanding placement
to 1% as defined below.

| Sphere | Signs | Expanding | Steady | Contracting | Timing control | Expanding at 1% |
|---|---:|---:|---:|---:|---:|---:|
| L2-6093 | 1,729 | 166.55 | 167.18 | 192.52 | 9.21 | 0.64 |
| L2-7093 | 1,841 | 181.09 | 178.55 | 217.66 | 7.53 | −0.13 |
| L2-8093 | 1,994 | 145.35 | 139.45 | 177.59 | 9.22 | −0.07 |
| L2-9093 | 1,861 | 141.10 | 139.75 | 165.08 | 3.28 | −0.47 |

Use the established [numerical window](CLOCK.md) through each
origin's active write 52 or its earlier stop. All 7,425 signs
come from the original settlements. The [reader](coast.py) follows
each hand, retaining the gates on each segment. An [independent
implementation](test_coast.py) solves for conserved spatial momentum,
integrates the proper rate, advances five components at each home
and uses a spectral link update. The two full-scale predictions
agree within $10^{-7}$ per sign. In the timing control the total
time agrees with the number of writes. Moving the free evolution
across noncommuting gates still changes the probabilities.

### Geometry and the two calibration searches

Use optical length b per write, with successive ratio q as in
[Radar](RADAR.md). Scale every spatial coordinate by s in $(0,1]$.
Shift an internal offset y to $(1-s)b+sy$. The hand waits at home
for the first fraction $1-s$ of optical time. In units of b take
the original left and right offsets to be l and r, and the original
distance to be d. Put $H=-\log q$ and $D(y)=q+(1-q)s(1-y)$.
The wait and the [geodesic proper duration](../unison_loom/APPOINTMENT_CHART.md)
on the shortened leg are

$$
W=-\log D(0)/H,\qquad
U=\frac{2}{H}\operatorname{asinh}
\frac{(1-q)s\sqrt{(r-l)^2-d^2}}{2\sqrt{D(l)D(r)}} .
$$

At $q=1$ take $W=1-s$ and $U=s\sqrt{(r-l)^2-d^2}$.
At zero scale the calculation recovers the ordinary prediction.
A zero distance in the duration formula gives the timing control.

Two separate numerical searches compare each alternative with
the ordinary prediction using a likelihood ratio of 20.

* At full scale vary x from zero to $2\pi$, keeping the ratio
  $\rho$. No low rate in this interval rescues geodesic motion.
* At the ordinary rates vary s from the smallest value needed
  for the [four-label physical misses](../unison_loom/CUTOFF.md#2b--four-labels-suffice-to-exclude-a-plane)
  to one. With emission and cutoff at each closing boundary,
  the smallest opposite separation after scaling must exceed
  $b_2+\max(b_1,b_3)$, where $b_0$ ends at label 1.
  The expanding lower endpoints are about 0.996. No scale in
  the tested intervals rescues geodesic motion.

These cover all three q values on each sphere. A [further
comparison](FREE_TURNS.md) varies both settings together and
examines arbitrarily fast clocks. To check the
interval calculation let a be the number of writes since reset.
Subtract half the largest rate from the generator, a common phase.
For a rate interval of radius R the probability remainder after
linearization is bounded by $(\rho R\sum U)^2/2$ at full scale.
For s, differentiate W and U above. Over these q values
$|W'|\le1.003$, $|W''|\le0.002$, $|U'|\le1.005(r-l)$
and $|U''|\le0.01(r-l)$. The offset differences sum to one
per write even across exchanges. The centered generator then
bounds the first derivative of the amplitude by $1.4a$ and
the second by $(1.4a)^2+0.03a$. Use probability remainder
$[2(1.4a)^2+0.03a]R^2$ in the [log tangent bound](CLOCK.md).
The analytical inequalities are evaluated in floating point.
The allowance is an empirical margin. It gives no formal
roundoff guarantee.

## 2b · All causal paths through these appointments

Allow any speed up to light speed, including arbitrary stops,
even a departure at the opening. Allow the optical period b
to vary from 0.84 to 1 and the flat conformal factor A to
satisfy $A b\le1.002$ throughout each write. All three charts
satisfy this. Use any $0.995\le s\le1$ with the same scaled
appointments. A new force that directly changes a hand's
calibration or its kicks lies outside this test.

In units of b, endpoints separated by time t and distance d
give proper duration at most $1.002\sqrt{t^2-d^2}$ by concavity
of the proper rate in velocity. For the first leg maximize the
bound at $b=0.84$ and $s=0.995$. Its time is $1-s+sy/b$ and
its distance is the scaled chord divided by b. The two internal
legs attain their bounds at $b=0.84$ and $s=1$. The final leg
attains its bound at $b=1$ and $s=1$. Allow all these upper
bounds M at once. This enlarges the choices available to the hand.

**From duration to a sign interval.** Write the plus probability
as $p=\sin^2\alpha$ for $0\le\alpha\le\pi/2$, the binary
[statistical angle](https://doi.org/10.1103/PhysRevD.23.357).
Changing a single duration by u changes this angle by at most
$\rho x |u|/2$. Indeed the derivative of p is a projector
commutator bounded by twice the centered generator norm times
$\sqrt{p(1-p)}$ by Cauchy–Schwarz. All subsequent fixed unitaries
preserve that norm. Integrate and extend to zero or one by continuity.
Evaluate at each leg's midpoint $M/2$ and allow angle error
$\rho x\sum M/4$. Clip to the angular range, convert back to
probability and widen by $10^{-7}$ on either side.

For each detector let p now denote the ordinary plus probability
clipped to $[10^{-7},1-10^{-7}]$. Project p onto its allowed
alternative interval to obtain r. Score plus by $p/r$ and minus
by $(1-p)/(1-r)$. If the alternative's conditional probability
is z in that interval, the expected factor is

$$
1+\frac{(z-r)(p-r)}{r(1-r)}\le1 .
$$

Thus the product E has expectation at most one under the whole
family. [Lean](Fringes.lean) checks the two scalar steps. The
interval construction, path bounds and multiplication of
conditional expectations are argued here. A factor of one
carries no information. The [address list](detours.json) gives
each other factor as write, home, sign, p, lower and upper plus
probabilities and log factor.

| Sphere | Informative signs | log E for the whole family | log E with expanding appointments fixed |
|---|---:|---:|---:|
| L2-6093 | 219 | 5.92 | 9.28 |
| L2-7093 | 247 | 10.80 | 15.13 |
| L2-8093 | 241 | 4.71 | 7.94 |
| L2-9093 | 313 | 7.28 | 10.18 |

Each broad comparison exceeds $\log 20$. For a fixed test
under its hypotheses, Markov's inequality bounds the chance
of $E\ge20$ by 5%. These analyses were developed on previously
studied histories. They are exploratory. No error rate across
the choice of tests, or logical impossibility of a chart, follows.
The tests leave a comoving local clock and other assignments open.

## 2a and 2b · What the entire finite record permits

Fix the actual comparison settings and trigger mask. Keep the
same conditional instrument law for every sign, with independent
draws, identical resets and no feedback from outcomes into settings.
Assume ideal unitary operations as specified by the law. We can
bound the probability change of **any decision based on these
signs**, including one after the numerical comparison window.

Shrink the three-dimensional chart as above, with $0<s\le10^{-6}$.
A second construction places all 962 sites on a line at successive
separations of $10^{-7}$ before shrinking. The unscaled line has
diameter 0.0000961, less than the least time allowed on any required
link and less than the earliest internal appointment. Both
constructions keep the actual gates and port labels as instrument
settings. A line carries no claim to derive the instrument geometry.

Within a write, internal differences in time and position both
scale by s. A home can wait until the final optical fraction s
before starting its itinerary. For every other required link,
both its spatial displacement and its time difference are affine
in s. At zero scale all internal events coincide with their own
closing boundary, so no required time difference becomes negative.
At full scale [the travel inequalities](radar.json) are strict.
Convexity preserves them for every positive intermediate scale.
After the last active write the hand stays home and receives one
ordinary turn per delivery write through its private seal. Even
at the last delivery the optical period exceeds 0.8, more than
enough for any of the shortened neighbour relays. This keeps
preparation, consent, admission and storage as supplied in
[Radar](RADAR.md). No physical timing of a global stop test follows.

**Bound on all readouts.** The remaining comoving duration after
the wait is at most $1.002s$ in all three charts. This follows
by bounding the conformal factor times b, or by differentiating
the wait formula. The sum of subsequent proper durations in the
write is at most that much on any causal path. To compare with
the ordinary opening turn, remove its final part and insert the
corresponding free exposures between the recorded kicks. By the
angular bound both changes together cost at most
$1.002\rho x s < 1.4s$ per active write. Delivery adds no
discrepancy. An age of a active writes costs at most $1.4as$.

For each sign the sum of the square roots of the products of
the two outcome probabilities is $\cos(\Delta\alpha)$. These
affinities multiply over independent draws. Writing F for their
product, Cauchy–Schwarz on the difference and sum of square
roots gives the total variation bound

$$
\operatorname{TV}\le\sqrt{1-F^2}
\le\sqrt{\sum_j\sin^2(\Delta\alpha_j)}
\le 1.4s\sqrt{\sum_j a_j^2}.
$$

[Lean](Fringes.lean) checks the finite product inequality.
Every swap permutes hands among homes that all read and reset
in that write. Thus the multiset of ages is obtainable by counting
gaps between triggers at each address. Include the active tail
after the last reset for that home's terminal sign. An [independent
count](test_compress.py) uses the archived read masks.

| Sphere | Active signs | Last seal label | Sum of squared active ages | TV upper bound at one millionth scale |
|---|---:|---:|---:|---:|
| L2-6093 | 2,829 | 189 | 4,167,524 | 0.002859 |
| L2-7093 | 2,161 | 111 | 1,250,848 | 0.001566 |
| L2-8093 | 2,323 | 90 | 582,978 | 0.001069 |
| L2-9093 | 1,861 | 68 | 294,526 | 0.000760 |

Each bound includes 320 private signs. It applies to any smaller
inbox and any deterministic copying, hashing or comparison of
the readings. Each home actually receives all active packets and
its own last sign. The [additional seal comparison](meeting.py)
is a separate protocol. The bound is on probabilities under the
specified instruments. It neither evaluates the likelihood of
one particular late sequence nor controls accumulated floating
point error in the simulator.

**Which measurement could change the answer?** The small charts
lose the opposite misses. A direct receiver measurement with a
known upper bound on extra delay could give a positive lower bound
on distance. For example, if an immediate echo is first detected
after 15 home periods and all other delay totals at most one
period on that clock, the unimpeded trip must take more than 14.
The [dependency through 264](ECHO.md) supplies no such bound on
delay. An observed lower distance would still leave the spatial
shape, the expansion rate and the response to a source to test.

## Reproduce from the published settlements

From the repository root with [the project dependencies](../../../requirements.txt)
installed, run

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.coast"
python -B -m "$p.detours"
python -B -m "$p.compress"
python -B -m pytest -q model/candidate_laws/unison_spindle
~~~

[Clock and geodesic reader](coast.py) · [Causal duration bounds](detours.py)
· [Full-history counts](compress.py)
