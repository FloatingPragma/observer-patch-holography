# Could the same transfer be a freely falling probe?

**Home 0 can follow a double through 147 consecutive holder
readings on L2-6093.** The records give homes 98, 221 and 96
at local writes 25, 65 and 79. Try the directions of these homes
in the [round sky used for the Maxwell comparison](MAXWELL.md).
A plane through the observer puts the three reports on alternating
sides. This survives a separate error of 72° at each visit. One
free massive trajectory in the de Sitter reference cannot do that,
whatever the ranges and elapsed times.

**Changing the map has a limit.** Suppose every address keeps
a bearing and every isolated track is free. On L2-8093 alone,
277 addresses must share one ray or all be at the centre.
Require a common map across the four 320-home histories and
this applies to **all 320**. Even with errors, opposite nominal
bearings require a tolerance of at least **11.25°** per reading.
Each sphere can have a different orientation of the whole sky.

This tests the identification of a holder with a detector
position and an isolated transfer with free flight. It leaves
other readings of the same journals open. In particular, the
angular modes of the electric field need no such identification.

[Carried signs](FLIGHT_HAND.md) · [Plan](FLIGHT_PLAN.md) · [Eight deliveries](manifest.json) · [Tracks and meters](flight.json)
· [Angular constraints](bearings.json) · [Finite algebra in Lean](Flight.lean)
· [Independent checks](test_flight.py) · [Gravity comparison](GRAVITY.md)

## Replay the turn

From the repository root run

~~~sh
python -B -m model.candidate_laws.unison_loom.flight_view loom-flight.html
~~~

Open the file offline. Choose **Test free flight** or
**Read a hidden word**. For the flight test select a settlement, set the angular error
and click the three visits. Step through the intervening contacts.
The [reader](flight_view.py) displays the recorded gains, measured
hand signs and noisy electric estimates beside the proposed angles.
It selects the strongest plane comparison found on each sample.
The comparison concerns the existence of a fit. It estimates no
probability of a physical turn.

## 1 · What the two receivers agree on

Use the [settled Loom archive](https://floatingpragma.ai/experiments/lss202-data.html#data-loom)
without changing the law or running a replica. The SHA-256 of the
[manifest](manifest.json) is
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Receivers 0 and 79 on L1 or 0 and 319 on L2 match active commitments
after delivery. They can then reconstruct the following comparison
from the two endpoint reports of each contact.

Call loads 0, 1 and 2 a vacancy, a single and a double. At opening
and each completed active write, mark every vacancy and double.
Between samples follow each one through contacts with singles only.
Exactly one endpoint carries the same discrepancy after each such
contact. End the track before any encounter with a second discrepancy,
even of the same kind. Start afresh at the next sample. Include holds.
Discard incomplete intervals. The 171 solitary contacts from the
first to last visit in the example all meet this test.

The [track reader](flight.py) checks both early and late legal
orders. An [independent reader](test_flight.py) follows only the
current holder's local slot and the partner's matching slot, with
no order on distant appointments. Every track agrees. These paths
preserve a signed unit through contacts. The procedure does not
establish the persistence of a physical body.

A step on a path joins completed records along the chain of local
contacts. The geometry test allows **any strictly increasing proper
times** on that path. It neither synchronizes other observers nor
assigns a duration to a version. The [modular hand](MODULAR_CLOCK.md)
can pass between homes and reset. No phase across resets enters
this test. Requested samples every two or four writes keep origin
labels divisible by two or four, with the same isolation checks on
every intervening slot.

## 2a · Can an independent meter see the motion?

For each solitary contact orient the predicted gain at the lower
address as if the discrepancy moves. The sign w is the kind
(+1 double, −1 vacancy) for a move to the lower address and its
negative otherwise. Use the same orientation on a hold. Compare
the opening average o, closing report c and loop report z in
[the electric balance](BALANCE.md). With B the ring matrix
before multiplying by the step, the reading and its variance are
\[
 Y=c-o+hBz,\qquad
 \operatorname{Var}\left(\sum wY\right)
 =\frac{2\sum w^2+(13/25)h^2\sum_t\|B^T w_t\|^2}{s},
 \qquad h=s=1/3 .
\]
The [calibration](LOAD_RETURNS.md) conditions on the load paths.
The independent Gaussian errors in this comparison survive path
selection because the opening difference alone decides the load.
Divide by the number of selected contacts. The forecasts are +1
for motion, 0 for holds and −1 for motion in the opposite direction.

| L2 contacts on complete intervals | Count | Mean ± one standard error |
|---|---:|---:|
| Moves | 4,997 | 1.049 ± 0.036 |
| Doubles moving | 2,494 | 1.042 ± 0.051 |
| Vacancies moving | 2,503 | 1.055 ± 0.051 |
| Holds | 4,884 | −0.028 ± 0.036 |
| Moves in the first A B A comparison per track | 598 | 1.171 ± 0.104 |
| Holds in those comparisons | 761 | −0.131 ± 0.090 |
| Moves in the first A B A B comparison per track | 708 | 1.154 ± 0.096 |
| Holds in those comparisons | 791 | −0.021 ± 0.088 |

Rows overlap. The pooled readings distinguish motion from holds
and from the reversed direction. One noisy reading gives little
information. Omitting the longest settlement gives 1.012 ± 0.044
on 3,403 moves. The L1 result is 0.908 ± 0.121 on 447 moves.

### Does the electric reading steer the same probe?

Before selecting tracks, keep **all** solitary comparisons. Let x
and y be the outgoing loads at the lower and higher addresses.
For the two choices of signed transfer j, compare the linear
work estimate \(o j\). The choice of lower work wins exactly
when \(o(x-y)<0\). Also use the preceding closing report in
place of o, omitting the first write.

| L2 predictor | Chose lower work | Fraction | Individual 95% interval |
|---|---:|---:|---:|
| Opening average | 5,609 / 11,326 | 49.52% | 47.71–51.34% |
| Previous closing | 5,267 / 10,609 | 49.65% | 47.77–51.52% |

These are the [uniform mixture intervals](GRAVITY_DIRECT.md)
for a common conditional probability. Invert
\(\mathrm B(k+1,n-k+1)/(p^k(1-p)^{n-k})<20\).
Under the proposed p the likelihood ratio has expectation at most
one at the bounded observation stops, allowing predictable skips.
For the opening predictor reveal the independent average noise
before the difference. The panels share comparisons. This archive
has been explored before.

The [law](law.py) gives the exact reason. Both opening readings
add the same electric term. Changing that term alone cannot change
the comparison, for any two unequal innovations. Induct over the
ordered contacts with the same opening loads, appointments and
innovations. All later load paths and stopping decisions agree,
even though loop and hand readings can change. This conclusion is
for ideal arithmetic and a fixed extraction from loads. The
[hand signs](FLIGHT_HAND.md) test a different response on
these same isolated transfers. Energy, proper
distance and physical acceleration remain uncalibrated here.

## 2b · Which motions are possible in an observer's ball?

Take a geodesic observer as the centre. Use a nonrotating set of
axes. Each visit identifies the position of one probe at the
sampled event. An apparent bearing needs a calibration mapping it
to this direction. The observer can compare reports retrospectively.
No simultaneous distant observation is presumed.

**Three visits.** In a de Sitter static patch put \(X=R\,n\) with
area radius R and unit bearing n. These are three spatial coordinates
of the ambient hyperboloid. For a free massive probe at proper time
\(\tau\), \(X''=H^2X\). Indeed, the ambient acceleration of a
geodesic is normal to the hyperboloid. Twice differentiating the
fixed ambient norm with unit timelike velocity gives that coefficient.
See [the de Sitter geodesics in section 4](https://arxiv.org/pdf/1602.07111#page=7).
At three ordered visits with gaps u and v,
\[
 X_b=\frac{\sinh(Hv)}{\sinh(H(u+v))}X_a
     +\frac{\sinh(Hu)}{\sinh(H(u+v))}X_c .
\]
Both weights are positive, including in the flat limit. A plane
through the centre cannot see signs +, −, +. Endpoints on one ray
force every intermediate visit onto that ray. Two centre readings
force every intermediate visit to the centre.

The same sign and ray tests apply to any positive scale factor
in a spatially flat expanding chart about a comoving observer.
Translation symmetry of the metric gives the
[conserved spatial momentum](https://jila.colorado.edu/~ajsh/astr3740_14/flrw.pdf#page=19)
\(a^2 dx/d\tau\). Thus the comoving x is affine in the strictly
increasing integral of \(d\tau/a^2\). Multiplication by any positive
radial scale preserves the sign test. Expansion alone cannot undo
the two crossings. Arbitrary lensing, forces, frame rotation or
curved backgrounds outside this comparison require their own test.

### How many interruptions are required?

A and B denote distinct addresses. Intervening visits are allowed.

* **Comoving regions.** A convex comoving region A and disjoint
  B cannot give A B A on the line just derived.
* **Static regions.** For fixed regions separated by a plane at
  any offset in X, a signed plane coordinate has form
  \(p e^{H\tau}+q e^{-H\tau}+r\). Multiply by \(e^{H\tau}\).
  A quadratic has at most two sign changes. A B A B fails.
  A B A is possible at a radial turning point.
* **Moving point detectors.** A free detector meeting the free
  probe twice lies on its geodesic. The two events span the same
  ambient two-plane and fix the same hyperbola branch. Two
  distinct detector worldlines therefore cannot both be visited
  twice, in any order. This last comparison requires exact meetings.

Cut a track just before the earliest violation and repeat from the
last visit of that violation. Every such interval requires at least
one break in the free description. They use disjoint gaps. One
cut suffices to remove every forbidden sequence ending there or
earlier. This counts the minimum cuts for the listed sequence
test alone. Other geometric constraints can require more.

| L2 detector assumption | Tracks failing / long enough | Breaks required | Breaks at stride 2 | Breaks at stride 4 |
|---|---:|---:|---:|---:|
| Comoving | 135 / 362 | 275 | 74 | 13 |
| Static | 71 / 282 | 100 | 12 | 0 |
| Free points | 133 / 282 | 245 | 42 | 5 |

The full sample has 799 segments and 3,424 intervals, of which
3,019 change holder. For the static comparison, 35 failures
involve a double and 36 a vacancy. The zero at stride four
leaves this particular test inconclusive.

## Can a change of bearings rescue the tracks?

Allow arbitrary radial motion. First assign each address a fixed
direction or a permanent centre label. Every time two endpoints
have equal labels, merge all intervening labels with them. Repeat
through shared addresses until no merger remains. This only uses
necessary conditions for free flight.

| L2 history | Maximum possible labels | Largest forced class | Class of 0 | Class of 319 |
|---|---:|---:|---:|---:|
| 6093 | 38 | 281 | 1 | 281 |
| 7093 | 104 | 164 | 164 | 164 |
| 8093 | 44 | 277 | 277 | 277 |
| 9093 | 198 | 24 | 14 | 7 |
| Common assignment | 1 | 320 | 320 | 320 |

Here the second column is an upper bound. For example, if home
0 must always denote the exact centre, all 277 members of its
class on 8093 must also be there. An origin of reports need have
no fixed relation to the detector's position. The four histories
separately require no common map. In the common comparison, using
only vacancies gives a forced class of 301 and only doubles gives
299. Sampling every second write of both kinds gives 307.

### Bound with a separate angular error at each event

For this test all nominal bearings have positive ranges at visits.
Let \(\epsilon\) bound the error at each visit. Give a pair cost d
when their nominal separation is at most \(2d\epsilon\). Equal
addresses cost zero. Add costs along chains. Suppose the two outer
addresses of a triple cost d. Their nominal midpoint on the sphere
has a cap of radius \((d+1)\epsilon\) containing both actual
directions. Below a right angle this cap contains every normalized
positive combination of the two. The middle nominal direction
then costs at most d+1 to either outer one, by the triangle
inequality. At or above a right angle the stated upper bound is
automatic.

[Integer calculation](bearings.py) on the four histories gives
cost at most four from address 221 to every address. A second
[calculation](test_flight.py) builds all proofs of cost at most
four by Boolean operations. Hence all nominal directions lie within
\(8\epsilon\) of one direction. A sky containing opposite nominal
directions requires \(16\epsilon\ge180°\). No sky directions were
chosen in deriving this bound.

### Check the supplied Maxwell directions

Use the unit vector along the sum of each triangle's three unit
corners. Omit visits at either receiving address in choosing the
three directions. Keep all intervening contacts. For each triple
of nominal directions a, b, c try a plane with unit normal m.
A positive margin
\[
 \alpha=\arcsin\min(m\cdot a,-m\cdot b,m\cdot c)
\]
excludes every free fit with error less than \(\alpha\).
The [search](bearings.py) tries the pair bisectors and both
normals to the triangle through a, −b and c. Only the three dot
products are needed to verify a result. These bounds need no
claim of optimality.

| L2 history | Writes | Homes | Margin |
|---|---|---|---:|
| 6093 | 25, 65, 79 | 98, 221, 96 | 72.23° |
| 7093 | 44, 66, 86 | 109, 296, 26 | 42.18° |
| 8093 | 7, 35, 65 | 145, 174, 145 | 67.88° |
| 9093 | 3, 21, 27 | 161, 91, 171 | 27.60° |

Every point of each round L2 triangle is within 10.82° of its
assigned direction. This follows from the vertex bound and the
same cap property. Even allowing 20° per visit gives 48 of 362
eligible tracks with at least 74 breaks. Sampling only every fourth
write gives 20 of 112 with at least 29 breaks. The plane test uses
more information than the static A B A B test. The [controls](test_flight.py)
include radial turning, passage through the centre, nonzero angular
momentum and an impossible reversal.

## What would a real turn imply?

Suppose three readings have independent lower range bound r and
margin \(\alpha>\epsilon\). Their signed spatial coordinates y
along m are at least \(d=r\sin(\alpha-\epsilon)\) at the ends
and at most −d in the middle. Define \(f=y''-H^2 y\), the departure
from free motion in this projection. On the first interval multiply
f by \(\sinh(Ht)/\sinh(Hu)\), on the second by the corresponding
decreasing weight from one to zero. Integration by parts cancels
the middle velocity. Each weight is between zero and one. The
result, including velocity jumps as impulses, is
\[
 I=\int |f|\,d\tau \ \ge\
 dH\{\coth(Hu/2)+\coth(Hv/2)\}
 \ \ge\ 2d/u+2d/v,\qquad (u+v)I\ge8d .
\]
Use \(x\coth x\ge1\) and the [finite reduction](Flight.lean).
For the 6093 example at 20° this requires \((u+v)I/r>6.32\).
The bound can also charge errors in a proposed de Sitter equation
to the residual f. No independent r or elapsed probe time was
measured. This gives no gravitational acceleration in SI units.

## A check on the law beyond the archive

For the ideal random law, choose any two distinct addresses and
a shortest path between them. On the received graphs its closed
neighbourhood has at most \(4(D+1)\) homes for graph diameter D.
The diameters are 11 and 23, leaving at least 32 and 224 homes
respectively outside. Start a vacancy at one end and a double
outside, with singles elsewhere. Keep the double fixed. Give
the vacancy one transfer per write along the path and back.
Require holds at all other solitary contacts. The two defects
never meet during this part, keeping consent active. Each finite
choice has positive probability. One can then bring the two
together and settle. Reversing kinds works too.

Thus a fixed bearing for every address on **every** such history
would put any pair at angular distance at most \(2\epsilon\).
The same holds for a fixed rule using any bounded window of the
holder's local load contacts on long stationary stretches. Insert
enough holds at the three samples so that those windows contain
only the stationary local pattern. This statement concerns the
directions assigned to such windows. It gives no frequency estimate
and makes no claim about the support of a particular pseudorandom
seed list.

## Consequence for the gravity comparison

The [two-rim implication](GRAVITY.md) needs a calibrated release
under matched preparations. The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1534)
also distinguishes a sky of measured delays from the order in which
reports arrive. A viable next comparison would locate a disturbance
from several independent arrival times and predict a further arrival
on the same clocks. It could use a collective field response or a
scattering model. These results leave that comparison, a physical
proper clock and a source-dependent pull open.
