# How recoil reaches two independent meters

Unison Anvil transverse changes the exchange of two
[Anvil instruments](../THEORY.md). The pressure channels
and the sign convention across each contact come from
the [corner experiment](../corner/THEORY.md). These are
choices of an experimental law. The final law remains open.

## 1 · Substrate

### What does a contact transfer?

Write A and B for the three differences at the ends,
expressed in the first instrument's basis. Their reserves
squared are f and g. Their powers are E and F, with
E² = f + A·A and F² = g + B·B. Put P = A + B, T = E + F
and S = T² − P·P. Both reserves are positive so S > 0.

The [rule](law.py) reverses both differences in the
frame at rest with the pair. For the four columns
a = (E,A), b = (F,B), K = a + b use the product with
positive time component. The reflection is

    a′ = 2 (a·K) K/S − a,     b′ = K − a′.

It fixes the component along K and negates its orthogonal
complement. Both squared reserves and the sum are unchanged.
Both powers remain positive, as seen in the rest frame.
Using 2 a·K = S + f − g gives

    δ = (f − g)/S,     A′ = B + δP,     B′ = A − δP.

The second result returns to its own basis. The reverse
service checks both vectors by boosting to rest and back.
The ordinary meters record the change h of the outward
component and the work w gained by the first end. The
other end reads h and −w. No extra readings are added.

**Equal reserves exchange the entire recoil.** An existing
instrument can hand on a pressure perpendicular to the
guide. The earlier rule reverses only the normal components
and retains both transverse components locally. Both use
the same initial reserve and the same contact order.

## 2a · Observer measurements and effective quantum fields

### What does the next home read?

A charge arriving along x turns toward y at B. Before the
next charge flight, B first exchanges with C across ports
k and l. C next exchanges with D through port z. The
[reader](read.py) uses the recorded partner order. The
three instruments have no earlier capture. Require
cumulative work compatible with zero before the turn at B,
before meeting B at C and before meeting C at D. Count
half a unit of rounding for every included term, even
at quiet marks. An upper work bound e at unit reserve
bounds the pressure norm by √[e(2+e)]. Call the three
bounds r,s,d respectively.

On the first charge use the [two phase increments](../../unison_aperture/watch/THEORY.md)
to obtain m = 2φ/θ. On a guide piece of duration t,
outward transfer x and endpoint voltages g and h,
the signed kick is I = qt(g+h)/2 and v = x/t.
The [guide equations](../../unison_rail/THEORY.md)
give the average power and the opening and closing
pressure differences

    H = √[m²/(1−v²) + I²/4],     v H ∓ I/2.

Take the negative of the incoming closing difference p
in the outward convention, and the outgoing opening
difference y₀. Thus p and y₀ are positive magnitudes.
Neither impact pressure is an input.

Write Dᵢ for the comparison of the source axis i with
port z at C. Set Dₖ = 0. For the other channels the
two-bend calibration gives Dᵢ. Indeed if the two outward
normals oppose, the cross products defining the two
turn axes rotate both transverse vectors by the same
quarter turn. Their dot product is unchanged. This
uses an alignment hypothesis that the forecast tests.

The first exchange sends B's recoil to C. The second
takes it out of C. At the second exchange C therefore
predicts

    h₂ = p Dₓ + y₀ Dᵧ      within r+d,
    w₂ = 1 − √(1+p²+y₀²)  with error in [−r,r+d²/2].

The power as a function of pressure has gradient norm at
most one. This bounds the effect of r. At D the initial
excess is at most d²/2. For the axial rival the component
along z at C is unaffected by the first exchange. If
L = max(s,d), the two relevant components have magnitudes
at most L. In the parent exchange formula the ratio of
their difference to total power has magnitude at most
L/√(1+L²). Thus |h₂| ≤ 2L(1+L²). A second rival reverses
the signs of both transverse directions.

### Can two distant homes determine both scales?

For this inverse experiment the common initial reserve R
is unknown. The [route reader](scale.py) tracks two facts
from occurrence records. A home without a prior capture
still has the original reserve. A pressure preparation
starts quiet and passes to the other home on each exchange
of two such reserves. At any encounter with an uncertain
reserve discard both preparations. End a preparation
when an impact or emission intervenes. At a single
successful turn on a quiet instrument with no emission
start a new recoil. The local order is enough because
exchanges with disjoint endpoints commute.

These are implications of a proposed transfer rule.
They use no hidden carrier identity. The same prescription
can fail on the axial control. A quiet receiver after two
or more exchanges records a normal impulse and a positive
gain W. The crossing at the source supplied momentum
−p eₓ − y₀ eᵧ. Each later comparison is a signed
permutation, so the possible absolute impulse readings
are 0, p and y₀. Two distinct nonzero magnitudes at
different receiving homes give the two pressures.
Discard readings at the source itself. Use the first
such pair, even when its work readings disagree.

By orthogonality the power gained by the instrument is

    W = √(R²+p²+y₀²) − R = U − V,

where U and V are the charge powers before and after the
turn. With the same carrier invariant on both legs,
p² − y₀² = U² − V². Hence p is the larger magnitude.
Solve for the two scales using only the two reports

    R = (p²+y₀²−W²)/(2W),
    V = (p²−y₀²−W²)/(2W),     m = √[(V−y₀)(V+y₀)].

Intersect the work intervals. Keep a tie if the division
or positive root is unresolved or either scale has width
above 0.02. The inversion receives neither the hand name,
the source pressures, the clock readings nor a numerical
reserve. The equality of pre-capture reserves, a quiet
preparation, the pressure axes and the elastic rule are
hypotheses. The scale of the meter is supplied.

Check the two pressures at the source. Where the source
has resolved phases, compare its weight and the duration
2φ/m against θ and the sum of the two guide intervals.
Use the direction choices at the source to predict the
signed impulses and common work at subsequent quiet homes.
This tests the guide clock in the same instrument. It
does not calibrate an independent proper clock.

The [independent check](audit.py) reverses the calculation.
At R = 1 and the declared m, each observed pressure gives
an interval of possible work by

    W = p²/(1+√(m²+p²)) = y₀²/(1−√(m²+y₀²)).

Both functions increase on their physical domains.
Round their ranges inward using rational bounds on the
roots. A common interior point with both measured work
intervals witnesses one simultaneous solution at half
a count. That check uses the known preparation only
after the inverse measurement.

As an additional check, bound m² directly with rational
endpoints. Where V > y₀ > 0, m² increases with p and
decreases with y₀ and W. Evaluate the two extreme corners
of each pair's measurement box with common work. To find
the fewest weights meeting these intervals, take the
smallest right endpoint and remove all intervals that
contain it. Repeat. Any solution must meet the interval
with that endpoint. Moving its chosen point right to the
endpoint loses no interval still under consideration.
This proves the count by induction. It concerns individual
weight intervals. It does not impose a common reserve
or identify the route of any charge.

## 2b · Emergent consensus universe

### Which sense of three dimensions survives?

The [additional analysis](rank.py) uses four distinct
homes in order. Take three consecutive transfers of the
same recoil into quiet recipients. Keep one passage per
source turn on each directed route. Equal cyclic choices
at the middle two homes give h₃ = −h₁. Opposite choices
give three different pressure axes. This follows by
applying the signed port permutation twice. Thus the
second case admits a common quadratic response

    Hᵀ G H = W(2R+W),     H = (h₁,h₂,h₃).

The ideal setting has G = I. The [fit](metric.py) allows
all six symmetric entries and R to vary. It treats this
as one common response across turns, homes and guides.
Only the first work reading in each pilot triple enters
the equations. The remaining work readings are checks.

For the interval linear system A u = b the midpoint
pseudoinverse supplies a numerical multiplier L and
candidate v. If the upper row sum bound on I−LA is g < 1,
every solution satisfies

    ‖u−v‖∞ ≤ ‖L(b−Av)‖∞ / (1−g).

Apply the same identity once per coordinate to narrow
the enclosure. The smallest diagonal lower endpoint
less the sum of the two off-diagonal magnitudes in its
row bounds the smallest eigenvalue from below when
minimized over all rows. Separately test G = I and
R = 1 by intersecting the attainable sum of squares
with the range of W(2+W) over the common work interval.
Use integer endpoints in half counts. This checks
compatibility per triple without assuming independent
samples or constructing a new global history.

For a fixed four-home route, a time-independent linear
reader of a two-component preparation at zero baseline
produces a matrix of impulse rows of rank at most two.
The three by three determinants use the actual reports,
with rounding intervals. Check the common work and quiet
preparation separately. A failure of either can give a
nonzero determinant even in a control.

This rank concerns a transferable pressure response.
A local memory of three numbers with signed permutations
has exactly this behavior. The observations do not
distinguish that explanation from spatial transport.
They supply no off-guide ruler, expansion measurement,
stress to curvature relation or electron identification.
