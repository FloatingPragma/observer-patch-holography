# Can motion and electric readings use one charge?

Unison Balance. The final law remains open. On each eligible
contact a home has two waves and its neighbour one. A local
comparison nudges the two offers in opposite directions.
The higher offer gets the extra share. The very same transfer
changes the electric field, moves the wave pair and enters
the count used for consent. There is no second population
that can continue moving after the recorded stop.

## 1 · Substrate

### One change to the allocation

Start with the ordinary [Spindle](../unison_spindle/README.md)
or [Loom](../unison_loom/README.md) opening, ballot and hand.
Each unit of opening load also gets a unit complex wave in
the lower two levels. Draw its direction uniformly from the
twelve port rays. These waves are classical memory. Their
intensities, the choice of coherent probes and the scale of
the offer change are supplied.

For a double write \(X=(x,y)\), \(H=XX^\dagger\).
Bring a neighbouring single through the live link into
the holder's frame. Let U send a wave from the holder to
its neighbour and Q be the [port projector](../chime/ports.py)
at both ends. Two polarizers using Q directly would in
general fail to have complementary answers on a transported
ray. In the first comparison U commutes with Q, so on its
own port ray both ends would give one.

The two effects in a common frame must have the form B and
\(I-B\) for complementary power on every input. Minimize
their total squared Frobenius difference from Q and
\(U^\dagger Q U\). Completing the square gives the unique
minimum
\[
  B=(Q+I-U^\dagger Q U)/2 .
\]
This is an allowed effect by convexity. This minimum applies
to the stated pair of effects. It gives no general law of
motion. Writing \(Q=(I+n\cdot\sigma)/2\) in the Pauli basis
and O for the induced rotation, B has contrast vector
\(b=(n-O^T n)/2\). Its length can range from zero to one.
The first contact on every link has zero contrast. Neither
end can supply a direction then.

Read \(q=\mathrm{tr}(BH)/\mathrm{tr}(H)\), using a half
for a zero denominator. Round q to the nearest multiple
of \(2^{-21}\). Write \(c=2q-1\). On a two against one
contact reduce the double's offer by \(c/\sqrt S\) and
increase the single's by the same amount, with \(S=1/3\).
Every other offer is unchanged. The two independent incoming
noises have variance \(2/S\). The signed difference
\[
  z=(\mathrm{offer}_{single}-\mathrm{offer}_{double})\sqrt S/2
\]
therefore has unit variance and mean c. The transfer occurs
for \(z>0\), with probability \(\Phi(c)\) in ideal arithmetic.
The same modified readings enter the hand turns. The first
links use the original turns, which make c zero even before
rounding. Later links are available before the fresh offers.

### What changes in the proof of repair?

A uniform bound proves termination without the original fair
coin hypothesis. The sum is conserved. Every comparison
divides the total as evenly as possible. The only strict
repair replaces a two and a zero by two singles. At either
odd sum every allowed allocation has conditional probability
at least \(\epsilon=\Phi(-1)>0\). The two-to-one gate uses
only past waves and the current, already available link
apart from the first blind comparison.

If there are opposite defects, choose a shortest path from
a double to a vacancy. All interior sites are single.
In each full pass move the double one edge nearer and hold
every other odd contact in place, until a strict repair
occurs. An earlier strict repair already achieves the aim.
A sphere with N homes and L links has conditional probability
at least \(\epsilon^{NL}\) of one such reduction in the next
N passes. The probability of no reduction in k such blocks
is at most \((1-\epsilon^{NL})^k\). Only finitely many
reductions are possible. Thus consent occurs almost surely
on every finite connected sphere under the ideal draw law.
This gives no practical upper bound on the run time.
The 21-bit aperture does not make the entire apparatus finite.

With the draws and priorities fixed, disjoint contacts
commute. They use distinct holders, link inputs fixed
during the pass and fresh noises assigned to the contact.
The mesh and hand use the resulting contact word and final
offers. Reverse legal order must therefore agree in exact
arithmetic. Changes of ballot are outside this statement.
The [original fair comparison](../unison/PREMISES.md)
fails whenever c is nonzero. Its selection result cannot
be claimed for Balance. A maximum randomness claim would
also have to specify the altered reference.

### Where recoil comes from

At an actual transfer put the single w in the old holder's
frame. Form the row \(a=(x\wedge y,w\wedge y)\) of the
two ordinary two by two determinants. Reflect the two
input columns by
\[
 (t,o)=(x,w)(2a^\dagger a/\|a\|^2-I).
\]
Leave the columns alone for a zero row. The bracket is
unitary and fixes a. Thus
\[
 tt^\dagger+oo^\dagger=xx^\dagger+ww^\dagger,\qquad
 t\wedge y=x\wedge y .
\]
Leave o with the old holder. Send \(U(y,-t)\) to the
neighbour. Protecting y forever would hide a component.
For a fixed nonzero y and a vector z orthogonal to it,
\(z^\dagger(tt^\dagger-xx^\dagger)z=0\) since
\(t-x\) is parallel to y. In a common frame every increment
would then lie in one hyperplane. Exchanging the roles of the
columns avoids imposing that constraint on all increments.

On a single moving into an empty home carry the one wave.
At a strict repair measure the two columns at the old holder
and transmit the second. With no allocation change leave
the waves alone. These operations preserve total intensity,
including each outgoing single. There is no debit of the
field energy or the cost of the apparatus from that total.

## 2a · Observer measurements and effective quantum fields

Write \(H=(eI+p\cdot\sigma)/2\). The four components
\(h=(e,p)\) obey
\[
 h^TJh=4|\det X|^2,\qquad J=\mathrm{diag}(1,-1,-1,-1).
\]
The right hand side is invariant up to the split. For
opening directions u,v its value is \(2(1-u\cdot v)\).
The four possible values are zero, \(2\pm2/\sqrt5\)
and four. They follow from the opening ray choices. The
scale has no independent conversion to physical energy.

The [reader](instruments.py) uses the single's intensity
and projections on axes 0, 1 and 5, reserving 4 to test
the answer. Three reference rays through the link and
the same output axes determine O. A fourth input and
output check it. Additional reference pulses measure
b at each end. All those settings are local calibration
equipment. The [comparison](measure.py) follows contacts
forwards and backwards, cutting a path at every meeting
of equal doubles. Even swapping unseen names there would
not change a forecast.

### Two ways to measure the response

Bring each incoming single minus the outgoing one into
the starting frame. Write d for the resulting four numbers
and s for their sum before this encounter. The transfer
equations imply
\[
  2d^TJh=-(2s+d)^TJd.
\]
Use the first resolved prefix of four to eight transfers.
No offer, power reading of the double, starting preparation
or terminal counter enters the pulse estimate. Its next
power prediction is \((1+b\cdot p/e)/2\) in the holder's
current frame. Its release prediction is the sum of the
two exiting intensities and their three signed components,
given the subsequent single impulses and pilot rotations.

The second reader uses the separate port ratio, including
at holds. Put b into the starting frame. Each row gives
\[
  (2q-1)(e+s_0)=b\cdot(p+s_v).
\]
Use the first resolved prefix of up to sixteen opportunities.
This estimate does not impose the quadratic identity. Both
readers share the pulse increments and pilot calibration.
Neither receives an initial intensity. The ratio is read
on the apparatus. It cannot be recovered exactly from one
binary outcome.

### What the clock can distinguish

Compare the alternating product with a unit reference carried
through \(\det U\) and separately with the unit in each
holder's basis. Balanced intensity differences against a
reference and its quarter turn give the two quadratures.
The first comparison is constant because the reflection
fixes the product and carrying multiplies both arms by
the same phase. The fixed reference sees link rotations.
A zero product has no phase reading.

A common turn of both columns would not change the power
gate, the motion or the field. Indeed independent changes
of phase on x,y,w multiply the exterior row by the y phase
and the two input phases. The reflection conjugates by the
diagonal matrix of input phases. Its outputs acquire their
respective input phases. The argument repeats through any
number of crossings and splits. Hence adding a rate to the
pair can change the interference meter while keeping the
entire power and electric comparison. The unturned product
does not measure elapsed time. The primary hand has its own
trigger and reset and is outside this exclusion.

## 2b · Emergent consensus universe

The [field prediction](measure.py) sums the three incident
closing readings with positive sign at the lower end.
Each oriented ring kick cancels in this sum because opposite
incidences have equal block trace. Thus the mean change
equals the actual change of charge at the home. Write B for
vertex by edge incidence and d for the change since opening.
Summed over active visits, the score \(d^T B\,close\) has
expected value \(d^Td\) and variance \(3\|B^T d\|^2\)
conditional on the history without the independent closing
noise. This includes shared-edge covariance. A stationary
source predicts zero. Consensus on these readings requires
no common clock origin. The contrast vectors can still be
internal polarizations on a surface. No measurement here
fixes depth or curvature.
