# Can a measured impulse predict a moving clock?

Unison Strip Relay is a candidate with additional memory. The final
law remains open. This calculation concerns one prepared clock
on a shortest line. All readings refer to encounters of homes
on the same line. A complete period is the resolution of the
moving clock.

## 1 · Substrate

### What moves

In addition to the ternary repair, place opposite unit charges
at one home. Leave one there. The other carries two strips of
tickets and one interior comparison for every pair of tickets
from opposite strips. The stationary charge and the line are
supplied. Each admission transfers the mobile charge one link.
Read the first strip to the right, one ticket per transfer, then
the second to the left. At the end emit a flash both ways and
increment the carried counter. Start again with the same strips.
A pulse flies one link per admission through the same service.
The [instrument](machine.py) never evaluates a speed, a mass
formula or a rate of clock slowing.

Initially both strips have r tickets. At the second return
a local magazine offers f extra tickets for the first strip.
Lay the same comparison tickets in rows of the new length.
If the last row falls short, return the whole offer. Otherwise
keep one ticket from the second strip per complete row and
send the rest to a counter. Write a and b for the new lengths.
For an accepted nonzero offer,
\[
 a=r+f,\qquad ab=r^2,\qquad g=r-b
\]
where g is the refund. This product follows from the design
choice to preserve the interior. All new tickets enter through
the magazine. The original boundary and interior inventories
are distinct.

A reflector acts on a completion at its home. Trade the
surplus \(a-b\) of the leading strip for as many tickets
from the opposite bank, send those traded away to a counter
and read the strips in the opposite orientation. At the next
completion at the source, retire the comparison tickets.
Send each whole strip to a different counter. An empty or
refused offer releases both original strips locally into the
two channels. In every case ticket identities are checked
by the simulator. No reader receives them.

### Which signals can reach another home?

In [Unison Fold](../unison_fold/README.md) one complete ballot,
field calculation and stopping flood take place per message
step. A charge intervention can reach a remote field reading
sooner than the pulse. Strip Relay [allocates](stages.py) a local
message opportunity for each communication stage.

Let L be the depth of the disjoint ballot layers, C the
largest ring length and D the stopping flood bound. Use
\(\max(L+2,C)+D\) opportunities per primary commitment.
These are protocol settings fixed at opening. An offer
exchange, the L layers and a final notification fit into
\(L+2\) adjacent transmissions. In parallel a ring of C
links can send every old link reading around its boundary
in C transmissions. Every end can form the ordered loop
products and the previous field gradient. The stopping
vote uses the next D transmissions. The earlier messages
of the instrument can be compared before this vote ends.
The first instrument opportunity launches its signals.
The remaining opportunities move them. Stop the apparatus
at 128 local opportunities or at earlier consent. Clock
marks belong to returned messages alone.

At every crossing, retain an electric contribution at both
adjacent homes with the sign of the lower home's gain. Add
the contributions at the field update, after the vote service.
Use this combined flux in the ordinary mesh step. The ternary
transfer and the hand swap use the primary register. The
additional charge does not vote. Subsequent offers contain
the resulting common electric shift. With exact arithmetic
their difference cancels it. The original almost sure
termination argument for the ternary process therefore
applies. No force from the electric field steers the strips.
The mechanical inventory does not include the field cost,
the sensor cost or the work of the controller.

A fixed initial graph, schedule, noise tapes and local programs
give the following causal bound. A message at an opportunity
uses only the holder and preceding messages from neighbours.
A changed input can affect a home at graph distance j only after
at least j such steps. This follows by induction. It applies
also to impulses retained locally until the field update.
The old ring products and the ballot inputs cannot read that
impulse early. A message on the selected shortest path attains
the bound.

This is a construction with a latency budget. The driver
evaluates the field and the ballot in batches. The proof
gives a way to carry out their dependencies within that
budget. The [asynchronous replay](local.py) executes the
instrument locally, with neighbours advancing in different
orders. The bound assumes the declared access to messages.
It would fail if a new channel could read uncommitted inputs
at a distance. An opening choice shared by all homes is
outside the test. The count of primary updates supplies no
clock reading to the estimator.

## 2a · Observer measurements and effective quantum fields

### Two weights without the strip labels

Use a strip ticket as the unit of released energy. This is
a calibration of the apparatus. Put \(W=f-g\), the net
number of tickets accepted, and \(p=a-b\), the number at
the mirror counter. The full reversal exchanges twice this
directional amount. Direct counting gives
\[
  W=a+b-2r,\qquad p^2-W^2=4rW .
\]
Thus for \(W>0\) the work and mirror alone predict the
rest release
\[
 M=\frac{p^2-W^2}{2W}=2r .
\]
At zero work this comparison gives no estimate. The
[unsigned traffic reconstruction](TRAFFIC.md) gives another
way to recover \(2r\). It withholds the work, all terminal
counters, individual ticket labels, the flight order and
every clock. Its proof allows violations of the product
identity. These readings predict a strip count. No conversion
to a physical mass scale is established.

### Echoes

The two end stations each bounce a pulse off an immediate
neighbour. Their counters increment on each return. The
first return gives the local display gain. Both offsets
drop out in differences. A challenge across the full path
returns immediately at one end and after one extra local
cycle at the other. The difference of the round trips must
equal that wait. Additional returns from the source and
the mirror give the distance between them from either end.
Reciprocal transmission is part of the service.

At the two successive moving flashes let u and v be the
differences of the arrival marks in local echo cycles at
the left and right banks. A period lasts \(a+b\) adjacent
transmissions. Its endpoint moves by \(a-b\) links. Thus
\[
 u=\frac{(a+b)+(a-b)}2=a,\qquad
 v=\frac{(a+b)-(a-b)}2=b .
\]
Both arrival differences are even in single transmissions.
The unknown half cycle of the local display at the first
arrival cancels. Arbitrary single arrivals need not have
this precision. After reversal the two readings exchange
places.

The [reader](clock.py) receives the first moving differences
and the measured mirror range l. It predicts the earlier
rest display interval \(\sqrt{uv}\), the two final release
counts u and v, the mirror exchange \(u-v\), the incident
and refunded amounts and the number \(n=l/(u-v)\) of
outward clock cycles. A fractional answer fails the test.
Subsequent flashes and the value on the returning register
test the prediction.

## 2b · Emergent consensus universe

### Which proper time is measured?

Fix the range unit by the neighbouring echo and express
durations in half cycles of that stationary echo. Calibrate
one carried beat by its measured rest period \(2r\).
Between corresponding cycle marks on one leg the stationary
elapsed reading T, travelled range l and carried reading
\(\tau\) then satisfy
\[
 T=n(u+v),\qquad l=n(u-v),\qquad \tau=2nr,\qquad
 T^2-l^2=\tau^2 .
\]
There is an exact converse in this class. For either order
of any two strips with one flash per full cycle, this
interval identity at one nonzero cycle count holds if
and only if \(ab=r^2\). Expand the difference of the two
squares and divide by \(4n^2\). Preserving the number of
interior comparisons supplies precisely that condition.
This gives a proper time for the straight legs of the
effective one dimensional description at cycle marks.
The return uses the sum of the two leg durations. Using
only the net displacement of a round trip loses the turn.

There is no extension to a clock riding every elementary
crossing with the same interval equality. Every single
advance takes the same transit as a pulse. Its interval
would be zero. Summing those zeros cannot give the positive
carried period. Nor is the set of boosts unrestricted.
For fixed integer r the allowed a divide \(r^2\). Repeated
multiplication by any Doppler ratio \(a/r>1\) eventually
leaves this finite set. Agreement here establishes neither
a universal continuum clock nor the physical calibration
of a third spatial direction.
