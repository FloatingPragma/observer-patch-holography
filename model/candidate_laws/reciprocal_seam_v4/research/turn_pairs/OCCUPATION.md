# How do the receivers keep track of the charge?

## A wire with equal terminal prices

In [the routing array](wires.py) each directed wire is two
ordinary links in series with initial forward readings −1 and
−2 in thirds. A lower moving through vacancies raises each
reading by three. The two squares change from 1,4 to 4,1.
The intermediate excess is 3/108. A whole forward transfer
restores the total price and leaves opposite copies on both
links. In general (a+3)²+(b+3)² = a²+b² requires a+b = −3.
The two nearest integers to −3/2 minimize the initial sum of
squares among these choices. Exchanging their order reverses
the intermediate bill. Two zero readings cost an extra 18/108
after a transfer. The background and the frozen exterior are
resources.

Give each mode one terminal seat. Include a separate parking
slot when a lower enters or leaves the array. Use the same
total inventory for both branches of a comparison. With n seats
and k lowers, hold the lowers on the first k donors. A sharp
requested occupation determines a set of routes by sorting its
bits towards the donors, moving 1 left across 0 on alternating
disjoint pairs for n rounds. Reverse the network to deliver them.
This is the odd-even transposition sorting network. For example
the jth 1 from the left with initial zero-based position xⱼ
and rank j from zero must move xⱼ−j times. It can start after
at most j+1 rounds of delay, including parity and the preceding
ones. To see the bound, the leading 1 can be delayed by one
round. Once its predecessor moves every round or has reached
its place, the next 1 with distance to cover can follow on the
next round. An adjacent follower uses the opposite parity. A
gap permits a step after at most one round of parity alignment.
Induction gives arrival by xⱼ+1 ≤ n.

Each switch has separate entrance and exit holders. Each uses
at most three gateways, including the wire to the next stage.
Every occupied route uses one feed and two wires per round.
Two lowers never use the same wire. Exactly 3n² wires suffice
in this construction, since there are n(n−1)/2 switches with
two extra crossed wires apiece, 2n² straight wires and n feeds.
The n−1 exchange forks use three additional links each. All
unused wires pay too. At n = 6 the 231 links cost 5 on each of
the 64 terminal words. At n = 3 one lower moving from the donors
through a zero-field network instead gains 14/12 in field price.
This test changes the background, preserving the wiring.

Each move preserves the stock charge minus the divergence. At
the reader the change in outward sum is −3 on occupation, zero
otherwise. The donors carry the balancing change. A measurement
on the entire guide counts a difference of −3 for an added lower
and +3 for a hole relative to the filled reference. The code
checks every boundary, including the intermediate holders, and
applies every move backwards. The full wire readings belong to
the mode word, including circulation on this network. No step
identifies two different field histories from their divergences.
Face motion is disabled.

## What supplies the occupied sign?

Each charged carrier has an odd address input. Coherent decoding
returns the electric routes and the ordered occupied slots to
the donors. It must keep the requested word coherently in the
controller during decoding. The inverse encoding erases this
temporary copy. In particular use the same path convention for
every occurrence of a word. The signed local moves on a path
can contribute a phase. The code checks that the reverse path
gives the reverse list of signs. Encoding and decoding include
these phases.

In this basis a neighbouring interchange exchanges the two
one-occupant words. On a double occupation the two occupied
ranks are consecutive at the donors. Compare the crossing with
the retraced route of [the local junction](../flux_turns/EXCHANGE.md)
on that pair. The two identical carrier inputs give −1. External
spectators at each donor contribute twice and cancel. Equal
field histories in price require the matched retraced reference.
For a fixed inventory with at least two donors use a retrace
on a reference pair in the idle branches. With fewer donors the
double occupation is absent. The chart slot of the guide is
encoded by the chosen terminal mode. The fork uses identical
odd carrier preparations after decoding the mode labels. This
requires coherent order control and these carrier inputs in
addition to the arrangement of seats.

The resulting mode interchange has amplitudes 1 on 00, swaps
10 and 01, and gives −1 on 11. The ordinary unchanged double
on a bare v4 contact would give +1. The occupied rule and the
coherent controller are changes to that contact. The code tests
the routing and the fork separately. They do not prove an
autonomous joint sequence on an uncommanded sphere.

## Which many-input generator is measured?

Allow a phase on an occupied mode and determinant-one rotations
of two consecutive modes, fixing their empty and doubly occupied
words. To transfer between nonconsecutive modes, bring the pair
together, act and undo the interchanges. An intervening occupied
mode contributes a minus on exactly one of the two passages
when a lower moves. The [calculation](many.py) forms every
matrix entry this way using the measured fork action.

Equivalently, on k occupied modes the product of k column
amplitudes is alternating. Indeed the adjacent interchange
above gives precisely the two-column determinant on the double,
and the two-mode rotation has determinant one there. These
operations generate a unitary on the single inputs by adjacent
elimination. Thus a minor gives each joint arrival amplitude
and differentiating gives the sum of the k single-input
generators on the alternating subspace. This conclusion uses
the specified rotations and the double sign. Ordinary hard-core
motion alone would not give these prices.

For two sites along one axis keep both spatial columns and
both rails. On the resulting eight modes the explicit matrices
at occupations 3, 4 and 5 have dimensions 56, 70 and 56.
The respective minima are −1.239319, −1.389316 and −1.239319
rounded to six places. The full spectra agree with all subset
sums within 3 × 10⁻¹⁵ in the replay. Start with the second rail
occupied at both ends. At count three, the complete 70-outcome
law agrees with squared minors to within 10⁻¹⁵. Replacing the
turns at the forks by idle preserves the one-input Hamiltonian
and changes the return from .006325 to .004209. The total
variation of the joint reports is .80239.

## Preparing the filled reference

The least energy at half filling is the sum of all the negative
prices. It is attained by filling exactly those columns. An extra
lower must enter a positive column, and removing one from a
negative column costs its absolute price. The two observations
therefore share the minimum m on this source. In the zero-pitch
block the second rail is filled and the first is empty. Away
from zero the two are mixed.

The [preparation](prepare.py) starts with the second rail full.
For each momentum block form X = h/(4g) and repeat
X ↦ X(3I−X²)/2 sixteen times. The cap follows from ‖M‖ ≤ 2g,
‖B‖ ≤ 2g. On (0,1] the scalar step increases the magnitude
towards one while retaining the sign. Use the columns of
I−X on the second rail, orthonormalize and complete the frame.
Compile the frame by eliminating entries with adjacent rotations.
The remaining input phases on a sharp filling contribute a
common phase. The intended region is periodic, so transforming
the site ports to and from Fourier ports is a supplied operation.

The replay checks the prepared projection against independent
diagonalization on all 64 pitches. The largest Frobenius error
is below 3 × 10⁻¹⁴. The 109,060 counted rotations are within
the momentum blocks. This count excludes Fourier transforms,
routing, idle operations and the supply. In the small occupied
test the rotations act directly on all 70 subset amplitudes.
Every intermediate mean is retained.

Without rotation the squared overlap with the required filling
is about 10⁻¹⁵⁹·³ and the expected number of missed occupied
columns is 323.25. For the chosen zero of energy the sharp and
rotated means are −1507.96447 and −2293.77260. The rotation
controller must take up 785.80812 phase units in the net
comparison. This is separate from the [charge transfer](READINGS.md)
on prepared copies. The calculation measures the change of
the specified generator. It supplies neither a thermodynamic
account of controller construction nor a low-cost preparation
on a physical sphere.
