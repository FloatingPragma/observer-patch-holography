# Which quantity can a charge carry through changing fields?

[Unison Aperture](README.md) converts the two defects at a
strict repair into a pair of mobile signals. Keeping the two
components of each arm gives a weight that survives the
local turns and electric exchanges. Projecting each arm to a
power alone can lose it. The final law remains open.

## 1 · Substrate

### Where do the charges and energy come from?

Run the Spindle or Loom repair to its own consent. At a
contact that changes (2, 0) to (1, 1), keep the excess
charge at the first home and the deficit at the second.
Reverse this assignment for (0, 2). The load still changes.
Two mobile signals now carry the difference. This changes
the parent law. No experimenter chooses a home, inserts
a packet or gives one an address.

The new rule assigns a cost of (n−1)²/2 to load n in
units of the central electric half square. The decrease
at each strict repair is one. Allocate half to each signal.
Odd exchanges preserve the load cost. The nominal electric
kick of the strict transfer cancels against the conversion.
This keeps the change of electric divergence equal to the
change in load plus mobile charge at each home.

Keep the ordinary turns, ternary comparisons, hand, loops
and drift. In the [update](law.py), make the other stock
and loop kicks first. Then give each existing signal one
service on the resulting field. Write G for a contact's
oriented central voltage. The sum of signal energies
gains the sum of decreases of G²/2 over those services.
Finally add the new pairs. Their energy increase is exactly
the decrease of load cost. These are separate accounts.
They leave the power source of the other stock and loop
kicks, measurement, memory and readout open.

The service order uses the two endpoint ballots in sorted
order, then charge, starting ballot, occupied fraction, arm
powers and phase for ties. Stable sorting keeps the earlier
order on a remaining tie. We retain this scheduling choice.
A receiver gets sums over each contact and does not receive
this queue. Nothing in the clock calculation uses its rank.

### How does the source split its power?

Use the [relative free hand turn](../unison_counterflow/THEORY.md)
on the triplet. Its plane P has two directions and its
orthogonal axis one. With W the free turn on that triplet,
the clock reference and a quarter turn give

    z = Tr(P W) conjugate(Tr((1−P) W)) / 2,
    a = (1 + |Im z|) / 4,     b = (1 − |Im z|) / 4.

Each signal starts with the two rows of the matrix
A = diag(√a, √b). Its clock starts at phase zero.
The a and b after any later operation denote the squared
norms of those rows. This split, choice of load cost and
coupling of a whole charge to the central voltage are
design choices.

### Which memory survives the electric kick?

Take the same doublet turn T the hand uses on the occupied
contact at this service. Act on A from the left by T.
For a signal in the interior, orient the rows toward and
away from the higher address respectively, exchanging
rows if necessary. Use that orientation before the turn.
At birth the first direction points from the emitting
home to its partner. Put the brighter output toward the
partner. A signal exactly at rest at a home tries the
outgoing contact with the greatest positive pressure and
otherwise waits. At a vertex reached in motion, choose
the better paying of the other two exits. Port order
breaks equal bids. If it returns during that same service,
use the same pair of contacts in reverse.

Along a contact the two row powers exchange work by the
[reciprocal gain rule](../unison_counterflow/THEORY.md).
A service splits at an arrival or a reversal. For a piece
of duration t and signed change x of occupied share, set
f = (t+x)/2 and h = (t−x)/2. A signal of signed unit
charge q changes G to H = G−q x. Let g = q(G+H)/2.
For the unique positive gain r the rows are multiplied
by √r and 1/√r. Then

    a′ − a = g f,     b′ − b = −g h.

The [solver](../unison_counterflow/gate.py) ends a piece at
the first event and checks the gain by a separate inversion
on replay. The code aborts on a simultaneous stop and
vertex crossing or excess events. No extension through
such a case is assumed by these results.

## 2a · Observer measurements and effective quantum fields

### Three readings and one invariant

For rows u and v, write

    U = a+b,     Pz = a−b,
    Px + i Py = 2 u†v,     M = 2 |det A|.

The first two readings are the sum and difference of the
powers. Balanced comparisons with and without a quarter
turn give the two remaining differences. Taking the
determinant of the Gram matrix gives

    U² − Px² − Py² − Pz² = M².

At a hand turn the three differences rotate, while the
sum and absolute determinant stay fixed. A row exchange
reverses Py and Pz. During an electric kick the transverse
pair Px, Py is unchanged by the reciprocal factors and

    U′ − U = g x,     Pz′ − Pz = g t,
    x/t = (Pz′+Pz)/(U′+U).

These rules preserve the same M through any finite sequence
of the admitted pieces. At conversion they give M = √3/4
on Spindle and 1/2 on Loom. This finite identity does not
assume a mass inferred from a frequency. The [inverse
test](MEASURE.md) asks what the observer can actually infer
without being given A, U, P, the hand choice or the identity
of a signal.

The erasing control replaces A after each service in motion
by the diagonal matrix of its row norms. It preserves U,
Pz and the just recorded work. It sets Px and Py to zero
and increases M² by Px²+Py². This gives a direct test of
a memory that keeps just the powers. Simply computing
√(U²−Pz²) also gives a varying apparent weight even when
the full memory is preserved.

## 2b · Emergent consensus universe

### Which clock do these measurements predict?

The extra clock uses two local comparisons. Its first
reader forms the two power outputs

    I± = (√(a h) ± √(b f))².

The second compares the normalized rows against the
antisymmetric unit vector (01−10)/√2. The squared overlap
of their tensor product with this vector is

    χ = |det A|² / (2 a b).

The clock turns by the negative of χ times the fringe
difference. This phase rule is part of the apparatus.
It gives no exchange statistics for two moving packets.
For a wait use the same test with x = 0 and t = 1.

Let B² = U²−Pz² = M²+Px²+Py². B is constant over a piece.
With L² = t²−x², one has I+−I− = B L. The measured
clock increment in magnitude therefore obeys

    Δφ = M² L / (2 B) = (M/2) Δτ,     Δτ = M L / B.

At rest with all three differences zero the rate is M/2.
A second expression for the same interval uses the
candidate displacements

    X = Px L/B,     Y = Py L/B,     Z = x,
    Δτ² = t²−X²−Y²−Z².

The identity follows by substitution. It is exact for each
piece. Add the positive intervals, including both sides of
a crossing. Using one net transfer instead would in general
change the answer. The scalar guide comparison L is a
distinct prediction for that clock.

Only Z is a transferred share between the two homes. X and
Y are inferred from responses to calibrated turns. A later
turn can convert them to a measured transfer. Even a
successful prediction leaves open whether independent
ranges and bearings assign those two displacements to
the same physical path. This construction establishes no
shared spacetime metric, gravity or clock in seconds.

### Could a different sign of the doublet be detected?

No experiment in this interface distinguishes A from −A.
In fact each packet can start with A W for an arbitrary
unitary W acting on its columns. All three analyzers and
the two powers depend only on A A†. So do the absolute
determinant, the clock increment and the scheduling key.
Every turn, gain and reversal acts on the left. Hence the
same W relates the resulting matrices and the two histories
produce the same field kicks. Erasing the overlap also
gives equal outputs. Induction covers all later comparisons.
The [full repair test](test_aperture.py) changes the sign
during transport and compares the sealed histories.

There is a smaller equivalent memory for the moving
amplitude. Keep four real numbers U, Px, Py, Pz. Rotate
the last three by the same pilot responses and recover
the two powers as (U±Pz)/2. During the kick use the work
and impulse updates above, leaving Px and Py unchanged.
For the clock replace the antisymmetric fraction by

    χ = (1 − (Px²+Py²)/(U²−Pz²)) / 2.

The denominator is positive on these preparations.
Together with the same charge, clock, shares and contacts,
these four numbers suffice for every reading. This
alternative does not carry a spinor sign at all.

Consequently even the sign acquired under a full spinor
rotation could disappear from this entire record. No
relative path phase compares the amplitudes of packets
traveling along different routes. A response requiring
three real components does not identify a spin one half
particle. The symmetry also leaves the exchange phase
unmeasured.
