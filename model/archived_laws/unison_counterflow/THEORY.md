# How do the two arms pay for motion?

Unison Counterflow tests one addition to the Spindle and Loom
repairs. The final law remains open. This page derives the
predictions for one release. The [weighing procedure](WEIGH.md)
uses records of the same interaction.

## 1 · Substrate

### What is supplied?

Each sphere runs the parent ternary repair, live link update,
hand and settlement test. One additional signal begins shared
equally by home 0 and its first contact. The two endpoints
report fractions summing to one. A transfer changes those
shares. When a home holds the full unit it takes the next
port in cyclic order from the entry port. Alternate the
direction of that choice at each crossing. This is a guide.
It does not derive a spatial bearing or the motion of a free
body from the unmodified parent.

The [extra rule](law.py) gives the signal two opposing beams
of positive intensities a and b. It also supplies a charge
q of zero or either unit sign. The same charge of opposite
sign stays at the opening. One opportunity of the supplied
echo apparatus is available per comparison. Use as much as
remains, ending the local comparison first if the packet
reaches a home or reverses. Continue from that event. A
reversal exchanges no stored energy with a controller.

### The comparison on one contact

Orient the contact toward its second home. G is its central
electric reading after ternary and loop contributions and
before this exchange. Use the sign for which sending charge
toward the second home reduces G. Let r be a positive gain.
The rule multiplies the intensities by r and its reciprocal.
The amounts f forward and h back are proportional to the
arithmetic means of their respective initial and final
intensities, with one common exposure. Thus

    a′ = r a,     b′ = b/r,      f/h = r a/b.
    t = f + h,    x = f − h,     G′ = G − q x.

Here t is the part of the service consumed, and x is the
signed change in the second home's share. Pay both arms
at the mean voltage over the transfer,

    g = q (G + G′)/2,     a′ − a = g f,     b′ − b = −g h.

These are two forms of **one** gain equation, since
(a′−a)/(b−b′) = r a/b when r differs from one. At unity
the equations agree directly. For fixed positive t,
dividing the forward equation by f gives

    (a (r−1) + b (1−1/r))/t = q G − q² t (r a − b)/(2(r a + b)).

The left side increases strictly from negative to positive
infinity and the right side is bounded and nonincreasing.
There is exactly one positive gain. If the link is neutral
the gain is one. These choices of amplification, response
and service define the candidate. A physical implementation
of its amplifiers would need its own account of cost.

### What follows?

Define U = a+b and P = a−b along the route. Let I = g t.
Adding and subtracting the two receipts gives

    U′ − U = g x = (G² − G′²)/2,     P′ − P = I.
    x/t = (P′ + P)/(U′ + U).
    U² − P² = 4 a b = M².

Thus the pressure impulse and the energy increment have
different measurements. A negative g x pays the field back.
The last equality follows from reciprocal gain. The observer
can test for an invariant without receiving either power.
At balance P vanishes and U reaches its minimum M.

The unit here is the central half square of the
[parent ledger](../unison_loom/connection.py). The added
kick on the lower home's oriented edge is −q x Y, with
the opposite orientation reversing the sign. Since
−Tr(Y²) = 5/6 and −Tr(E Y) = (5/6) G for the traceless
block electric matrix E, the change in −Tr(E²)/2 is
5/6 times the change in the central half square. The
identity isolates that one operation. It does not pay for
the preceding ternary or loop operation, later drift,
preparation, memory, readout or reset.

The signed current out of each home is its lost share
times q. Thus the divergence of the central electric meter
is the change in ternary stock plus q times the change in
share since opening. The loop contributions cancel in the
divergence. The simulator checks this identity at each
comparison, including when a contact is traversed twice.

### Endpoints and turns

The [solver](gate.py) brackets the mean pressure between
q G ± q² t/2 since |x| < t. At a proposed pressure the
imbalance P′ = P + g t gives both positive final beams from
their fixed product. The ratio (P′+P)/(U′+U) increases
strictly with P′ because U′>|P′| and U>|P|. This gives
the same unique solution as the gain equation.

For the first possible reversal solve

    g t = −P,      g x = M − U,      g = q G − q² x/2.

Choose the root with sign opposite to P. A neutral signal
cannot reverse. To see why the endpoint check works, regard
x as a function of t on that branch. At fixed g the
displacement is (U′−U)/g and its derivative is P′/U′,
including the limit at zero pressure. Increasing g increases
the displacement for fixed t. Substituting g = q G − q² x/2
therefore divides this derivative by a positive factor.
Displacement is monotone up to the first turn. If that path
reaches the end of the contact first, set x to the remaining
share, infer U′ from work and choose the sign of P′ in the
direction of motion. The duration is x(U+U′)/(P+P′).

The implementation checks the positive gain directly on
reverse replay and verifies the endpoint time and absence
of a missed turn. It stops with an error on excess events
within one comparison. No general claim about arbitrary
initializations, a simultaneous halt and arrival at a vertex,
or convergence of repeated reversals is needed for the
reported finite histories.

## 2a · Observer measurements and effective quantum fields

### How is a pulse made?

Let z be the [free relative turn](../unison_return_field/wave.py)
of the chosen hand. A quarter turn and a balanced comparison
give bright and dark power fractions

    B = |1 + i z|²/4,     D = |1 − i z|²/4.

They sum to one. The preparation supplies a unit input.
The following taps determine the beams. Unused power stays
outside the traveling signal.

| Setting | a | b |
| --- | ---: | ---: |
| Balanced | B D | D B |
| First moving preparation | B² | D² |
| Second moving preparation | B/2 | 2 B D² |

For the last row, keep half the bright output and the two
unlike outcomes of two further splits of the dark output.
Reversing a moving preparation exchanges the columns.
All rows give M = 2 B D. The choice of taps preserves
the product deliberately. The existence of this family
is therefore part of the construction. The empirical
test is whether a measurement through the electric field
recovers that weight and predicts the readings of other
instruments as the signal moves.

The Spindle turn gives B = 3/4, D = 1/4. The Loom turn
gives equal halves. Rescaling the input would rescale
the invariant. No uniqueness of this scale follows.

## 2b · Emergent consensus universe

### Which clock advances?

A separate phasor starts at one. Rotate it by the negative
of twice the incident intensity times the opposite flow,
summed over the two arms. The positive angle is

    A = 2(a h + b f) = U t − P x = U′ t − P′ x.

This choice of phase per encounter supplies the action
unit. The last equality follows from the work and impulse
measurements. For L² = t² − x² the two endpoint averages
satisfy

    ((U+U′)/2)² − ((P+P′)/2)² = M² + g² L²/4.
    A² = (M² + g² L²/4) L².

The first line subtracts a quarter of the squared difference
of the endpoint vectors from their common invariant. The
second uses x/t as the ratio of their mean imbalance to
mean energy. At a junction without a turn both parts
use the same U and P at the vertex. Add their angles.

In the neutral preparation the phase therefore advances
by M per standing span and by M times the square root
of 1−v² for a full span at fixed share speed v. This is
a measured comparison in the guide's units. With pressure,
using the same formula for a whole accelerating segment
would miss the second term. No clock comparison here
fixes a spacetime metric, a conversion to seconds or a
value of Planck's constant.
