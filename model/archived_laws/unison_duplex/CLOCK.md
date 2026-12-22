# What can observers recover when clocks overlap?

Unison Duplex is a candidate on separate Spindle and Loom
settlements. The final law remains open. This page proves a
finite implication from the [specified launch and comparisons](law.py).
Time indices order the exchanges of the named homes. The
[echo service](../unison_tally/INFERENCE.md) is supplied.

## 1 · Substrate

### One center and three returns

Each home has one outgoing and one returning complex number
per contact. All three outgoing numbers initially equal the
home's opening load less one. Return entries start silent.
Power is the sum of squared magnitudes divided by three.
Either nonzero sign therefore launches one unit of the same
electric charge. The sign sets a phase.

Use the [opposed triplets](../unison_opposed/THEORY.md)
comparison on a contact. Let z transport from i to j. Pair
one outgoing entry c at i with the returning entry v at j
facing i. The other direction uses the other two entries.
Write n = cos θ and b = sin θ for the hand coefficients.

    c' = n conjugate(z) v − i b c
    v' = n z c − i b v

The two by two matrix is unitary. Charge the change of |v|²/3
to the ledger at j and its negative at i. Add the contribution
from the opposite comparison. After the field responds, the
transport becomes Z. Multiply v' by Z conjugate(z). Each
return thus follows the new phase standard of its own contact.
That operation uses the change of the link over this one
transaction and leaves power unchanged.

### Which exchanges can replace a local cycle?

The central electric reading G at i is the gain after the
ternary and loop contributions, before posting the wave.
Use q for the power of the three outgoing entries. For
d = qᵢ−qⱼ a swap would change G to G−d, saving d(2G−d)/2
in half its square. Both ends calculate the same saving.

Make an offer only when |d| exceeds one half, the saving
is positive and at least one center is vacant. For vacancy
include the power of its three returns at the adjacent
homes. The comparisons use powers and gains rounded to
millionths. A home accepts its unique largest positive
eligible offer. A tie for best withholds consent. Exchange
only on mutual acceptance. The held control disables offers.

On a match swap the **whole outgoing triplets** through
the live link, in their original port order. Post −d at i
using the actual powers. The returns belonging to these
centers skip the pair rotation but still adopt their new
link standards. Returns belonging to other centers operate
normally even at those homes. Thus no entry enters two
transactions. The sum of charge changes at each home equals
its measured change in total power. The field receives
this current in addition to the ternary current.

### Why there is an isolated cycle even in a crowd

Suppose a center has three equal entries c and each associated
return at its own neighbour has the form z a. A step without
a move preserves this form, with

    c' = n a − i b c,        a' = n c − i b a.

This follows by substitution, including the phase update to Z.
The links need not be constant. An arbitrary wave arriving
from another center uses the other entries at that home.

Starting with one common unit and no return, let t count
local rotations. With α = π/2−θ the result is

    c = (−i)^t cos(t α),       a = (−i)^(t−1) sin(t α).

On Spindle, θ = π/6. The power at the center goes from one
to a quarter for two readings and back to one. Each return
then carries a quarter on those two readings. On Loom,
θ = 0. The power goes from one to zero and back to one.
Each return carries a third at the middle reading.

A center with returns out cannot exchange with an occupied
center. Its contrast with a vacant center is below the
cutoff. Thus a transfer always starts with the entire unit
at one center and silence in the destination's outgoing
triplet and its own returns. Multiplication by the live
transport phase preserves the common form on arrival.
Induction proves the cycle and the offer rule through
arbitrarily many overlaps on these openings. The half unit
cutoff is a design choice.

## 2a · Observer measurements and effective quantum fields

### Recover the paths first

Let rᵢ be the power on **one** of the three returns of center i.
Write Kᵢⱼ for the full exchange current into i from j and Jᵢⱼ
for the reported total wave current in that direction.
Define the oriented difference D r on that edge to be rᵢ−rⱼ.
A change over one transaction is denoted by Δ. Directly from
the two local comparisons,

    J = K − D Δr.

An exchanging edge has no returns of its own two centers before
or after, so |J| = 1. Every other edge has |J| ≤ 2/3.
Threshold at 5/6. Quantization cannot close this gap. The
initial occupied set and the signed matches determine every
subsequent occupied set. Following each launch through those
moves is unique in this class. This argument uses no internal
identity number. It does assume the declared launch and the
absence of other creation or loss processes.

### Read the period without giving the reader a hand angle

Start with r zero. Summing K−J gives D r at each reading.
On a connected survey the only missing part is a common
offset. One vacant center fixes it because its own returns
are silent. Other waves can still contribute power there.
Vacancy persists somewhere if there is at least one initial
vacancy. If all centers were occupied, equal simultaneous
cycles would be invisible in these currents. The reader
needs another comparison in that case.

The [reader](radial.py) integrates along a tree from home 0,
subtracts one vacant value and checks the other paths. With
e = 0.5001 × 10⁻⁶ each edge difference has error at most t e
after t reports. Multiply by the sum of the two tree depths
to bound the error at a home relative to the vacancy. Check
that every reading admits zero or has lower bound above 1/8.
The allowed nonzero readings are at least 1/4. The number of
successive positive readings followed by a return to zero
gives the period, including the final zero. Retain the last
unfinished waits separately. This calculation uses no phase,
gain, total intensity, period or value of b.

### Predict the withheld banks

The total power at home i is its center occupancy Bᵢ minus
three rᵢ plus the sum of its neighbours' r. The coherent
detector reports the mean of the three local sums of outgoing
and returning entries. For each launch multiply its initial
sign by the transports on all its moves. Multiply c and a
above by this factor for its present center, using the count
of rotations along that path. The coherent prediction at
home i is cᵢ plus the mean of the neighbours' a values
transported into i by their current link standards.

For complex error h = √2 e and k full transfers the error
in the product of transports is at most (1+h)^k−1 by
telescoping. Add the error for one more transmission for
each return, then combine the components by the triangle
inequality and include h for the observed sum. The numerical
allowance is 10⁻¹⁰ in each product. The signed opening
is an exact discrete reading.

## 2b · Emergent consensus universe

For a path between full concentrations with R cycles and k
moves the elapsed signal spans are P R + k with stationary
period P. The common phase at the last maximum relative to
the first, divided by the product of link transports, is
exp(−i θ P R). The same path under a clock advancing through
each transfer picks up an extra exp(−i θ k). These alternatives
tie for Spindle at multiples of twelve moves and always for
Loom. Overlapping signals can also cancel in the detector.

A resting cycle has duration P under the declared service.
Each move traverses one adjacent span in one signal interval.
With that null assignment the sum of intervals along the
resolved path is P R. This identifies a clock on a path of
rests and adjacent exchanges. Taking one straight interval
between the endpoints need not give this answer. Echo
calibration starts at the first return. The initial
transactions enter the reconstruction as ordered preparations,
with no assigned cosmic time. Neither clock comparison tests
a freely moving massive body at an intermediate speed.
