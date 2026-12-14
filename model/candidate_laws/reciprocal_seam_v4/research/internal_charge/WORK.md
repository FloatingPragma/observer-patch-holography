# How much work follows one charge?

## The two positions inside a cut

On each copy a balanced binary tree of depth six feeds 64 inlets.
Each inlet has a tip one edge farther out. A lies one edge above the
root, B one farther and the keeper one beyond B. Every edge starts
at zero in the ordinary preparation. At A open the double against a
vacancy towards B. The [four records](tree.py) each have probability
1/4. Keep each collar, swap the singles if needed and move the upper
to the keeper. Every record gives the lower at A and the same electric
readings. A separate control interchanges the role of the singles.
The colour control starts with one colour at A.

Book each path by moving the single through vacancies. For charge
q in thirds, an edge crossed away from A acquires q outward toward A.
Either endpoint can check the other's opposite reading. The exterior
at each vertex is fixed by the material charge minus the divergence.
On a tree, stripping leaves fixes the flow everywhere. A return to
the same position gives the same flow, even after a sequence of
crossings. Thus for one mobile single per copy the charge placement
can label an entire electric record. In a coherent booking, internal
movements leave no separate path log. A copied path log would require
a different interference calculation.

The outward record of a patch changes by q at either occupied
position. For a lower, q = −3. The extra cost per ordinary edge is
q²/108. A tip and its inlet have prices 8/12 and 7/12. Their
half difference d is 1/24. Adding lead edges shifts both equally
and changing the spacing of the stores changes B's price. Either
change leaves d fixed. The colour costs 1/216 in the same comparison.
The upper gives zero despite the fixed field of its parked partner.

More generally, supply s internal edges and an integer background f
on the final edge oriented from tip toward inlet. The remaining
internal edges start at zero. Both endpoints of the bias lie within
the patch. It changes the initial boundary data at those endpoints.
No preparation of that bias by the zero-field source is presumed.

    216 d = (f+q)² − f² + (s−1)q² = q(2f+sq).

For s = 1 and q = −3 the magnitude is at least 3/216 for every
integer bias. The minimum occurs at f = 1 and 2, with opposite signs.
For s = 2 and f = 3 the difference vanishes. The signed clock
[distinguishes](test_readings.py) the first two biases. The occupied
preparation below requires positive d. The inversion control uses
separate matched detector inputs.

## Price the occupied guide

Prepare 130 copies. Use the [alternating preparation](../charged_ring/SPIN.md)
on the selected inputs. At join k the controller mixes the k inputs
by a Fourier matrix and reads total output address modulo k relative
to the sum of input addresses. The first k−1 tracks occupy distinct
addresses. Their missing address h gives the Fourier minor with
row h and the last column removed. For reported difference r the last
track lies at h+r modulo k. Shift it back by r. Its amplitude relative
to the last-column entry at h is a phase independent of h. The unitary
cofactor identity therefore gives the alternating signs and probability
1/k for each r. This applies inductively to 130. The
[last join](../charged_ring/fusion.py) also checks the minors
numerically. Copying h destroys the coherent order. The sign follows
from the preparation, with no exclusion of differently prepared sectors.

During free evolution each copy has the same generator. The inner
product of alternating products of orthonormal columns U and V is
det(U†V), by expansion in permutations. The mean total work is the
sum of the one-column means. For the width, the part of H acting
within the occupied columns contributes the trace times the same
product. Replacing just one occupied column by an orthogonal output
gives mutually orthogonal terms for distinct vacancies. The standard
deviation is therefore the Frobenius norm of (I−VV†)HV.

Use the [moving detector](READINGS.md) to set the two negative
columns at each pitch. At rest these are the inlet pair. Park one
lower per store. The addition takes one lower from A to the stationary
tip. The withdrawal moves one stationary inlet lower to B. The two
stored inputs in the reference have opposite spin so the receiving
slot at B is empty. Exchanging A and B gives a second experiment.
The guide contains 128, 129 or 127 lowers. In each branch exactly
that many tracks cross the outside cut. Relative to the reference
the guide charge is −1 or +1, balanced by the stores.

The [work reader](occupied.py) adds the cable squares divided by
108, twice the gain times each odd contact probability and the
[route price](../charged_ring/SPIN.md) from the twelve return signs.
The selected route price is common to all 130 occupied inputs,
including those at the stores. The full guide has 1280 dimensions.
The [spectrum check](test_guide.py) places the two stationary pairs
at the edges of the filled and empty levels. The neighbouring levels
outside those pairs are more than one phase unit away. The exact
spectral preparation has zero width. The computed width is below
10⁻¹⁰ in each bank.

Write C for the mean of the two sharp-position bills at one patch,
including the six contacts, and a,b for the store bills. Common
route prices cancel. The ordinary transfer calibration averages the
two sharp input prices. This average need not be a sharp energy.

| Transfer | Stationary work | Ordinary mean | Difference |
|---|---|---|---|
| A to guide | C+d−a | C−a | d |
| Guide to B | b−(C−d) | b−C | d |

A different ordinary reference changes a subtracted work price.
The signed recoil measurement uses neither store nor their reference.

## Transfer with a finite supply

The [battery](balance.py) uses three independent neutral contacts.
Their odd and even signs differ by 2g each at g = π/4. Moving a
separate lower through r uncharged edges stores r/12 electric phase
units. A high record has all three odd signs and the displaced lower.
The low record has even signs and zero displacement. A joint contact
couples the high record and occupied store slot to the low record
and the same spin at one tip. For withdrawal use the inlet and start
with the low record. This coherent coupling is supplied.

The two allowed records tie the high flag exactly to occupation of
the selected store slot. Identify them with occupied and empty in
that slot, respectively. Within this subspace the release is quadratic
on the 256 guide inputs plus that slot. Its diagonal price there is
the bare store price plus 6g+r/12. The hopping matrix element to the
chosen address is g/32. The stationary input has amplitude 1/8 at
that address. A resonant two-mode exchange would take π/(2g/256)
= 512 matched intervals. The calculation propagates the entire
occupied bank for that exposure including off-resonant motion.
The other parked lower is unchanged.

Scan the eleven integer ranges 0 through 10. Maximum complete return
to the target occupation occurs at 8 and 7 for addition from A and B,
and at 7 and 6 for withdrawal into A and B. These are also the raw
price differences after removing the neutral contribution. The
squared determinant gives .99986332 in either direction at the peak.
Both neighbouring settings give less than .002. Counting only the
change in store occupation would give .99993510 at the peak.

The initial interaction expectation is zero. Switching off costs
the negative of its final expectation. The five changes in guide
field, contacts, bare store, neutral signs and electric supply sum
to that switch work within 2×10⁻¹⁰. The absolute switch contribution
at the peak is about .000260. This balance covers the interval
from the prepared input through disconnection. Preparing the controller,
the alternating order and the instruments has no work model here.
