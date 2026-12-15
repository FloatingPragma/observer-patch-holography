# Which observer supplies the two-state turn?

**The lowest charged doublet on the eight receivers admits two
orders with opposite signs at fixed electric charge.** The
intervention exchanges a neutral label with the donor. Closing
that boundary to material transfer prevents the sign on this
stationary doublet. Including the donor in the ordinary release
instead gives 630 distinct frequencies at the same inventory.

[Experiment](donor_turn.py) · [Probabilities](donor_turn.json) ·
[Integer matrices and independent spectrum](test_donor_turn.py) ·
[Scalar and order identities](Reading.lean) · [Replay](README.md#replay)

## 2a · Record both orders on the same release

Use the [Level 202 replica and strict opening](displacement.md#2a--weigh-the-change-in-a-neutral-preparation)
with D = 1557804867, seed 2026120202, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep the four electric settings and the two pairings of four
uppers with four vacancies. Use a third input with sharp
uppers at 0, 2, 4 and 6. Book the whole exchange of D with
site 0 to deliver the lower. D keeps the displaced neutral.
Use fresh preparations on this wiring. The following sign
readings concern the simulation.

Count five sweeps of the two receiving matchings. Pulse the
lower with phase exp(.1 i X) for cell X and count three more
sweeps. Each holder counts two continuing records per sweep
including waits. Compare two operations at the stop.

* Z uses the [weak centre](return_sign.md) once on every arm
  site. Its sign is negative on each single and positive on a
  vacancy. D does nothing.
* Prepare eight equal coherent routes. On route j transpose D
  with site j by whole swaps out and back, omitting the last
  outward contact from the reverse list. Return every
  intervening label. Each swap carries its two electric
  writes. Recombine into the uniform port. Accept only this
  port with a neutral at D. The accepted map is K.

Compare K after Z with Z after K in a balanced two-path
interferometer. Retain the output port and final charge site.
On separate copies also require the neutral at D to change.
For this question toggle one blank bit on an upper at D before
and after the route. Read the bit only at the end. It records
a change without recording the direction. A sharp initial label
record in this trial would be a different instrument. Use
coherent equal routes, aligned path phases and parked free
evolution during bookings. These are supplied controls.

| Input | Require D change | Bright | Dark | Miss |
|---|---|---:|---:|---:|
| Either pairing | No | 9/64 | 1/64 | 54/64 |
| Either pairing | Yes | 0 | 1/64 | 63/64 |
| Sharp product | No | 9/64 | 4/64 | 51/64 |
| Sharp product | Yes | 0 | 4/64 | 60/64 |

These probabilities include all launches. At f = −1 the across
pairing puts the lower at site 7 with probability .19349. The
dark port and site 7 together occur with probability .00302.
For both pairings the entire charge distribution conditioned on
a dark answer agrees with the untested distribution. All
site-resolved probabilities in the [receipt](donor_turn.json)
allow 10⁻⁹ absolute numerical error. Adding eight rates costs
at most 8 × 10⁻⁹. No sampling precision is assumed.

As a changed law of the booked instrument, leave two neutral
labels in place on every elementary swap. Keep the release,
alphabet, paths, symmetry between ends and electric writes.
The charge route is unchanged. The other seven labels on any
accepted route keep their order, so K = 7I/8. The bright rate
is 49/64, the dark rate zero, and requiring D to change rejects
every launch. Both original and changed operations give the
same result on sharp electric tests of the bookings alone.

## 1 · What is being rotated?

On each word there are three arm neutrals equal to D and four
different from it. The route to the lower fails the neutral
test at D. Let F sum the four transpositions changing the donor.
Then

    8K = 3I + F,      FZ = −ZF,      F² = T − 5I.

For the second identity, every accepted change reverses the
parity of the number of arm singles. For the third, two changes
have four ways back to the original word. The twelve other
ways each transpose one unlike pair among the arm neutrals.
The [sum T of neutral transpositions](displacement.md#is-there-a-lower-stationary-line-with-that-sign)
has the same twelve terms and nine equal pairs. The
[integer check](test_donor_turn.py) verifies the identities on
all 560 words. It checks F against each arm contact, the
charge question at every site and both initial pairings.

The bright and dark amplitudes are 3Z/8 and FZ/8 up to the
dark port convention. Selecting only a donor change removes
the bright term. The signs in the table therefore distinguish
active transfer. **Even the product preparation gives a perfect
order reversal on a change.** The minus sign alone cannot
identify a spatial spin.

F and Z commute with the undriven arm sweep and with the
charge pulse. Thus the same relations apply on the
[weighed stationary lines](displacement.md) without filtering
the launches. At T = 6, F² = I. Restricted to either stationary
doublet including D at total inventory four, the two operators
are anticommuting unitary involutions. The physical change
operation has amplitude F/8 in the accepted port. An observer
can read either arm weight to distinguish the two directions.
The operation taking one direction into the other returns
exactly one upper across the boundary in one direction or
the other. The sum of both arm and donor charges is unchanged.
The mathematical doublet is a joint record.

The dark rate also tests the label sector. For 2r neutral
labels including D, r of each kind, on a connected arm with
one lower, use one route to every arm site. Two changes give
r returns, while the transposition sum has (r−1)² equal pairs.
On arm label spin j the transposition sum is
j(j+1)+(2r−1)(2r−5)/4. Hence the dark probability is

    (j+1/2)² / (2r)².

This counting extension assumes the same coherent routes and
stationary spectator during release. [Lean](Reading.lean)
checks the polynomial identity and port algebra. Here the
four possible numerators are 1, 4, 9 and 16. A total dark
rate p bounds the weight outside the doublet sector by
(64p−1)/3. A reading of 1/64 within 8 × 10⁻⁹ bounds that
weight by .000000171. The inference uses this instrument's
calibrated phases and acceptance. Spatial rotation angles
play no part in the formula.

### Closing the arm to material exchange

The two directions at one such arm frequency carry three and
four mobile uppers respectively. Including the lower gives
arm loads four and five. At either load the frequency has one
direction by the [stationary scan](displacement_scan.py).
A load-preserving turn acting on the arm and returning to that
frequency must be diagonal on these two directions. Two such
turns commute. The argument allows arbitrary intermediate
motion and requires any other apparatus to return to its
original record. A comparison changing the guide orientation
requires the corresponding return map on records.

There is a quantitative test. For a normalized one-weight
input v and two unitary turns A and B let a and b be their
separate probabilities to miss the same complete ray on
return. The balanced order port has dark probability
p = ‖ABv−BAv‖²/4. Both return amplitudes along v have a
common term ⟨v|A|v⟩⟨v|B|v⟩ of modulus √((1−a)(1−b)).
The remainder in either order has modulus at most √(ab)
by projecting off v and applying Cauchy–Schwarz. For a+b ≤ 1
the bright amplitude thus has norm at least

    √((1−a)(1−b)) − √(ab) ≥ 1−a−b.

Multiply by the sum of the two roots, which is at most one.
The [difference of squares](Reading.lean) gives the bound.
Consequently a+b ≥ 1−√(1−p) also when the sum exceeds one.
Perfect reversal costs at least one unit of total miss
probability on those two separate tests. This uses complete
returns, including apparatus, and unconditioned unitary orders.
It cannot be applied to a filtered dark fraction alone.

## 2a · Include D in the free release

Take separate copies at the same eight-sweep stop before testing
K or Z. Include the donor link. Index the links from 0 at D.
The archived priority rule gives three successive groups

    (7,5,0,3)    (6,1,4)    (2).

The sweep on this preparation takes **three** continuing counts.
After one sweep D reports the lower with probability .02484 to
.03310 across the twelve trials. The initial site 0 probability
times the [isolated transfer probability](../../../SPEC.md#the-local-comparison)
predicts each reading. D participates only in the first group
and the other contacts in it have disjoint endpoints.

With D active the 630 words of one lower, four uppers and four
vacancies form one inventory. For each field diagonalize this
sweep. Independently order the eight neutrals with the moving
lower omitted. A hop preserves that order. Resolve the common
neutral rotations by taking the kernel of removal of one upper
at each upper count k from zero through four. Its multiplicity
is the difference of consecutive binomial coefficients. Each
multiplet has one four-upper component. Combining the five
matrices of sizes 9, 63, 180, 252 and 126 gives the same
minimum spectral chord within 10⁻¹⁰.

| f | Minimum chord |
|---|---:|
| −1 | .0000731244 |
| −2 | .0000075188 |
| 0 | .0000008082 |
| −3 | .0000050433 |

With sweep and orthogonality residuals below 10⁻¹⁰ the 630
trial frequencies have disjoint spectral neighbourhoods.
Assuming this accuracy for the gate calculation, their true
separations exceed 8 × 10⁻⁷. Two orthogonal unit inputs cannot
both return to a common unit phase with vector residual below
2.8 × 10⁻⁷. The circle neighbourhood of radius 4 × 10⁻⁷
around that phase contains at most one spectral direction.
Each input would need squared projection greater than
1−(.28/.4)² onto it, contradicting orthogonality.

This excludes an exactly stationary doublet under the specified
nine-holder release at this inventory. A [coarser clock comparison](charge_order.md)
tests whether the near pairs share one charge profile.
The result permits other guides and a different physical rotation
of a composite signal. The experiment does not establish a
spatial spin or an electron mass.
