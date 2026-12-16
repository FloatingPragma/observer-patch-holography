# How must the two charge modes turn when the chart turns?

**On the selected 299 reports, preserving the named spatial
questions and one free count forces the spinor action of
the two turns, up to a phase for each operation.** The two
orders of perpendicular half turns have opposite sign for
one added charge or one hole. They have the same sign on
the filled reference. Two observers measure a returning
charge price near .02778 in the same construction.

The claim concerns a finite group and a restricted class
of operations. It assumes the directional two-tag transport.
The complete survey fails the symmetry condition. The
boundary of this smaller instrument is essential.

[Plan](PLAN.md) · [Port selection](chart.py) · [Charge comparison](turn.py) ·
[Replay](experiment.py) · [Tests](test_rotated_chart.py) · [Scalar checks](RotatedChart.lean)

## 2b · Where can both observers turn their apparatus?

Use [the two reconstructions](../README.md) at Level 202,
radius 3000, run `20261203-electric-seams-v1`, seed 2026120202,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer 0 at 1597151118 uses the optical chart. Home
1597151106 uses signed arrivals. Each builds the 11778
reports and 56458 moves. All pulse and charge counts
are synthetic follow-ups. The replay binds both original
input digests.

At each of the 933 [complete stars](../../assignment/SPIN.md)
use the X quarter turn taking (x,y,z) to (x,−z,y) and
the Y half turn taking it to (−x,y,−z). They generate
eight proper rotations preserving the sixteen weighted
attempt directions. If both were symmetries of the
whole survey, its centroid would be fixed. The two
axes have only their chosen centre in common. The
nearest complete star to the centroid is over 1.76
chart units away. Thus no tested centre works globally.

For a separate instrument keep a step only if every
rotated image has the corresponding step at the same
weight. Start at the centre, follow these common steps
and retain its connected component. Every invariant
connected selection through that centre lies inside
it, by following its paths. Conversely rotating an
accepted path permutes the same eight tests. Send
every omitted attempt to the other copy as in the
[reflecting transport](../MOTION.md). These are new
boundary bookings. Nothing in the original records
says the omitted steps were absent.

471 centres give just 17 reports. The unique largest
selection centres on report 5854. It has 299 reports,
776 real edges, one complete star and 3232 reflected
attempts per copy. Both homes agree on every retained
address, rotation and transition. A second check first
intersects the eight sets of transformed coordinates,
then their actual edges, before finding the component.

## 1 · What is forced by the complete comparisons?

Use the [fixed fork](../fixed_fork/TREE.md) whose
[decoded generator](../fixed_fork/PACKET.md) is h.
A seat question identifies a report, copy and rail,
summing over the two tags. Specify a linear unitary
W on single-charge columns that takes each question to
its rotated question with copy and rail unchanged. To
test the motion compare W before and after the same
free count on two coherent paths. Require a dark
difference port on a spanning set of inputs. This
means W commutes with exp(−ih). Since ‖h‖ < 1.2, the
spectrum lies in a single logarithm branch and W
commutes with h. The numerical replay verifies the
full matrix equality for the constructed ideal turns.
The central witness below tests a much smaller subset.

Write W as spatial permutation followed by a two by
two unitary on each moved question. The nonzero
on-site A to B block of Q is (Σ w/2) I. It equates
the two local matrices on the two rails. Call them Uᵢ.
For a real edge of direction d the two oriented blocks
give, with R the spatial turn,

    Uᵢ P_d = P_Rd Uⱼ,      Uᵢ P_−d = P_−Rd Uⱼ.

The second equation follows by taking the adjoint
of the relation on the reverse edge. Since P_d +
P_−d = I, adding them forces Uᵢ = Uⱼ even for rank-one
effects. Connectivity gives a constant matrix on each
copy. The real directions at the centre span three
dimensions. Thus U σ·d U† = σ·Rd for every d.

For the X quarter turn (I−iσₓ)/√2 works, and for
the Y half turn −iσᵧ works by multiplication.
Any two solutions differ by a matrix commuting with
all three Pauli matrices. Commuting with Z makes it
diagonal and commuting with X makes it scalar. The
other copy uses opposite directions and has the
same solutions. At a reflection the transfer block
is a nonzero sum of positive weighted effects. Its
covariance equates the remaining two phases. This
proves uniqueness up to a common phase per turn
within the stated class.

Two X quarters and one Y half therefore anticommute,
independently of the phase conventions. This is a
projective action of these spatial rotations. With
the scalar directional control each P_d becomes I/2.
A position permutation with untouched tags then works
and the two half turns commute. The transport of the
two tags is a substantive input.

## 2a · Can the charged apparatus implement the turns?

Use [the odd position pulse](../electric_turn/SPATIAL.md)
with pitch 1/4 and one free count. Its source is the
constant B pair and its destination is the A pair
constant within a copy with opposite signs on the
two copies. A spatial permutation fixes both patterns.
Conjugating a pulse by an ideal rotation therefore
rotates its direction. A half turn around its own
axis preserves the axial pulse. Either perpendicular
half turn negates it, since opposite ramps enter
with opposite signs. The only two by two matrix
with these transformation rules is a multiple of
that Pauli matrix. This uses the symmetry of the
generator to predict the pulses. The controller
applies position phases equally to both tags.

The X, Y and Z strengths are .00405019, .01649472
and .01649472. The X quarter symmetry equates the
complex coefficients for Y and Z. Take the half
sum of the Y and Z pulse amplitudes. Both that
sum and the half difference have strength .01166353.
Let V denote each normalized pulse. The compositions
Vᵧ†V_z and V_z†Vₓ give the X and Y half turns up to
phase. The normalized sum followed in reverse after
Vᵧ gives (I−iσₓ)/√2 up to phase. Reversing just Z
in the sum gives the opposite quarter turn. Its
individual strength is unchanged.

Use the [filled-mode interchange](../electric_turn/READOUT.md)
for each composition. Bring the required spatial mode
to the source with a spatial basis change identical
on both tags. Exchange through an empty spare doublet
and back. Undo the basis change. Apply this to all
4 × 299 tag pairs and perform the spatial permutation
on the same occupied basis. This realizes the declared
operation on every mode. A coherent mode sorter, spare
banks and identical relative path phases are supplied.

For a witness, compare one free count before and after
a turn, starting with an equal mixture of the two
central B tags on copy zero in an otherwise vacant
array. Each table entry is a difference-port fraction.
The two arms use identical exposures in opposite order.

| Turn and release | Observer 0 | Home 1597151106 |
| --- | ---: | ---: |
| Complete X or Y half turn | 0 | 0 |
| Spatial X half turn alone | .01312028 | .01312032 |
| Spatial Y half turn alone | .00978396 | .00978386 |
| Spatial half turns alone on scalar transport | 0 | 0 |
| Complete X quarter turn | 0 | 0 |
| Same quarter permutation with reversed Z response | .01312016 | .01312025 |

As in the [angular cross comparison](../../../../../../openwave/consensus/angular_locality.md),
individual strengths leave a relative sign open. The
last setting distinguishes it on this charge instrument.

### Which charge carries the sign?

Use the filled negative band. With n reports a common
spatial and tag reorientation preserving h acts on the
negative band through its A columns by polar projection.
Indeed the negative-band projection of A has squared
singular values (1+m/E)/2 and is invertible onto that
band. Positive columns have the corresponding B
description. Since the two spatial half turns commute
as permutations, their order comparison reduces to
the tag matrix C = (XY)† YX. On the filled band
the overlap is det(C)²ⁿ. For an added constant B
charge in tag zero multiply by C₀₀. For a hole in
the constant A column multiply by its conjugate,
by the complementary minor identity. The difference
probability is half of one minus the real part.

Both homes obtain full difference on the hole and
addition and zero on the filled reference. The code
computes C from the realized pulses. An independent
dense release with 17 reports takes determinants on
the occupied columns of h itself. For the energy test
apply the two turns in sequence on fresh added copies.
Their product is diagonal on the constant B tags.
Transfer that same additional charge back to its
empty store with the [signed seat test](../fixed_fork/DETECTOR.md).
The sign of the outgoing cost is reversed for reporting.

| Positive addition price per matched count | Interval |
| --- | ---: |
| Observer 0 | .0277743 to .0277812 |
| Home 1597151106 | .0277737 to .0277806 |

### Do two copies of that addition also pass the exchange test?

Use the X and Y half turns from these same pulses as
the filter operations on two independent filled banks.
For each turn U take (I ± iU)/2 on the resting input,
initially maximally mixed. Retain the actual accepted
phase. Decode the two tag pairs into four adjacent
seats and use the [four-visit mixer](../paid_path/PATH.md).
Rejection at either filter remains an outcome.

Neither home records two charges at a common output
for equal filters. Opposite filters give .1249989 to
.1250002 of all attempts across both axes and homes.
Change the interleaving to six visits while preserving
the single-charge matrix. Equal filters now give
.1249997 to .1250012 and opposite filters give zero.
This additional control tests a distinct mechanism.
The spatial argument fixes a projective action on
single charges. The occupied exchange still depends
on the funded path and decoder.

### Accuracy and limits

Count the pulses, the one-count comparison and the
eight-count transfer with their separate local stops.
Match the preparation and continuing clock records
between homes. Use 2³⁸ shots per setting with the home
address and stream 13. At .0001 risk per frequency,
ten calibration, eight motion, three order, five price
and 24 exchange readings per home give total risk
at most .01.
The single-frequency radius is below .000004245.

Use the [calibrated 513-pass exchange](../electric_turn/READOUT.md)
and retain its accepted phase. If r bounds the missed
amplitude before the cubic correction, the corrected
miss is at most r³. Normalizing the accepted coefficient
then changes it by at most r⁶. The occupied error per
interchange is at most 12√2 (r³+r⁶). Sum two per
tag pair and add a numerical allowance of 10⁻¹⁰.
This gives under 2.5 × 10⁻¹⁰ per turn. The counts
use these normalized transfers with the omitted ports
bounded on all inventories. Allow four such errors in
the order comparison and two before the return price
or the two-source mixer.
The numerical allowance is checked by small examples,
without an interval proof of machine arithmetic.

The result concerns the constructed unitary operations
and their simulated comparisons. A tag acted on by
these same operations remains indistinguishable from
a spatial spinor here. The argument does not identify
a laboratory rotation apparatus, give continuous
rotation symmetry, constrain hidden systems beyond
the declared columns or establish an electron.

## Can an oriented loop split the resting frequencies?

The [loop experiment](FIELD.md) resolves a local change at
the centre with the same added charge. A transfer phase alone
has zero first derivative on its resting frequencies. The
detector and the energy comparison ask different questions.

## Replay

From the repository root with the [test dependencies](../../../../../../../../requirements-tests.txt)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion.polarization.rotated_chart
python -B -W error -m "$m.experiment"
python -B -W error -m "$m.field"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
```
