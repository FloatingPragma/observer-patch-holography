# Which field costs can the charge observations distinguish?

**Both source experiments have identical complete-write
interference under two different work accounts.** One
follows the stationary principal oscillator. The other
uses [the two ordered v4 strokes](../../../../../../../../openwave/row_26/q_strokes.md)
and prices the endpoints with the centred energy. For
both the pulse and the held charge a mixed work reading
could distinguish them.

[Replay](strokes.py) · [Number basis and transfer checks](test_strokes.py) ·
[Pulse](README.md) · [Persistent electric change](HELD.md)

## 2a · Why the reader still works

Use the same [homes, calibration and reference](README.md#2a--who-measures-the-change)
and the same two gates. On a field mode with singular value
k = √x, call the normalized integrated magnetic coordinate
y. The two shears are

    v = y − k E,      E′ = E + k v,      y′ = v.

In the regular representation [E,y] = 54 i k. With χ = 1/108
the successive unitaries exp(−i χ E²) and exp(−i χ y²)
implement the two shears. Splitting the appointment in an
arbitrary positive proportion and compensating each
generator by its inverse duration leaves the product fixed.
The centred endpoint form is χ G with
G(E,y) = E²+y²−k E y using symmetric ordering.
The first switch changes χ G to the electric generator,
the second to the magnetic generator and the last back
to χ G. At unchanged coordinates the work entries are the
successive differences. Their sum vanishes over a complete
free step because G is invariant. The source gates still
cost work.

The stationary oscillator and the two strokes implement
the same linear transformation of every moving coordinate.
On each finite oscillator space in the irreducible
representation the relative unitary therefore commutes
with every Weyl translation and is a scalar. Use the same
moving representation on both charge branches. The scalar
cancels between these histories. For the static electric
label the electric stroke contributes exp(−i χ ‖E_static‖²)
and the other contributes one. This reproduces the chosen
static phase, including its change on delivery. A different
central phase would need an extra comparison.

The replay advances the raw electric and magnetic
coordinates on the actual signed incidence. For one mode
let a,b denote the initial and final two-component
displacements. Its vacuum overlap has real exponent
−χ G(b−a)/(2 sin ω) and phase χ det(a,b)/k.
For example choose canonical coordinates proportional
to E and (y−k E/2)/√(1−k²/4), with their common scale
fixed by the bracket. The squared coherent amplitude
is then χ G/sin ω and the imaginary inner product is
the stated determinant. The [tests](test_strokes.py)
compare with direct evolution of number states under
the two quadratic generators. They check the raw
shears against the independent modal phases and
visibilities through 17 writes. These comparisons
assume the common moving vacuum. They do not prove
that a hidden realization has that vacuum.

In the [gate ledger](THEORY.md#what-does-the-switch-pay)
replace the oscillator work weight ω by sin ω, keeping
exp(−itω) in the overlap and the static cost U unchanged.
The first balanced gate pays half the corresponding full
displacement cost, and the second pays the remaining
difference. The code reports these terms for the held
field alone at four writes with zero relative material
phase. An independent two-mode calculation compares the
energy at both outputs for each analyser phase.

## Which additional observation could decide?

Measure the field work for a complete displacement on
the delivered branch against parking. Subtract the
two single results from the joint result. Use identical
gain, background, clock and state preparation for each.
If the first balanced gate is used, double its excess
work. The free charged terms are additive on this menu
and cancel in the mixed comparison. Extra mixed switching
or binding work would need an independent account.

The [single-pulse method](../../../../../../../../openwave/row_26/q_load.md)
and the [clock test](../../../../../../../../openwave/row_26/q_clock_cost.md)
distinguish the two prices. Here the remote pulse on
withdrawal has the opposite sign. Its mixed cost thus
negates the registered four-sign cross term. In both
experiments the centred mixed cost is zero because
the two electric links differ and their magnetic
translations share no incident face.

For the other prediction use the [six moments](THEORY.md#why-an-unseen-exterior-cannot-absorb-the-entire-line)
of the signed launch. The pulse uses α x f(x) and the
held link uses f(x)/12, with f(0) = 1 and f(x) = ω/sin ω.
Both bounds include the geometric tail. This gives
the following predictions in the field action unit
for the exact launch means.

| Gate | Centred | Principal | Extra allowance for electric mean error |
| --- | ---: | ---: | ---: |
| Pulse | 0 | .0041773–.0042183 | .0000161 |
| Persistent step | 0 | .0000947–.0000959 | .00000033 |

For the last column assume absolute error 10⁻⁶ in each
of the signed pulse differences used to calibrate the
moments. The 572 distinct rim and interior links give
a vector error at most 24 times this. The inversion
for Dʲj multiplies that bound by 0, 1/9, 3/9 or 10/9
for degrees zero through three. Use ‖Dʲj‖ ≤ 1.5 (4/3)ʲ.
For each inner product add the two linear errors and
their product. Propagate through the positive series
and its tail, then add all three cost radii. Phase gains,
contact price and work gain are held at their declared
calibrations for this comparison.

No independent controller work reading is present.
The principal budgets in the two experiments would
require payment of the excess wherever the contact
supplies only the centred price. The charge phase alone
cannot assign that payment. The switched realization
accounts for the endpoint readings without such an
extra mixed payment, subject to its controller premises.
No inference about the time between records follows.
Use `radiation.strokes` in the [parent replay](../README.md).
