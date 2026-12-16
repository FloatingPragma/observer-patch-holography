# Which spatial combinations predict a new charge reading?

[Protocol](PLAN.md) · [One count](pulse.py) · [Charge calibration](calibration.py) ·
[Turn](READOUT.md) · [Two homes](README.md)

## 2a · Use only position, rail and copy

Keep the [free matrix h](../MOTION.md), its two copies and both
occupied rails. Call the incoming constant B columns S and the
outgoing A columns T. T has opposite signs on the two copies.
Both are normalized. Use a scalar voltage pulse on the charged
seats with integrated phase t times the position projected
on the unit direction v. The two tag slots see the same phase.
Let X be that position operator. The opposite copy uses the
same positions. On any attempted step the projected change
has magnitude at most one. A reflection has zero change.

    U(t) = exp(−itX) exp(−ih) exp(itX)
    M(t,v) = T† [U(t)−U(−t)] S / 2

A path splitter, opposite voltages and a difference output
implement this transfer. A real combination with coefficient
one-norm at most one uses input and output path amplitudes
equal to the square roots of the absolute coefficients.
Place the signs on the output. Put unused norms on disjoint
idle paths. These operations address spatial modes equally
on both slots. They require coherent path reference phases.

### Why does a single strength suffice?

Let F swap the two copies. It exchanges each attempted move
with its inverse, so FQF = Q†. Exchanging the rails with
opposite signs while applying F conjugates h to −h. This
implements inverse counts in the declared energy convention.
A common extra term on the array would survive this operation.
The [phase reference control](../../../../../../openwave/rest_reference/reference_slip.md)
motivates the [shift test](test_electric_turn.py). All arms
must match exposures including waits. A common shift of the
array and store is invisible. A relative shift affects the
store reading. Uncontrolled path drift is outside the bands.

On the two tags write J for conjugation followed by the
real matrix with first row (0,1) and second row (−1,0).
It sends every directional effect to its opposite. Thus FJ
preserves h, sends t to −t in the voltage phases and reverses
the free unitary. Its copy part preserves S and negates T.
Since h² is block diagonal, the off-diagonal block of the
inverse free unitary is the negative of the forward block.
These two signs cancel. The odd difference therefore gives
J M J⁻¹ = −M. Every real mixture retains the form

    M = [ a+ib    c+id ]     M†M = s² I
        [ c−id   −a+ib ]     s² = a²+b²+c²+d².

The calculation uses the law to establish this transfer
property. No slot label enters the strength measurement.
Removing the directional part leaves a scalar operator
commuting with F. The odd-copy output then vanishes at
all gradients. The full-array calculation gives amplitudes
below 10⁻¹² in that control.

### Which amplitudes are calibrated?

Use identical electric arrays with all mobile seats vacant
except one added lower. Keep the same empty windings, exterior
and delivery rule. This is a separate calibration preparation.
On an empty terminal with fixed exterior each occupied word
still has the same increments and one-body transfer.
The [occupied echo](READOUT.md) discharges the spectator
condition when returning to the filled measurement.

Query the output T after the difference operation. For an
input of unit norm the probability of success is s².
Alternate a sign on the accepted output, the inverse,
a sign on the input and another forward count with a
common minus sign. In the plane of success and failure
the two reflections advance the angle by twice arcsin s.
With n odd counts the charge probability is sin²(n arcsin s).
Sum both slots. Count every other outlet as a failure.

First use 15 counts. Invert the Hoeffding interval on
the increasing branch. Use fresh copies and the largest
odd n at most 127 for which the upper angle times n is
below 1.3. Keep the second interval and check intersection.
The derivative bound below gives 15 arcsin s < π/2 for
all the initial queries. Additional mixtures have the same
bound by the coefficient budget.

## 2b · Reserve a new direction

The three axial currents give matrices Mᵢ. Read the three
strengths and the three strengths of (Mᵢ+Mⱼ)/2. Recover

    Gᵢⱼ = Re Tr(Mᵢ† Mⱼ)/2
         = 2 sᵢⱼ² − (sᵢ²+sⱼ²)/2    for i ≠ j.

Use the squared strengths on the diagonal. Propagate
the absolute errors in the squared readings through this
sum. The spectral norm of that entrywise error matrix
bounds the eigenvalue errors. On the combined pulse the
smallest eigenvalue exceeds .00004406 at both homes.
The calibration has three independent directions.

Reserve v = (1,2,−2)/3. A linear spatial response predicts
(Gv)ᵢ / √(Gᵢᵢ vᵀGv) for its cosine with axis i. Use fresh
counts of the actual v pulse and its three half sums with
the axes to check this. Divide the numerator and positive
denominator intervals outwards. For the uncorrected
pulse at t = 1/4 the X prediction misses by about .00083.
At 1/8 it misses by about .00020. Both discrepancies exceed
the count allowances. Finite pulses need a correction.

### How large can the finite-gradient correction be?

Use a real path mixture with signs chosen before recombination,

    L(v) = [8 M(t/2,v) − M(t,v)] / 9.

It equals t M′(0,v)/3 up to fifth order. The derivative
is linear in v. To bound the remainder put W = Σw and
cI = Σw ddᵀ on the full direction set. Differentiating a
conjugated step multiplies each nonzero displacement by
its signed projection times i. Copy changes give zero.
For a fixed direction, the remaining spatial partial
permutation has norm at most one. Sandwich their direct
sum between the columns of square roots of wP_d, sharing
the absolute projection weights equally between the two
sides. Opposite directions have complementary effects.
Thus the jth derivative of the conjugated h has norm
at most Σw |v·d|ʲ/2. This gives b₁ = √(Wc)/2, then
bⱼ = c/2 for j ≥ 2. Here W = 3π/8 and c = 3π/32.

In the differentiated propagator each partition of the
derivative labels contributes at most the product of b's
for its blocks. Ordered insertions have unitary factors
between them and the simplex volume cancels the number
of block orders at one count. Grouping by the block
containing the first derivative gives

    B₀ = 1
    Bⱼ = Σᵣ binom(j−1,r−1) bᵣ Bⱼ₋ᵣ,    1 ≤ r ≤ j.

Hence B₅ < .845. Taylor through degree four and odd
subtraction give an operator error per L below

    [8(t/2)⁵+t⁵] B₅ / (9 · 120) < 9.55 × 10⁻⁷.

The discrepancy of L(v) from ΣvᵢLᵢ is at most that
error times 1+‖v‖₁. Normalizing the vectors costs at
most twice this discrepancy divided by the lower bound
on √(vᵀGv). Add this allowance to the two count errors.

| Cosine with the reserved pulse | Optical prediction | Optical reading | Signed prediction | Signed reading |
| --- | ---: | ---: | ---: | ---: |
| X | .291914 | .291907 | .291910 | .291912 |
| Y | .693507 | .693515 | .693508 | .693506 |
| Z | −.692328 | −.692328 | −.692331 | −.692329 |

The largest combined allowance is .000738. A response
proportional to the Euclidean metric gives 1/3, 2/3 and
−2/3. Even the smallest mismatch exceeds .025. This is a
directional response of the finite apparatus. No shared
time or physical geometry outside these comparisons follows.
