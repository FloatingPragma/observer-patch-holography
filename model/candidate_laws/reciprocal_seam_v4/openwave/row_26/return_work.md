# What remains when the charges come back?

**Two outside observers can measure the energy of a pulse even when
they do not know the starting field.** On the eleven homes, 91 ways
of exchanging and returning the charges give 26 energies. In 51 cases
adding the energies of the individual exchanges gives the wrong answer.
The pulse is the difference between two experiments. Its energy and
the total work supplied by the controller can differ.

[Record and matrices](return_work.json) · [Decoder](return_work.py) ·
[Independent forward checks](test_return_work.py) · [BC identities in Lean](ReturnWork.lean) ·
[Local calibration](face_price.md)

## 2a · Which records are available?

The [matched extracts](settled_bc.md) give the charges on GABCDEHJKLF
in thirds as (0,0,−3,0,−3,1,1,1,1,1,0). See the [receipt](return_work.json)
for both manifest SHA-256 digests of Level 202, release
`20261203-electric-seams-v1`, seed 2026120202, shot zero.
The cuts r3000 and r13952 sample the same draw. Only DL has an archived
booking and inverse among these contacts. It has no intervening field
write. The archive supplies neither an absolute incident field nor the
following experiment.

Use simulated follow-ups on matched copies. Hold the sharp stocks
except for the specified [whole exchanges](../../SPEC.md#the-local-comparison).
The two arms share an arbitrary initial electric and magnetic preparation.
Each field team counts its own continuing field writes from launch.
A supplied controller coordinates the bookings. These counts have no
established conversion to elapsed time on a moving material clock.

1. Make a common free field write from E₀ to E₁. Book a set of disjoint
   contacts in one arm. Each oriented link records the electric jump
   jₑ = q(right)−q(left). The blank omits the bookings.
2. Make one more free write. Immediately reverse the same exchanges,
   recording −j. Call the returned electric reading Eᵣ and the blank Eᵦ.
   The two arms again agree on the stocks. Without the intervening free
   write the opposite jumps cancel exactly.
3. Continue the field alone. On fresh matched trials the [outside
   teams](../row_27/rail_match.md) P (1597177765→1597177786) and Q
   (1597177412→1597177456) subtract blank from booked at writes 2, 3 and
   4. They read no charge placements or absolute face values.

## Two energy comparisons

Use the [derived action and invariant](rail_work.md). Write C for the
oriented face-by-link incidence, A for the diagonal face areas,
K = A⁻¹ᐟ² C/3 and χ = 1/108 in the declared field units. The signed
work W is the increase of the field invariant H on the booked copy.
The two bookings give

    W/χ = j·(E₀ + E₁ + j) − j·(E₁ + j + Eᵣ + j − j)
        = −j·(Eᵣ − E₀).

Thus even the uncorrected work only needs local differences. The
preparatory free step is essential to this formula. To remove the
contribution of the incident field, use the blank as well.

    ℰ = W + χ j·(Eᵦ − E₀) = χ j·(Eᵦ − Eᵣ)
      = χ ‖K j‖² = Σ_f (C j)²_f /(972 A_f).

Indeed the magnetic difference in normalized coordinates is v = −Kj.
The electric difference after return is Kᵀv. The pair (Kᵀv,v) is
one free step from (0,v). Its conserved energy is ℰ for all later
common free steps. In general H of a difference differs from the
difference of H. [Lean](ReturnWork.lean) checks the work cancellation,
linear response and price identities on one booked direction under
the stated registration and free conservation hypotheses.

**Example.** On BC alone, B (1597177784) and C (1597177736) give δ = +3.
The incident faces 6 and 7 have weights 1/18 and 1/9. The returned BC
contrast is −δ/6 = −1/2. The outside contrast Q₂ is −δ/18 = −1/6.
Hence ℰ = δ²/648 = Q₂²/2 = **1/72**. This last conversion applies when
BC is the only source. [The contact comparison](../row_23/pulse_gap.md)
gives the same pulse energy with different free matter gaps. On its
base launch the predicted controller work is 101/5832. A separate
[meter comparison](../row_23/pulse_gap.md#which-extra-comparison-would-fix-the-unit)
would test whether the two actions use the same energy unit.

## What the two receivers can infer

In the order GA AB BC CD DE EH AJ BK DL EF let j be the ten jumps.
The signed answers z = (P₂,P₃,P₄,Q₂,Q₃,Q₄) equal Tj/1458. The reversed
exchange subtracts the response shifted by one write, giving the
individual [reverse pilots](../row_27/rail_match.md). Independent
rational propagation on the [local chart](rail_flux.md) verifies all
60 entries of T. Each of the six face sums f = Cj, in order 3,5,6,7,8,9,
is a linear combination of (P₂,P₃,Q₂,Q₃,Q₄). The rows are

    −9     0       0       0     0
    99   −81    −171     162     0
     0     0     −18       0     0
     0     0     180    −162     0
     9     0   −1380    1350  −486
   −99    81    1389   −1350   486

Multiplication by the selected rows of T gives 1458 C. Reserve P₄
for the independent consistency check

    −1275 P₂ + 1242 P₃ − 486 P₄ + 938 Q₂ − 900 Q₃ + 324 Q₄ = 0.

**Five suffice, even with one answer missing.** Every coefficient in
the check is nonzero. The five selected rows on GA, AB, BC, DE, EH have
determinant 6377292 before division by 1458. The face sums fill the
five-dimensional space of zero total. With fewer than five scalar
linear answers on the unrestricted real span, a nonzero face pattern
can give the answers of the zero input. Its energy is positive.
This lower bound holds even along the all-zero branch of an adaptive
linear test. The real span is larger than the allowed sharp bookings.

**Resolution.** For integer jumps use the displayed decoder in the
order faces 3, 6, 7, 5, 8. After each rounding, substitute the exact
inferred contrast before reading the next one. The respective gains
of the new errors are 9, 18, 162, 81, 486. The last face follows by
zero sum. Absolute error strictly below 1/972 per contrast (1/1944 per
raw reading) suffices. This bound is sharp on unrestricted integer
currents. One unit on EH gives (0,0,2,0,0,3)/1458, indistinguishable
from zero at the midpoint tolerance. The actual EH jump here is zero.

## Smaller test on the recorded charges

Enumerate all 91 disjoint settings, including the empty one. There
are 45 face patterns. The pair (P₃,Q₂) resolves all 26 energies.
Different energies differ by at least 54/1458 in one of these two
readings. Use errors strictly below half this gap per contrast.
P₄ alone also works at a smaller gap, 1/1458. The three Q readings
together leave three conflicting classes.

| Exchanges | 1944 ℰ | Sum of individual values | 1458 P₃ | 1458 Q₂ |
|---|---:|---:|---:|---:|
| None | 0 | 0 | 0 | 0 |
| BK | 64 | 64 | 720 | 0 |
| DL | 64 | 64 | 72 | 0 |
| BK and DL | 64 | 128 | 792 | 0 |
| BC and DL | 139 | 91 | 99 | −243 |

BK and DL give opposite changes on face 7. Together they vanish at
Q through write four while P sees a pulse. BC and DL reinforce there.
The cross term is a test of the signed field assignment. Different
currents can share the same face sums, so passing the reserved check
does not identify every microscopic exchange.

## Can a material detector check the sign?

[Two integer contacts](paired_work.md) give the same pulse energy with
opposite signs of work. The two holders at each contact can recover
the ratio using their own clock, an exchange-sign measurement and
a matched blank. A [separate check](../row_23/integer_probe.md)
predicts a local hop from two outside field readings.

## 2b · What would make this a gravitational source?

A second, independently calibrated observer comparison must tie
the same excitation to stress and geometry. The [six local coefficients](face_price.md)
stay fixed as the pulse changes. The [arrival orders](../row_27/rail_order.md)
also constrain how to place the endpoints. Neither a booked pulse
nor its unit fixes a rest mass, an acceleration or a light deflection.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.return_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_work"
~~~

From `Lean/` run
`lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ReturnWork.lean`.
