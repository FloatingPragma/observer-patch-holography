# Can static measurements predict a mobile price?

**Moving the opposite source gives different increments at
both contacts.** The original charged contact and a balanced
reference predict the four new increments from the local
held prices. A second release with a static controller tests
the return to the balanced value.

[Design](PLAN.md) · [Calculation](contact.py) ·
[Charge and work readings](README.md) · [Tests](test_mobile.py)

## What is held out?

At 1207–1204 move the lower and initially park the dual at
1197. At 1197–1189 move the dual and initially park the lower
at 1207. These are the [original contacts](../joint_price/README.md).
Permit just the specified link for each calibration and test.
Use the same switch to price each held end, the original
activation from the held root and a second activation after
raising each static price to a common level within the receipt
error. The held routes have at most four links, so the launch
weight bound in [the protocol](READOUT.md) becomes p⁴ or
better. With 65536 attempts for each such setting the chance
of missing any of the four is below 10⁻³⁰. The mobile register
success bounds exceed .95. The code checks the minimum and
second price with the [residual calculation](../joint_price/SPECTRUM.md).

For the new locations 12 and 18, reveal the [held purchases](READOUT.md)
at both ends. Freeze the predicted intervals before passing
the new bias to the oscillator solver. No new mobile measurement
enters that prediction. The calibration measures each contact
separately. It cannot predict one contact from the other.

## A finite bound on the response

Take the root as price zero. Let the tip exceed it by 2h,
of either sign. Denote the balanced generator by H and its
ground line by ψ at price E. The biased generator is
H+hI+hZ, where Z has eigenvalues −1 at the root and +1 at
the tip. On the active link a transported label or port memory
can be removed by a change of basis at the tip. Use one copy
of the scalar problem. The [gap estimate](../joint_price/SPECTRUM.md)
gives a unique ground ray and a second price at least E+D,
where D = .04. Swapping the two ends and reversing all
oscillator coordinates preserves H and reverses Z. Hence
⟨ψ,Zψ⟩ = 0. Put z = Zψ, Q = I−|ψ⟩⟨ψ| and A = Q(H−E)Q on
the complement. Define S = ⟨z,A⁻¹z⟩.

Write the new price as E+h−x. The original ground vector
gives x ≥ 0. Since |h| < D the complement lies strictly
above this trial value. Eliminating it gives

    x = h² ⟨z,(A+xI+hQZQ)⁻¹z⟩.

Both signs of h give the same x by the swap symmetry.
Put B = A+xI and R = B⁻¹ᐟ² hQZQ B⁻¹ᐟ². The average of
the two inverse factors (I±R)⁻¹ is (I−R²)⁻¹, as in the
[scalar identity](Mobile.lean). It lies between I and
I/(1−h²/D²). Also A ≤ B ≤ (1+x/D)A. To bound x in the
last factor, use Z² = I. In the split along ψ, z and their common
orthogonal complement, Z exchanges ψ and z and preserves
the remaining space. H−E ≥ DQ. Thus the centered energy
is at least the smaller of D−|h| and the lower eigenvalue
of the matrix with diagonal 0,D and off-diagonal h.
This gives x ≤ h²/D. Combining these inequalities yields

    h² S/(1+h²/D²) ≤ x ≤ h² S/(1−h²/D²).

Invert this bound on the original contact to enclose S.
The results lie in .63863–.64794 at 1207 and .63578–.65048
at 1197. For the new sources propagate both ends of each
held interval through the same inequality. For the balanced
test include the recorded controller difference. Its small
residual bias can have either sign.

## What verifies the forecast?

The two forward calculations use the midpoint of the
integer static witnesses. Let ρ be the radius of the
resulting tip bias interval. The true two-site operator
differs in norm by at most ρ, below 3 × 10⁻¹² here.
Expand the predicted line interval by ρ at each end and
lower the second-price floor by ρ. The distance between
the two ground projections is at most 2ρ divided by
the remaining gap. Indeed the old ground vector has
residual at the new price at most 2ρ, and each excited
component costs at least that gap above the new price.
Debit and clock launch weights allow this loss.

Use the [two fresh registers](../joint_price/SUPPLY.md)
for each of the eight independent clock settings. The
calculation passes only synthetic count rectangles to
the [phase decoder](../joint_price/reading.py), with seed
12071812. It uses 2²⁰ trials per quadrature per duration
and powers of two through 2²⁷ counts. The existing per-sign
allowance covers all eight series at joint error below
.014 by a union bound. The weights for payment exceed
.98. Sixteen attempts per mobile setting miss any of
the twelve calibration and test debits with probability
at most 12(.05)¹⁶. The count calculation and register
calculation share the field and the generator. These are
two checks on a simulated line, with no independent
experimental data or enclosure of floating-point error.
