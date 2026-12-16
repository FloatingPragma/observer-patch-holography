# Can a momentum spread rescue the free reading?

**Neither position map admits one fixed spatial metric
and one rest mass at the specified accuracy.** The
test allows a distinct distribution of momenta for
every command. It concerns a free interpretation of
the low group on the [cancellation control](README.md).
The full interacting charge is outside this calculation.

[Fixed test](VELOCITY_PLAN.md) · [Calculation](velocity.py) ·
[Independent checks](test_field.py)

## Reading a square without tracking a hidden trajectory

At each receiver use the six signed commands and zero
on separate copies. Start with the successfully returned
charge in the lower price group D. Repeat after t = 0,
1 and 8 matched counts. Write F for propagation by one
count and Xᵢ for a diagonal address score. Use either

    Vᵢ = F† Xᵢ F − Xᵢ       or       D Vᵢ D.

The second reader tests for a return to the lower group
before squaring. For either reader measure
Mᵢⱼ = Re ⟨Vᵢ ψ, Vⱼ ψ⟩ at that stop. The following
coherent apparatus suffices. For any one score X or
sum of two scores, take R larger than its largest
absolute value. At each address rotate a flag with
success amplitude X/R. Use two balanced paths, one
with the flag between F and its inverse, the other
with just the flag. Read the difference output with
the flag set. Its probability is ‖Vψ‖²/(4R²).
For the second reader require the D flag as well.
Keep the other outputs in the denominator. The sum
scores give the cross terms by polarization. All
operations stay in the vacuum of the cancelled field
with the [same work switch](../interchange/WORK.md).
A destructive position measurement at two stops would
define a different instrument.

On other copies measure price and form I = mean(1/E²).
The lower bound keeps this score finite. The calculation
uses the exact price labels of the nominal numerical
matrix. Under free kinematics in light units, if one
count's velocity gives the group velocity and E is
the energy with no offset, then every momentum obeys
speed² + m²/E² = 1. Averaging gives

    trace(G M) + m² I = 1.

G includes any fixed lengths, angles and common speed
conversion. A positive symmetric G suffices. Off-diagonal
entries of M appear doubled in the six coefficients.
The seventh coefficient is I. The same derivation works
for a coherent input when the velocity and energy are
joint functions of momentum. This identification is the
hypothesis tested here.

## Fit at release, then withhold the other stops

Solving seven equations for the six spatial coefficients
and m² gives an indefinite G in three of the four cases.
For the unrestricted electric reader the fitted eigenvalues
are 17.75, 19.21 and 65.26 rounded, and m² is .0232141.
Its largest errors after one and eight counts are .000134
and .001086. Even this fit assigns mean squared speed
.22363 to the zero command. No rest condition was imposed.
For scale, if the original line itself set the mass,
the signed preparations would require squared speeds
between .00324 and .00854 and the zero setting would
require zero.

Allow all 21 records to refit together. Each interval
brackets the least achievable largest absolute error
in the dimensionless equation. The bounds hold separately
for observers 12 and 18, with a separate fit for each
observer and map.

| Map | Velocity reader | Lower bound | Feasible error below |
| --- | --- | ---: | ---: |
| Corner | All outputs | .0001056 | .000116 |
| Corner | Lower group | .0008790 | .001295 |
| Electric | All outputs | .0001395 | .000150 |
| Electric | Lower group | .0007401 | .001640 |

The least decisive case misses the .0001 tolerance by
only .0000056 or more. The tolerance describes calculated
means. No finite sample separation at that precision
is claimed. A [calibration](test_field.py) with balanced
opposite free momenta gives zero mean motion and recovers
the supplied positive metric and mass from the squares.

## Check the bound independently of the optimizer

Let A be the 21 by 7 table. The calculation returns a
positive trial and an integer weight y on its rows.
The solver only suggests these numbers. Check the trial
by substitution. In z = yᵀA put the first three entries
on the diagonal of a matrix and half the next three on
its off-diagonal. When this matrix and z₇ are positive,
the weighted predicted sum is nonnegative for every
allowed G and m². Since Σ y < 0, the largest error
is at least −Σ y / Σ |y|.

Check the three leading minors of twice the matrix
in integer arithmetic after rounding A in units of
10⁻¹⁴. Allow 101 such units per entry for rounding and
a further table perturbation of 10⁻¹². For each
weighted entry multiply this allowance by Σ |y|.
Subtract six times that amount on the doubled diagonal
before checking positivity, covering the whole row
error. Deduct one allowance from the scalar. The
[direct check](test_field.py) also uses eigenvalues
on the unrounded table.

## Does changing the work zero suffice?

As a separate diagnostic discard the price column.
Any stationary free speed distribution would have
constant trace(G M) across the three stops for each
command. The same holds for any calibration that makes
the squared speed a fixed function of conserved energy.
Write R for the seven release rows without price and
B for the 14 differences from release. The replay
returns a scaled integer left inverse U, in units of
10⁻⁸, with ‖I−UB‖∞ < 1 on each table. It follows that
Bg = 0 implies g = 0 even for an arbitrary real six-vector.
Thus changing the energy zero or using a nonlinear
function of conserved price alone cannot restore exact
stationarity with a fixed nonzero metric.

For nonzero release speeds the largest change divided
by the largest absolute release value is at least

    (1−‖I−UB‖∞) / (‖U‖∞ ‖R‖∞).

Use maximum absolute row sums. Each difference has
twice the entry allowance above. The integer check
adds twelve entry allowances times ‖U‖∞ to the
residual. This rank test concerns exact stationarity.
Its relative bound can be much smaller than .0001.
The precision of the rounded table tests does not
cover changes in the nominal calibration, clock or
field law. Propagation and the spectral calculation
use floating point.

These results leave position-dependent motion, a
different position reader and a different clock open.
The [paired surface reconstruction](../../../../openwave/row_26/paired_screen.md)
uses two registered marks on Level 202. Its
[lag comparison](../../../../openwave/row_26/screen_clock.md)
does not identify the duration of a Level 4 release.
Using those distances here would require a correspondence
for the same charged preparations and clock records.
