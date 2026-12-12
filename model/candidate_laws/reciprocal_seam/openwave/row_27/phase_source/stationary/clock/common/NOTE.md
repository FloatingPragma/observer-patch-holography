# Can the two light readings separate a clock change from a contact response?

Yes, for the two stated causes. On Level 4 a current confined to the five sides of
**any of the twelve pentagons** and their outgoing contacts cannot drive one
of the two optical modes at this frequency. Their average would mistake
half of the selective response for a shared change. The unaffected mode
tests a common clock rescaling independently.

[Local observations](../readings.json) · [Reconstruction](compare.py) · [Results](contrasts.json) · [Checks](test_rate_extraction.py) · [Finite implications](Projection.lean)

## Two receivers make the comparison

Use the [same two launches](../README.md) from faces 10 and 14 and the
two quadrature windows at 430 and 434. These simulated means use release
20261203-electric-seams-v1, seed 2026120113, manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
Each receiver divides its late complex amplitude by its early one, then
divides this ratio for the high-work run by that for the low-work run.
Twice the phase of this quotient divided by $2^{19}\arccos(2/3)$
gives the fractional rate reading. We use the branch near zero.

Call the two readings $b$ (same launch sense) and $d$ (opposite senses).
For a common rescaling $c$ and a selective contribution $s$, the model
$b=c+s$, $d=c$ gives $c=d$, $s=b-d$. Thus $(b+d)/2=c+s/2$.
The two receivers both give $s=-3.38790\times10^{-10}$ and $c$ equal
to zero to the recorded precision. With an imposed $2^{-32}$ stretch of
the high-work receiver labels the inferred common term is $-2^{-32}$
to within $4\times10^{-17}$ and the selective term changes by less than
$10^{-16}$. These are differences between stored simulated means. They
are not experimental error bars. The [original error analysis](../README.md)
separates rounding from window and detector uncertainties.

## Why the second direction is protected

Use the [two integer solutions](../line.py) $u,v$ of the face equation
$C^T C U=6 A U$ with $U=(u,v)$. Their area norms squared are 1920 and
960. The code checks the signed seam differences $C U$ in the loaded chart.
All twelve pentagons have value $(-3,0)$, all their neighbours $(0,0)$.
The 60 sides therefore have differences $(\pm3,0)$ and all 60 outgoing
contacts give $(0,0)$. On 4,320 other seams the second mode’s seam difference is
nonzero. A unit write on 4–48 gives $(1,1)$ in this basis. The control
tests sensitivity to a different current location.

Multiplying the free face recurrence by $v^T A$ gives the second-order
scalar recurrence with coefficient $4/3$. Any additional electric
current $j$ enters through $(Cv)^T j$, zero on the specified contacts.
With equal initial projection and first step the projected trace is
unchanged for any sequence of such currents. Lean checks the induction
`protected_projection`. This protects the exact modal projection.
A finite receiver window can also contain other frequencies. The
[reflection check](../test_clock.py) separately protects the local
opposite-sense comparison for the original one-contact source. Currents
outside the 120 contacts, changes to the free update and different
receiver clocks are separate possibilities.

## Does the protected pair weigh the entire source?

For the [ten-word preparation](../../../../../row_26/vacuum_release/resonant/modular/LIGHT.md)
consider the weak incident field limit and the first derivative in
material exposure. Write $x,y$ for the summed real transfers with
write magnitude 1 and 4 relative to the incoherent reference. A
common displacement on the interfering arms gives one factor of
the charge for the incident phase and another for the returning current.
The squared projections are the same on the five sides. Thus the
[resonant coefficient](../README.md#why-one-line-changes) generalizes to

$$
\Delta E=-(x+y)/2,\qquad
\Delta\theta'_u=\frac{(3^2/1920)(x+16y)}{2\cdot36\cdot6\sqrt{5}},
\qquad \Delta\theta'_v=0 .
$$

For the original signed swap $x=0,y=-2D$, giving $-D/(2880\sqrt5)$.
This is the coefficient growing with record count in the weak comparison,
not a frequency claim at infinite time for fixed nonzero exposure.
The seven new entries in the receipt are predictions from the recorded
transfers. No new remote detector bank was sampled for those preparations.

At unchanged work the prepared control moves the bright coefficient by
$6.45\times10^{-7}$. Conversely the source with 0.00835461 additional
work has zero response on both modes by the [exact cancellation](../../../../../row_26/vacuum_release/resonant/modular/LIGHT.md#why-one-weak-field-can-miss-the-source).
Two finite-strength echoes recover the missing energy. This excludes
using the two weak rates alone to measure all the internal work.

An additional common interaction $u_0$ leaves the data invariant under
$c\mapsto c+r$, $u_0\mapsto u_0-r$ (Lean `ambiguity`). A geometry can
also affect two spatially different patterns differently. Identifying
a gravitational rate needs an independent clock or propagation model
on the same paths, source and survey. The cone’s two images use a
separate preparation. OW-27 stays Partial for that optical comparison.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.clock.common
python3 -B -m "$m.compare"
d=model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/clock/common
python3 -B -m pytest -q "$d"
f="$PWD/$d/Projection.lean"
(cd Lean && lake env lean -DwarningAsError=true "$f")
~~~
