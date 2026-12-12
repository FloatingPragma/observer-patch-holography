# What does a moving observer weigh when a source is under stress?

The [opposite-boost comparison](../../../row_02/opposite_boosts/README.md)
recovers energy from two signed momentum readings if the measured pair
belongs to one four-momentum. Apply the same detector to a stationary
chamber with supports crossing its boundary. It now reads **energy plus
one integrated normal stress**. Three orthogonal comparisons and one
independent energy reading determine the source of the static weak-field
clock potential. This is a conditional inference, with no new moving
detector data.

## Which clocks, cuts and records?

At rest identify the same bounded material region on every copy. Use
reciprocal clock and ruler comparisons to establish an orthonormal frame,
the signal speed $c$ and opposite rapidities $\pm\eta$ along a common
axis $i$. Each moving observer sums signed momentum on **their own
simultaneous cut** of that region's world tube. Include the surveyed
fields and supports and account for impulse transferred to the instruments.
Use a common pointer zero or the crossed instruments of the earlier test.
An uncalibrated bias that reverses with motion can mimic the signal.

Assume a symmetric physical stress tensor on this chart, stationary over
both cuts, including any steady energy current. The calculation uses flat
local Lorentz geometry. Bound departures from this approximation before
using it for a finite weak-field region. Write $E,J_i,P_i$ for the
rest-volume integrals of $T^{00},T^{0i},T^{ii}$ in energy units.
Take $g=\cosh\eta$, $s=\sinh\eta>0$. On the moving cut $ct'=gct-sx_i$
is constant. Thus $dx'_i=dx_i/g$ and the transverse lengths are unchanged.
Stationarity lets the reader use the same rest integrands at these
different times. The longitudinal Lorentz transformation gives

$$
p_i(+\eta)=\frac{(g^2+s^2)J_i-gs(E+P_i)}{c g}+z_i.
$$

Changing $s$ to $-s$ cancels the current and zero in the difference.
[BoostWeighing.lean](BoostWeighing.lean) checks the algebra from the
tensor transformation and cut factor, including the held prediction that
doubling rapidity multiplies the difference by $2g$. The resulting weights
and static source are

$$
W_i=\frac{c[p_i(-\eta)-p_i(+\eta)]}{2s}=E+P_i,\qquad
A=\sum_i W_i-2E=E+\sum_i P_i.
$$

Use the same equations for differences between stationary preparations.
Errors in $A$ are bounded by the sum of the three weight errors plus
twice the independent energy error. With no energy reading, shifting $E$
by $a$ and each $P_i$ by $-a$ preserves every pointer and shifts $A$ by
$-2a$. With independent isotropy, one pair suffices for $A=3W_i-2E$.
With complete static force balance and zero surface moments, each $P_i$
vanishes by [the virial argument](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean).
Then the earlier four-momentum result is recovered.

## A comparison that could fail

On the [52–40 chamber](../strain_identification/README.md), the held
stationary preparations differ by 0.004631015910 contact units. With
the same physical energy calibration and the stated strain family
$b_c(u)=b_c(0)e^{au}$ for logarithmic proper strain $u$, the prediction
is $\Delta A=(1-a)\Delta E$. The three choices $a=0,1,2$ give
$\sum_i\Delta W_i=3\Delta E,2\Delta E,\Delta E$ respectively, despite
identical unstrained energy readings. These possibilities concern the
chamber before imposing isolation. For a balanced closed assembly the
supports would have to cancel any net internal stress.
The [holder measurements](../strain_identification/HOLDER_HISTORY.md)
and observer 203's electrical readout establish no moving momentum
calibration.

Calling $A/c^2$ an active mass requires the complete static weak-field
source with the same vacuum, supports and normalized metric response.
The [source budget](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)
keeps omitted energy, traction, momentum drift and field error explicit.
A common coupling and an exterior prediction for observers releasing a
probe remain open on Reciprocal Seam.

With the project Lean environment, run the following from RER.

~~~sh
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_26/tagged_mass_response/boost_weighing/BoostWeighing.lean
~~~
