# One more clock separates two gravitational predictions

**2a · What we have.** On v5 Level 202, job `20261216-v5-r13952-02`,
shot 0, fork 204, the [28 World views](probe_geometry.md) put U, T,
H and Y one, two, three and four equal steps from C on the same
ray. Add 1600534000 to 729, 550, 556, 559 and 731 respectively.
The [material experiment](../row_26/HELD_PHASE.md) measures first-hit
waits, which respond to the probe interaction. The coefficients below
use a different comparison. No such proper-time ratios are in that
receipt.

**2b · Minimal measurement under an explicit exterior hypothesis.**
Use H to identify two successive reference marks. At each other
station count the separation of the corresponding received marks
on a local clock calibrated independently of the source. Repeat
in a stationary interval long enough to resolve the spacing.
Take ratios of intervals between the same marks. Stable propagation
delays cancel. Cross-calibrate the instruments or bound their relative
gains. Only a common gain cancels below.

Grant a static spherical exterior centred at C, fixed areal radii
$i d$ in U, T, H, Y order, $d>0$, and an exterior time coefficient
proportional to $1-2GM/(c^2r)-\Lambda r^2/3$. Each station used
must be in the static region outside the source. In particular T and U
already participate in delivery. Establishing an empty exterior there
and the origin at C would require new evidence. The
[earlier example](exterior_clocks.md) used ratio $6/7$ for its two
radii. The current H and Y ratio is $3/4$. One change of units
cannot identify those pairs.

## An exact ambiguity on H and Y

Let $u,t,h,y$ be the squared clock readings for the four separations,
up to a common factor. Write $\mu=GM/(c^2 d)$ and $L=\Lambda d^2/3$.
The hypothesis predicts $A(1-2\mu/i-Li^2)$ for some $A>0$.
When $L=1/37$, the ratio $y/h$ is exactly $3/4$ for **every**
allowed $\mu$. A null change in this ratio could coexist with an
inward acceleration. At $\mu=0$ the ratio itself would give
$L=(1-y/h)/(16-9y/h)$ on this calibration.

## Add T, reserve U

The three squared readings admit the following direct inversion.
$$
 9A=-37t+84h-38y,\quad
 3A\mu=24h-14t-10y,\quad
 9AL=-t+3h-2y.
$$
The uniform term drops out of $12h-7t-5y$ identically.
Its sign gives the sign of $\mu$ when $A>0$. Three clocks are minimal
for determining $A,\mu,L$ with unknown common gain on the interior
of this family. With two clocks only one independent ratio remains.
If U also lies outside the source, its held reading must obey
$$
 3u=16t-21h+8y.
$$
A uniform error at most $e$ in each of $t,h,y$ costs at most
$16e$ in $A\mu$ and $15e$ in the held prediction for $u$.
Add the uncertainty of the observed $u$ for a direct test.

For the weak perturbation at fixed background let $s=d/a$ in
units of the de Sitter radius $a$, $0<s<1/4$, $F_i=1-i^2s^2$.
Per unit change of the source, put $m=\delta(GM/(c^2 a))$.
Let $Z_{ij}$ be the log slope of the unsquared clock ratio
at $j$ versus $i$. The same calculation gives
$$
 6sF_2F_3 Z_{23}=m(1-19s^2),\qquad
 12sF_3F_4 Z_{34}=m(1-37s^2).
$$
They cannot both vanish for nonzero $m$. This supplies a check
on the predicted timing of a compact source even where H and Y
alone miss it.

[Lean algebra](ThreeClocks.lean) · [Exact rational controls](test_three_clocks.py).
The control also allows a separate lapse multiplier at each radius.
That freedom can reproduce every clock reading above on an unchanged
spatial reference. The clock inversion alone therefore cannot
establish a shared physical metric.

**A test of the ruler.** If the radial metric is also the reciprocal
of $f(x)=1-2\mu/x-Lx^2$ in units of $d$, the radial light time for
an interval in common static units is proportional to $\int dx/f(x)$.
Equal light times across all three equal steps would require three
distinct interior points with the same $f$, by the integral mean value
theorem. Since $f'$ has at most one positive zero unless both coefficients
vanish, this would rule out a nonflat exterior in that family. Assigning
the same equal steps to both clocks and radii would lose this test.

For OW-26 compare the compact coefficient with an **independent source
and strength prediction**, without fitting the coupling to the clocks.
OW-27 still needs a light-path comparison. A static uniform coefficient
alone also leaves the expansion history in OW-28 and the excess-gravity
profile in OW-19 open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_three_clocks"
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_27/ThreeClocks.lean
~~~
