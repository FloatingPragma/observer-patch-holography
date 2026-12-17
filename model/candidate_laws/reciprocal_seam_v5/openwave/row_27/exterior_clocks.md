# What a measured exterior total would imply for two stations

**2b · Conditional OW-26 and OW-27 forecast.** On a spherical static
exterior the same two stations can test the mass, the clock law and a
bent ray. Even with the spatial response granted, the clock law needs
independent evidence. One clock ratio suffices if the residual radial
pressure has one sign throughout this band.

**2a · What the observers have.** At [v5 World fork 204](../../research/holography/common/settled/scatter/REDISTRIBUTION.md)
the eight homes compare a neutral exchange, directional frequencies and
a retained entropy. See the [enclosing protocol](../row_26/ENCLOSING_PLAN.md).
In the [spatial inversion](../../research/holography/common/settled/scatter/CUTS.md)
two enclosing apertures can give the total $M$ from the intercept of
$R C_R$ against $\sqrt{1-R^2}$, **if** the physical fixed-volume area
responds by the stationarity rule and the same spherical source lies
inside both cuts. Use $M=0$ for the ideal transfer and $M=1$ for the
ideal loading. These are source hypotheses. Neither the station
identification below nor a measured exterior metric follows from the
entropy reports. Keep this test separate from the [charged fork](TWO_PORT.md).

## The extra balance

The [spacetime paper](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
“Two regional balances for a static spherical exterior”, uses zero
cosmological term. Here retain the reference term $3/a^2$. In light-speed
units set $r=ax$, use a dimensionless static time coordinate, and let
$\delta$ denote the derivative at zero source change $\epsilon$. Write
to first order
$$
 ds^2/a^2=-N^2dt^2+dx^2/f+x^2d\Omega^2,\quad
 F=1-x^2,\quad f=F-2\epsilon M/x,\quad N=\sqrt f\,e^{\epsilon W(x)}.
$$
Use only $f>0$ and fixed **areal** stations $u=3/4$, $v=7/8$.
The resting normal comparison fixes the spatial part under the stated
exterior support hypothesis. Static symmetry removes flux. The remaining
radial equation has residual
$$
 P=a^2\delta(G_{\hat r\hat r}+3/a^2)
 =\delta[(f-1+2xf\,\partial_x\log N)/x^2]=2F W'/x .
$$
A second vacuum balance on one radially boosted normal at each point
would force $P=0$ because the remaining term is $\sinh^2(s)P$ for
nonzero rapidity $s$. This is an extra premise. A common constant in
$W$ changes only the time coordinate.

Let $U$ send two identified marks to $V$. Compare the spacing received
at $V$ with the spacing sent at $U$ on calibrated proper clocks. Let
$K_x=1/(xF(x))$. For a test body released from rest use its own proper
time $\tau$ and the measured areal range. The two predictions are
$$
 Z=\delta\log\frac{\Delta\tau_V}{\Delta\tau_U}
   =M(K_u-K_v)+W(v)-W(u),\qquad
 A_x=\delta\left(a\frac{d^2r}{d\tau^2}\right)
   =\delta[-f\,\partial_x\log N]=-M/x^2-FW'.
$$
Thus a one-sign $P$ and exact agreement on $Z$ force $W$ constant
throughout. With clock residual bounded by $e$ the same sign gives
$\int_u^v|A_x+M/x^2|\,dx/F\le e$. A narrow pressure peak can still
spoil a point acceleration. The background acceleration in these units
is outward $x$. Only the **excess** is inward. Converting the coefficient
to $G_N$ requires the common energy and duration comparison in
[CUTS](../../research/holography/common/settled/scatter/CUTS.md), so that
$aM=G_N\delta E$. No pull has been used to calibrate the coefficient.

## How a fixed receiver tests bending

Use an outward direct null ray. Fix the angular separation $\Phi$ of
the stations by requiring a reference launch angle $\alpha=\pi/3$
to the local outward radial. Then hold both stations fixed and aim at
the same receiver again. Record the two propagation angles $\alpha,\beta$
to the respective outward radials. The arrival sightline must be
reversed to give the propagation direction. The impact ratio $b$ may
change with the aim. The null constants of motion give
$$
 \sin\theta_x=b N(x)/x,\qquad
 \Phi=\int_u^v \frac{b\,e^{\epsilon W(x)}}{x^2
                   \sqrt{1-b^2N(x)^2/x^2}}\,dx .
$$
Comparing just the two sines repeats the clock ratio. Holding $\Phi$
fixed adds the independent comparison. Write $b$ now for its reference
value, $b^2=27/28$. Average with positive weight
$(1+b^2-b^2 z^2)^{-3/2}\,dz$ on $1/v\le z=1/x\le1/u$.
Differentiating the integral at fixed $\Phi$ gives
$\delta\log b=M b^2\langle z^3\rangle-\langle W\rangle$, hence
$$
 \delta\theta_i/\tan\theta_i=M(b^2\langle z^3\rangle-K_i)
                     +W(i)-\langle W\rangle,\quad i=u,v .
$$
For one-sign pressure each normalized bearing residual is bounded by
the clock residual in magnitude. Exact agreement of **either** bearing
alone would force constant $W$ under that sign hypothesis.

[Calculated slopes](exterior_clocks.json) per unit loading for constant
$W$, in radians for angle changes, have zero counterparts on the transfer.

| Reading | Reference | Slope |
|---|---:|---:|
| Release at $U$ | .75 | −1.77777778 |
| Release at $V$ | .875 | −1.30612245 |
| Proper spacing ratio | .73192505 | −1.82857143 **in log ratio** |
| Emission angle | 1.04719755 | −1.90191408 |
| Arrival angle | .57437888 | −1.89401704 |
| Signed turn $\Phi+\beta-\alpha$ | −.19534477 | +.00789705 |

With $\Phi=.27747390$ held, the turn is a small difference. At fixed endpoints an error below
.0039 radians per unit variation on **each** bearing slope suffices to
separate its sign from zero at exact loading. That tolerance includes
all differencing and calibration errors. No such precision is assumed in
the archive.

**Pressure control.** Keep the same $f$ and set $W=16t^2(1-t)^2$ with
$t=(z-1/v)/(1/u-1/v)$. Both values and first derivatives vanish at the
stations. The clock and both release predictions survive exactly, but
the emission slope shifts by $-\sqrt3\langle W\rangle<-.447$ even in the
zero-total arm. The uniform mean is $8/15$ and the minimum weight divided
by the mean weight gives the stated bound. This static alternative
violates vacuum and the one-sign premise. It illustrates what the spatial
data and two endpoint releases alone leave free.

The [tests](test_exterior_clocks.py) enclose the analytic turn with real
balls and independently solve for the ray reaching $V$ under both source
changes and the pressure control. The numerical completion uses the
displayed metric at small finite offsets. Only the slopes are forecast.

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.exterior_clocks"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_exterior_clocks"
```
