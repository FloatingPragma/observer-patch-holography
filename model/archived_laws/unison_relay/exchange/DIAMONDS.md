# A gravity test using the twelve recovered directions

**There is room for three predictions after the fit.** The measured
angular response gives six axes. Twelve equal-speed directions
alone have rank nine for a symmetric spacetime tensor. One independent
rest measurement supplies the tenth component. This is a measurement
design. The number of physical diamonds measured here is zero.

[Geometry from the measurements](DEPTH.md) · [Design calculation](frames.py)
· [Numerical checks](frames.json) · [Tests](test_information.py)

## 1 · Which premise has the law supplied?

The L0 source sweep supplies an angular Gram matrix, using receiver
14's delivered loop reports and a paired calibration. Each home counts
$\pi/(6\log 3)$ per active write. The 20 receivers in each run agree
on the reports. We can also reconstruct the same directions from the
contacts in a single delivery, assuming a uniform ring response.
Identifying these directions with spatial directions at one event in a
local Lorentz frame is a **further** premise. No pair of homes is
assigned a velocity just because it lies on an axis.

## 2a · The scale-independent reading

[Gibbons and Solodukhin, equation 43](https://arxiv.org/pdf/hep-th/0703098#page=8)
give a useful separation of geometry from the field equation.
Use a sufficiently small 3+1D causal diamond with timelike unit
tangent $u$, tip proper duration $\tau$, waist area $A$ and maximal
spatial volume $V_3$. With $c=1$ the leading geometric prediction is

$$
J=\frac{3V_3/(4\pi)}{(A/(4\pi))^{3/2}},
\qquad
D(u)=\frac{40(J-1)}{\tau^2}=G_{ab}u^a u^b+\text{higher orders}.
$$

The first expression cancels a common choice of length unit.
If we infer area and volume by inserting the same radius into
Euclidean sphere formulas, $J=1$ identically. Such a test has zero
sensitivity. The duration, rim and maximal slice need operationally
distinct calibrations. At a flat reference radius $r$ the linear change
is $\delta\ln J=-3(\delta A-2\delta V_3/r)/(2A)$.
This is the area variation with the leading volume change removed.
[Wang](https://arxiv.org/abs/1904.01034) distinguishes several small
diamond constructions. Substituting a different cut or a count of
imported versions requires its own relation.

## 2b · Nine directions plus rest, three withheld

Suppose observers can compare diamonds about the **same** event
at rest and at the same measured speed $0<\beta<1$ in all recovered
directions $n$. Put $\gamma=(1-\beta^2)^{-1/2}$. For a common tensor
write $a=G_{00}$, $p_i=G_{0i}$ and $S_{ij}=G_{ij}$. At leading order

$$
D_\pm(n)=\gamma^2(a\pm2\beta p\cdot n+\beta^2 n^\top S n).
$$

At fixed speed the replacement $a\mapsto a+\lambda$,
$S\mapsto S-\lambda I/\beta^2$ leaves every moving reading unchanged.
The rest channel reads $a$. The six matrices $n n^\top$ have Gram
entries $(n_i\cdot n_j)^2$, diagonal 1 and off-diagonal $1/5$.
The eigenvalues are $2$ once and $4/5$ five times, so these six
contractions determine the spatial symmetric part. Three independent
opposite-direction differences determine $p$.

Use these specific labels in the measured frame. Denote by $D_j$ the
reading towards corner $j$ and put $q=(\sqrt5-1)/2$. Read rest and
corners 3, 8, 9, 1, 4, 5, 0, 11 and 10. Set
$d=(D_3-D_0,D_8-D_{11},D_9-D_{10})^\top$. The predictions are

$$
\begin{pmatrix}D_2\\D_7\\D_6\end{pmatrix}
=
\begin{pmatrix}D_1\\D_4\\D_5\end{pmatrix}
-
\begin{pmatrix}-1&q&q\\q&-1&q\\-q&-q&1\end{pmatrix} d .
$$

This follows by expanding directions 1, 4 and 5 in the basis 3, 8
and 9. It tests the angular dependence of the odd part. It cannot
by itself distinguish the Einstein tensor from another common
symmetric tensor. The maximum amplification of a uniform input error
is $1+2\sqrt5$ on a prediction, before the error of the withheld
measurement. Include orientation, speed, duration, calibration and
finite-size errors as well. [The checks](frames.json) use the measured
angular Gram data at three illustrative speeds and no simulated gravity
values.

## What would complete the comparison?

First identify matched tips, a clock and two independent geometric
readings on the same law. Compare equal-duration diamonds in the
neutral and two opposite-source preparations. Keep the odd control
and the average of the two impulses minus neutral. Ordinary field
energy can also be even under reversal. A source calibrator must
separate field, material and preparation work and test conservation.
A radius or duration chosen by fitting the inferred stress to the
area would remove the proposed test.

For the thermodynamic route [Jacobson](https://arxiv.org/abs/1505.04753)
requires a specified vacuum variation at fixed volume and a relation
between modular energy and stress, with extra assumptions for
nonconformal fields. The OPH [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
and [finite tensor bound](../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
give a conditional chain for their own ten settings. Their inverse
constant cannot be copied to this design. The new directions give
a way to test the common tensor premise. A physical Einstein
prediction also requires the appropriate source, balance and
coupling at the same centre and scale.
