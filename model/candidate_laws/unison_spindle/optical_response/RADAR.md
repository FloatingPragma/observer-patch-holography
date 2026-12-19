# Can the same sky and radial clocks give opposite volume trends?

**Yes, even imposing radial null convergence.** For the same
four angular profiles and a common round-trip time, there are
two regular interiors. Between every two consecutive profiles
the volume increases in one and decreases in the other. A
second measurement of transverse separation inside the wall
would discriminate. This comparison gives an example of the
[spacetime paper's freedom in the curvature](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2809).

[Inputs](SKY.md) · [Simple extension](ball.py) · [Focused interiors](radar.py)
· [Checks](test_radar.py) · [Algebra](Optical.lean)

## 1 · What is given to the observer?

Take the smooth positive multiplier $k_i(n)$ fitted on even
labels in each of four windows on one L3 history. Direction
$n$ is in the supplied angular chart of a central observer.
Use the fits with the actual sampling operator. For L3-1804 and
L3-2804 all four issued matrices survive the odd-label residual
test. The other two histories include failed predictions.
Keep them as examples of the geometric calculation only.

Place the windows at their label midpoints, with the last
ending at consent. These are averages assigned to four cuts.
This placement and a unit lapse are assumptions. Assume that
the angular distance per radian on a wall is

$$
 F_i(n)=R_0/\sqrt{k_i(n)},\qquad R_0=16.41067\ldots
$$

in light travel distances per active write. The
[angular calibration](ANGULAR.md) explains this choice.
The observer's chart uses

$$
 ds^2=-dt^2+dr^2+S(t,r,n)^2d\Omega^2,
 \quad S(t,0,n)=0,\quad S(t,L,n)=F(t,n).
$$

Radial light has unit speed. A resting clock accumulates $dt$.
$L$ is the supplied one-way radar time. No observed wall echo
sets it. The local transverse ruler reads $S$. For angular
Maxwell data at the wall the tangential electric and radial
magnetic coefficients of the canonical Hamiltonian are proportional
to 1 and $1/S^2$ in unit-sphere coordinates. This follows from
$h_{ij}/\sqrt{\det h}$ on the electric displacement and magnetic
flux densities for the spatial metric $h$. It motivates the
angular calibration. This argument supplies neither an
identification of the two recorded blocks as Maxwell polarizations
nor a solution of the driven bulk field with those boundary data.

A useful alternative is a medium in flat coordinates. For the
same action the permittivity and permeability tensors in the
Euclidean radial frame can both be chosen as
$P_{\rm tangent}+(S/r)^2P_{\rm radial}$. Inverting these
tensors gives the very same quadratic Hamiltonian. The
resting clocks can agree as well. This statement uses canonical
fields in the specified frame. [Frame dependence of electromagnetic
readings](https://arxiv.org/abs/2307.14555) matters for moving detectors.

## 2b · First choose the shortest reference time

Set $L=R_0$, $u=r/L$. Write $H(u,n)$ for the solid harmonic
extension of $k_i$, obtained by multiplying each angular degree
$\ell$ by $u^\ell$. For $p=2,32$ put

$$
 q=1+u^p(H-1),\qquad S=r/\sqrt q .
$$

The positive lower bound on $k_i$ extends to $H$ by the maximum
principle. At the centre $(q-1)/r^2$ is smooth in Cartesian
coordinates. This makes the spatial metric
$[I+(q-1)xx^\top/r^2]/q$ regular. The volume relative to a
Euclidean ball of radar radius $L$ is
$3\int_0^1 u^2\langle1/q\rangle du$.

The [bounds](ball.json) use $m=\langle q\rangle$ and the
identity $\langle 1/q\rangle=1/m+
\langle(q-m)^2/q\rangle/m^2$. Bound the second term above
using the angular variance from orthonormal coefficients and
the minimum sky value. The resulting two integrands relative
to $3u^2du$ are increasing. Use left and right bounds on
16,384 cells. In all four fitted examples the final volume
exceeds the initial one by at least 15% with $p=2$ throughout.
Using $p=32$ on the last cut and 2 on the first reverses that
conclusion. These are bounds on the fitted profiles only.

**The short radar time has a physical cost.** For the radial
rays $D_\pm=\partial_t\pm\partial_r$ the optical shear is zero
and the null Ricci reading is
$\mathrm{Ric}(D_\pm,D_\pm)=-2D_\pm^2 S/S$.
Indeed the angular metric changes by a scalar along a fixed
direction and the radial rays are affinely parameterized.
If this contraction is nonnegative, a ray sent from a regular
centre starts at slope one and is concave. Before a caustic
its cut must have $F\le L$. Here every fitted $k_i$ has upper
bound below one. Both examples at $L=R_0$ fail. With $p=2$
even the central value is $6(\langle k_i\rangle-1)/L^2<0$.

## A longer radar time with focusing in both directions

Now supply the same $L=3R_0$ to both constructions. Define
$F/L$ by interpolating the four values with
$z(s)=10s^3-15s^4+6s^5$ for fractional time $s$ between cuts.
Continue constantly beyond the ends. Each interval is at least
11.5 writes. Choose $m,d>0$ with $m\le F/L\le1-d$ from the
sky bounds. For $u>0$ define

$$
 p_j(u)=\exp[j(1-1/u)],\quad
 S/L=v=u-A(t)p_a(u)-B(t,n)p_b(u),\quad B=1-F/L-A.
$$

Use $p_j(0)=0$. All derivatives of these corrections vanish at
the centre. The metrics are smooth in space and twice continuously
differentiable in time. At the wall both corrections equal one,
so both charts give the same $F$. Since $p_j\le u$ for $j\ge1$
and $A,B\ge0$, $v\ge m u$. There is no second zero of the
angular ruler. It can turn over before the wall.

For the shrinking interior increase $A$ from $d/4$ to $d/2$
in three equal increments $\delta=d/12$ using the same $z$.
For the growing one reverse the sequence. Thus $B\ge d/2$
and its change per interval has magnitude at most
$C=1-d-m+\delta$.

**Focusing.** For either coefficient $g\ge g_0$ with change at
most $c$ we have $|g'|\le 2c/T$ and $|g''|\le 6c/T^2$ with
$T=11.5$. In units of $p_j/(L^2u^4)$, both
$D_\pm^2(gp_j)$ are bounded below by

$$
 g_0 j(j-2)-4Lcj/T-6L^2c/T^2.
$$

This follows by differentiating $p_j$ twice. The
[chosen powers](radar.json) give strictly positive bounds for
both terms on every history. Hence $D_\pm^2 S\le0$. This checks
both radial null directions at every angle. No claim is made
about all null directions, a source tensor or its coupling.

**Volume.** Differentiate $3\int_0^1\langle v^2\rangle du$
with respect to $z$. The term controlled by $A$ has magnitude
at least $6\delta m/(a+4)$. Indeed
$\int u p_a\,du\ge1/(a+4)$ by $x=1/u-1$ and
$(1+x)^{-3}\ge e^{-4x}$. The other term has magnitude at
most $6C/b$ since $v\le1$ and $\int p_b\,du\le1/b$.
The first bound strictly exceeds the second. The sign is
opposite to the change of $A$ throughout each open interval.
The proper-time derivative vanishes at the knots.

| History | $a$ | $b$ | Lower bound on absolute volume change per interval, in units of $4\pi L^3/3$ |
|---|---:|---:|---:|
| L3-1804 | 13 | 1,650 | 0.00142 |
| L3-2804 | 12 | 650 | 0.00236 |
| L3-3804 | 12 | 1,305 | 0.00166 |
| L3-41004 | 12 | 1,076 | 0.00186 |

The large values of $b$ create a thin layer with steep gradients.
These are counterexamples to uniqueness for the specified
comparisons. They are unsuitable as a weak-field approximation.
An independent [integration](test_radar.py) resolves the layer
and checks both derivatives. [Lean](Optical.lean) checks
algebraic implications used in the bounds.

## Which new measurement would decide between these two?

On L3-1804 place a comparison at $u=1-1/13$ on the last
model cut. The one-way radar delay would be 45.445 writes in
both descriptions. The transverse separation per radian
would differ by $L(d/4)(p_a-p_b)=1.0993$ light-write units
in every direction. A pair of nearby rays at the same radar
delay, with a separately calibrated transverse ruler, could
distinguish these readings. This comparison would have to be
realized on the law. No such ruler was read here.

The records establish the field comparisons in [the sky test](SKY.md).
They supply no measurement of either radial continuation.
The [OPH null balance](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2767)
also needs the relation to the very same measured source.
Radial focusing alone leaves even the sign of volume growth open.
