# Can a single observer's eight readings predict a distorted image?

**The long settlement resolves the motion. It leaves the focusing
ambiguous.** Two four-coordinate constructions give the same means
for all eight measured components and satisfy all four radial
Einstein constraints. They disagree on focusing. Neither solves
the full field-only equations. The remaining angular equations
require a specific distortion at the front of either profile.

[Follow-up plan](CONE_PLAN.md) · [Calculation](cones.py) ·
[Numbers](cones.json) · [Independent numerical checks](test_cones.py) ·
[Symbolic contractions](test_metric.py) · [Replay](REPLAY.md)

## 2a · First check every component against a detector

Use the [actual vacancy paths, clocks, signs of load and next
opening averages](LIGHT.md). Predict all eight components on each
selected close using $p_t=(q_t-q_0)^\top Z$ with no fitted offset,
gain or variance. In the control keep the vacancy at its first
selected address. Leave the positive population at its actual
reported addresses. Both are conditional readings given
the transactions. The control changes the prediction only.

| L3 | Components | Whitened squared residual | Upper tail | Fixed vacancy residual | Fixed upper tail | Log likelihood ratio for motion |
|---|---:|---:|---:|---:|---:|---:|
| 1503001 | 888 | 901.36 | 0.370 | 898.91 | 0.392 | −1.22 |
| 1513001 | 29,040 | 29,407.55 | 0.0641 | 30,337.28 | 0.0000000556 | 464.86 |

The conditional Gaussian reference uses the full within-cut
covariance $V$, eight degrees of freedom per cut and no fitted
parameters. The statistic measures overall residual size. It
cannot validate every temporal feature. These are reused data.
The original surface law predicts the same means. Neither the
continuations below nor the residual test predict the future
moves of the vacancy.

## 2b · One chart across the whole interval

Use aligned trends at observer 0 as the tips of past light cones
with proper-time label $u$ in the reconstruction. Supply the
origin time conversion and a common sky orientation. Interpolate
successive eight-vectors with smooth convex weights. This defines
a reconstruction between samples. It supplies no new data there.
Write $\gamma$ for the unit sky metric and

$$
 G(u,\omega)=\sum_m C_m p_m(u)\,\phi_m(\omega).
$$

This is an angular gradient. Take a common affine range $R$,
$x=r/R$, and a step $b$ from zero to one with
$b_x'=630 y^4(1-y)^4/a$ for $y=(x-a)/a$ in $[0,1]$, zero elsewhere.
Choose $a=1/4$ or $1/2$. These steps are $C^4$ at the joins.
The geometry is flat on an inner collar. Use the affine-null
form, following the [characteristic approach](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.87.124027),

$$
 ds^2=-f\,du^2+2\,du\,dr+
 w^2\gamma_{AB}(d\theta^A+U^Adu)(d\theta^B+U^Bdu).
$$

Each fixed $u,\omega$ is a null geodesic with affine tangent
$k=\partial_r$. The tip normalization is $w(0)=0$, $w'(0)=1$,
$U=0$, $f=1$ near zero. Primes below denote $r$ derivatives
unless specified. In radial gauge take $A_r=0$, $A_A=e b G_A$,
$\partial_r A_u=e b' U^A G_A$ and zero initial potential.
Then $F_{AB}=F^{ru}=0$, $F_{rA}=e b' G_A$. Both profiles have
exactly $\int F_{rA}\,dr=eG_A$. Projecting onto the eight harmonics
returns the predicted means for the same instrument with zero
static offset. The earlier spatial harmonic ball and these
characteristic flux integrals are **different hypotheses**.
A radius bound in one cannot be transferred to the other.

### Four constraints

Take $T_{\mu\nu}=F_{\mu\alpha}F_\nu{}^\alpha-
g_{\mu\nu}F_{\alpha\beta}F^{\alpha\beta}/4$, with zero cosmological
term for this construction. For $h=w^2\gamma$ the
[component calculation](test_metric.py) gives

$$
 T_{rr}=e^2 b'^2 |G|^2/w^2,\quad T_{rA}=0,\quad h^{AB}T_{AB}=0,
$$

$$
 R_{rr}=-2w''/w,\quad
 R_{rA}=\frac{\partial_r(w^4\gamma_{AB}U'^B)}{2w^2}
 -\partial_A(w'/w).
$$

1. Set $z=w/R$, $\chi=\kappa e^2/(2R^2)$. Solve
   $z_{xx}=-\chi |G|^2(b_x')^2/z$ with $z=x$ before the step.
2. For both angular components integrate
   $U'^A=2w^{-4}\gamma^{AB}\int_0^r w^2\partial_B(w'/w)\,ds$.
3. At fixed $w,U$, changing $f$ by $\delta f$ changes $R_{AB}$
   by $-\gamma_{AB}\partial_r(\delta f\,w w')$.
   Write $H=h^{AB}R_{AB}$ evaluated at $f=1$. Take
   $f=1+\int_0^r w^2 H\,ds/(2 w w')$, with the integral divided
   by the endpoint denominator. This sets $h^{AB}R_{AB}=0$.

Indeed for $D=R_{\mu\nu}-\kappa T_{\mu\nu}$ and trace-free
Maxwell stress the $ru$ Einstein residual is
$-fD_{rr}/2+U^A D_{rA}-h^{AB}D_{AB}/2$. This proves all four
$r\mu$ constraints where $ww'>0$. This last integration extends
the original test of $rr$ and $rA$. It does not solve the
trace-free angular equations or the other components.

### Regularity and different optical predictions

Put $J_a=\int_0^1 (b_x')^2/x\,dx$ and
$M=8\max_t \sum_m(C_m p_{tm})^2/(4\pi)$.
The vector harmonic addition identity and Cauchy–Schwarz bound
$|G|^2$ by $M$, also between cuts. If $\epsilon=\chi J_a M<1/4$,
a first drop of $z/x$ to $1/2$ is impossible. Up to that point
integration bounds $1-z_x$ by $2\epsilon<1/2$. Hence throughout
the interval $z\ge(1-2\epsilon)x$, $z_x>0$, and

$$
 \chi J_a |G|^2 \le 1-w'(R)
 \le \chi J_a |G|^2/(1-2\epsilon).
$$

This controls the continuum of rays without a finite ray sample.
$J_a$ scales as $a^{-2}$. The two first derivatives at zero
coupling differ by a factor of four. At the **illustrative**
$\chi=10^{-6}$, every $\epsilon<0.00078$. The bounds on mean
slope loss over cuts and sky, rounded outwards, are

| Start | Inner profile | Outer profile |
|---|---:|---:|
| 1503001 | 0.00005367–0.00005373 | 0.00001341–0.00001343 |
| 1513001 | 0.00007713–0.00007726 | 0.00001928–0.00001930 |

These are consequences of the chosen mean fields and range.
They do not measure $\chi$. The [data-only contrast](LIGHT.md)
has a separate error allowance. Neither table entry can be
assigned to a measured angular size.

## Where the rest of Einstein's equations fail

This additional check matters even for an effective description.
Consider $s=r-aR$ just within the step, with
$b'=B_0s^4+O(s^5)$, $B_0=630/(aR)^5$. Then
$w=r+O(s^{10})$ and $U=O(s^{11})$ by the radial equations.
When $U=0$ the trace-free part of $R_{AB}$ vanishes identically
for arbitrary $f,w$, including angular dependence. Restoring
the shift gives at worst $O(s^9)$ because Ricci uses at most
two derivatives. Meanwhile $F_{uA}=O(s^5)$ and $f=1+o(1)$, so

$$
 T_{AB}^{\rm TF}=e^2 B_0^2 s^8
 \left(G_A G_B-\gamma_{AB}|G|^2/2\right)+o(s^8).
$$

The tensor in parentheses has norm squared $|G|^4/2$. The
nonzero measured-mode prediction therefore precludes a
shear-free field-only solution in these two constructions.
[Symbolic checks](test_metric.py) verify the zero-shift identity,
the stress coefficient and the second-derivative terms.

**A local prediction if shape is allowed to change.** Assume a
regular front with no incident distortion, the same leading field,
no additional stress at that order and a first trace-free metric
correction $h_{AB}=w^2(\gamma_{AB}+s^{10}P_{AB}+o(s^{10}))$,
with the expansion differentiable twice to that order.
The leading trace-free Ricci change is
$-45(aR)^2 s^8 P_{AB}$ from $-\partial_r^2 h_{AB}/2$.
The angular equation then requires

$$
 P_{AB}=-\frac{\kappa e^2 B_0^2}{45(aR)^2}
 (G_A G_B-\gamma_{AB}|G|^2/2).
$$

At leading order the two image axes contract differently, with the
larger contraction along $G$. This is a necessary coefficient
within this front model. It supplies neither a solution at later
depth nor an observed shape. Unknown incident shear or extra
material stress can change the prediction.

## A charged source changes the gravity budget

With $J^\nu=\nabla_\mu F^{\mu\nu}$, the constraint is

$$
 Q=\int_0^R w^2J^u\,dr
 =[w^2 F^{ru}]_0^R-\mathrm{div}_\gamma g,\qquad g=eG .
$$

Our construction requires $J^u=-e b'\mathrm{div}_\gamma G/w^2$.
It defines a conserved current by antisymmetry. Neither its
material realization nor the conservation of Maxwell stress alone
follows. A changing normal flux could supply the same divergence.
For example $w^2 F^{ru}=e b\,\mathrm{div}_\gamma G$ makes $J^u=0$
in this constraint. This changes the mixed stress and requires
re-solving the other equations. It does not set all current
components to zero.

Assume a time-independent endpoint term and keep the unknown
static offsets of the [measured contrast](LIGHT.md). Integration
by parts gives $\langle\phi_m,g\rangle=C_m\int Z_m\,\mathrm{div}\,g$.
Using the same $b_{tm}$ contrast weights as in that test (unrelated
to the radial step), put

$$
 A=\max_t(\|(Cb_t)_1\|+\|(Cb_t)_2\|).
$$

Each harmonic block has pointwise norm one, so
$\langle |Q|\rangle\ge e L/(4\pi N A)$ for $N$ selected cuts
and solid-angle average. On 1513001 $A=0.52484$, giving a lower
bound of $0.06470\,e$. The other history gives zero. No additional
independent measurement enters.

For timelike streams with number density $n$, unit velocity $V$,
mass $m$ and charge $q$, the contributions to null stress and
current magnitude are $mn(k\cdot V)^2$ and $|q|n|k\cdot V|$.
They cannot carry nonzero $Q$ while contributing zero null stress.
Assume calibrated lower bounds $m/|q|\ge m_0>0$,
$|k\cdot V|\ge\zeta>0$ and nonnegative remaining null stress.
Then with common $R$ and $w\le R$, the **additional term** in the
optical inequality for the mean slope loss on 1513001 is at least

$$
 \frac{\kappa m_0\zeta}{2R}\langle|Q|\rangle
 \ \ge\ 0.03235\,\kappa m_0\zeta e/R .
$$

This follows by summing absolute contributions before applying
the triangle inequality. It is a conditional lower bound in the
same shear-free flux calibration. With shear the mapping and the
optical coefficient need their own distortion bounds. The
field-only examples saturate the radial stress at every point.
They leave no room for such additional massive carriers at fixed
geometry and field.

## The comparison to reserve

An observer would need independently identified directions and
ranges to a source of known transverse shape, or a proved substitute,
along with a calibrated clock, flux conversion, endpoint flux,
material source and stress response. Compare angular sizes **and
axis orientation** with a separate foreground flux reading.
Changing the measured field direction should rotate the predicted
distortion under the stated front assumptions. A surface-only
account, changing endpoint term and unrelated source remain open.
A second receiver confirming the same journal adds no second ray.
No reconstruction of expansion, physical gravity, or a particle
spectrum follows from these two histories alone.
