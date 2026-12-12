# Can a charge comparison and an echo set the scale?

[Two interiors](exterior/README.md) storing 722 and zero units give identical histories for the specified exterior instruments. A different storage circuit gives an outside response.

[Four local hands](beam/flight/README.md) rule out using first counts as exact static light intervals. An [equal-work control](beam/range/README.md) delays a first arrival with the same launch readings.

[Two turns](beam/README.md) distinguish electrical directions at 38077. A [second tagged reply](echo/spectrum/README.md) at 77348–77458 takes four comparisons. Neither test supplies the physical angular calibration.

Calibrated [oblique returns](local/FLIGHT.md) would let one observer predict both Λ and the charging work without an outer clock. [Two distinguishable electrical changes](echo/direction/README.md) leave the polar angles open.

A [timed reply](echo/README.md) and [isolated action](tick/README.md) on the same preparation permit a [test with two clocks](local/README.md). A [single clock with four intervals](front/PROOF.md) can also identify Λ under explicit geometric premises. The [measured surfaces](front/README.md) around observer 0 fail that test.

[Three disjoint exchanges](cuts/README.md) separate one charge without adding a wave. The [fourth work test](layers/README.md) rules out one equally spaced shell interpretation. A [second stationary clock](clocks/README.md) can replace the radius survey under an additional bound.

**One upper bound can force both the scale and the interior curvature.**
Stationary observers compare the work of charging two spherical shells
with the light time between them. They need a radius ratio and one
clock ratio. They can leave the absolute area and the horizon location
unknown. The [catalogue turns](../catalogue/README.md) give a concrete
target for this test. The existing circuits measure a different work.

[Scalar inequalities in Lean](Capacitor.lean) · [Catalogue calculation and controls](test_capacitor.py) · [Angular comparison](../area/README.md)

## The comparison

Assume the [regular static spherical reconstruction](../../vacuum_identity/README.md)
through the outer station, with nonnegative radial and angular null
Ricci contractions. In units $c=\hbar=1$ use the central proper time
$t$ and areal radius $r$,

$$ds^2=-q^2dt^2+dr^2/U^2+r^2dΩ^2,\qquad q(0)=U(0)=1,\quad q,U>0.$$

The outer clock has measured rate $0<q_b<1$ relative to observer 0
at the regular centre. Set $b=\sqrt{1-q_b^2}$. Determine $a/b$ from
the ratio of the two shell radii, $0<a<b$. This defines coordinates
$r=Rx$ with an unknown positive scale $R$. It assumes no lapse profile
between the stations. Using the colour readings requires independent
evidence that their area ratio and normalized gap give these comparisons.

On matched copies with the same geometry and stationary apparatus measure

* **W**, the electric energy in a spherical capacitor charged to $+Q,-Q$,
  referred to the central clock. Use the reversible charging work with
  supports, self costs and changes in other fields removed. Require a
  radial vacuum Maxwell field between the shells and zero added field
  elsewhere. Take the test-field limit or control backreaction.
* **T**, half a prompt radial echo between the two shells, also referred
  to the central clock. Remove reflector and emission delays. A stationary
  clock at the outer endpoint can measure the round trip and divide by
  $2q_b$. Use the unperturbed light paths.

Write $\gamma=Q^2/(8π)$ in rationalized units. Calibrate the charge
and energy or time units independently. Put

$$
 H=1/a-1/b,\quad L=\operatorname{atanh} b-\operatorname{atanh} a,
 \quad d=b/a-1,\quad c_* = q_b^2-2d .
$$

For $c_*>0$ the sufficient threshold is

$$
 \frac{WT}{\gamma}\le HL
 \quad\Longrightarrow\quad
 R=\frac{\gamma H}{W}=\frac{T}{L},\qquad
 \Lambda_{\rm eff}=\frac{3}{R^2}.
$$

The conclusion concerns the sampled ball through $b$. Identification
with the late vacuum term needs the [common stress reference](../../volume_readout/VACUUM.md).
An extension to a horizon would need separate evidence. The test uses
no area-per-cell proposal.

## Why the upper bound suffices

Let $g=q/U$. A stationary local observer sees field $Q/(4πr^2)$ and
energy density half its square. Multiply by $4πr^2dr/U$ and by the
redshift $q$ to obtain the central energy. Radial null propagation
gives $dt=dr/(qU)$. Thus

$$
 W=\frac{\gamma}{R}\int_a^b\frac{g(x)}{x^2}\,dx,
 \qquad T=R\int_a^b\frac{g(x)}{q(x)^2}\,dx.
$$

Use $x$ derivatives and write $D=1-U^2+xU^2q'/q$,
$J=xgD$. The [null Ricci identities](../../vacuum_identity/README.md#boundary-identity)
give $g'\ge0$, $J'\ge xg'$ and $J(0)=0$. Integration yields

$$
 g(x)(1-D(x))\le \frac1x\int_0^x g(t)dt
 \le \frac1b\int_0^b g(t)dt\le G,
 \qquad G=\frac1H\int_a^b\frac{g(t)}{t^2}dt\ge1.
$$

For the last comparison, the mean through $b$ is at most
$g(a)+b\int_a^b(g(t)-g(a))dt/t^2=g(a)+d(G-g(a))\le G$,
since $c_*>0$ implies $d<1$.

Now $(q^2/x^2)'=2g^2(D-1)/x^3$. Integrating inward from $b$
and setting $z=x/b$ gives, on $[a,b]$,

$$
 q^2(x)\le z^2q_b^2+2G x^2\int_x^b g(t)\frac{dt}{t^3}
 \le z^2q_b^2+G(1-z^2)+2G(G-1)zd .
$$

Indeed the part with $g-1$ uses $1/t\le1/x$ and
$\int_a^b (g-1)dt/t^2=(G-1)H$. The last expression is bounded by

$$
 G^2(1-x^2)-G(G-1)c_*
 \le G\,[G-(G-1)c_*] (1-x^2).
$$

The first gap is $(G-1)[z^2q_b^2+G(1-z^2)(1-q_b^2)+2G(1-z)d]$.
Since $g\ge1$, substitution into the time integral gives

$$
 m=\frac{WT}{\gamma HL}\ge\frac{G}{G-(G-1)c_*}\ge1.
$$

Hence $m\le1$ forces $G=m=1$. Monotonicity and regularity then give
$g=1$ through $b$. Equality in the integral of continuous positive
functions requires $q^2=1-x^2$ on the whole annulus. There $D=0$.
The nondecreasing $J$ must therefore vanish all the way to the centre.
With $U=q$ and $D=0$, $(q^2-1)/x^2$ is constant. The measured outer
lapse fixes that constant to −1, giving the claimed curvature.

**Finite precision.** A strict upper bound below one rejects the joint
assumptions. If $m\le M$ and $1-M+Mc_*>0$, then
$1\le G\le Mc_* /(1-M+Mc_*)$ and $R=\gamma HG/W$.
Use worst-case bounds on the calibrated inputs including the positive
margin. A near-equality bounds this scale without certifying constant
pointwise curvature. [Lean](Capacitor.lean) checks the envelope and
scalar inferences, with the geometric and integral steps given above.

**Control.** Keep $q^2=1-x^2$ but take $g=1+x^2$, $U=q/g$.
Then $J=x(g-1/g)$ and $J'-xg'=g-1/g+xg'/g^2\ge0$.
Both null signs and the same shell ratios hold. Yet $G=1+ab$ and
$T/R=2L-(b-a)$, giving $m=1.392962$ at the settings below.
The work and echo together separate these geometries.

## The Level 202 prediction and the available work

Use the oscillation cosine $C$ from the first three signed sums on
each [catalogue pair](../catalogue/README.md). Test the *proposed*
radius labels $x^2=(1-C)/2$ and squared lapse $1-x^2$. The only
archived inputs to these signal histories are their openings. The
later turns and opposite circuit work are calculated follow-ups.
Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

| Face pair | Proposed $x^2$ | Circuit costs $W_+,W_-$ | Even cost |
|---|---:|---:|---:|
| [77348–77458](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0) | 1/6 | 5/2, 7/2 | 3 |
| [38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 7/36 | 3, 4 | 7/2 |
| [16875240–16875241](../catalogue/unequal/README.md) | 7/36 | 10, 11 | 21/2 |

For $a^2=1/6$, $b^2=7/36$ one obtains $q_b^2=29/36$,
$c_*=0.645309$, $H=0.181702905$, $L=0.0399127441$ and the
**equality prediction $WT/\gamma=0.0072522615434$**. For illustration,
calling a single field step $T=1/3$ would require capacitor work
$W=0.02175678463\,\gamma$. With a full elementary charge,
$\gamma=\alpha/2$ and an illustrative $\alpha=1/137.036$, that is
**0.00007938346** in reciprocal field-time units. These two unit
identifications are supplied controls.

The actual even circuit cost is $(W_++W_-)/2$. The opposite
[closed writes](../../../row_26/catalogue_source/README.md)
cancel the background cross term and measure the squared norm of a
circulation. They restore the stocks and leave zero added divergence
at every owner. In particular the last two circuits triple that cost
at the same proposed outer radius. No charged shells, inter-shell
echo, or central calibration were recorded. Equating any of these costs
and one update directly with the required capacitor and echo would fail
the equality prediction. The comparison makes no physical assignment
of the faces to shells and leaves OW-28 open.

Run from the research repository root. The Python check reads the
existing receipts, recovers the three radii and prices and checks both
analytic controls by separate numerical integration.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor
python3 -B "$d/test_capacitor.py"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Capacitor.lean")
~~~
