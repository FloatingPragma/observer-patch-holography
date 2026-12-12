# What does a broad probe measure?

Both probes accelerate inward in the source comparison. At the widest
setting their recoil inertias differ by about 2%, yet one acceleration
is 8.47 times the other. Taking the change of opening work as a static
potential predicts motion **outward**. The opposite signs persist in
the broad limit.

A second comparison asks how long the observers judge one step to be.
It transfers well from one charge to the other. Its leading effect on
a round fixed-volume survey cancels. Compare the [magnetic survey](dual/NOTE.md),
which uses different records.

On a [stationary source family](source/NOTE.md), a local charge kick
predicts the pooled magnetic shell response within 0.055% at both waits.
The [two rates and the marked signal](ticks/NOTE.md) test whether this
can be the proper geometry of the same observers.

## What A and B do

These are prospective simulated means on the regular Reciprocal Seam
chart. Use the [declared field, schedule, quantization and vacuum](../../../../../SPEC.md#declared-construction)
with no extra linear phase. A and B use paired local comparison numbers.
Exchange exposure at release is a separate hand. Distances are in face pitches.

* A uses the neutral two-order source and twelve settings in the
  [retarded comparison](../ASYMPTOTIC.md#the-measured-comparison).
  Its contact exchanges a lower and a colour. Measure higher minus lower
  opening work by odd parity on fresh copies. The gap is $F_4=0.96051418$.
  Use the same smooth start at band 32. Write $\delta$ for the derivative
  at zero source rate of the high-minus-low difference **divided by the
  source gap**. Never divide by the number of appointments.
* At B one tag of charge $p=-3$ or $+1$ has positive normalized amplitudes
  $\psi(x)\propto(1-|x|^2/w^2)_+^3$ on both sublattices. Its three companions
  have charges $(1,1,1)$ or $(-3,1,1)$ respectively. Park them at $v_i+8b_i$
  for $i=0,2,4$, outside the two-hop neighbourhood. Other owners carry
  upper singles. Give each joint assignment its minimum electric field.
  Calibrate isolated phase differences on copies with equal endpoint
  amplitudes. Repeat with A present, cancel those isolated phases and use
  the [finite kick scan](../RECOIL.md) to stop the mean across settings,
  before examining motion.
* Read work on every contact incident to the support using separate copies.
  Open the tag contacts together with the field parked. Keep every landing.
  Compare with [one more free field step](free_step/NOTE.md) at the original
  stopping kick. The two readings have different units.

## Two predictions from different observations

Let $P$ be a face centre relative to B, $b_j$ one of the six unit face
directions, $v_j=(b_j+b_{j+1})/3$ and $\psi_j=\psi(P+v_j)$. Use the weights
$w_1=\psi_{j-1}\psi_j/2$ and $w_2=\psi_{j-1}\psi_{j+1}$ for steps $d_1,d_2$
between the indicated endpoints. Each edge occurs twice, each two-step
pair once. Set $F_1=F_4^{p^2/16}$ and $F_2=F_1^3$.

Write the joint cross price as $V_0+\sigma u+\tau v+\sigma\tau J_L$,
with plus signs for lower first at A and tag first at B. For a path with
visibility $F$, use $\beta=2Tv$, $\alpha=2su$, and $x+iy=-4pH(T-s)$ from the
[ordered product](../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel).
The two quadratures at zero kick are the averages over A of

$$
 Z=F e^{i\beta}\cos(2TJ_L),\qquad
 \delta Z=-2F e^{i\beta}\sum_s f_s \sin y
 (\sinh x\cos\alpha-i\cosh x\sin\alpha).
$$

Here $f_s$ is the scheduled exposure per unit rate. A kick multiplies $Z$
by $e^{ik\cdot d}$ and adds $i(\delta k\cdot d)Z$ before rotating the
derivative. Use the work minimum near zero, with positive Hessian $B$,
so $\delta k=-B^{-1}\nabla_k\delta W$ with the derivative on the right
taken at fixed kick. With the adjusted quadratures the records give

$$
 W=3/2-\sum w_1\Re Z_1,\quad B=\nabla_k^2 W,\qquad
 \delta a=\tfrac12\sum w_2 v_j\Re\delta Z_2.
$$

The diagonal acceleration cancels because all three displacements at each
site sum to zero. For a distinct pair sharing a landing the two leg
amplitudes contribute $1/4$ and twice the landing minus the two starts
is $v_j$. Both orders contribute. An [independent test](test_cold.py)
uses the full position matrix with arbitrary link phases. Test the
hypothesis that $W$ is a radial static potential by measuring
$-B_{rr}[\delta W(R+1)-\delta W(R-1)]/2$ on other copies.

At $R=55,T=392,w=5.25$ the [fine calculation](readings.json) gives

| Tag | Inverse radial mobility | Inward acceleration change | Outward prediction from work |
|---|---:|---:|---:|
| Lower | 4.197 | 6.4583 × 10⁻⁸ | 6.7833 × 10⁻⁸ |
| Colour | 4.113 | 7.6229 × 10⁻⁹ | 7.8425 × 10⁻⁹ |

The signs hold for all 24 combinations of the two charges, three widths,
two spacings (42 and 55) and two waits (334 and 392) on both regulators.
The analytic expressions below each agree within 0.24% on the finer
calculation. The normalized ratios differ by less than 0.106% between
regulators. Those checks estimate numerical sensitivity only.

## Why the limit keeps both signs

Take the derivative first, send $R$ to infinity in the stated flat part
of the window for each fixed packet, then broaden the packet, moving the
companions out beyond its two-hop neighbourhood at each new width.
With radial unit vector $N$ and the retarded constants $K,c$, set

$$
 J=\frac{16p^2\pi K^2}{8cR},\quad A=\sum w_1,\quad S=\sum w_2,\quad
 D=\sum w_2 P\cdot v_j,\quad L=S-6D .
$$

The [first differences](../ASYMPTOTIC.md#4-first-differences-of-the-front)
apply to finitely many translated paths. The [rest correction](../RECOIL.md)
is lower order since the mean source has zero dipole, each probe word is
neutral and the isolated phases are compensated. The one-bond change is
$-2F_1 J(b_j\cdot N)^2$ to leading order. Opposite settings cancel the
first midpoint terms. The six-direction average gives
$B_{rr}=F_1 A/6+o(1)$ and $\delta W=F_1 A J+o(R^{-2})$. The two predictions are

$$
 -B_{rr}\frac{\delta W(R+1)-\delta W(R-1)}2
 =\frac{F_1^2 A^2 J}{6R}+o(R^{-2}),\qquad
 \delta a=-N\frac{F_2 L J}{16R}+o(R^{-2}).
$$

For the second formula, fix a corner $j$. Its total weight is $S/6$.
By reflection its weighted mean offset is $t v_j$, with $t=3D/S$. In the
first difference only this mean matters. Put $X=\sqrt3 v_j\cdot N$.
The [unshifted corner](../ASYMPTOTIC.md#5-the-released-probe) contributes
$\sqrt3 X(3X^2-5/2)/4$. Translating both midpoints adds
$t\sqrt3 X(3X^2/2-1)$ by differentiating $(3/2)X^2/R$ along $v_j$ and
removing $-1/R^2$. Summing against $v_j$ gives $-3(1-2t)N/16$, since
$\sum X^2=3$, $\sum X^4=9/4$ and the transverse terms cancel. Thus the
six-site coefficient is multiplied by $S(1-2t)=L$.
[Lean](Cold.lean) checks the moment reduction, sign identity and shell
algebra. The kernel analysis and the physical interpretation are separate.

| Width | Occupied owners | A | L |
|---:|---:|---:|---:|
| 1 | 6 | 1 | 1 |
| 2.25 | 36 | 1.30649 | 3.96613 |
| 5.25 | 204 | 1.46236 | 5.55876 |
| Broad limit | | 3/2 | 6 |

Indeed the translated normalized amplitudes approach each other in norm.
Counting neighbours gives $A\to3/2$ and $S\to3$. The two-step product is
even about its midpoint coordinate $P+v_j/2=0$ in the continuum. In
coordinates divided by $w$, the integrals and first moments are approximated
with error $O(w^{-2})$ using centred fundamental cells and the uniformly
bounded second derivatives of the compact cap products. Restoring the
length factor $w$ leaves a vanishing midpoint error. Thus $D\to-1/2$.
The signed ratio of the actual acceleration to the work prediction tends
to $-F_1$. This identifies the failure of a static-potential reading of
the terminal work, including for long waves.

## A step length from the same comparisons

Pool the two quadratures with a common phase convention. At the central
face use $d_{\rm vis}^2=\log|Z|/(3\log F_1)$, calibrated on the isolated
one-hop reading. The isolated squared lengths are $1/3,1$. At zero drive
with A present use $\delta d^2_{\rm vis}=\Re(\delta Z/Z)/(3\log F_1)$.
Inverting the three opposite single-bond averages for the lower gives a
tensor $h$. Predict $d^\top h d$ for the two-step paths and the other charge.
The material step is perpendicular to the dual face direction. For either
path $(\sum b\cdot N)^2=3(d\cdot N^\perp)^2$, giving

$$
 h=\frac{H_0}{R}(I-NN^\top)+o(R^{-1}),\qquad
 H_0=\frac{2JR}{-\log F_1}=0.05309679 .
$$

The charge cancels. Across 14 radii and both waits on both regulators,
the [withheld charge test](test_cold.py) using only the lower to predict
the colour differs by less than 0.0116% and 0.0425% of $H_0/R$ for the
opposite one- and two-step averages respectively. The [replay](ruler.json)
also fits both charges separately.

Even granting a round three-dimensional continuation with equal transverse
components, the [two-radius projection](../../../operational_coarea/rotating_rim/return_area/lapse/NOTE.md)
in these units gives

$$
 \mu=\frac{\int_a^b r^2(h_{rr}+2h_{tt})\,dr-[r^3h_{tt}]_a^b}{b^2-a^2}.
$$

For $(h_{rr},h_{tt})=(u,v)/r$ only $u/2$ survives, even with trapezoids.
Here the leading answer is zero. The angular change alone is a radial
shift by $H_0/2$ per unit perturbation. For proportional radii the uniform
little-oh contributes $o(1)$. Finite fine-grid values at 42 and 55 range
from −0.00001568 to +0.00000709. Adding $0.002/r$ radially returns an
extra 0.001. Neither this sensitivity nor the transfer to another charge
establishes the missing transverse dimension or a proper-area calibration.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold
python -B -m "$p.measure" --verify
python -B -m "$p.ruler" --verify
python -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
