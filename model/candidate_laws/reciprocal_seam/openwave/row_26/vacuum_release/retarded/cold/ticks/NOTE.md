# Does the magnetic ruler predict how fast a clock runs?

The radial reading agrees with the [magnetic shell](../dual/NOTE.md)
to 0.12%. Turning the same instrument by 60° more than doubles the
inferred mass. The radial agreement follows from a shared denominator.
A signal that visits the same faces provides an independent test.

[Design](DESIGN.md) · [Rate calculation](compare.py) · [Simulated means](readings.json) · [Signal](flash.py) · [Traces](flash.json) · [Finite algebra](../Cold.lean)

## Define the two hands

Keep the source, paired comparison counts and units of the [cold
test](../NOTE.md). No material tag is needed. Each face pair compares
its reconstructed magnetic difference $X=z_f-z_g$ on fresh copies.
Let $V_j$ be the variance of its $j$th forward difference over free
field comparisons after all drives cease at record $T$. Use separate copies for
each quadrature. No joint measurement of noncommuting records is required.

* For $V_0$ pool the magnetic readings at $T$.
* For $V_1$ record the electric values on each link. The next free
  increment of $z$ is $-L^+C^\top E/(3\kappa)$ up to the constant.
* For $V_2$ the next second difference is $-\Phi(T+1)/(9\kappa)$
  up to the constant by the field recurrence. Only the two flux readings
  are needed.

Here the subscripts count time differences. In the magnetic survey the
subscript on the blank variance counts pitches. The trial rates are
$\omega_0=\sqrt{V_1/V_0}$ and $\omega_1=\sqrt{V_2/V_1}$. They measure
rms change relative to rms size per record. For one frequency $\theta$
both give $2|\sin(\theta/2)|$. On this broadband field they need separate
blank calibrations. Neither counts the ticks of a demonstrated proper
clock. The three blank variances are 0.005035817, 0.002704480 and
0.002011525. The [spectral check](test_rates.py) weights each component
by $(\lambda/9)^j$.

For the source change of $V_j$ replace both magnetic kernels by their
$j$th forward differences before multiplying them. This follows by
applying the linear functional to both factors of the measured covariance
change. The zero-drive means of the transverse differences vanish.
Thus with $e_j=\delta V_j/V_j$, $\delta\log\omega_j=(e_{j+1}-e_j)/2$.
All changes are per unit source work and per unit weak drive rate.

## Rotate the same instrument

Assume for this test a static round interpretation. Let the squared
length changes be $u/R,v/R$ in the radial and transverse directions.
The shell gives $\mu=u/2$. A lapse change $-\mu/R$ would imply
$\mu_{\rm hand}=[\delta\log\omega(55)-\delta\log\omega(42)]/(1/42-1/55)$.

| Hand from adjacent faces | Leading coefficient | Wait 334 | Wait 392 |
|---|---:|---:|---:|
| Magnetic shell | 0.00401342 | 0.00401460 | 0.00401460 |
| First rate, radial | 0.00401342 | 0.00401793 | 0.00401793 |
| First rate, 60° | 0.00945397 | 0.00945756 | 0.00945755 |
| First rate, pooled six directions | 0.00764045 | 0.00764435 | 0.00764435 |
| Second rate, radial | 0 | −0.00000137 | −0.00000137 |

Both regulators give the same distinction. In the plane limit at
fixed order, $e_1=o(1/R)$. Indeed a forward difference of the transverse
kernel multiplies its positive-frequency amplitude by
$e^{i\theta}-1=O(|k|)$. Away from zero lag the smooth sum in the
[magnetic proof](../dual/NOTE.md) now costs $O(R^{-3})$, and there is no
frequency alias. Near zero lag the dyadic bound with three integrations
by parts gives $O(R^{-2})$ for each differenced kernel, again giving
$O(R^{-3})$ in the sum. The same argument with one more difference gives
$O(R^{-5})$ for $e_2$ as in the [local test](../local/NOTE.md).

Consequently the first rate returns half the directional squared length
coefficient. Rotating the pair changes the result from $u/2$ to
$(u+3v)/8$. The second hand eliminates the reused magnetic variance.
The radial agreement alone adds no independent evidence of time dilation.

A check of the smaller terms uses the scaled kernel
$l/f+s(f+it)$ in the [magnetic calculation](../dual/NOTE.md), with
$s=p_\perp-l$. Its first two derivatives are
$t l/f^3+s(i-t/f)$ and $3l/f^5-(2l+s)/f^3$. Integrate the imaginary
part of each square using the same common regulator as for the pole.
The even powers give
$\int_0^\infty\Im f^{-2n}\,dt=\pi\binom{2n-2}{n-1}/(2\cdot4^{n-1})$
by differentiating the simple pole. The cross term with $i$ in the
first derivative integrates to $-2s(l+s)$ by the endpoint differences
of $1/f$ and $f$. The integrals are therefore
$-\pi l^2/16+(\pi/2-2)s(l+s)$ and
$\pi(27l^2/256-3ls/16+3s^2/16)$. Average the six source axes. With
$H$ the magnetic coefficient before its angular factor and $\alpha$
the angle of the queried pair to the radial direction, this gives

$$
 e_j\sim H\frac{V_0}{V_j}\frac{c^{2j}}{R^{1+2j}}
 (a_j\cos^2\alpha+b_j\sin^2\alpha),\qquad
 (a_1,b_1)=(-1/8,1-4/\pi),\quad(a_2,b_2)=(123/128,3/8).
$$

The fine-grid differences from these terms stay below 0.163% and
0.384% respectively across both waits, all 14 radii and all three
angular comparisons.

## A separate marked signal

At the same end of the preparation park matter and launch opposite unit
electric circulations on copies from radius 42. Read half the magnetic
difference at 55 and on either side. The driven background cancels
**for each source separately**. On the regular chart the first difference
is $-L e_{42}/3$ at comparison one and subsequent values obey
$B_{n+1}=2B_n-B_{n-1}-LB_n/9$. This is exact by linearity of the field
step, including for means in arbitrary incoming radiation. The code
propagates the difference directly. It is unchanged by either source sign,
rate or the incoming mean. There is no precision threshold in this identity.

The first nonzero central value is $1/(3\cdot9^{12})$ at 13, since just
one shortest path reaches the centre of the array. The largest magnitude
through 39 is at 37. Moving the receiver one pitch out moves that peak
to 39. Translating both ends by three vertical spacings gives an off-axis
path with exactly the same trace. The two flanking faces at offsets
$\pm(-1,2)$ in lattice coordinates see equal signals by reflection.
Moving just the emitter by one such spacing gives a maximum difference
0.02501. The controls check timing and asymmetry. These coarse peaks
alone would not resolve the small shifts predicted by a weak metric.

## A common light cone would give a contradiction

Use the long-wave branch in the same observer labels and schedule. Its
speed is unchanged in every direction since the entire marked response
above is unchanged. This statement concerns a free pilot with no
material contacts during propagation. Under a common static metric with
zero shift, assume paired counts give one common time coordinate up to a
source-independent scale. The paired counts alone do not imply this. Write the lapse variation relative to infinity as $\nu/R$.
The fractional radial travel-time change per pitch in those labels
would be $(u/2-\nu)/R$ to first order by the null condition. Thus

$$
 \underbrace{u/2-\nu=0}_{\text{unchanged radial pilot}},\qquad
 \underbrace{\mu=u/2}_{\text{round proper shell}},\qquad
 \underbrace{\nu=-\mu}_{\text{ordinary positive static mass}}
 \quad\Longrightarrow\quad \mu=0 .
$$

Even without the last equality, matching the oblique cone as well
requires $u=v$. The [Lean inequalities](../Cold.lean) show that the
three radial coefficient errors together must cover at least $2\mu$.
At the predicted positive shell value that is 0.0080268 per unit
source contrast. This is a test of the joint interpretation. The field
calculation supplies no independent proof of a three-dimensional
proper volume, a static identification of the face observers or a common
physical clock. A different signal carried by active matter or a
different correspondence between the records and rest observers would
need its own prediction and checks.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.ticks
python -B -m "$p.compare" --verify
python -B -m "$p.flash" --verify
~~~
