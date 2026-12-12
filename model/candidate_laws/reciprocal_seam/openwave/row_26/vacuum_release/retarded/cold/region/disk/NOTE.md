# Weighing a circulation with two disks or three clock readings

**For a compact free pulse on the regular plane the regional entropy slope has the required energy coefficient.** Neighbours share internal electric differences and magnetic fluxes. The centre's magnetic history gives the same answer in the radial wave limit. Two disk sizes remove the unknown spatial moment. One disk at three times gives an independent check.

The source is a freely spreading circulation. This result identifies a regional modular energy for that preparation. It supplies neither the mass of a stationary body nor the change of proper area at fixed proper volume.

[Disk replay](read.py) · [Results](readings.json) · [Checks](test_disk.py) · [Finite algebra in Lean](Disk.lean) · [Interval derivation](../../source/diamond/line/NOTE.md) · [Rim controls](../rim/NOTE.md) · [All compact streams](SUPPORT.md)

## What the neighbours measure

Take the [c2–c5 construction](../../../../../../../SPEC.md) on a periodic triangular face chart with one field step per paired comparison. Length is in face pitches. Set $h=1/3$, $\kappa=18$, $c=1/\sqrt6$. Keep the material stationary with all exchanges off. A source adds either sign of a compact electric circulation with probabilities $p/2$ and otherwise does nothing. The field advances freely. The disk observers receive no preparation label. The source reports its label on separate copies for a work calibration. Include every trial. These are commissioned simulations and ideal mean readings.

Work in a sector with no net charge or harmonic shift. Write the electric field as $\sqrt\kappa\,Cz$ where $C$ is the oriented edge by face matrix and $P=\Phi/\sqrt\kappa$. Only differences of $z$ are accessible. Put $q=z-hP/2$. A neighbour's electric difference corrected by half a step of flux difference measures a $q$ difference. Paths internal to a disk suffice to compare any two of its addresses. On separate copies measure the $P$ readings and polarized covariances. This is a quantum record algebra. A histogram of magnetic reports alone lacks the conjugate comparisons.

At the electric midpoint the extra stream is $q=f$ with zero shift of $P$. Put $H=C^\top C$. The conserved quadratic work in action units per comparison is
$$
 E_*=\frac{h}{2} f^\top H f=\frac16\sum_{\langle ij\rangle}(f_i-f_j)^2 .
$$
Owners count each seam once. The mean excess work is $pE_*$. The alternatives have the same cost and opposite field means. If observers receive the sign and blank label, each conditional record has the blank entropy. Losing the label matters.

* **Disk preparation.** At $d^2=x^2+xy+y^2$ take $f=(1-d^2/s^2)_+^{m-1/2}$ with $m=3,4$. These are the electric profiles of the smooth time pulses in the wave limit, up to amplitude and scale.
* **Line preparation.** Apply the even pulse of half-width $s$ comparisons to one central face. Its stream is $\sqrt{s/\kappa}\sum_n(1-n^2/s^2)_+^m T_{|n|}(I-H/18)e_0$, with $T_j$ the Chebyshev polynomial. The [line experiment](../../source/diamond/line/NOTE.md) also treats two faces. The preparations differ on finite charts. This pulse has limiting radius $cs$, smaller than the disk profile at the same $s$.
* **Control.** Put the stream on one face, keeping the same blank, instrument and work calibration. This retains short wavelengths even at large survey radius.

The real loop preparations are supplied. The line experiment gives an integer multiple construction for rational weights. No archived sphere trajectory enters.

## A local calculation without an exterior reference

On nonconstant modes the blank covariances are
$$
 X_0=\frac12\sqrt{(I-H/36)/H},\qquad Y_0=(4X_0)^{-1},\qquad
 \operatorname{Cov}_{\mathrm{sym}}(q,P)=0 .
$$
This follows by completing the square in the conserved quadratic form. The commutator of a $q$ difference with $P_j$ is $i$ times the corresponding difference of Kronecker deltas. Choose one reference face and compare every other face to it. Use their conjugate fluxes. The total disk flux commutes with these readings and is itself accessible. Condition the flux covariance on this total by its Schur complement. Both at the midpoint and one comparison to either side, the total flux shift inside the disk vanishes. The central distribution has zero entropy change.

The six rotations and six reflections preserving the disk split the Gaussian blank into independent sectors. All displacements in this experiment belong to the invariant sector. It suffices to average $q$ over each orbit and **sum** $P$ there. Each difference of means and its conjugate still have unit commutator. The [small chart check](test_disk.py) retains every face, uses an orthonormal basis of differences and includes the mixed covariance.

Let $X,Y$ be the conditional canonical blocks and $f_0,g_0$ the two displacement columns in these coordinates. The [first-law argument](../../source/diamond/line/NOTE.md) gives the right derivative $S'_R$ of the entropy with respect to $p$ at zero. At a faithful finite thermal blank it is the change of the quadratic modular expectation. Thus it equals the derivative for a centred Gaussian random displacement with the same covariance increment. The blank symplectic eigenvalues are the square roots of the eigenvalues of $XY$. Differentiating the sum of the thermal entropies gives
$$
 S'_R=f_0^\top Y D(XY) f_0+g_0^\top D(XY)Xg_0,\qquad
 D(u)=\frac{\log[(2\sqrt u+1)/(2\sqrt u-1)]}{2\sqrt u}.
$$
The mixed block gives zero at first order by momentum reversal. At one step on either side of the midpoint, before taking differences and sums, the displacements are $(f-Hf/18,\mp Hf/3)$. The temporal second difference uses both sides. The source may be prepared at the first of the three readings by the inverse free step.

## Why the time record can measure a disk

Take the wave scaling of the regular plane in the [interval derivation](../../source/diamond/line/NOTE.md), with smooth comparisons strictly inside the disk. Write $\chi$ for the circulation field, $\Pi=\partial_t\chi$ and $B(t)=\kappa_0\Pi(t,0)$ for the central magnetic report. The derivative algebra of a disk of radius $R$ contains $\Pi(\psi)+\chi(\zeta)$ for compact smooth tests there, with $\int\zeta=0$. Indeed the flux is local and the electric reports measure gradients. For radial zero-mean $\zeta$, the smearing vector with radial component $r^{-1}\int_0^r u\zeta(u)\,du$ is smooth and compact, with divergence $\zeta$.

For a radial smearing $v$ put $Pv(x)=\int_{\mathbb R}v(x,y)\,dy$. To obtain both radial reports from the central history choose a time test with even and odd parts
$$
 f_e(t)=c\,P\psi(ct)/\kappa_0,\qquad
 f_o'(t)=-c\,P\zeta(ct)/\kappa_0 .
$$
The integral condition makes the odd primitive compact. In the wave equation the coefficients multiplying the initial $\Pi$ and $\chi$ in $B(t)$ are proportional to $\cos(c|k|t)$ and $-c|k|\sin(c|k|t)$. Integrate by parts in the odd term. The one-dimensional Fourier transform of $Pv$ equals the spatial Fourier transform of $v$ on the corresponding axis. Rotation gives all wave numbers. Thus $B(f)=\Pi(\psi)+\chi(\zeta)$ using only $|t|<R/c$.

Conversely, every smooth even compact line profile $w$ is such a projection. The inverse is $v(r)=-\int_r^\infty w'(x)\,dx/(\pi\sqrt{x^2-r^2})$. Substituting $x=\sqrt{r^2+y^2}$ proves smoothness at the origin since $w'(x)/x$ is smooth and even. Projecting back and integrating in polar coordinates gives $w$ directly. The derivative of an odd compact time test gives zero total spatial integral. Hence the two algebras agree on the radial channel. The Gaussian reference separates this channel from all angular modes. A radial displacement changes only that factor. There is no assumption that a time line generates the entire nonradial disk.

This argument identifies the smooth limiting comparisons. The large-chart calculation below separately treats the sharp edge and central flux. No uniform convergence of all finite entropies or identification of a sharp continuum boundary operator is assumed.

## A prediction at three times

Let $E$ be the continuum energy in the same clock, $J=\int r^2 T_{00}\,d^2x$ at the electric midpoint, and $s_R=c S'_R/\pi$. For a smooth even central pulse with both its original and shifted support inside the comparison window, the [line moment formula](../../source/diamond/line/NOTE.md) gives
$$
 s_R(t)=RE-(J+c^2 t^2 E)/R .
$$
Translation multiplies the time Fourier transform by a phase, so the squared transform derivative picks up $t^2$ times its original power. More generally a term linear in $t$ cancels between the two offsets. It follows that
$$
 \boxed{\displaystyle
 E=\frac{b s_b(0)-a s_a(0)}{b^2-a^2}
  =\frac{R[2s_R(0)-s_R(-t)-s_R(t)]}{2c^2t^2}} .
$$
Both estimates use the same preparation. The [Lean identities](Disk.lean) propagate additive response errors through the numerators.

There is an independent continuum check. In units with $c=1$ the Maxwell disk generator of [Casini and Saba, Eq. (3.15)](https://arxiv.org/pdf/2612.09766#page=12) has the local ball weight plus two excess terms. For a radial stream the angular electric term vanishes. The magnetic term makes the moment
$$
 J_{\rm eff}(t)=\int r^2 T_{00}(t)\,d^2x+
 \frac{1}{4\pi}\int_0^R Q_r(t)^2\,\frac{dr}{r},\qquad
 Q_r(t)=\int_{|x|<r}\Pi(t,x)\,d^2x .
$$
For compact fields of zero total flux, $Q_r$ vanishes beyond the support and $\dot Q_r=2\pi r\partial_r\chi$. The second derivative of the first integral is twice the integrated spatial stress trace, $2\int\Pi^2$. Differentiating the second term twice and integrating by parts adds $\int(|\nabla\chi|^2-\Pi^2)$. The sum gives $2E$, including at the midpoint where the trace itself vanishes. This explains why a calculation using only the instantaneous canonical stress misses the three-time result.

For a compact nonradial displacement the extra angular term of that equation also has a fixed integral times $1/R$ once the entire packet is inside. With zero net magnetic flux the same is true of the flux term. Both therefore cancel from the two-radius numerator. This extension uses the continuum Maxwell result. The [full-support check](SUPPORT.md) tests the finite lattice directly, without assuming that modular generator.

## Finite results and resolution

Use the area-equivalent radius $\sqrt{n\sqrt3/(2\pi)}$ of $n$ faces inside each nominal cut. This is a chart calibration. The files also give the paired result using the cut label itself. The table gives the range for $m=3,4$ on the period-384 chart. Each pair uses $s$ one pitch below the smaller cut. The time test uses the **smaller** disk and offsets of one comparison. All entries are ratios to the local electric work $E_*$.

| Cuts | Disk profile, two radii | Disk profile, three times | Time pulse, two radii |
|---|---:|---:|---:|
| 6, 12 | 1.015–1.018 | 0.905–0.913 | 1.103–1.117 |
| 8, 16 | 1.008–1.011 | 0.970–0.982 | 1.046–1.067 |
| 10, 20 | 1.006–1.008 | 0.978–0.985 | 1.033–1.037 |
| 12, 20 | 1.005–1.007 | 0.979–0.985 | 1.022–1.026 |
| 16, 20 | 1.003–1.005 | 0.986–0.992 | 1.014–1.017 |

The one-face control gives paired ratios 1.144–1.150 and time ratios 0.244–0.268 on the smaller disks. The [separate frequency calibration](SUPPORT.md) explains much of the first discrepancy. A change from 192 to 384 in the period changes some ratios by several percent. The periods test numerical and finite-size effects separately from the analytic wave argument.

The calculation uses 160 decimal digits. For the 1,459-face disk the smallest occupation in the invariant sector is about $4.0\times10^{-69}$ on the larger chart. Treating ordinary double precision eigenvalues as reliable occupations fails here. The numerical intervals assume the exact c5 calibration. They give no finite-shot precision estimate. Observers would need to qualify the calibration and measurement errors before inferring entropy from a finite number of trials.

The [two-radius implication](../../../../../../experiments/modular_monopole/README.md) also needs proper geometry, fixed-volume stationarity, boundary stress and the identification of release records with the predicted acceleration. Neither this disk nor its central history supplies those hypotheses. The time dependence excludes treating the prepared circulation as a stationary mass solely because its current vanishes at the midpoint.

## Replay

Use Python 3 with NumPy, SciPy and python-flint 0.9.0. From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk
python3 -B -W error -m "$p.read" --verify
python3 -B -W error -m "$p.calibrate" --verify
python3 -B -W error -m "$p.support" --verify
python3 -B -W error -m "$p.support" --verify --wider
~~~
