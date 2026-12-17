# A second metric with the same central prediction

[Comparison plan](PHASE_PLAN.md) · [Clock and transfer](transverse.json) · [Metric and reader](envelope.py) · [Tests](test_envelope.py) · [Signed response](REGION.md)

**2b · Exact conditional result.** There is a local conformal metric with positive cosmological constant and positive null radiation. Its first curvature variation at the common origin agrees with all the [sharp angular comparisons](README.md). At a displaced event the two constructions disagree by more than a factor of two. This is an alternative effective dictionary. No observation here shows that observers use its extra family of phase comparisons.

The [earlier classification of conformally flat pure radiation solutions](https://utf.mff.cuni.cz/~podolsky/2009/conflatpure.pdf#page=6) includes positive cosmological constant. The argument below constructs and verifies a local example directly. Pure radiation denotes a rank-one null stress. Identifying electromagnetism would require further field equations and measurements.

## The observer comparison

Use an already calibrated [background](../scopes/OVERLAP.md). Measure lengths in units of its radius $a$. The coordinates
$$
 X=(t,\mathbf x,s),\quad
 t=N_{\mathbf x}\sinh T,\quad s=N_{\mathbf x}\cosh T,\qquad
 N_{\mathbf x}=\sqrt{1-|\mathbf x|^2}
$$
satisfy $X^2=1$ in ambient signature $(-++++)$. $T$ is a comparison of local clocks. The coordinate $t$ supplies no global time. The unit induced metric is $g$. Embed the [six-home bright signal](panel.py) as $U=(3/5,4/5,0,0)$ alongside the spatial unit covectors $Z=(0,0,1,0)$ and $S=(0,0,0,1)$.

Let $\lambda$ be a setting, independent of elapsed time. Use the linear comparison
$$
 A=(\tan\lambda,\sec\lambda\,b),\quad
 b=\frac{Z+S}2+\frac{Z-S}2\cos(\sqrt2\lambda)
                         +\frac{U}{\sqrt2}\sin(\sqrt2\lambda),\qquad
 M(\lambda,X)=A(\lambda)X.
$$
All ambient $A$ entries are covector components. Select the stationary value on the continuous branch through $\lambda=0$ at $O=(0,\mathbf0,1)$. Require $A'X=0$, $D=A''X>0$, and set $F=M(\lambda(X),X)$. A crossing can be read from the sign of the setting derivative. Its inverse slope $1/D$ is the limiting width of $|A'X|<\varepsilon$ divided by $2\varepsilon$, isolating this one crossing. The branch condition matters even when the second derivative is positive.

For $c=\sqrt{1+\alpha^2}$, $P=c-\alpha F>0$, the candidate proper metric is
$$
 \tilde g=a^2g/P^2.
$$
This assigns a scale to a station by an extremum rule. The phase scan, frequency, choice of axis, amplitude and conversion to proper scale are hypotheses. The linear comparisons can be evaluated on the calibrated chart without inputting a curvature tensor.

## The exact implication

The [uniqueness argument](UNIQUE.md) specifies the additional hypotheses that select this envelope. The [one-exposure alternatives](COMPLETION.md) concern the uncorrected local detector and have a different central normalization.

Set $q=A'dX$. The length and speed of $b$ are both one, with $b\cdot b'=0$. Hence $A^2=1$, $(A')^2=0$ and $A\cdot A'=0$. Since $A'X=0$, $q$ is null on the chart. The derivative of the crossing condition is $d\lambda=-q/D$. On the unit hyperboloid $\nabla^2 X=-Xg$ componentwise. Differentiating $F$ therefore gives
$$
 dF=A\,dX,\quad \nabla^2F=-Fg-q\otimes q/D,\quad \Box F=-4F,\quad
 |dF|_g^2=1-F^2 .
$$
Here $\nabla^2$ denotes the Hessian. In four dimensions, substituting the connection difference
$-(\delta^i_jP_k+\delta^i_kP_j-g_{jk}P^i)/P$ gives
$$
 G(\tilde g)+3\tilde g/a^2
 =\frac{2}{P}\nabla^2P+
 g\left[-3-\frac{2\Box P}P+\frac{3(1+|dP|_g^2)}{P^2}\right]
 =\frac{2\alpha}{P D}q\otimes q .
$$
The leftover multiple of $g$ is $3(1+\alpha^2-c^2)/P^2=0$. Changing the constant part of $P$ changes this test. The right side is conserved by the contracted Bianchi identity and is positive null radiation for $\alpha>0$. The mathematical statement identifies the stress a physical source would have to supply, in units of $8\pi G_N$. Assigning that stress to the records by definition would beg the question.

For a $g$-unit timelike observer $n$, the new unit vector is $\tilde n=Pn/a$. The reading is $2\alpha P q(n)^2/(a^2D)$. At $O$, $F=0$, $D=1$ and $q(n)=\gamma+w\cdot u$ with $u=(3/5,4/5,0)$. Setting $\alpha=8\epsilon/(3\pi)$ recovers the [original first derivative](REGION.md) exactly at $O$. This choice matches a normalization. It does not fix the strength in nature.

## Two equal proper ranges

On the transverse line $X=(0,zZ+sS)$, $s=\sqrt{1-z^2}$, follow $\lambda=0$. Then $F=z$, $D=s$. This line is a spacelike geodesic up to reparametrization because the background line is geodesic and the gradient of $P$ there is tangent to it. A constant ambient timelike $n$ in the first three coordinates is tangent to the hyperboloid and transverse to the line. The displayed connection gives parallel transport of $Pn/a$ along it. The observable $Q$ is the ratio of its sourced normal curvature to its central value for the same amplitude,
$$
 Q=\frac{c-\alpha z}{c s},\qquad d\ell=\frac{dz}{s(c-\alpha z)} .
$$
Here $\ell$ is signed proper distance divided by $a$, zero at the centre. For $Y=1/Q$, differentiating gives $Y'=c(\alpha-cz)/(c-\alpha z)$ and $Y''=-Y$. Thus
$$
 Y(\ell)=\cos\ell+\alpha\sin\ell,\qquad
 Y(\ell)+Y(-\ell)=2\cos\ell .
$$
The sum tests the model without fitting $\alpha$. The difference measures it if $\sin\ell\ne0$. Equal **proper** displacements need not have opposite $z$. A physical prediction requires an independent range and an independent normal-curvature or equivalent small-volume measurement for these observers.

## 2a → 2b · Displacing the eleventh comparison

[Level 202 v5 registration](../scopes/README.md#registration), fork 204. The [saved count digest](transverse.json) fixes the two banks before this comparison. At the transverse settings $z=\pm3/4$ the last XY tilt has $w_Z=0$. Use its ten-setting unsigned forecast and two new [AC renewal counts](../skytime/README.md) at zero and positive $z$, keeping the missed opportunities. On each independent renewal, disagreement including a simultaneous tie occurs with probability
$d\,\mathbb E T=\sqrt d$, $d=(1-z^2)/2$. The ratio estimates $s$. Each of $2^{27}$ renewals contributes one bit. Apply Hoeffding half-width $\sqrt{26/(2\cdot2^{27})}$ before taking the ratio. The clock gives $s=0.66155$ in $[0.66081,0.66229]$.

The [signed post-launch reader](experiment.py) independently gives both locations using the same linear operator as in the central test. Average the opposite positions to cancel the dipole and apply the degree-three factor $24s/(16/(3\pi))$ to $H_{\rm even}$ after [deconvolution](REGION.md). This is a local normal derivative in units of $16/(3\pi a^2)$. The numerical reader uses the nominal $s$ of its calibrated geometry. The forecasts use the independent clock interval. The signal is the sharp pair. Both predictions agree at $z=0$.

| Conditional reading at $|z|=3/4$ | Estimate | Simultaneous sampling interval |
|---|---:|---:|
| Ten unsigned filters times the clock ratio | .90796 | [.90534, .91060] |
| Ten unsigned filters divided by the clock ratio | 2.07465 | [2.06865, 2.08066] |
| Signed angular relay | .90832 | [.89405, .92258] |

Use the [same bound](experiment.py) on the combined spatial coefficients. The ten unsigned rates, one spatial contrast and two clock counts require at most $26e^{-26}$ total sampling exception. These are frozen-model uncertainties. This is a follow-up chosen after the central comparison. The two metric interpretations are incompatible on this reader. An independent material or optical measurement of the displaced ruler is absent.

As a separate algebra check [the script](envelope.py) differences the full metric and connection directly at four events and three amplitudes. Largest absolute component discrepancy is $2.63\,10^{-6}$ or less with coordinate step .00016. Adding .02 to $c$ or increasing the phase frequency by 10% gives residual traces −.51335 and −.38719 on the tested noncentral frame. Neither numerical check supplies a measured spacetime metric.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -Werror -m "$m.envelope"
~~~
