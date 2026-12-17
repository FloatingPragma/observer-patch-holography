# A common tilted event away from the centre

**Result.** The same signed detector that gives a null outer product at the centre predicts opposite signs on two displaced cuts. A regular, conserved continuation of all the proposed through-centre readings is unique in the spacelike region swept out by the cuts. It describes a **signed variation**. A positive null beam throughout that region fails the displaced comparison.

## 2a · A comparison on the paired World records

Use [the registered source](PLAN.md), [the activation counts](receipt.json) and [the fixed-volume calibration](../skywalk/README.md#source-normalization-and-geometric-implication). The [Level 202 opening](../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
Only the opening is archived. The counts are simulated follow-ups on fork 204, conditional on the heralds. For D, B, A, C, X, Z, U, T add 1600534000 to 782, 777, 730, 731, 728, 776, 729, 550. Match the two-loop source to separate pilot copies. The [reader](region.py) takes both displaced [DB programs](../scatter/RADII.md) and appends three turns each of the paired high-bit exchange and phase. It checks every terminal axis on both odd launch columns with the electric field included. The two 168-visit programs read $\pm v$ for $v=(0,1/2,1/2)$. The extra turns are pilot operations. Their transport prices need no identification with the exposure energy. No visit counts as elapsed time.

Keep **one** event $X=(0,v,1/\sqrt2)$ in the supplied unit de Sitter chart. Rest and both gentle X filters have normals $(1,0,0)$ and $(5/4,\pm3e_x/4,0)$ in time, space and fifth-coordinate blocks. The boost leaves $v$ fixed and gives zero time shift, so all three label the same event. Both balls below fit even under the largest tilt since $(5/4)\sin(\pi/4+\arcsin(1/8))<1$. The tilted rims are different cuts. The pilot certifies equality of the three sign settings. Their common spacetime interpretation is a calibration.

On each cut let $\mathcal D=-\delta A|_V/(8\pi)$ for geodesic aperture $a$, in the [proposed ruler](../skywalk/README.md#source-normalization-and-geometric-implication). Divide by the known finite attenuation $4/27$ before forming
$$
 L=\frac{30\mathcal D}{C s\cos a\sin^4a},\qquad C=\frac{16}{3\pi},\qquad s=X_4.
$$
The table uses the second independent bank in each frame, including misses. This is a further analysis of that bank. Both apertures use the same counts. Entries are rounded, with widths rounded out.

| input | rest | $+X$ | $-X$ |
|---|---:|---:|---:|
| ray, $\sin a=1/8$ | $0.03618\pm0.03578$ | $1.92965\pm0.07155$ | $-0.32269\pm0.07155$ |
| ray, $\sin a=1/16$ | $0.03620\pm0.03558$ | $1.92964\pm0.07115$ | $-0.32268\pm0.07115$ |
| predicted ray | $0.04$ | $1.93$ | $-0.32$ |
| fair mixture, $\sin a=1/8$ | $-0.00136\pm0.03578$ | $0.54772\pm0.07155$ | $0.56435\pm0.07155$ |
| fair mixture, $\sin a=1/16$ | $-0.00136\pm0.03558$ | $0.54781\pm0.07115$ | $0.56434\pm0.07115$ |
| predicted mixture | $0$ | $9/16$ | $9/16$ |

Conditional sampling widths use [the Bernstein bound](experiment.py) on the full linear functional below, including its empirical dipole. A scaled one-copy difference is $18/d^2$ times a variable in $\{-1,0,1\}$, for filter gain $d$. Its probability of being nonzero is bounded by the squared maximal one-pass probability, since the conditional probability of a difference is half the absolute difference of two comparison scores. This gives the stated variance and absolute bounds. Union failure for these twelve comparisons is at most $24e^{-26}$ for the fixed tests. The widths exclude uncertainties in the geometry, gain, calibration and source identification.

## 2b · What glues under the geometric hypothesis

Take $X=(Y,s)$ on $X^2=1$ with ambient signature $(-++++)$, $s>0$, induced metric $g$, origin $O=(0,0,0,0,1)$. Write $p=(1,u,0)$ as a **covector**, $B=p(X)$, $\delta=|u|^2-1$, $q=dB$, $e=ds$, $f=sB^2$. On the slice of unit normal $n=(\gamma,w,0)$ through $O$,
$$
 X=(w\cdot v,Mv,N_v),\quad M=I+\frac{ww^T}{1+\gamma},\quad
 N_v=\sqrt{1-|v|^2},\quad b=w+Mu.
$$
Then $B=b\cdot v$, $|b|^2=p(n)^2+\delta$ by [the normal identity](Ray.lean). In the ray test $u=(3/5,4/5,0)$ gives $B=2/5$ and $p(n)=1,17/10,4/5$. In the fair mixture $u=0$. Two independent comparisons square the mean of this mixture.

Assume the calibrated spatial scale $h=-Cf/4$ in matched coordinates. The conformal variation $\dot g=2hg$ agrees with each restriction. In fact three distinct full spatial tangent restrictions in this gauge force it at their common event. A quadratic difference vanishing on three distinct hyperplanes would have three different linear factors. The centred visit ruler gives $h_c=h+Cs|b|^2/24$ instead. Its extra term has Hessian equal to minus itself times the metric, hence is a pure infinitesimal coordinate change and contributes zero to every fixed-volume comparison. Its **coefficient depends on the frame**. Gluing absolute scale readings requires common zero calibration or consistent coordinate reidentification. Curvature readings alone cannot determine an arbitrary metric perturbation, including homogeneous vacuum freedom.

For the proposed representative,
$$
 \dot{(G+3g)}=-2\nabla^2 h+2g\Box h+6hg=C\,T,\qquad
 T=\tfrac12(\nabla^2 f-g\Box f-3fg).
$$
Here $\nabla^2$ denotes the Hessian. Indeed $\nabla q=-Bg$, $\nabla e=-sg$, $q^2=\delta-B^2$, $q\cdot e=-sB$. Thus $\Box f=2s\delta-18f$ and
$$
 T=s\,q\otimes q+B(e\otimes q+q\otimes e)+s(6B^2-\delta)g,\qquad
 T(n,n)=s(|b|^2-6B^2).
$$
This is conserved because $\operatorname{div}\nabla^2 f=d\Box f+3df$. It gives the variation of the unit-normal Einstein reading since the background has $G=-3g$. This calculation imposes no matter field equation.

**Uniqueness from normal data with conservation.** At $O$ all ten components are accessible in principle. At $0<s<1$ the through-centre normals fill the future unit cone section in $\ker ds$, of signature $(-++)$. An open set of them fixes the six tangential components by quadratic polarization. The other four components are invisible pointwise. To see what conservation adds, write
$$
 X=(\sin\chi\, Z,\cos\chi),\quad Z^2=1,\qquad
 g=d\chi^2+\sin^2\chi\,\bar g,
$$
where $\bar g$ is the unit three-dimensional de Sitter metric. A symmetric conserved difference with the same readings has only $U_{\chi\chi}=a$ and $U_{\chi i}=b_i$. Taking the divergence gives
$$
 \partial_\chi b_i+3\cot\chi\, b_i=0,\quad
 \partial_\chi a+3\cot\chi\,a+\sin^{-2}\chi\,\bar\nabla^i b_i=0.
$$
Consequently
$$
 b_i=\frac{D_i(Z)}{\sin^3\chi},\qquad
 a=\frac{A(Z)+\cot\chi\,\bar\nabla^iD_i}{\sin^3\chi}.
$$
Boundedness along each ray down to the regular vertex forces $D_i=A=0$. On an annulus these free functions remain without boundary data. The uniqueness conclusion needs normal coverage along the rays, not merely ten central axes or three displaced cuts. No through-centre slice samples a timelike or nonzero null $Y$. Continuity can fix boundary values but supplies no continuation into the timelike interior.

## A displaced aperture reads the local variation

On the unit spatial three-sphere $h_c=Cs(|b|^2-6B^2)/24$ is a degree-three harmonic. Its average at distance $t$ from an arbitrary centre equals its central value times $P_3(t)=2\cos^3t-\cos t$. Expand the cubic on $\cos t\,X+\sin t\,\xi$ and use zero first and third moments and tangent covariance $I/3$ for $\xi$. For any scale profile $h$, cancelling the volume change by displacement of the round rim gives
$$
 \mathcal D=3\cot a\int_0^a\sin^2t\,\langle h\rangle_t\,dt
              -\sin^2a\,\langle h\rangle_a.
$$
Inserting $P_3$ gives $(4/5)\cos a\sin^4a$ times $h_c(X)$. Thus the conditional finite prediction is $L=T(n,n)/s$ at every centre for this source. Directly measuring such a fixed-volume response with separate rulers is an open comparison.

For the noisy transfer, divide [the post-launch probe](panel.py) by the finite attenuation. The reflected cubic gate divided by the two lapse factors is proportional to $3(1+v\cdot v')^2+N_v^2N_{v'}^2$. The row denominator is constant by the calibrated moments. Every realized $H$ is therefore at most quadratic with zero equilibrium mean. Its even part multiplied by $s$ is degree three, and its odd part multiplied by $s$ is degree two. The second harmonic has $P_2(t)=(4\cos^2t-1)/3$ and contributes $\sin^4a/3$ times its central value. The exact **single-ball** reading is
$$
 L=\frac{24H_{\rm even}(v)+10H_{\rm odd}(v)/\cos a}{C}.
$$
Opposite pilots merely separate the two components. The [reader](region.py) also integrates the actual one-ball volume and rim independently, using the six signed tangent axes for cubic angular averages and 16 Gauss nodes for the radial integral. Every coefficient agrees within $3\times10^{-11}$.

## Physical interpretation and a field control

For the ray, $T=s\,q\otimes q$ on $B=0$ only. At $B\ne0$ the trace is $21sB^2$ and the unit timelike direction $q^\sharp/B$ reads $-3sB^2$. Even the observed tangential block has rank at least two, since it adds a rank-one form to $6sB^2\bar g$ in an orthonormal frame. No invisible components can turn this block into a single null beam. The opposite measured signs already exclude a common absolute positive energy reading under the calibration. Negative **variations** can occur in conventional fields. A single real canonical scalar stress also fails pointwise. Subtracting $6sB^2g$ leaves rank two on the independent $q,e$ plane, and subtracting any other metric multiple leaves rank at least two on its nondegenerate orthogonal complement.

A local signed realization exists, with substantial extra hypotheses. For an ambient null linear form $D$, $\phi=|D|^{3/2}$ solves $(\Box+27/4)\phi=0$ wherever $D\ne0$. Its minimally coupled scalar stress $S=d\phi\otimes d\phi-g[(d\phi)^2-27\phi^2/4]/2$ obeys
$$
 \tfrac12(\nabla^2-g\Box-3g)D^3
   =\tfrac43\operatorname{sgn}(D) S.
$$
For $|u|=1$ take $D_\alpha=t+\cos\alpha\,u\cdot\mathbf x+\sin\alpha\,s$. Then $f=\partial_\alpha D_\alpha^3|_0/3$. Fourier interpolation of this trigonometric cubic gives
$$
 f=\sum_{j=0}^6 w_j D_{\alpha_j}^3,\quad
 \alpha_j=2\pi(j+1/4)/7,\quad w_j=\tfrac2{21}\sum_{k=1}^3 k\sin(k\alpha_j).
$$
All seven fields are smooth near $O$. A generic offset avoids zeros near any specified event with $s>0$. Linearity gives a signed combination of seven free scalar stresses, equivalently their first variation under independent amplitude changes. This example needs negative mass squared and signed weights. Neither a stable positive-energy source nor the physical existence of such scalar fields follows from the paired comparisons.

From the repository root, with the [receipt](receipt.json) in place, run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -Werror -m "$m.region"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_region"
~~~
