# Two tilted comparisons test a continuation away from the pole

**2b · Scope.** The [new calibration](CENTRE.md) gives the exact central tensor in the specified geometry. Can we keep the same source throughout the chart by improving how the two opposite shutter probabilities set the conformal scale? **No** for the class below. The obstruction already appears in the contrast and the common part of two normal readings. A change in the source, in the event matching or in the form of the ruler remains possible. This result does not test arbitrary metrics or the full variable-blank Fisher metric.

[First displaced event](../centred/README.md#two-discriminating-continuations) · [Ratio calculator](overlap.py) · [Exact differentiation](test_overlap.py) · [Registration](README.md#2a--who-compares-what)

[A zero-source control](NODE.md) makes the sharpest comparison. On one of the two tilts the unchanged H excess vanishes exactly. No finite rescaling can supply the conformal ruler's nonzero prediction there.

## Which measurements must agree?

Use the [sharp profile and through-origin cuts](../centred/README.md#2b--a-common-reconstruction). Write $g$ for unit de Sitter geometry, $s=X_4>0$ and $B=p(X)$ for the ambient null covector $p=(1,u,0)$. The calibrated source is the unmodified signed excess per accepted offer, with the same background volume and duration conversion as at the pole. For drive $E$ set $k=zEs/14$, with $z=4/(3\pi)$. The target dimensionless normal excess at a matched event is
$$
 J_n^{\rm source}=2k[p(n)^2-6B^2].
$$
Indeed $|b_n|^2=p(n)^2$ for this sharp source, and in every cut $b_n\cdot y=B$. Physically this specifies how to price the same signed extra reports **away** from the pole. If proper support or elapsed time changes that price, the test changes.

Within this comparison take $g'=F(s,B)g=U^{-2}g$ with $F>0$. Here $F$ is squared length relative to the vacuum. At each event compare two normals $n_1,n_2$ of through-origin cuts with $p(n_1)^2\ne p(n_2)^2$. They are background unit normals, so the corresponding unit normals are $N_i=U n_i$. In particular $ds(n_i)=0$. At $Y=(0,0,1/2,0)$ the opposite X tilts have $p(n_i)^2=2.89,.64$. This gives a comparison using the same two filters and the same Y aperture, under the event identity. A filter designation alone does not establish the identity. Independently measuring the two directional curvatures, for example by [calibrated radar](../radar/README.md), would test the assignment.

For any such normal the exact conformal Einstein formula gives
$$
 \begin{aligned}
 J_n&=(G(g')+3g')(N,N)=C p(n)^2+I,\\
 C&=2U U_{BB}=-F_{BB}/F^2+3 F_B^2/(2F^3),\\
 I&=3(U^2-1)+2U\,L U-3|\nabla U|_g^2,\\
 L U&=(1-s^2)U_{ss}-2sB U_{sB}-B^2 U_{BB}-3(sU_s+B U_B),\\
 |\nabla U|_g^2&=(1-s^2)U_s^2-2sB U_sU_B-B^2 U_B^2 .
 \end{aligned}
$$
To derive this, the covariant change of $G$ is
$2U^{-1}\nabla^2U+g(-2U^{-1}\Box U+3U^{-2}|\nabla U|^2)$. Use $G(g)=-3g$, $\nabla^2s=-sg$, $\nabla^2B=-Bg$ and the ambient gradient products $1-s^2,-sB,-B^2$. Taking a difference eliminates $I$, including any common cosmological offset. The remainder after that subtraction determines $I$. The target is
$$
 C=2k,\qquad I=-12kB^2 .
$$

## Even a signed comparison fails on the actual conformal mark rule

The measured start of the [centred reader](CENTRE.md) is $F=1-\xi x/(1+x^2)$, $\xi=zs$ and $x=E B^2/14$. Put $y=x^2$, $l=1+y$, $h=\xi^2 y/l^2$. The ratio of the geometric half-difference of $C$ to the source half-difference $2k$ is
$$
 \frac{(1-12y+3y^2)(1+3h)+(2+6y)(3h+h^2)}
      {l^3(1-h)^3}.
$$
[Direct differentiation](test_overlap.py) and averaging the two single-drive ratios give this expression. For $0<y<.001$, $h<y/4$. The first numerator term is at most $(1-11y)(1+3y/4)$, the second is at most $2.1(3.001)y/4$, and $l(1-h)>1$. Thus the ratio is strictly below one at every such displaced setting with nonzero signal. At the shared Y aperture the relative deficit is $1.34834\,10^{-6}$ at $E=1/36$ and $1.20601\,10^{-11}$ at $E=(7/128)^2/36$. These are analytic predictions below the sampling precision. The first uses the unattenuated calibration as a scale comparison. Only the common attenuated drive is used across the full panel.

## Why changing the activation curve alone cannot solve both comparisons

Consider a smooth function of $s,B$ near an interval of $s$ with $B=0$, away from the equator and the pole. Assume $F(s,0)=1$, $F_B(s,0)=0$. These are the unshifted value and zero linear signal at the nodal directions of the sharp ray. Require the two normal readings for each point of this neighbourhood. A finite panel alone gives no such neighbourhood.

**Single drive.** The contrast equation $U U_{BB}=k$ with $U(s,0)=1$, $U_B(s,0)=0$ fixes the first terms. With $W=kB^2$ write
$$
 U=1+W/2+A W^2+D W^3+O(B^8).
$$
The contrast forces $A=-1/24$. Equivalently $F=1-W+5W^2/6+\cdots$, already incompatible with complementary gates on both arms. Even allowing an independent even part fails the other comparison. In fact $I$ acquires a term $(15/4-11/(12s^2))W^2$, which cannot vanish on any interval of $s$.

**Opposite drives.** Now require only the signed half-difference of the two equations and impose $F_++F_-=2$. Set $F_\pm=1\mp v(s,B)$. The half-difference of $C$ is
$$
 \frac{1+v^2}{(1-v^2)^2}v_{BB}
 +\frac32\frac{v(3+v^2)}{(1-v^2)^3}v_B^2 .
$$
Setting this equal to $2k$ with $v=v_B=0$ on the node gives $v=W-4W^3/5+O(B^8)$. Smooth ODE uniqueness makes the profiles even in $B$. Now $U_+$ has $A=3/8$, $D=-7/80$, and $U_-$ reverses the odd terms in $W$. The signed half-difference of $I$ has the additional term $(291-51/s^2)W^3/20$. This also cannot vanish on any interval.

**Coefficient check.** Since $k$ is proportional to $s$, $L W^j=[j(j-1)/s^2-3j(3j+2)]W^j$ and $|\nabla W|_g^2=(s^{-2}-9)W^2$. Substituting the displayed series gives
$$
 I=-12W +[-90A+(4A-3/4)/s^2]W^2+
 [-192D-6A+(12D-4A)/s^2]W^3+O(B^8).
$$
The terms used here have coefficients fixed as functions of $s$ by the contrast on an interval. The [symbolic test](test_overlap.py) checks both substitutions. The obstruction concerns a prescribed source and common conformal geometry. In particular a measurement of an extra isotropic pressure, a different proper density conversion or an independent longitudinal response would have to be evaluated on its own predictions.

## Can one new duration or density conversion rescue the measured rule?

There is a stricter test for the actual centred aperture. Allow any common local multiplier of the original excess, different at each event and on each drive. This includes dividing by a changed duration and volume when both tilts see the same multiplicative conversion of that excess. In both readings the source is still proportional to $p(n)^2-6B^2$. Therefore the combination
$$
 \mathcal D=I+6B^2 C
$$
must vanish. One can compute it from two chosen tilts without the multiplier, using $C=(J_1-J_2)/(p(n_1)^2-p(n_2)^2)$ and $I=J_1-Cp(n_1)^2$. It must vanish even after taking a signed half-difference if only the paired response is required.

Hold $s,B$ fixed and vary the drive. For the measured $F$ set $\xi=zs$ and $W=\xi E B^2/14$. Expanding the inverse length gives
$$
 U=1+W/2+3W^2/8+(5/16-1/(2\xi^2))W^3+O(E^4).
$$
Use the full gradient and $L$ above. In particular the term $W^3/\xi^2$ is proportional to $sB^6$ and has $L$ eigenvalue $-63$. This yields
$$
 \mathcal D=\frac{105+3/s^2}{4}W^2+
 \frac{327+9/s^2-480/(zs)^2}{4}W^3+O(E^4).
$$
[Direct series differentiation](test_overlap.py) checks both coefficients. At $B\ne0$ the quadratic term is positive. The cubic term is strictly negative for positive drive since $0<s\le 1$ and $0<z<1/2$. Thus **no common multiplicative recalibration of the excess** makes this geometry agree on a neighbourhood of zero drive, even in the signed comparison. An additive background that changes with the measurement, a response depending on the orientation, or a different ruler would change the test. The conclusion is local in the drive and conditional on the normal and event identifications. It supplies no measurement of such extra terms.
