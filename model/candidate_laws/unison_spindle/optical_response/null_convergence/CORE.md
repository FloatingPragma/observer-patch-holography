# Equal geometry on a whole central ball permits opposite volume changes

**A central observer can be given exactly the same local clocks and
paths throughout half the radar radius while the total volume grows
in one description and shrinks in another.** In both metrics every
null direction has nonnegative Ricci curvature. This is a conditional
geometric statement. It assigns no physical speed or radius to a
particular observer record.

[Calculation](core.py) · [Exact bounds](core.json) · [Independent checks](test_core.py)
· [Calibration and measurements](README.md)

## 2b · What a return can constrain

In units with radial light speed one, let $t$ measure time on the
central clock. Fix the one-way radial delay to the wall at $L$.
Let $u=r/L$, $\tau=t/L$ and take

$$
 ds^2=L^2[-d\tau^2+du^2+W(\tau,u,n)d\Omega^2].
$$

For $0\le h<1$ choose $W=u^2$ throughout $0\le u\le h$.
Every future causal path from the centre to the centre with elapsed
time $D$ has $|dr|\le dt$ and must visit each intervening radius
twice. Its greatest radius is at most $D/2$. If $D\le 2hL$, every
part of that path lies in the common flat ball. The bound is sharp
for a radial light signal with an immediate reflection.

For $h=1/2$ every such return through duration $L$ has exactly the
same available causal paths in both descriptions. This applies to
a chain whose successive legs are causal, including any waits.
It requires identical apparatus and local preparations when comparing
its observable outcomes. Information arriving independently from outside
that ball can differ. The statement makes no claim about the place
of a signal origin unless it is identified with the centre.

## Two outer regions

Take the same four cut times and wall areas for both choices.
In active writes the times are $5,16.5,44.5,(65+N)/2$, with $N$
the last active label. Put $Q_i(n)=1/(9k_i(n))$ for the four
[issued angular fits](../sampling.json) on each L3 history.
Use $L=49.2320\ldots$ as a supplied unit conversion.
The following calculation needs only $L<50$, time gaps at least 11.5,
and the bounds

$$
 1/9\le Q_i\le5/9,\qquad |\nabla Q_i|\le4,\qquad |\Delta Q_i|\le64
$$

on the unit sphere. The [angular check](bounds.py) verifies these by
bounding $1/5<k_i<1$, $|\nabla k_i|\le6/5$ and
$|\Delta k_i|\le8$ on all sixteen fitted skies.

Set $a=13$, $b=3072$, $\lambda=1/(1-h)$,
$s=\max(0,\lambda(u-h))$ and $p_j=\exp[j(1-1/s)]$ for $s>0$,
extended by zero at $s=0$. For $h=1/2$ this gives $s=\max(0,2u-1)$.
Put

$$
 C=A p_a+B p_b,\qquad B=1-Q-A,\qquad W=u^2-C.
$$

In the shrinking case $A$ starts at $1/6$ and increases by
$\delta=1/72$ at each cut to $5/24$. Reverse this sequence for
growth. Interpolate $Q,A$ with $z(x)=10x^3-15x^4+6x^5$
in the fractional time $x$ of each interval and hold them fixed
beyond the endpoints. Both descriptions have $W=Q$ at the wall.
All spatial derivatives of each correction vanish at $u=h$. Since
$0\le p_j\le s^2\le u^2$ and both coefficients are positive,
$W\ge Q u^2\ge u^2/9$. The centre is regular.

### Null curvature in the shell

In this calculation subscripts $t,r$ denote derivatives in
$\tau,u$. Write $f=\log\sqrt W$. A null vector with base components
$(1,c)$ has angular component $\sqrt{1-c^2}\,e/\sqrt W$, with $e$ a
unit direction on the round sphere. Substitution into the Ricci tensor
of the metric above gives the [component formula](PROOF.md#all-directions)

$$
 \begin{aligned}
 W\,\mathrm{Ric}(k,k)
 &=c^2 R+(1-c^2)P+cJ
 -2\sqrt{1-c^2}\sqrt W\,e\cdot\nabla(f_t+c f_r),\\
 R&=-W_{tt}-W_{rr}+(W_t^2+W_r^2)/(2W),\\
 P&=1-\Delta f-(W_{tt}+W_{rr})/2+W_t^2/(2W),\\
 J&=-2W_{tr}+W_t W_r/W .
 \end{aligned}
$$

For $s>0$ the derivatives are

$$
 (p_j)_r=\lambda j p_j/s^2,\qquad
 (p_j)_{rr}=\lambda^2 j(j-2s)p_j/s^4.
$$

The first doubles and the second quadruples for $h=1/2$ relative to
differentiation in $s$. Since $s\le u$, $\lambda\ge1$ and $j\ge6$,
$(p_j)_{rr}/2\ge2(p_j)_r/u$.
Use $W_r^2/(2W)\ge2-2C_r/u$ and
$\Delta f\le|\Delta W|/(2W)$ to obtain

$$
 s^4[c^2 R+(1-c^2)P]\ge
 \frac{\lambda^2}{12}[a(a-2)p_a+b(b-2)p_b]
 -2p_a-(70+288)p_b .
$$

Here $1/6\le A\le M=5/24$, $1/6\le B\le N_b=8/9$,
$|A_t|\le d=1/8$, $|B_t|\le D_b=6$, $|A_{tt}|\le2$,
$|B_{tt}|\le70$, $|\nabla B|\le g=4$ and
$|\nabla B_t|\le18g$. These follow from $|z_t|\le9$,
$|z_{tt}|\le114$ and a change of $B$ at most $4/9+\delta$.

For the mixed terms put $\alpha=\lambda a$, $\beta=\lambda b$.
Use $1/\sqrt W\le3/s$,
$|W_r|\le2+(\alpha M p_a+\beta N_b p_b)/s^2$ and
$|W_t|\le d p_a+D_b p_b$. Expanding the products gives

$$
 \begin{aligned}
 s^4 |J| &\le
  [2\alpha d+9d(2+\alpha M)]p_a\\
 &\quad+[2\beta D_b+9\{D_b(2+\alpha M)+(d+D_b)\beta N_b\}]p_b,\\
 2s^4\sqrt W\,|\nabla(f_t+c f_r)|
 &\le[3g(18+\beta)+27g(2+d+D_b+\alpha M+\beta N_b)]p_b.
 \end{aligned}
$$

For the last line bound
$|\nabla(W_t+cW_r)|/\sqrt W$ and
$|W_t+cW_r|\,|\nabla W|/W^{3/2}$ separately, using
$p_j/s\le1$ for the radial contributions in the second term.

Subtracting both bounds at $\lambda=2$ gives

$$
 s^4 W\,\mathrm{Ric}(k,k)
 \ge (2959/96)p_a+2102907p_b .
$$

For general $\lambda\ge1$ each positive term scales as $\lambda^2$
and each loss grows at most linearly. At $\lambda=1$ the coefficients
are $263/192$ and $1059015/4$. Thus the sign holds for every
$0\le h<1$. The Ricci tensor vanishes on the common flat part.

The same estimates apply to timelike readings of the Einstein tensor
before adding any vacuum term. With $T=\partial_\tau$,

$$
 W G(T,T)=1-\Delta f-W_{rr}+(W_t^2+W_r^2)/(4W)
 \ge C_{rr}/2-288 p_b/s^4 .
$$

For a unit spatial vector $v$, $W |G(T,v)|$ is bounded by
$|J|/2+\sqrt W|\nabla f_t|$. The mixed bounds therefore give
$G(T,T)\ge|G(T,v)|$. Expanding $G(T+yv,T+yv)$ for $0\le y<1$
gives a lower bound of
$y^2\mathrm{Ric}(T+v,T+v)+(1-y)^2G(T,T)\ge0$.

### Volume has opposite signs of change

Volume in units $4\pi L^3/3$ is $3\int_0^1\langle W\rangle\,du$.
For each correction $du=ds/\lambda$ in the shell and
$1/(j+2)\le\int_0^1p_j\,ds\le1/j$ by the substitution
$w=1/s-1$ and $e^{-2w}\le(1+w)^{-2}\le1$.
The sign of the change is opposite to that of $A$. The magnitude
between cuts is at least

$$
 \frac{3}{\lambda}
 \left[\frac{\delta}{a+2}-\frac{4/9+\delta}{b}\right]
 =\frac{859}{368640\lambda}.
$$

At $h=1/2$ this gives $859/737280$. Taking the flat part closer
to the wall narrows this bound and steepens the outer gradients.
The examples describe no weak-field limit. The numerical relay and
source predictions for [the uncompressed profiles](README.md)
belong to those profiles alone.

~~~sh
python -m model.candidate_laws.unison_spindle.optical_response.null_convergence.core
python -m pytest -q model/candidate_laws/unison_spindle/optical_response/null_convergence/test_core.py
~~~
