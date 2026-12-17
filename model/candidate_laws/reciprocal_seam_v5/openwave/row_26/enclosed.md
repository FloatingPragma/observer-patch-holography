# What if the enclosed mass can vary?

**OW-19 and OW-28 · 2a → 2b.** The [four stations](logconvex.md)
exclude a constant mass coefficient under the proposed joint clock
and light calibration. If the enclosed profile is free, the same
readings admit both zero and positive cosmological term, even with
the dominant energy condition on the band.

Use the $+i/2$ launch on either registered World line, v5 Level 202
job `20261216-v5-r13952-02`, shot zero. The [records](ruler.json)
give paired tick rates $t_j$ and direct tagged returns at $j=1,2,3,6$.
For $k=.9$ the nominal $2t_j^2=1-k/j$ fits every raw tick band
$±.005$ on both lines. The returns take $j$ source appointments.
The clock and prompt banks are separate simulated follow-ups.

## A supplied family with the same signals

Grant the proposed static interpretation in one choice of units.
Interpolate the station index by $1≤x≤6$ and set
$$
a=x-k\log x-c,\qquad F(a(x))=1-k/x,\qquad
\mu_L(a(x))=ka/x-La^3.
$$
Take $c=.95,.98,.99$ and $0≤L≤10^{-5}$. Then $a>0$,
$F=1-\mu_L/a-La^2$ and $da/F=dx$. Thus the squared lapse fits and
the optical increments are exactly $1,1,3$ with one common time gain.
The areal ruler is **unchanged** when varying $L$ at fixed $c$.

Here $\mu_L=2G M_L$ in light-speed units and $L=\Lambda/3$ in inverse
squared ruler units, using $ds^2=-Fdt^2+da^2/F+a^2dΩ^2$. The enclosed
mass excludes the cosmological term. Write $u=x-k$, $s=c-k+k\log x$.
All three choices have $\mu_L>0$ and
$$
d\mu_L/dx=ks/x^2-3La^2 F
> .9(.05)/36-108(10^{-5})>0.
$$

## Does a local energy condition distinguish the choices?

For this metric, impose $G_{ab}+\Lambda g_{ab}=8πG T_{ab}$ as a
conditional check. In units of $8πG$ times the matter stresses, with
primes in $a$, write
$$
h=\frac{ks}{xu a^2},\qquad
n=-a h'/h=4-2s/u-\frac{k}{s}(a/u)^2.
$$
The static components give
$$
\rho=\mu_L'/a^2=h-3L,\qquad p_r=-\rho,\qquad
p_\perp=F'/a+F''/2+3L=nh/2-\rho .
$$
At $c=.95$, $n=-3/2$ at $x=1$, so the tangential null condition fails
near the inner station despite increasing mass. At $c=.98$,
$n>0$ and $(4-n)h>12L$ everywhere, giving $|p_\perp|<\rho$.
The radial bound is saturated. The [check](test_enclosed.py) verifies
the identities symbolically and covers the band by 2,500 closed
subintervals, each with the full $L$ range.

The active density gives an additional check. In these units
$\rho+p_r+2p_\perp=(n-2)h+6L$. At $c=.98$ the inner station has
$n=1.95$ and negative active density despite satisfying the dominant
condition. At $c=.99$ the same interval test gives $n>2$ on the whole
band and verifies the dominant condition again. This family also
satisfies the strong energy condition for the matter stress, including
the saturated radial inequality. Even positive active density and
one fixed areal ruler leave $L$ undetermined.

The anisotropic stresses include radial tension. No claim is made
about pressureless matter, a regular centre, an exterior continuation
or a horizon. Only the detector records come from the release. The
ruler and profiles were constructed to fit them. OW-19 needs a source
and profile fixed independently and tested against motion and light.
OW-28 needs an independent expansion or horizon calibration. Even
fixing this band metric leaves the split between vacuum and matter
undetermined.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_enclosed"
~~~
