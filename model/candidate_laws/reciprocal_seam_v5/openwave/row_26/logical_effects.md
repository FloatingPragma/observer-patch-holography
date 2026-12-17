# Which aperture readings survive a coherent launch?

**2a · Two parity questions recover the change.** On fork 204 the receiver
can distinguish transfer from loading without learning which route each
copy took. The proportion sent by each route must stay fixed across the
two arms. Without that condition even complete knowledge of the delivered
signal can miss a change of aperture weight.

Use the [eight World homes and 54-visit programs](UNTAGGED.md), both
complementary exposures and the [native parity detector](../../research/holography/common/settled/scatter/DELIVERY.md).
The [receipt](logical_effects.json) pins the registration and aperture
calibration. These are simulated follow-ups on supplied stock. Each
completed copy uses one classical choice of centre or plus, with arbitrary
coherence **within** the three letters
$d=(D-B)/\sqrt2$, $b=(A-C)/\sqrt2$, $z=(X+Z)/\sqrt2$.
No route record reaches the receiver.

## Measure blanks to predict the active signal

On separate copies select DB or AC, check the other six homes for vacancy
and ask for the even sign on the selected pair via the AC reader. Count
every miss as zero. Write $D_e,A_e$ for these two rates. In a held bank
select a uniformly random one of DB, AC, XZ, UT and ask for odd instead,
giving rate $O$. Let $z_0,z_1$ denote the **joint** blank probabilities
on centre and plus. The [exact check](test_logical_effects.py) gives

$$
 D_e=z_1/4,\qquad A_e=z_0/2+z_1/4,\qquad 4O=1-z_0-z_1.
$$

Both active letters are odd on every pair after delivery. The blank is
even, with pair probabilities $(0,1/2,1/2,0)$ and $(1/4,1/4,1/2,0)$.
Thus coherent cross terms cannot affect these readings. In units of
$2k$, $k=\pi/4$, the two exposures cost $4O$ in mean exchange action
by the [generator identity](../../research/holography/common/settled/scatter/ECHO.md#the-two-exposures).
Transport, electric offset, preparation, retries and analysis are separate.

With route proportions $\pi_i$ the joint active probabilities are
$p_i=\pi_i-z_i$. An aperture with frozen weights $u,v$ prices them at
$W=up_0+vp_1$. Subtract the minus arm from the plus arm. At fixed
proportions, even unknown ones,

$$
 \Delta W=2(u-2v)\Delta D_e-2u\Delta A_e .
$$

If the centre proportion changes add $(u-v)\Delta\pi_0$. The replacement
activation in [the aperture experiment](ENCLOSING.md) adds a baseline
$(1-u\pi_0-v\pi_1)/2$ to $W$, so its changes also agree at fixed mix.
This inference concerns means. It does not implement a public reply or
identify its entropy on arbitrary inputs.

## A held comparison with coherent letters

The [replay](logical_effects.py) draws the two routes equally. Use
$f=(d+b)/\sqrt2$. With probability $7/8$ launch
$z/\sqrt2-(1+i)f/2$ by the [three-visit split](../../research/holography/common/settled/scatter/ECHO.md)
followed by a paired turn on DB and AC and one AC phase turn.
Otherwise launch $f$ for increased activity or $z$ for decreased activity.
The same two turns send $d$ to $f$ up to phase. Divide differences by
$2t$, $t=1/16$. Load both routes together or transfer toward centre.

| Change | Centre | Plus | Held $4O$ slope | $W$ at 3/4 | 7/8 | 15/16 |
|---|---:|---:|---:|---:|---:|---:|
| Load | .49880 | .50115 | 1.00101 | .26842 | .47460 | .61830 |
| Transfer | .50093 | −.49934 | .00084 | .18302 | .11543 | .07798 |

The expected first two columns are $(1/2,\pm1/2)$. Each of 12 banks has
$2^{26}$ fresh copies. For sampling error $e=.0004$ per rate Hoeffding
gives joint failure below $1.2\,10^{-8}$. The slope errors are at most
$2e/t$ per route, $4e/t$ on the held check and
$(u+|2v-u|)e/t$ on $W$, conditional on calibration and exact preparation.

## Exactly which common effects exist?

For $h=(d-b)/\sqrt2$ use the ordered basis $f,h,z$. The delivered
isometries have cross Gram
$V_0^*V_1=\operatorname{diag}(1,g,j)$ with $g=(1+i)/2$ and
$j=(3-i)/4$. The common line is $V_0 f=V_1 f$. The joint rank is five.
Marking $d$ versus $b$ on $f$ and forgetting the answer makes UT under
the centre inverse occur with probabilities 0 and 1/8 instead of 0 and 0.

Two Hermitian scores on the letters come from one delivered observable
**iff their $ff$ entries agree**. Use the five independent columns
$S=(V_0 f,V_0 h,V_0 z,V_1 h,V_1 z)$. In $M=S^*HS$ the two prescribed
three-by-three blocks overlap only at $ff$. Any Hermitian completion
defines a form on the span, extendible by zero. A positive contraction
exists exactly when the free two-by-two cross block can be chosen with
$0\le M\le S^*S$. This is an abstract effect criterion, with no assumption
that arbitrary such measurements are available at the homes.

For diagonal letter scores $(a_i,b_i,c_i)$ in $d,b,z$ the following
scalar test is equivalent. Require all scores in $[0,1]$ and a common
$m=(a_i+b_i)/2$. Put $r_i=(a_i-b_i)/2$ and
$R(s)=\sqrt{(s^2-r_0^2)(s^2-r_1^2)}/s$. Require

$$
 |j|\le\sqrt{c_0c_1}+\sqrt{(1-c_0)(1-c_1)},\qquad
 |g-r_0r_1/m-r_0r_1/(1-m)|\le R(m)+R(1-m).
$$

At $m=0,1$ omit the second inequality since both $r_i=0$.
Indeed the active and blank spaces are orthogonal, so cross terms
between them can be set to zero. The blank block and its complement
give the first disk intersection. Taking Schur complements at $ff$
gives two disks for the $hh$ cross entry, centred at $r_0r_1/m$ and
$g-r_0r_1/(1-m)$ with radii $R(m),R(1-m)$. This proves the test.
For example $(1,0,0)$ on both routes passes the Hermitian test but
fails as a probability. A certain yes on $V_0d$ and certain no on
$V_1b$ require orthogonality. Their squared overlap is $1/8$.

**Sharp limit.** Total active weight is the common odd projector.
For unequal $u,v$, $W$ alone fails even the Hermitian test on $f$.
Changing every route while sending only $f$ preserves all received
copies. Thus the worst absolute error is at least $|u-v|/2$, achieved
in the exact-rate limit by pricing all activity at $(u+v)/2$.
For replacement activation the analogous radius is $|u-v|/4$.
The weighted **blank** score passes even the contraction test on all
three apertures. The parity experiment above only needs signed sample
averages.

With a complete delivered density $\rho$, the remaining width for $W$
can be smaller. In $S^+\rho(S^+)^*$ with $S^+$ the left pseudoinverse,
the two private two-by-two blocks $B_i$ have zero cross block. Write
$x_i$ for their columns against $f$ and $a$ for the common diagonal.
Each route must contribute at least $x_i^* B_i^+ x_i$ to $a$ by
positivity. For admissible data $x_i$ is in the range of $B_i$ and any
split of the remainder is positive. Hence for unrestricted conditional
mixtures the exact width is $|u-v|(a-\sum_i x_i^* B_i^+x_i)$.
The two load preparations above leave respectively $7/72$ and $1/8$
of this common mass free if their route proportions are unconstrained.
This last bound presumes exact data, especially at singular blocks.

**2b · Scope.** These are calibrated interval and aperture scores.
No elapsed proper time, gravitational strength or geometric area follows
from the parity readings alone.

From the repository root run

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.logical_effects"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_logical_effects"
```
