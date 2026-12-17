# Two vacancy questions calibrate the action on the three held lines

**2a · OW-04.** Each left observer L in the [three-line receipt](BLIND_LINE.md)
can ask only “am I empty?” Use the same accepted copies, continuing order
C–L then C–R, and fixed exterior. Each period is one L visit. C–R cannot
change that answer. The [checks](test_rate.py) replay all three guarded
preparations in the seven-receiver reconstruction. These are simulated
follow-ups. The archive supplies the registration and primary records.

| Conditional probability on fresh copies | Each of the three lines |
|---|---:|
| $P$, empty at visit 1 | .249998135833 |
| $F$, empty at 2, no earlier question | .437474606916 |
| $J$, empty at both 1 and 2, including misses in the denominator | .124999999993 |

Within the [release action](../../SPEC.md#release-and-detection) allow
unknown common exchange $0<g<\pi/2$ on the active link and squared-link
coefficient $0<\chi\le1/20$ on both links per matched comparison.
Allow **any fixed pair of sharp singles** A,B with charges $a,b$
from the registered table. Start the
release with equal incoherent weights on AB0 and A0B and fields $(0,0)$
and $(0,-b)$ directed from C. The last primary comparison supplies this
split. The inverse uses no charge or colour reports. It assumes this
preparation class, a matched exposure on both contacts, and coherent
misses. It does not invert arbitrary mixtures of stock pairs.

## Why the repeated question matters

For distinct positives the electric cost in units of $\chi$ is
$1+1_{0,L}-1_{0,R}$ with $1_{i,h}$ indicating symbol $i$ at home $h$.
Replace B by neutral 4. The cost becomes $1-1_{A,L}+1_{A,R}$.
Replacing A as well by 5 and using $\chi/9$ gives the same latter price.
These are alternative preparations with their corresponding exterior
accounts. The rescaled coefficient is a rival calibration.

All three give exactly the same **uninterrupted** L frequencies at
every age. Indeed, rename 0 and A in the rival and multiply each word
by its permutation sign. Each swap changes sign and the two electric
costs sum to two, so each transformed generator is $2(g+\chi)I-H$.
The ordered propagator is therefore the complex conjugate up to phase.
The uniform initial A-at-L pair and the final vacancy pair exchange
roles. The two transition sums agree since for the positive pair the A
and B labels are interchangeable and the row and column sums of the
transition probabilities are one. But the rival gives
$J=.124999533958$, a gap above $4.66\,10^{-7}$.

## The inverse

Write $h(t)=g^2\operatorname{sinc}^2\sqrt{g^2+(\chi t/2)^2}$,
$p=2P=h(a^2)$. At a first hit the order is 0AB. C–R can exchange
the singles with probability $h(a^2-b^2)$. If B comes to C, the next
move into L changes its squared field by $(a-b)^2-a^2$. Thus

$$
J-P(1-p)=P\,h(a^2-b^2)[p-h(b^2-2ab)] .
$$

The alternatives are distinguished by R. For identical singles the
bracket is zero directly. All arguments lie on the first sinc lobe.
The vanishing residual forces $a=b$ since
$(b^2-2ab)^2-a^4=(b-a)^2[(b-a)^2-2a^2]$ for integer charges.

Now put $x=\chi a^2/2$, $w=\sqrt{g^2+x^2}$ and
$z=(\cos w+i x\operatorname{sinc}w)e^{3ix}$. In the
[two colour sectors](BLIND_LINE.md#why-a-finite-observation-window-works-at-every-age)
indexed by $\sigma=\pm1$, the two-period L-to-L vacancy return has
squared modulus $(1-p)(1-p+p^2-2p\Re(z e^{-i\sigma g}))$ by multiplying
the two-order blocks. Initial vacancy is uniform off L, hence

$$
F=\tfrac12[1-(1-p)(1-p+p^2-2p\Gamma)] .
$$

Identical labels use $\Gamma=\Re(z e^{-ig})$. Distinct positives
average the sectors, giving $\Gamma=\cos g\,\Re z$.

At the measured $.499<p<.501$, write $g_0=\arcsin\sqrt p$.
Since $0\le\sin g-\sqrt p\le gx^2/6$ by integrating the cosine
difference in sinc, $x\le.225$ gives $.78<g_0\le g<.82$ and
$g-g_0\le .44 x^2$. Then $w<.86$ and
$g-g_0\le\arg z=3x+\arctan(x\tan w/w)<1.05<g+g_0$.
Identical labels require $\Gamma\ge1-p$, or
$F\ge N(p)=p(3p^2-6p+4)/2$. The observed deficit exceeds .000024.
Thus the singles are distinct positives. At fixed $p$, increasing
$x$ strictly increases $g$ because $g\operatorname{sinc}w$ increases
in $g$ here and decreases in $x$. Both $g$ and $\arg z$ increase,
so $\Gamma=\sqrt{1-p}\cos g\cos(\arg z)$ decreases strictly.
This identifies $g,\chi$ on the stated branch.

## Resolution

Allow $5\,10^{-10}$ absolute error around each printed rate. For unequal
charges put $\Delta=|(b^2-2ab)^2-a^4|$. The tested arguments of sinc are
below .91. Since $\operatorname{sinc}u\ge.84$ there, differentiating
$\operatorname{sinc}u=\int_0^1\cos(tu)\,dt$ gives
$-d(\operatorname{sinc}^2u)/d(u^2)\ge.84^2/3$. Thus the absolute joint
residual exceeds $.003\chi^2\Delta$.

For the same unequal pairs the largest squared-field sum $D$ obeys
$D^2\le20\Delta$, $a^4\le3\Delta$ by enumeration. The silent $F$
is even in $\chi$ by permutation sign and conjugation. Only three layers
matter. Subtracting $D/2$ from the electric term per unit $\chi$, the
first two propagator derivatives have norms at most $3D/2,(3D/2)^2$
by integrating one or two insertions. Centre the detector by $I/2$.
Taylor's bound gives $|F(\chi)-F(0)|\le(3D\chi/2)^2$.
At zero $F=N(p(0))$, and $|p-p(0)|\le a^4\chi^2/4$ by the same
sinc integral using $|\operatorname{sinc}u|\le1$. Also $|N'|\le2$.
So the deficit is below $47\chi^2\Delta$. The joint residual would
exceed $1.5\,10^{-9}$, incompatible with the interval upper bound
$1.1\,10^{-9}$.

The [interval test](test_rate.py) brackets the remaining solution by
$.78539815<g<.78539818$ and $.009257<\chi<.009261$ at the corners,
using monotonicity above. Thus $.011786<\chi/g<.011792$.
These are sufficient tolerances on calculated
rates. No trial precision is claimed. The short positive branch and
common clock convention are supplied. Simultaneous sign reversal
conjugates every history, and inverse rescaling of both coefficients
and exposure preserves it. Their ratio survives that scale ambiguity.
Neither an absolute energy offset nor a physical time unit is measured.

From RER run `python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/row_04/test_rate.py`.
