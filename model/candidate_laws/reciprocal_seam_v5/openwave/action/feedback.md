# Two moving charges and a frequency-dependent return

**2a · OW-23.** The two end observers can read the phase accumulated
while two charged tags are on the same side of an unobserved cut.
They need only the first two visits and a separate phase reference.
The inferred interaction between the sides has different strengths at
two frequencies. The same **constant** electric price during an exchange
and during a wait accounts for both, including two held comparisons at
visits 3–6.

[Replay](feedback.py) · [Terminal probabilities](feedback.json) ·
[Independent checks and bounds](test_feedback.py)

## What the endpoints ask

**2b.** Use the [registered World line](../echo/compare.py) through
1597151118 (observer 0), 1597151113, 1597151115 and 1597151114,
in that order. Level 202, job `20261216-v5-r13952-02`, shot 0,
manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Priorities 6, 3, 5 put the centre first, followed by both outer
contacts. Each end counts one visit per such list. The [survey](../echo/README.md)
locates the appointments. These are new simulated follow-ups with
activation, isolation, fixed exterior, prepared stocks, coherent fields,
work and detectors supplied. No proper duration is assigned.

Place two tags 5 among two 1s. On each outer pair, bit 0 means tag on
the left and bit 1 tag on the right. Launch
$(|00⟩+ηu|01⟩)/√2$, where $u=1,-1,i,-i$ and $η$ is a common unit
phase. Only the right pair needs coherent preparation. Fields from
left to right are $(-2,0,-2)$ on 00 and $(-2,0,2)$ on 01, in thirds.
The [primary](../../SPEC.md#primary) records singles on every contact
and leaves the two alternatives coherent. Use fresh copies. After
$n=1,2$ visits ask whether **both ends hold a tag**. Count every attempt.
This singles out 01. As a reference use only the isolated right pair,
its same two orders and fields and one visit, asking for a tag on
the right. Call this bank 0. Stable quadratures across banks are
required. The test also replaces 5 by 2, with fields zero. This keeps
the exchanges and removes the electric contrast. The latter control
requires terminal labels because 1 and 2 have equal charge.

## The interaction after eliminating the hidden orders

In all six orders the two outside fields have squared value four
each. The middle field is zero with one tag per side and $±4$ with
both on one side. These statements follow by counting tags to the
left of each cut. Remove the common scalar phase. On centre turns
01 and 10 have equal central labels, so they set the unit reference.
Each of 00 and 11 reaches its own hidden order. The identical two by
two blocks are
$$
\begin{pmatrix}a&b\\ b&c\end{pmatrix}
=\exp\left[-i\begin{pmatrix}g&-g\\-g&g+d\end{pmatrix}\right],
\qquad d=16χ .
$$
On the next turn the visible orders undergo $V=R⊗R$ with
$R=((1-i)I+(1+i)X)/2$ and $X$ the exchange. This uses the
[calibrated](polarization.md) $g=π/4$ and common matched exposures.
Each hidden order has two identical outer pairs and accrues
$e^{-iδ}$ from the middle field while the middle contact waits.
The [action](README.md#action-fixed-by-the-registered-contacts)
predicts $δ=d$. For the equal-charge control $d=δ=0$.

Allow independent $δ$ for the test. Set $M=e^{-iδ}b²$, $C=e^{-iδ}c$.
For either aligned input $x$ the central output is $ax+h$ and
$h'=Mx+Ch$, starting at $h=0$. Here $h$ is the hidden amplitude
times $b$. With $z$ denoting one list of delay, the exact effective
turn before $V$ is therefore
$$
\operatorname{diag}(K,1,1,K),\qquad K(z)=a+\frac{zM}{1-zC}.
$$
The ratio of the 00 and 11 diagonal product to the 01 and 10 product
is $K^2$. This cancels separate scalar factors on either side. It
equals one for a factorized diagonal response. The frequency origin
uses the equal-label reference and the known outer rotations. A
common change of scalar phase per entire list is unobservable.

## Recover the hidden phase

For each bank take $W=[p_1-p_{-1}+i(p_{-i}-p_i)]/2$. If the separate
inputs reach the selected outcome with amplitudes $A,B$, then
$W=ηA^*B$. Applying $V$ gives $(A,B)=(a,-i)/2$ after one list,
$(M,a-1)/2$ after two. The right reference gives $W_0=-iη/2$.
Consequently
$$
a^*=2W_1/W_0,\qquad
M^*=\frac{-2iW_2}{W_0(a-1)},\qquad C=\frac{-a^*M}{1-|a|^2}.
$$
The last identity uses unitarity of each symmetric two-order block.
The checks include an unknown .3 radian offset. Recording the input
order instead makes all three fringes vanish.

With ideal outer rotations and absolute error $10^{-6}$ in each
calibration probability, interval arithmetic gives
**$.1480<d<.1483$ and $.1479<δ<.1484$ radians** on the charged line.
Indeed put $y=d/2$, $w=\sqrt{g^2+y^2}<π/2$. Then
$\arg a+g=\arctan(y\tan w/w)-y$ increases strictly in $y$.
Its derivative is
$g^2\cos w(\sin w/w-\cos w)/(w^2|a|^2)>0$.
Bracket $d$ by the two endpoints. Since $M=i|b|^2e^{-i(d+δ)}$,
$-\arg(-iM)$ puts $d+δ$ between .2962 and .2964 modulo a turn.
The quoted wait price uses that lift. The inferred prices agree
with the independent pair prediction $16/108$. The bound assumes
the stated real exchange form and fixed central $g$.

## Two scales and a held test

For $z=e^{iω}$ the phase slope of $K^2$ is
$2(1-|C|^2)/|1-zC|^2$, by substitution of the unitarity identity.
Its peak is at $-\arg C$, moving from .785398 to 1.101894 radians
per end visit with charge. At the two chosen settings $z=i,-1$ the
phase changes from the equal-charge control are −.875431 and −.094794
radians modulo a turn. The bounds above give errors below .00012 on
each peak location and .0012 on each phase before subtraction.

Use separate late copies at $n=3,4,5,6$. Program the entrance
quadratures $u=-iz^n,+iz^n$ and average the differences of the two
terminal coincidence probabilities over those four stops. This is a
finite frequency comparison on the measured end clocks. It tests
the predicted impulse response, without assuming that this average
itself measures the infinite harmonic phase. The columns use exact
probabilities. The rival drops only the idle price, preserving all
single-turn sharp transitions and the full first-list response.

| Phase step per visit | Equal charge | Charged forecast | Charged replay | Rival |
|---|---:|---:|---:|---:|
| $π/2$ | .029297 | .126862 | .126862 | .083830 |
| $π$ | −.224609 | −.277011 | −.277011 | −.261703 |

The same $10^{-6}$ allowance including the late readings changes
each forecast comparison by less than .0013. These are resolution
requirements, with no sampling claim. The data test a **delayed
interaction** beyond separate propagation on the two sides. They
also show why its phase change alone cannot identify a running
coupling. After removing the measured return series,
$(K-a)(1-zC)/z=M$ at every frequency in this channel family.
No lightest charged threshold is measured. An extra hidden phase
of different origin gives precisely the same readings as the
electric wait price. The two scales are frequencies of a matched
comparison, with no independent mapping to physical momentum.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -m "$p.feedback"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_feedback"
~~~
