# Removing an unknown bridge background

**The three recorded spectator settings suffice if the parent and colour
responses have a rational ratio.** A fourth setting drops that assumption.
Both statements concern exact probabilities in the
[bridge experiment](README.md). This is a retrospective inference.

Hold the material order fixed at 726–1049. Change only the stock at 732
from vacancy to colour to label 5, with responses $x=0,c,v$. The fourth
setting is label 4, $x=u$. It is a proposed control, absent from the bank.
The settings refer to material labels even if two responses coincide.
Assume $c\ne0$, $u+v=d\ne0$, one fixed real split and a common nonzero
real gain $g$. Use the same coherent echo, private coins and second-word
return measurement as in the [three-cycle calculation](README.md#a-test-using-locations-alone).

Let the opening be $F+x$ with arbitrary common $F$. The two phases
relative to blank are

$$
a_x=\alpha e^{-2igux},\qquad b_x=\beta e^{-2igvx}.
$$

The square law gives $\alpha=e^{-ig(u^2+2Fu)}$ and likewise for
$\beta$ with $v$. The proof allows **any** fixed unit factors here.
It also allows either echo sign and signed responses. It requires the
same spectator shifts as the product responses and excludes an
untracked phase or compensating charge that changes with the setting.

## What the return counts imply

Require $R=p_1p_3-(p_2-p_1)^2=0$ and $p_2<3/4$ at each setting.
Then $a_x=1$ and $\operatorname{Re}b_x=1-8p_2/3$. At vacancy and
colour require the latter two numbers to be $\cos(1/12)$ and
$\cos(1/36)$ respectively, as in the exact one-record calculation.
Thus $b_c/b_0$ gives

$$
z=\frac{gcv}{\pi}
=\ell+\frac{\epsilon_c/36-\epsilon_0/12}{2\pi},
\qquad \ell\in\mathbb Z,\quad \epsilon_c,\epsilon_0\in\{-1,1\}.
$$

The numerator of the correction is a nonzero rational for **every**
choice of the two signs. Hence $z$ is irrational, allowing all full
turns. More generally it suffices that every compatible phase difference
is an irrational multiple of $2\pi$.

Suppose $u\ne0$. Dividing $a_c,a_v$ by $a_0$ gives integers
$n=gcu/\pi\ne0$ and $k=gvu/\pi$.

* **Three settings.** If $d/c$ is rational, then $v/c=k/n$ and
  $u/c=d/c-k/n$ are rational. Thus $z=n(v/c)/(u/c)$ is rational,
  a contradiction. Alternatively, a calibrated irrational $gc^2/\pi$
  already contradicts $n=(gc^2/\pi)(u/c)$ without the cosine data.
* **Four settings.** Now $a_u/a_0=1$ gives the additional integer
  $h=gu^2/\pi\ne0$. Then $z=nk/h$ is rational, again impossible.
  No parent ratio or numerical gain is needed.

Thus $u=0$ and $v=d$. There is no bound on the split in this argument.

## Two controls

1. With $c=1$, $g=1/108$, $u=216\pi$, $v=-3$ and $F=-108\pi$,
   the first three settings reproduce the **entire** installed phase
   pair at each setting. Here $d/c$ is irrational. The fourth exposes
   $h=432\pi$, which is not an integer.
2. With $g=2\pi/5$, $c=1$, $F=0$, both $(0,-3)$ and $(5,-8)$ give
   identical phases at all four material settings. Their corresponding
   charges agree modulo five. The irrationality test fails here.

The [exact checks](test_offset.py) cover both aliases and all cosine
signs. Rounded frequencies cannot certify an irrational phase or exact
zero. The existing rates come from the assigned responses. This eliminates
an unknown common background in the inverse problem and leaves independent
physical selection open.
