# Which statistical surface gives the area change?

**2b · A matched survey gives the entropy balance at one fixed
statistical volume.** The direct three-coordinate ruler fails the
same comparison. Both use the same four measured exterior signs.
The difference matters because neither instrument has been
identified with independent physical lengths or clock rates.

[Records](MEASURE.md) · [Raw ruler](ruler.py) · [Exact check](exact.py) ·
[Matched ball](ball.py) · [Tests](test_outside.py) · [Lean](Outside.lean)

## What is being tested?

At each retained comparison let $p$ be the probability of
the route with the larger count, $p_0=4^g/(1+4^g)$ the reference
and $J=2+g(2X-1)$. Keep the outside transactions through the stop.
Allow changes of the route weights with the **conditional outside
detectors held fixed**. One such family comes from the
[disclosed central setting](MEASURE.md#predict-a-separate-measurement-using-the-inside-report).
A two-sided interpolation is obtained by weighting a record by
$1+t f$ and normalizing for $|t|<1$. This is a change in the
conditional ensemble. The observer can perform it on records.
It supplies no new experimental outcome.

With $S$ the binary transaction entropy in nats,

$$
 S(p)-S(p_0)=-\log 2\,\Delta\mathbb E J
                  -D_{\rm KL}(p\Vert p_0).
$$

This is the [finite record bound](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222)
on these two routes. A successful area comparison at fixed volume
must have $\eta A'_p=g\log4$ at the reference. For $g=0$
the first derivative is zero for both routes. Test $g=1,2$
at the same calibration and volume. All four L3 settlements
contain both kinds of comparison.

## First use the four readings directly

Let $y$ be the exterior sign word. Project off the mean of its
four components using the three orthonormal contrasts

$$
 z=B^\top y,\qquad B=\tfrac12
 \begin{pmatrix}
 1&1&1\\1&-1&-1\\-1&1&-1\\-1&-1&1
 \end{pmatrix}.
$$

Permuting the appointments just rotates or reflects these scores.
The score coordinates are statistical settings. Their relation to
the rank-three spatial band is open. Give each word weight
$\exp(u\cdot z)$ against the measured detector's law and normalize.
This is an explicitly chosen family of questions. All geometry
below compares distributions of answers. The law of a word uses
only the [four exterior measurements](MEASURE.md#hide-the-route).

Use the Fisher metric in these three parameters, with a sphere
of positive curvature taken to have positive scalar curvature.
At the origin put $G=\operatorname{Cov}(z)$, and let $C$ be
the centred third moment tensor. In coordinates orthonormal for
$G$ the scalar curvature of this exponential family is

$$
 R=\tfrac14\left(\sum_{ijk} C_{ijk}^2
                   -\sum_k\left(\sum_i C_{iik}\right)^2\right).
$$

For instance, differentiating twice the embedding by twice the
square root of each probability gives normal second derivatives.
The Euclidean Gauss equation gives the expression above, as
checked [separately](ruler.py). At fixed small volume
$4\pi\ell^3/3$, the [small-ball calculation](../seal_survey/AREA.md)
gives $A=4\pi\ell^2(1-R\ell^2/30+O(\ell^4))$ in units of the
statistical length. Thus $-R'_p/g$ has to be the same on both
positive gaps for a common nonzero leading response.

| Meter | $g$ | $R$ | $\partial_p R$ | $-\partial_p R/g$ |
|---|---:|---:|---:|---:|
| Outside | 1 | 0.028198 | −0.121223 | 0.121223 |
| Outside | 2 | 0.000587 | −0.020221 | 0.010110 |
| Contrast | 1 | 0.532153 | −1.161621 | 1.161621 |
| Contrast | 2 | 0 | 0 | 0 |

These are [predictions](ruler.json) from the calibrated joint
law. No single sphere supplied an empirical curvature derivative.

### Can a change of precision rescue this comparison?

Let $x=c^2$ with $c$ the mean sign on a forced hold, common to
all four binary meters. Keep conditional independence and a fair
sign on free contacts. Write $a,b$ for the last column at
$g=1,2$. For every $0<x\le1$,

$$
 b=\frac{867 x (1-x)^2(34+x)}{4(17-x)^4}\ge0,
 \qquad 2a-17b>0.
$$

[Exact arithmetic](exact.py) sums the 16 words again in unscaled
axes $(1,-1,0,0),(1,1,-2,0),(1,1,1,-3)$. Permutation symmetry
of the first three contacts makes their covariance diagonal.
Differentiate the rational expression for $R$ at $p_0$.
For the numerator and denominator of $(2a-17b)/x^2$ separately,
substitute $x=t/(1+t)$ and multiply by $(1+t)^{\deg}$.
Every [integer coefficient](exact.json) is positive, including
the leading one that controls $x=1$. At $x=0$ there is no
route signal. This rules out a common leading price in this
class, even though both one-sided derivatives have the right
sign. [common_price](Outside.lean) checks the incompatibility.

## Compare with a second measured encounter

Use a second pair in the same settlement at the same $g$.
The reference stays at $p_0$. The first member is the source.
Make a uniformly weighted question out of eight actual answers.
Count a **disagreement** on the source and an **agreement** on
the reference. Thus the measured fraction on a matched pair
is $(4+D_{\rm source}-D_{\rm ref})/8$. All eight terms enter
one fraction. The [matched records](MATCH.md) test its mean $Q$.

$$
 Q=\tfrac12+\frac{c}{16}\Delta\mathbb E J.
$$

Only the reference value one half comes from matching by design.
The slope is predicted by the law for the exterior reports.
The means can also be calculated from the joint sign distribution
by summing the hit frequencies. The [two calculations](ball.py)
agree. No transaction count enters the measurement of $Q$.

### Independent calculation of the statistical area

Erase the word on a miss. On a hit retain the four signs of
the chosen arm. Hold the fraction of hits fixed as the survey
question varies. Let $w(y)$ be the conditional distribution of
these retained words, and $z=B^\top y$ the same contrasts as
above. For small $u$, weight the hits by $(1+u\cdot z)^2$,
normalizing within the hits. This **choice of instrument**
changes the earlier ruler. It is a conditional survey on the
available reports, with a separate erasure probability. It
neither changes the repair nor sends a new signal.

Under the map to twice the square roots of the probabilities,
the erasure coordinate is constant. The others trace the
sphere of radius $2\sqrt Q$ in the span of $\sqrt w$ and
$\sqrt w z_i$. The span has dimension four when the contrast
covariance has rank three. This is a three-dimensional patch.
To see how far it extends, centre and whiten $z$ to obtain $h$.
A unit direction $n$ and angle $\chi$ give amplitudes proportional
to $\sqrt w(\cos\chi+\sin\chi\,n\cdot h)$. Positivity holds in
all directions when $\tan\chi\max\|h\|<1$. The [rank and
radius checks](ball.json) separate the predicted distribution
from empirical frequencies. Sparse counts can leave too little
support to fit this chart.

Use a common length calibration $L$ per Fisher unit. Direct
integration of the round metric, with $a=2L\sqrt Q$, gives

$$
 A=16\pi L^2 Q\sin^2\chi,\qquad
 V=16\pi L^3 Q^{3/2}(\chi-\sin\chi\cos\chi).
$$

Here the observer is at the centre in **question space**.
This is an exact statistical ball. Treating it as the geometry
inferred by a freely ranging observer needs more evidence.

### Fixed volume and the entropy ceiling

Choose $\chi_0=0.10$ at $Q_0=1/2$ for the numerical check.
Keep its volume fixed by moving the rim. As in the
[paper's calculation](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2442),

$$
 A'_Q=16\pi L^2\Phi(\chi),\qquad
 \Phi=\sin^2\chi-\tfrac32\cot\chi(\chi-\sin\chi\cos\chi).
$$

The derivative is positive and decreases with $Q$.
Indeed $2\sin^2\chi\,\Phi'=3(\chi-\sin\chi\cos\chi)
-2\sin^3\chi\cos\chi$ vanishes at zero and has derivative
$8\sin^4\chi$. The rim angle decreases at fixed volume.
The graph of area therefore lies below its tangent.
With one detector and this fixed volume, set

$$
 \eta=\frac{\ln2}{c\pi L^2\Phi(\chi_0)} .
$$

Then for either gap and every admitted route reweighting
within the chart,

$$
 \Delta (S+\eta A)\ \le\ -D_{\rm KL}(p\Vert p_0),
 \qquad S'_p+\eta A'_p=0\quad\text{at }p_0.
$$

This uses the entropy identity and the area tangent.
[ceiling](Outside.lean) checks the combination. The
[saturated ceiling theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40)
gives first-order balance. It is a complete implication for the
specified statistical instrument at one volume. Changing the
reference arm or varying both arms is outside this proof.

**Controls.** For the contrast detector and $L=1$ the implied
price is 11,042.29. Changing the reference gap from 1 to 2 gives
8,058.72 for the first gap. Dropping the reference leaves the
unmatched hit fraction at $0.325$ or $8/17$ for the two gaps.
The slopes then require different prices at common volume.
Even with matching, halving the reference angle changes the price
to 176,550.51. The one-sided detector also changes the price.
Thus this calculation supplies no scale-independent gravitational
coupling. It holds the binary region fixed when changing the
survey radius. A physical small-ball limit would also have to
derive how the matter contribution scales with that radius.

The distinction matters for [Jacobson's small-ball argument](https://arxiv.org/abs/1505.04753)
and for [holographic entanglement entropy](https://arxiv.org/abs/hep-th/0603001).
Their geometric and quantum assumptions have not been established
for these classical transaction probabilities. The [clock check](CLOCK.md)
tests an additional identification on the same recorded comparison.
