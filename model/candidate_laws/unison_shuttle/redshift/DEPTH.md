# What exterior clocks can tell us about depth

**2b · Conditional comparison.** Suppose all 80 owners in the
[clock test](PLAN.md) could compare the exact static potential
$U(x)=\int |x-y|^{-1}d\mu(y)$ on a unit sphere in a Euclidean
three-ball. Even all possible directions and a known total positive
weight leave the source depth ambiguous when its angular distribution
is free. This is a limit on inference. The plan fixes the angular
weights at their reported positions, so its two specific templates
can still differ.

## A positive alternative for every interior point

Spread each point of weight $m$ at $y$ uniformly over a small sphere
**centred on that point**, of radius $0<b<1-|y|$. At distance
$d=|x-y|>0$ from the point, the polar cosine $t$ has uniform measure
$dt/2$ by the area element in three dimensions. For $d\ne b$,

$$
\frac m2\int_{-1}^1\frac{dt}{\sqrt{d^2+b^2-2dbt}}
=\frac{m(d+b-|d-b|)}{2db}
=\frac{m}{\max(d,b)}.
$$

Every exterior receiver has $d>b$. The replacement preserves each
weight, its centroid and the sum of potentials in every direction
while changing the radial distribution. [Depth.lean](Depth.lean)
proves the integral and its consequence for a finite catalogue with
arbitrary receiver set. Its theorem **separate** shows how one clock
inside two alternative shells and one outside distinguish their
radii at fixed positive gain.

## Moving all the weight to one larger radius

For a point at $0<a=|y|<b<1$, put the same weight on the sphere
**centred at the origin**, now with nonuniform density at $b\omega$

$$
d\mu_b = m\,\frac{1-|y/b|^2}{|\omega-y/b|^3}
\frac{d\Omega(\omega)}{4\pi}.
$$

This is positive and integrates to $m$. Apply the
[Poisson formula, Axler, Bourdon and Ramey, §1, equations 1.14–1.15 and Theorem 1.17](https://www.axler.net/HFT.pdf#page=19)
to the constant 1 and to $z\mapsto |x-bz|^{-1}$ at $z=y/b$.
For $|x|>b$ the latter is harmonic on a neighbourhood of the closed
unit ball. Thus the shell gives exactly $m/|x-y|$. Sum over points
inside $b$ to move a whole catalogue. Even a second *exterior*
radius and all exterior gradients agree. The Poisson step uses
the cited analytic result outside Lean.

## A comparison that can distinguish the alternatives

Place an independently located clock at the centre. For one point
and its replacement it sees $m/a$ and $m/b$ respectively. Two
unit-radius references along and against $y$ see the same values
$u=m/(1-a)$ and $v=m/(1+a)$ in both models. For a common affine
reading $L=C+gU$ with $g\ne0$, compare

$$
\frac{L_{\rm centre}-L_{\rm far}}{L_{\rm near}-L_{\rm far}}.
$$

The point exceeds the shell by $m(1/a-1/b)/(u-v)>0$.
The theorem **distinguish** checks this ordering even if each model
chooses its own gain and offset. For several points the central
gaps add, and any two unequal exterior readings suffice. A flat
exterior needs an independent gain calibration for this test.

The interior clock, independent distances, removal of propagation
delays, static source assignment and lapse coupling are hypotheses.
A [measured energy bound](../fringe/BOUND.md) alone supplies none
of them. This comparison has no interior reading in the seal test.
It neither establishes gravity on Shuttle nor excludes other kernels.
