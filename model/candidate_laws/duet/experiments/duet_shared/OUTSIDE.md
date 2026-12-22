# Can other clocks predict the records on a missing face?

**At the level of exact rates, yes.** Keep every report involving
homes 10 through 14 out of the input. On the other 15 homes,
15 individual readings and 14 pair readings suffice to reconstruct
the mean occupation of all 190 placements before two halves reunite.
Ten of those pair readings also distinguish [Duet](../../SPEC.md)
from [Duet Shared](README.md) for every mixture of the specified
launches. The final law remains open.

This is a finite calculation on the two laws. It uses the delivered
contact graph from the [Duet pulse](ECHO.md) as a supplied calibration
for both. The new predictions concern two halves. The single pulse
archive supplies no sample estimates of them.

A [separate two-half experiment](FACE.md) tests a prediction
with ten ring observers. They count payments and read prices.
Observer 13 can also test the ordered answers with prices hidden.

[Exact inverse and forward calculation](outside.py) ·
[Tests](test_outside.py) · [Duet source comparison](../../geometry/SOURCE.md)

## 1 · What is prepared

Use the complete Level 0 sphere, upper hands, single loads and
blank edges. All homes have reserve 3 except the two ends of one
edge, each with a spare half. The edge can have any distribution.
Use the ordinary proposals and stop on the first payment bringing
both halves together. A sample at a question refers to the incoming
placement. Pool counts before dividing by the total number of
questions of that type. The theorem concerns the ratio of
expectations, including runs with no such question. It does not
concern the mean of within-run fractions.

Write $x_{ij}$ for the expected number of questions with the two
halves at $i,j$ divided by the expected total. An offer is independent
of the placement before it. This makes the same $x$ apply to every
specified load contact, including those outside the face. The
stopping payment is a reserve question.

## 2a · What the outside homes read

Use $p$ for the empty ready rate, $z=\exp(-1/32)$ and $g=1-z$.
These are the [upper hand calibrations](ECHO.md). For each ready
bit $X_i$ form $Y_i=1-X_i/p$, retaining waits. Use load questions
with both homes outside the face. At each home take the mean of
$Y_i$. On selected edges take the mean of $Y_iY_j$ on the same
question. No price, assignment of halves, launch label or timestamp
enters these statistics.

An empty home gives conditional mean zero and an occupied home
gives $g$. If either is empty the product mean vanishes. For two
holders Duet gives joint ready probability $p^2z^2$. The common
admission draw of Duet Shared gives $p^2z$. Thus

$$
\mathbb E Y_i=g\sum_{j\ne i}x_{ij},\qquad
\mathbb E Y_iY_j=c x_{ij},\qquad
c=\begin{cases}g^2&\text{Duet},\\g&\text{Duet Shared}.\end{cases}
$$

The ten edges of the ring join 5 through 9 to 15 through 19.
Add the four edges 0–1, 0–4, 2–9 and 3–8. The contact graph
determines this choice. No edge touches the missing face.

### Which rule supplied the rates?

Each transfer to an empty home has the same probability per directed
offer. In these units each directed reunion has rate $r=z$ on Duet
and $r=1$ on Duet Shared. Define $H_r$ on the 190 placements.
Put $-1$ on each allowed move to a distinct placement. On the
diagonal put the number of such moves plus $2r$ on adjacent pairs,
just the number of moves elsewhere. This is the loss matrix in
units of the common directed payment rate. Its quadratic form sums
squared differences and a positive term on adjacent placements.
Every placement can reach an adjacent one, so $H_r$ is invertible.

Let $E$ denote the 30 adjacent placements. Since
$H_r\mathbf1=2r\mathbf1_E$, a uniform edge launch gives uniform
pooled occupation. All edge launches have the same expected total
exposure by edge symmetry. Summing the occupation equation fixes
the pooled adjacent fraction at $30/190=3/19$ for every launch.
The sum $S$ of the ten measured ring products on Duet is at most
$3g^2/19$.

On Duet Shared write $H_1=6I-A$ where $A$ counts moves between
distinct placements. For a launch at edge $e$ the ring occupation is

$$
\frac1{19}\sum_{k\ge0}[(A/6)^k\mathbf1_{\rm ring}]_e .
$$

Indeed $H_1^{-1}$ applied to a unit edge launch sums to $19/6$.
All terms are nonnegative. The [integer count](outside.py) through
$k=64$ gives at least .02551 over all 30 starts, greater than $1/64$.
Using $1/33<g<1/32$ gives disjoint intervals

$$
0\le S_{\rm Duet}\le\frac3{19\cdot32^2},\qquad
\frac1{64\cdot33}\le S_{\rm Shared}\le\frac3{19\cdot32}.
$$

The upper limit for Duet is below .000155. The lower limit for
Duet Shared exceeds .000473. Given an error interval, keep each
rule whose bound it intersects. If neither survives, check the
preparation, calibration and law. Intersection alone does not
certify a fit.

### A finite decision without an exposure estimate

For each complete release add $Y_iY_j$ over every load question
on the ten ring edges. An empty record contributes zero. Call this
sum $Z$. In a binary test with one of these two rules, choose Duet
Shared when the average $Z$ is at least .0195. At 110,000 independent
releases the [error bound](outside.py) under either rule is at most
$5/104$. This is a sufficient count from the proof. No such sample
is used here.

To see this, write $\ell=13/600$ for the offer probability of one
load edge and $\alpha=p^2z/600$ for the proposal probability of a
particular transfer to an empty home. The mean number of proposals
through reunion is $T=19/(6r\alpha)$. Since $p>40/41$,
$\alpha>1/660$, so $1900<T<2160$. Hence $\mathbb E Z=\ell TS$.
The upper Duet bound gives less than .00722. The lower ring fraction
.0255 on Duet Shared gives more than .03181. Both means are over
.012 from the decision threshold.

For the second moment let $b=(1-p)/p<1/40$ and $a=1/32$.
An empty home gives $\mathbb E Y^2=b$. A holder gives $g+zb$.
On an edge with no holder the product has second moment $b^2$.
One holder adds at most $ab$. Two holders give at most $b^2+a$,
since a common rejection contributes $g$ on Duet Shared and
independent admissions give $(g+zb)^2$ on Duet. At most four
ring edges touch a holder. The pooled chance of a doubly occupied
ring edge is at most $3/19$ summed over the ring. Thus the expected
sum of squares is bounded by

$$\ell T(10b^2+4ab+3a/19).$$

Only a ring placement gives a nonzero expected score on the next
proposal, at most $\ell a$. Starting anywhere, the expected
number of proposals in adjacent placements through reunion is
$1/(2r\alpha)$, since each has that reciprocal chance of ending
the release. Thus any remaining expected score is between zero
and $B=\ell a/(2r\alpha)$. A scored load question changes neither
placement nor future upper-block rates. Conditional on the placement,
its signed score therefore factors from the future mean. The cross
terms in $\mathbb E Z^2$ contribute at most $2B\mathbb E Z\le2B^2$.
Together the bounds give $\mathbb E Z^2<.8$. The one-sided variance
inequality for $n$ independent releases bounds the risk by
$.8/(.8+n\cdot.012^2)$. It counts entire releases as independent,
allowing correlated reports and arbitrary edge mixtures within
the stated protocol.

### Reconstructing the missing records

Outside $E$ there is no initial deposit and every transfer out has
six equally weighted directions. Each nonadjacent $x_{ij}$ is
therefore the average of its six neighbours in the placement graph.
These 160 linear relations leave 30 free edge values. To see
uniqueness given the edge values, take a maximum absolute difference
between two extensions. A positive maximum propagates along equal
neighbours until it reaches the boundary where the difference is zero.

Append normalization, the 15 marginals and the 14 measured edge
occupations. The [solver](outside.py) constructs 30 rational columns
satisfying the homogeneous interior equations and giving the identity
on these 30 additional rows. It checks the integer product after
clearing denominators. Thus the readings determine every $x_{ij}$.

The edge launches span 29 dimensions after normalization, since
$H_r$ is invertible and their exposures agree. A linear reader with
these 15 individual means needs at least 14 additional scalar means
to recover the whole table. The construction meets this bound.
It makes no minimality claim for a different detector or for just
one face statistic.

## 2b · What this tells the hidden face

Take the five diagonal placements in the face. They constitute the
same small region in both of [Duet's proposed charts](../../geometry/CLOCK.md)
at the specified cuts. Let $a,b,d$ sum the inferred single-home
occupancies over 0–4, 5–9 and 15–19 respectively. Let $R=S/c$.
The sum of the five recovered diagonal probabilities reduces exactly to

$$
\frac{55217989}{123113787}
-\frac{1333}{6294}a-\frac{2653157}{25918692}b
-\frac{14702425}{25918692}d+\frac{724}{2059}R .
$$

Only the ten ring products enter this sum. The entire table also
predicts each withheld marginal and each diagonal product on a face
question using the same two-home formula. The tests compare the
recovered table with the forward calculation for every pure launch
and with the [independent source variation](../../geometry/source.py)
at shifts $0,\pm.16$. They also construct two positive launch
mixtures with equal outside single means and 13 equal selected
products. Changing the remaining product on 5–15 changes the
diagonal probability.

### How precise would the clocks have to be?

If every input mean of $Y_i$ or $Y_iY_j$ has absolute error at most
$\epsilon$, multiply the following rounded upper bounds by
$\epsilon$. They sum absolute coefficients and require no independence
between the readings. They assume the correct rule and exact $p,z$.

| Reading | Duet | Duet Shared |
| --- | ---: | ---: |
| Five diagonals together | 3,858 | 258 |
| Any one of the 190 placements | 348,329 | 20,370 |

The largest error bound is severe. Exact recovery gives no assurance
that a finite archive resolves a shift. This result gives an
ensemble prediction for a missing face. It does not track the
two halves on a particular release. Both charts survive. Establishing
matter stress in a proper region requires independent ranges and a
source calibration on the same records.

~~~sh
python -m model.candidate_laws.duet.experiments.duet_shared.outside
~~~
