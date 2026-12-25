# Two adjacent windings on a Janus sphere

**2a · What can eight homes predict?** On 20 homes at seed 1044,
the eight homes around two adjacent pentagons pool their version 6
records. They know 59 of the 60 signed pages. Whichever legal last
page arrives, the field they read at version 7 has one positive core
in the first pentagon and one negative core in the second.

Janus v1 is a research candidate. The final law has not been found.
[Recorded pages](records/pair.json) · [Detector and forecast](fields/pair.py) · [Core count](fields/cores.py) · [Tests](test_pair.py) · [Causal set on this opening](CAUSAL.md)

## Repeat the comparison

From the repository root, use the [model environment](../../README.md)
with assertions enabled. The first command regenerates the receipt.
The second checks all 144 last inputs by running the native law.

```sh
python -m model.candidate_laws.janus.fields.pair
python -m pytest -q model/candidate_laws/janus/test_pair.py
```

Both use screen home numbers. The opening fixes all requests and private
poles before any reply. After a home seals at v4, it collects records.
No further request, drive or adjustment maintains the pair. The hand of
each receiver advances by $\pi/(6\log 3)$ per version in modular units.
Compare the oriented loops $(0,1,3,4,2)$ and $(0,2,8,9,5)$ on equal
local readings since each receiver's own seal. They share contact 0–2.

| Preparation | v6 | v7 | v8 |
|---|---|---|---|
| Seed 1044 | +1, −1 | +1, −1 | 0, 0 |
| Opposite pole at home 2, slot 3 | +1, −1 | 0, 0 | 0, 0 |

The control changes both signs on one page and preserves every product
$w=xy$. It preserves the initial indices. The complete v6 records differ
and predict different v7 readings. This example was chosen after examining
ordinary openings. It establishes a finite implication on these records,
without estimating how often such pairs occur. The pair lasts one
observed interval and fails a two-interval persistence test.

## The detector

Each home sums the two reported signs separately in the requested bins.
For each complete seal count its three authored pages once. Write the
twelve bin totals as $X=\sum x e_q$ and $Y=\sum y e_q$.
With $V$ the matrix of unit icosahedral directions put $a=VX$, $b=VY$.
The reading is the two real numbers

$$ Z=(\|a\|^2-\|b\|^2,\ 2a\cdot b). $$

Join consecutive commands linearly, then evaluate $Z$. The signed number
of turns around zero is the winding. Reversing the loop reverses the sign.
The loops use the cyclic order of the received prefixes. A boundary through
zero leaves the winding undefined.

**Link to the port algebra.** If $H$ denotes adjacency of port directions
and $T$ sends each direction to its opposite, their dot products give
$V^\top V=(I+H/\sqrt5)(I-T)$. This is four times an orthogonal projector of
rank three. For the [installed algebra](../../archived_laws/fold/GAUGE.md),
it selects the three-dimensional simple ideal. To see this, the six
opposite sums $e_i+e_{\bar i}$ span the constants and an irreducible five.
Proper turns act doubly transitively on the six pairs because a turn about
one pair cycles the other five. The five must therefore lie in the
eight-dimensional ideal. The brackets of opposite sums for port pairs
$(1,7),(7,0),(0,1)$ are odd and independent. On the three coordinates
$(0,1,7)$ they give the identity matrix. Each satisfies $Hc=-\sqrt5 c$,
by the [generator coefficients](../../archived_laws/fold/instrument.py).
These three and the five fill the eight. The bracket acts by skew
matrices, leaving the orthogonal complement of the eight and the centre
as the three-dimensional ideal. The projector above annihilates both
the eight and the centre.

Both vectors turn together under a change of port frame. The two
numbers in $Z$ are unchanged. At a simple zero the projected vectors
are perpendicular and have the same nonzero length. Their Lie bracket
is nonzero. This describes two inferred command directions. A physical
gauge charge would require a measurement on a transported excitation.

## Predicting the next reading

**2b · Shared evidence.** The eight v6 books together contain 18 complete
seals. Match reciprocal prefixes to find neighbours in question order.
Two distinct first pages are absent from the 18 authored lists. They
distinguish the two remaining authors. One prefix gives all three pages
of one, the other gives two. The two-page prefix is enough to fix its
author's next input direction by the [memory rule](SPEC.md#one-exchange).

The next complete seals for each receiver come from the neighbours of
the authors it holds. All those neighbourhood lists are in the pool.
The predictor enumerates the twelve requests and twelve private poles
for the missing third reply. They give 44 distinct possible pages.
Their multiplicities count inputs. The pole law supplies the probabilities.
Every completion gives the first row's v7 indices. The corresponding
v6 records of the control predict its loss of winding. The predictor
has no seed, final book or version 7 input. The [test](test_pair.py)
changes the last slot of home 19 in the original opening, checks the
unchanged early books and measures both contours on each fresh run.

## What persists between readings?

All sign tests use integers in the basis $1,\sqrt5$. Let $B$ be the
polar form of $Z$ on pairs of commands, so $Z(p)=B(p,p)$. On any convex
mixture of commands $p_i$, the value of $Z$ is a convex combination of
the values $B(p_i,p_j)$. If one coordinate has a strict common sign
on all these coefficients, zero is excluded. Where this test is
inconclusive the reader bisects the domain and tries again.

**Recorded endpoints.** For a triangular filling with commands $p,q,r$,
the two derivatives in triangle coordinates at $s$ are $2B(s,q-p)$
and $2B(s,r-p)$. Their determinant is quadratic. Test the signs of its
six polarized coefficients on each subtriangle. A strict common sign
makes every zero simple with that sign. The boundary winding then
counts the zeros without cancellation. Recursing over every choice
of diagonal in the convex pentagon gives the same count at each
recorded endpoint. A nonzero winding in the table has exactly one
core there. A zero entry has none. This test uses affine commands
on each triangle with no additional interior vertices.

**Interval.** On each of the nine boundary contacts test all convex
mixtures of the four endpoint commands at v6 and v7. For the original
run all nine exclude zero. Any continuous interpolation of these
boundary records within those hulls preserves the two windings throughout
the interval. This stronger statement uses the measured v7 commands.
The earlier prediction of the v7 indices alone does not supply it.

**Limit.** Extra opposite zeros inside a loop can cancel in its net index
between observations. A [comparison between readings](WINDING.md) finds
such a pair in one reconstruction of this opening and predicts the contact change through v8. A moving or bound pair of identified particles
would need further evidence. At full collection all homes have the
same field value. A constant reading gives zero winding if nonzero
and an undefined winding otherwise. This detector therefore cannot
show permanent winding on this finite sphere.
