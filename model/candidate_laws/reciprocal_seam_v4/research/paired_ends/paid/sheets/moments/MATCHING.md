# Can one v4 matching account for the local work distribution?

**1 · The first four diagonal moments exclude every sharp launch
on one frozen matching with a common exchange coefficient.**
The conclusion allows an unknown positive scale and energy offset.
It also excludes any coherent launch supported on at most two
prices. It concerns a specific transfer of the work instrument.

[Design](CONTROL.md) · [Reader](reader.py) · [Registered matrices](compare.py) ·
[Spectral checks](test_moments.py) · [Scalar implications](Work.lean)

## What is compared?

L and R use the [first seat](README.md) with both supplies.
For a proposed v4 realization compare the spectral distribution
of the instantaneous generator in one fixed stock word with its
compatible field, on one live matching. This comparison would
require an unwrapped energy instrument for that launch, for
example a switched reference with the supplied work store.
The registered records below fix the contact and its generator.
They do not contain a new measurement with that instrument.
A sweep phase or an occupation after several contacts would
give a different experiment.

Let V, S and F be the second, third and fourth central moments
of the signed work distribution. For both banks the simultaneous
intervals are contained in

| Quantity | Range |
| --- | ---: |
| V F − V³ − S² | .1178441 to .1178454 |
| F/V² | 1.417134 to 1.417138 |
| V divided by the squared magnitude of the first link | 1.611328 to 1.611331 |

The first row has units of the sixth power of the local work
unit. Its sign and both ratios are invariant under a common
change of unit and zero.

## How many independent exchanges?

The [matching generator](../../../../../dynamics.py) has a diagonal
electric price and one term g(I−swap) per active bond. From a sharp
launch discard self-swaps. Different remaining swaps produce
orthogonal words. With n distinct swaps, V = ng² from the squared
norm of the off-diagonal column. A specified sharp output with
a resolved direct transition has squared amplitude g² in this
generator. Measuring both phases of the first link therefore
requires an integer in the last row for a sharp-to-sharp mapping.
The measured interval contains none.

The first two rows alone require no choice of output. Within
one matching, live edges have no common holder. Each swap
changes only its own electric reading at fixed exterior flux
on the tree. Other field terms are constant on the orbit.
The orbit from the word is a product of two-choice contacts,
one per distinct active swap. Its sharp input factors, so the
spectral distribution is a convolution. Subtract the initial
diagonal of a single contact. Its two by two matrix has diagonal
0 and d, and off-diagonal −g. Applying the square to the first
basis vector gives components g² and −gd. Thus its variance is
g² and fourth moment g⁴+g²d². Counting the six ways two different
contacts can each occur twice gives

    F = (3n²−2n)g⁴ + g² Σ dᵢ².

For n ≥ 2 the ratio F/V² is at least two. For n ≤ 1 the
distribution has at most two prices. On any such support the
square of work is affine in work. The Gram determinant of one,
work and work squared therefore vanishes. It equals the first
row of the table, which is positive. This last argument includes
any coherent state with support on at most two prices.

## Controls and scope

Rebuild the two [Level 4 holdings at 1950](../points/CLOCK.md)
with f = −1, 0. For the [Level 202 registration at D](../points/STAR.md)
use the lower at D, colours 1, 2, 3 at H, G, I and the electric
readings 1, −3, 1 in IG, DG, HG order. The linked preparations
give the manifests, seeds and observer records. Diagonalize each
matching separately, testing both sharp words on each holding and
all 24 words on each of the three star matchings. The variance
ratio agrees with one to within 10⁻¹² in the replay. A
[separate six-site tree](test_moments.py) checks one, two and
three exchanges with unequal electric differences under a changed
clock and offset.

A sequence of overlapping matchings, a coherent preparation with
more than two prices or an extended apparatus may produce other
distributions. The [pulse agreement](README.md) fixes a compatible
numerical rate for the guide. It leaves the construction of the
charged instrument from such operations open.
