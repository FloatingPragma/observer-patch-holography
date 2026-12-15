# Can a fixed release separate the bulk price from the cost of the ends?

**Two moving splittings predict a mean work difference of .0277699 to
.0277857 in phase units.** The holders measure 1/36 in magnitude. The
cheapest promotion out of the five occupied low modes costs .4857242.
A second promotion between paired moving modes costs .9712028. Both
fall inside their predicted intervals. The small mean difference
compares broad signals. It is not a transition between stationary
levels of this finite device.

## What changes in the apparatus?

Keep the [source](PREPARATION.md), the ten holders, the launch with
five independent tracks and their matched counts. As in the
[disjoint comparison](CLOCK.md), link 4–5 participates and there are
no end charges. Hold every contact active under one static sum on each
track. This is the simultaneous control in [v4](../../dynamics.py).
The paid exchange on one edge has gain g = π/4. The construction
requires neither a physical clock conversion nor a switch during the
exposure. Preparation and readout use supplied coherent rotations,
including the link records. No circuit cost is inferred for them.

At one count let U denote the single-track propagation in position
order. The [detector](passive.py) keeps five lowers throughout. For
each j from 1 to 9, occupy four other distinct roots excluding 0 and
j. Put the fifth input on (j + w0)/√2, using holder labels as basis
vectors and w drawn from 1, i, −1, −i. Measure the total load at 0
or on (i + z0)/√2 using each nonzero holder i and the same four
choices of z. All 1,332 means include failures. The four spectator
contributions are constant as w varies. The additive reading follows
from the [order calculation](CLOCK.md).

For i,j positive the signal contributes

    |Uᵢⱼ + w Uᵢ₀ + z* U₀ⱼ + z* w U₀₀|² / 4.

Weight the means by w z*, sum over both phases and divide by four.
Only Vᵢⱼ = Uᵢⱼ U₀₀* survives. For output 0 use weight w and divide
the sum by two. The real symmetric generator makes U symmetric.
Complete column zero by reflection and set V₀₀ to the squared norm
of column one. This reconstruction retains a common complex factor.
Relative frequencies are insensitive to it.

### Resolution and aliases

Use an allowance ε = 10⁻¹⁰ per computed load. This is a calculation
on exact probabilities up to the stated numerical tolerance. It
provides no finite sampling guarantee. Each directly reconstructed
entry has error at most 4ε. Column one has error at most
a = 4√10 ε. Its squared norm has error at most a(2+a).
The operator error is bounded by the Frobenius allowance

    R = √[(40ε)² + a²(2+a)²].

The reader checks symmetry, overall visibility and return strength.
The exact V is normal. If an observed eigenvalue lay farther than R
from its spectrum, the resolvent bound would exclude it. Disjoint
radius R disks around the ten observed eigenvalues therefore match
them one to one to the exact spectrum. For measured column norm A
the angle allowance is asin(R/(A−a)), less than 6.5 × 10⁻⁹ per
phase here. Differences pay twice. Half-splittings pay once.

The branch assumes .77 < g < .79 and absolute alternating offset
|d| < .1, covering the declared exposures. The width from the roots
below is g + √(g²+d²) + √(4g² cos²(π/10)+d²) < π. Cut at the
unique angular gap greater than π and check the inferred ranges.
One count cannot exclude arbitrary higher aliases outside the model.

## Where do the extra two frequencies come from?

For 2n holders subtract the mean electric price and 2g. In these
units the generator has off-diagonal −g, alternating diagonal d,−d
and a further −g at each tip. Write x for a relative frequency.
Extend the amplitude by one ghost equal to the adjacent end value
on each side. The two successive transfer matrices have rows
((±d−x)/g, −1) and (1,0). Their product T, odd step after even, has
determinant one and trace (x²−d²−2g²)/g².

Both boundaries hold precisely when (1,−1) Tⁿ (1,1)ᵀ vanishes.
The scalar sequence starts at zero and at
[(x+g)²−g²−d²]/g². Each next value is the trace times the present
value minus its predecessor. The [Lean identities](Reading.lean)
prove the boundary factor and recurrence. Thus the first nonzero
polynomial factor multiplies the Chebyshev polynomial of the second
kind of degree n−1 at half the trace. Substitution of cos(kπ/n)
gives the complete list

    end pair             −g ± √(g²+d²)
    moving pairs         ±Wₖ,   Wₖ² = d² + 4g² cos²(kπ/(2n)),  1 ≤ k < n.

The lower end root lies below every moving pair. The upper lies
between zero and |d| for d nonzero. Here “end” means fixed by the
boundary equation. Localization at a single end is unnecessary.

At n = 5 fit W₁ and W₂ only. Subtract the squares to find g² and
take the intercept for d². Predict all offsets and require a common
centre across all ten readings. The interval calculation widens
each half-splitting before squaring. For the signed order the sum of
the five lowest frequencies is the lowest additive energy in that
sector. The fifth level is −W₄. The cheapest empty level is the
upper end root, followed by +W₄.

| Independent comparison, bit 1 | Prediction | Work difference |
|---|---:|---:|
| Fifth to sixth level | .48572397 to .48572446 | .48572422 |
| Fifth to seventh level | .97120258 to .97120310 | .97120284 |
| Reflected signals | .02776990 to .02778566 | .02777778 |

For the first two comparisons, orthonormalize the measured modes
and use fresh copies with the first four occupied modes fixed.
Read every electric square and exchange sign, sum the
[v4 work](../../CELL.md) and divide by six. These probabilities
are computed at the supplied settings. The interval covers
propagation of load error in the prediction. The [test](test_passive.py)
also checks the corresponding many-body levels by direct
diagonalization on 252 occupations. A one-tip price change of
1/108 fails the common-centre test. Tripling the electric coefficient
retains the pattern and triples the inferred bulk price. Reversing
the tie bit preserves the spectrum and flips the reflected difference.

## How narrow is the signal at rest?

Use only the odd holders for one input. Reflect about the centre
to prepare its even counterpart, with the same four orthogonal odd
spectators. The two signals have equal exchange bills by reflection.
Their electric bills differ by 2d. The comparison measures a change
of mean work at fixed charge. The formal bulk edges ±|d| would be
the stationary frequencies on an alternating pattern without ends.

For a normalized input on either sublattice, let v list its n amplitudes.
At the corresponding signed bulk edge the squared residual is

    g² [ |v₁|² + |vₙ|² + Σⱼ |vⱼ+vⱼ₊₁|² ].

One end term is the missing diagonal price and the other is a hop to
a tip. The quadratic form divided by g² has diagonal 2 and adjacent
entries 1. Its least eigenvector has components proportional to
(−1)ʲ sin(jπ/(n+1)), by the sine addition formula. The smallest
root mean square error about that edge is 2g sin(π/(2(n+1))).
The reflected test uses that envelope. The bound is .406552 at
n = 5. Even when the reference frequency can shift, the opposite
sublattice contribution alone bounds the standard deviation below
by 2g sin(π/(4n+2)). The corresponding matrix has one end diagonal
1 in place of 2. Alternating signs turn it into the difference
operator with one free and one zero end. The first sine has pitch
π/(2n+1).

The first bound drops below |d| at n = 177 for these parameters.
This is a size dependence of a specified signal class. It implies
neither successful preparation there nor a need to run that size.
The proof gives no spatial spin, species identification or physical
mass calibration.
