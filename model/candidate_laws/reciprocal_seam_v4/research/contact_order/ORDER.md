# How does the order enter the price?

## Same placement, different arrivals

At a patch x let U be one [v4 exchange](../../dynamics.py) on
the final edge toward A, and let V be one electric phase on that
edge with exchange off. Use the ordered basis consisting of the
entering single and its transfer to the parent. The two entries
of D are the squared outward readings divided by 108. Write X,
Y and Z for the Pauli matrices on the indicated pair of inputs.

    U = exp[−i(D+g(I−X))],    V = exp(−iD),    g = π/4,
    A = VU,    B = UV,    W = A†B.

The [probe](probe.py) obtains the columns from the registered
sector. For a lower at an inlet the two outward readings are −3
and 0. With q the charge in thirds and e the entering reading,

    Δ = D₀ − D₁ = q(2e−q)/108,
    ω² = g² + (Δ/2)²,    p = g² sin²(ω)/ω².

Here p is the probability of transfer. Subtract the trace part
of the generator to obtain a matrix squaring to ω²I, which gives
this expression for p. On reversing the orders the final labels
have identical probabilities. Their relative phases agree at
the entering end and differ by −Δ at the other. Hence

    W₀₀ = 1−p + p exp(−iΔ).

A balanced comparison of A and iB has output probabilities
|Aⱼ₀ ± iBⱼ₀|²/4 at end j. At the entering end both are .25015096.
At the other end they are .27064570 and .22905237. The imbalance
is p sin Δ. Matching the two marginals independently puts an
imbalance at both ends and misses a joint probability by over .01.
Copying the operation order before interference also changes the
reading. Both paths must use the same material reference and
preserve coherence until the flags are read.

## Two release laws

Each patch has two paths carrying one identical stock and the
[ten route spin code](../charged_ring/SPIN.md). Each path has
the same static field price. The free generator adds the sign
prices below to that field and the common route energy. A sign
price is defined by the norm of the complete outgoing difference
or sum. The two orders are used to define one comparison operator.
The construction assumes this operator as an interaction. Running
the two histories consecutively as free time steps would give
another evolution.

In the **contrast loss** experiment compare incoming paths a and b
by the positive price

    g (‖Aa−Bb‖² + ‖Ba−Ab‖²)/2.

For each of three axes compare the two paths at one address and
also compare them across a directed booking. Align the paths at
x, use U on the edge at x and V on the edge at the source y of
the other path. The [tree calculation](probe.py) replays the
currents for every x and y. Moving across x changes only that edge.
Hence at y distinct from x the electric phase is common before and
after the transfer, even if the two edges meet at a parent.
The history order then has no effect. If V instead prices the
whole field, every booking sees the same relative phase.

Since W is unitary with determinant one, (W+W†)/2 equals
Re(W₀₀)I. Thus on a local booking the price has diagonal g and
off-diagonal −gχ with χ = 1−p(1−cos Δ). This holds on both
inputs of the test edge. Averaging the two orders cancels mixing
of the two ends exactly. For a single order the omitted matrix
element has magnitude above .04 before multiplication by g.
The directed coefficient is one. Pricing the whole field
attenuates both coefficients equally and the gap vanishes.

In the **signed** experiment use ordinary exchange signs on the
six bookings and one further comparison at each patch. For path
s = ±1 give its input z the price

    g ‖Az + is BZz‖²/2.

Z marks the two input orientations coherently. At B, the store,
use identical idle operations and the same two sign settings.
Their price is g. In particular a common constant added to the
price of every lower in guide and store cancels in the transfer.

Write W = aI+i(xX+yY+z₀Z) with real coefficients. The Hermitian
part of iWZ is −z₀I. Consequently each sign contributes
g(1−s Im W₀₀) on the entire edge. No other end is populated by
this generator term. Removing the input sign Z gives a nonzero
off-diagonal entry. For a general phase exp(iφ) in place of is,
the squared magnitude of the off-diagonal entry before the gain
is cos²φ (x²+y²). The measured edge has x²+y² > 0. Exact
decoupling in this class therefore requires a quarter turn of
either sign. The [control](test_orders.py) checks 33 phase settings.
The number of returns, their strength and the use of this class
are choices.

## A common speed distinguishes the two

Use the three [directed comparisons](../internal_charge/READINGS.md#guide-and-directions)
with the same gain. Let Aⱼ denote their anticommuting spin axes.
For pitch q measured from the alternating pattern write

    uⱼ = 1−cos qⱼ,    u = Σuⱼ,    L = Σ Aⱼ sin qⱼ.

Remove the mean sharp price C, including six ordinary contact
prices g, the common field and spin prices, and g for the signed
return when present. X,Y,Z below act on the two paths. In the
contrast loss experiment change to their sum and difference.
In the signed experiment retain the two original paths. Direct
expansion of the [contact matrices](guide.py) gives

    H_loss − C = (d−gu) Z + g Y L,    d = 3g p(1−cos Δ),
    H_sign − C = d Z − gu X − g Y L,  d = g p sin Δ.

The spin axes commute with the path matrices. Squaring either
expression eliminates the cross terms between different Pauli
directions. The two prices are C±W(q), each a doublet, where

    W(q)² = d² + 2v² u + 2g² Σᵢ<ⱼ uᵢuⱼ,
    v² = g(g−d) for loss,    v² = g² for the signed comparison.

In both ordinary preparations v² is positive. Only q = 0 modulo
2π attains |d|. Thus each selected pair has just one minimum
of the positive excitation energy on the pitch torus. This
includes every even periodic list admitting the alternating
pattern. For the signed comparison the error in replacing
W² by d²+g²|q|² is bounded by g²|q|⁴/6. Indeed the deficit
of each 2uⱼ from qⱼ² is between zero and qⱼ⁴/12, while
2Σᵢ<ⱼ uᵢuⱼ is between zero and |q|⁴/6. The curvature at zero
gives inertia |d|/v² for nonzero d. The statement concerns the
specified phase chart. It gives no Lorentz transformation law.

Within spin-independent constant traceless additions to the
ordinary signed kinetic matrix, a Y component splits opposite
spin signs at a generic pitch. An X component x changes the
quadratic coefficient to g(g−x). Requiring both degenerate spin
and the neutral coefficient therefore leaves only the Z direction.
This test selects the direction within the stated class. It
does not determine the size of d or the number of comparisons.

## What selects the value?

The lower gives .03266732 on the signed release, a colour .00363602
and the upper zero. Moving both paths together through extra
zero-background edges leaves the local difference of squares
unchanged. Inserting a background f changes e to q+f. On a
lower the settings f = 1 and f = 2 exchange the two signs.
Increasing the wait to two changes sin Δ to sin(2Δ), giving
.06510792. Removing the wait, using equal orders, or omitting
the exchange gives zero. The timing and field reference are
physical inputs to the model. The same signs can also be
programmed as a diagonal price. The joint order and charge
records distinguish mechanisms only when their predictions
for those records differ.

## What survives on a registered matching?

For an enrolled edge in a [registered release](../../SPEC.md),
decompose its words into orbits of the full swap. On a distinct
pair choose the larger stock label at the first endpoint as
the first basis element. Form A and B on that pair with its
actual electric readings. The signed contribution is scalar
on the pair, as proved above. A fixed word pays g for either
sign. The term therefore commutes with the matching generator.
In particular the other disjoint swaps change neither the
endpoint labels nor this edge's electric reading.

Let M± sum these additional terms on a matching with k edges.
They satisfy M+ + M− = 2kgI. With the registered generator H
the [route reversal](echo.py) gives

    exp[−i(H+M−)/2] exp[−i(H+M+)/2] = exp(−ikg) exp(−iH).

Both starting signs give this identity. Match the common phase
to an idle arm and account for the kg reference price. Composition
recovers every registered amplitude at whole comparison boundaries,
including superpositions with external references. The
[tests](test_orders.py) cover all ordered stock pairs at five
incoming readings, the five priced code columns and changing
matchings. The construction supplies half exposures and a coherent
midpoint route change. It gives no equivalence during the exposure
or for work on the two switches.

Without the reversal, sectors can acquire different phases. On
0–16–12 with a lower at 0, colours at 16 and 12 and initial
readings −2 and −1, observer 12 records the lower after four
intervals with probability .83424446 instead of the registered
.82966497. The proof covers the disjoint schedule only. The
freely interfering guide has simultaneous endpoint comparisons
and keeps opposite route signs throughout.
