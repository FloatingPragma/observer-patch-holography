# A recurring charge signal on nine occupied homes

The [local preparation](PREPARE.md) produces a reproducible
oscillation after its meters have left. Two different initial
charge layouts and two receivers give the same frequency at
each of two electric settings. The frequencies at the two
settings differ. Preparing this response takes coherent
meters and many retries. The [stability test](STABILITY.md)
limits which products can explain it. Neither this test nor
the [two clocks](CLOCK.md) establishes a rest energy.

The [free transfer experiment](passage/README.md) sends
a phase signal from the sender to nine other homes on a
nonplanar guide. First arrivals can be reproduced by copying
the departure sign. The next arrivals distinguish that copy.
The [complete packet](passage/ARRIVAL.md) loses its original
clock signature on the first unassisted crossing.

A [negative and a vacancy](dimer/README.md) admit propagating
bound packets on a repeated line. The electric price opens
a gap between the two currents of this comparison.

On [fork 204](source_time/README.md) a returning charge reads
the neutral preparation it crosses. A change of that preparation
slows the paired counter while the electrically timed interval
between crossings stays fixed.

## What sharp launches measure

[Experiment plan and registration](PLAN.md) · [Integer calculation](contrast.py) ·
[Tests](test_contrast.py) · [Sharp release replays](REPLAY.md)

[Two clocks and a forecast](CLOCK.md) · [Settings before the samples](CLOCK_PLAN.md)
· [Which part persists?](STABILITY.md)

**2a · The reading.** Fix which three of the nine homes carry
a negative single. Keep the electric links, clock, charge
detectors and the other controls unchanged. For the other six
positions assign three positive colours in the multiplicities
below. Select the order uniformly among distinct words. Let
$p_{abc}$ denote the probability of the same charge event with
multiplicities $a,b,c$. Then

$$
 \frac{90p_{222}-120p_{321}-15p_{420}+20p_{330}+30p_{411}}5
$$

is exactly the probability of that event for the uniform mixture
on the five-dimensional colour singlet at this layout. This is
a comparison of ensembles. It does not prepare a pure singlet
or identify the colour sector of an individual trial.

## Why these coefficients work

Fix a layout of the positive positions and number the six
colour slots in spatial order. In the [free release](../../../SPEC.md#release-and-detection)
the electric cost and the amplitude of a move between unlike
charges depend only on the charge layout and links. Such a move
preserves the relative order of positive ranks on the path.
A swap of two positive ranks contributes a linear combination
of the identity and their permutation, even for equal colours.
For each final layout the amplitude on the six names is
therefore a sum of permutations with colour-independent
coefficients. The same holds for the effect of a charge event
by taking products with adjoints and summing over accepted
layouts. A colour-dependent choice of gates or a copied
colour name in the middle need not obey this argument.

Consider the subspace invariant under a common determinant-one
unitary on the three colours. Invariance under the diagonal
phases forces multiplicity 222. Differentiating the rotations
of two colours, and combining their real and imaginary
generators, shows that both collective raising maps kill
an invariant. One replaces one occurrence of 2 by 1 and
sums over its positions. The other does the same for 3 to 2.
On the 90 words their stacked integer matrix has rank at
least 85 by elimination modulo 101. Conversely, split the
six positions into two triples and multiply their alternating
determinants. These tensors are invariant. Five independent
choices, also witnessed modulo 101, exhaust the kernel.
On three positive positions the analogous invariant is the
single determinant. The diagonal phases require one of each
colour, and exchanging two names with a compensating minus
sign forces the alternating coefficients.

Let $F$ have the five independent products as columns. The
orthogonal projector onto the invariant subspace is
$P=F(F^T F)^{-1}F^T$ on multiplicity 222 and zero elsewhere.
For a permutation $U$ of the slots the trace on a fixed
multiplicity is the number of fixed words there. Each cycle
of length $k$ takes a single colour, so the trace is the
coefficient of $x^a y^b z^c$ in the product of $x^k+y^k+z^k$
over cycles. The [exact check](contrast.py) verifies for
**all 720 permutations** that

$$
 \operatorname{tr}(PU)=
 \operatorname{tr}_{222}U-2\operatorname{tr}_{321}U
 -\operatorname{tr}_{420}U+\operatorname{tr}_{330}U
 +\operatorname{tr}_{411}U .
$$

Extend by linearity to the measured effect, divide by the
rank five, and multiply the five uniform means by their
word counts. The identity concerns the event probability.
It does not recover the complex amplitudes of the release.

## Cost to the receiver

Select a multiplicity with probability proportional to the
absolute coefficients 90, 120, 15, 20 and 30. Before launch
the receiver knows whether to use the hit or its complement.
Report the hit on a positive setting and its complement on
a negative setting. If the combined fraction of yes answers
is $p$, the singlet reading is $(275p-135)/5$. An absolute
error on the binary fraction is enlarged by 55. Keep the
whole interval before any intersection with the probability
range. Small signals can remain unresolved.

**2b · Scope.** All these comparisons are on the registered
path. This algebra gives a way to ask about the singlet
motion on sharp launches. It supplies neither a physical
clock conversion nor evidence of binding or particle identity.
