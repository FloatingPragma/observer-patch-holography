# Can a single transported hand carry an unknown coherent label?

**The present hand loses the label at the first active read.
Removing only the reset cannot make every possible outcome
preserve a fixed two-dimensional code.** This limits a specific
particle interpretation of [Shuttle](../README.md). It leaves
classical identities, collective codes and recoverable information
in other records open.

## 1 · What changes at a read

[Each load change](../../unison_loom/law.py) triggers a measurement
at the end of its write. The [plus effect](../../unison_weave/law.py)
is a rank-one projection. Either outcome resets the hand to PLUS.
Thus two incoming preparations give the same later hand law after
a read given the later settings. The earlier sign remains in the
journal. No other hand or link gets a copy of that sign as an input
to subsequent repairs.

Suppose instead we keep each sharply conditioned hand. On an
orthonormal pair of input letters write $a,b$ for their overlaps
with the transported detector. For a superposition $(x,y)$ the
probability of plus is $|ax+by|^2$. Whenever it occurs the
conditional output is a single known ray. A recovery map given
only this output, sign and settings has one output for all such
inputs. If $a$ or $b$ is nonzero, there are two nonparallel
inputs with nonzero probability of this outcome. Perfect recovery
on every branch is then impossible. Equivalently the plus effect
on the code has determinant zero, so it can equal a scalar
multiple of the identity only at zero.

## 2a · Is the branch silent on a possible code?

On [5,317 paired exchanges](RAYS.md) receivers 0 and 1279
agree on **2,735 plus signs out of 10,634**. These are measured
counts under the actual reset preparation. We can also ask
a question about other preparations by using their calibrated
effects, without manufacturing signs.

For each of 18 groups the operator $F$ averaging the transported
plus effects is greater than $0.06149 I$ in the stated numerical
calibration. For any fixed orthonormal pair the average of
$|a|^2+|b|^2$ thus exceeds 0.12298. At least one setting attains
that bound. In that setting some orthogonal superpositions
differ in plus probability by more than 0.12298. Hence **no fixed
two-dimensional input code escapes all these reads**. This
statement requires a common calibration of the input basis in
the group. It makes no assertion about codes selected separately
for every known path.

[Finite implication](RankOne.lean) · [Frame bound and rounding](RAYS.md)
· [Recorded settings and results](rays.json). The Lean proof takes
the overlap bounds as hypotheses. Its numerical inputs come from
the calibrated response on the measured paths. Only the original
preparation was run. A quantum particle in an effective description
need not be stored as one protected hand.

## 2b · A design consequence

For a sharp two-outcome read on a single carrier, if both outcomes
occur and each must retain every unknown letter of a $k$-dimensional
code, each branch must have rank at least $k$. Otherwise some
nonzero letter lies in its kernel and adding that letter to an
input with a nonzero output leaves the same conditional ray.
Orthogonality of the output subspaces therefore requires at least
$2k$ dimensions. This dimension bound assumes no second memory.
For the full five-level code, a nontrivial sharp read on the same
five levels cannot meet it.

A simpler option is to defer the measurement while the carrier
moves. [Thread](../../unison_thread/README.md) tests that option
on separately generated settlements. Its withheld release signs
can discriminate one premature reset. They cannot certify an
arbitrary unknown input or the existence of a stable particle.

~~~sh
(cd Lean && lake env lean ../model/candidate_laws/unison_shuttle/hand_test/RankOne.lean)
~~~
