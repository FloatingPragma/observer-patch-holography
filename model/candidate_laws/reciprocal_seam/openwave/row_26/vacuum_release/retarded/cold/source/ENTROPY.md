# Can the source owners predict the magnetic change from their shared bits?

## Test chosen before replay

Use the same [stationary sources](NOTE.md). At the lowest colour-uniform
mode measure the dressed exchange parity on the two active bonds, each
on separate copies. Both endpoints report the same bit per trial.
Repeat toward the middle and high modes and the mean-work match.
Include all exits. Test whether the first variation of the **sum of
the two binary entropies** predicts the distant magnetic response on
both independent changes. Compare against the entropy of the sharp
charge address measured instead. The receiver-side inputs are the
previously calibrated vacuum and chart constants. No survey result
sets a coefficient.

Test two separate physical identifications. Could one fixed multiple
of the full opening work serve as the stress for this source and
survey? Can the same two records with the same gain supply the
regional entropy at every enclosing radius? Apply both tests to
first variations on a common reference. No conclusion requires
resolving a microscopic pull.

As a stronger control also read the two disjoint commuting parities
on the **same copy**, then give the reports a common trial identifier.
Withhold the equal mixture of low and high compared with the middle.
It has zero signed kick contrast. Determine whether pooling the bits
retains the prediction or adds an independent correlation. Repeat from
an interior reference with weights (3,2,1)/6 for two-sided changes.

## One bit suffices for the leading magnetic reading

Every one of the 90 words has exactly one lower and one colour
on each of the contacts 01 and 23. In the odd projector the diagonal
therefore contributes one half even for an exchange leaving the 90
words. Only an exchange within the support contributes interference.
Consequently the two odd probabilities obey
$p_{01}+p_{23}=1+D$ for the signed work $D$ in the [kick test](NOTE.md).
For the three uniform stationary modes and their mixtures, symmetry
gives $p_{01}=p_{23}=(1+D)/2$. Either bond suffices on this family.
The kick and the ordinary parity measurement give independent ways
to read the same coefficient.

At a reference $D_0$ the sum of the two marginal entropy slopes is

$$
 \delta S_{\rm sep}=\beta\,\delta D,\qquad
 \beta=\log\frac{1-D_0}{1+D_0}.
$$

This follows by differentiating the binary entropy. Equivalently,
the difference in the mean negative log reference probability obeys
this identity exactly for finite transfers. The finite entropy change
also subtracts the relative entropy and need not have the same sign.
For example the high and low modes have equal binary entropies.
The magnetic shell change per unit weak drive has leading coefficient
$0.00401341765\,\delta S_{\rm sep}/\beta$ for nonzero $\beta$. The
coefficient comes from the [magnetic calculation](../dual/NOTE.md),
without fitting the shell.

## What changes when observers identify a common trial?

With joint signs $i,j\in\{1,-1\}$, the probability is
$[1-(i+j)D+ijZ]/4$, where $Z$ is the mean product of the two swaps.
The double swap exchanges the sectors $ac,bd$ and takes $ad$ to the
absent $bc$. The two parallel writes add. The calibrated visibility of
their sum is $F_{12}=0.89884727$. On low, middle, high the products are
$F_{12}[(1-1/s)/2,-1,(1+1/s)/2]$, where $s=\sqrt{1+2F^2}$.
Thus the common trial adds a correlation accessible to the observers.
The sharp address reports just which of the three charge sectors occurred.

[Simulation](entropy.py) · [All bit probabilities](entropy.json) · [Independent checks](test_source.py)

Use the interior reference with weights $(3,2,1)/6$, so that either
sign of a small probability transfer is possible. The entries are
derivatives in nats per unit transferred weight. The first two
contrasts also test the leading shell prediction from parity against
the [finite simulations](readings.json) to within 0.055%.

| Direction | Separate bits | Paired bits | Charge address | Leading shell |
|---|---:|---:|---:|---:|
| High minus low | 0.403392 | 0.534371 | 0.249015 | 0.00439033 |
| Matched minus middle, equal work | 0.119576 | 0.337289 | −0.136200 | 0.00130141 |
| Half low and half high minus middle, equal kick | 0 | 0.178888 | −0.210015 | 0 |

Here $\beta=0.368761$. At the low reference the coefficient is 1.228058.
There a contrast between two other preparations means the difference of
two one-sided slopes from the low reference. The equal-kick control then
has joint slope 0.401564 and separate slope zero. The tests also
differentiate the complete probability tables numerically on both sides
of the interior reference.

## The two Einstein inputs

Apply the [two-radius test](../../../../../experiments/modular_monopole/README.md)
to the **same** regional first law and area balance. Giving the entire
opening work a constant conversion to stress would predict zero projected
mass for the second contrast. Giving the magnetic shell a positive
conversion to proper area deficit predicts a nonzero term there. No
choice of an intermediate entropy slope reconciles both. In common
units, if its deviation from zero is bounded by $e_1$ and its deviation
from the positive area reading $B$ by $e_2$, then $B\le e_1+e_2$.
This tests these identifications jointly.

Even using only the active work, a fixed pair of bits with fixed gain
cannot supply a nonzero regional first law at three enclosing radii.
For a compact stress contrast, with mass $M$ and radial second moment
$I$, the first-order integral is $s_R=\pi(RM-I/R)$ outside its support.
A single slope $s_*$ reused at three distinct radii would give three
roots of $\pi M R^2-s_*R-\pi I$. Hence $s_*=0$. This also covers
signed contrasts. [Lean](../Cold.lean) checks the parity implication,
the error budget and the three-radius identity. A regional entropy
derived from the actual records accumulated at each radius and its
independently calibrated boundary cost remain open.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source
python -B -m "$p.entropy" --verify
python -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
