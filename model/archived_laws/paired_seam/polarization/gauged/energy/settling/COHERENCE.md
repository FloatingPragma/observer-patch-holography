# Can the neighbours weigh a coherent preparation?

On the [same settled background](README.md), yes, with a choice
of measurement basis at the source. Three neighbours can recover
the **mean energy change before measurement** for any density
matrix on ten paired orbitals at A. The local counter, the ten
individual occupation numbers and the electric word stay fixed.
The input can be entangled with a reference. No outcome from A
goes to the reader.

The result uses repeated independent copies with the same reduced
density matrix. On each copy A must accept one of sixteen settings.
The other homes must be able to read a word repeatedly with a
[diagonal comparison](CLOCKS.md). Those controls are supplied.
The unfiltered initial-slope comparison does not provide this
repeated measurement on one copy.

## What goes wrong with the ordinary reading?

Label the ordinary parity in each pair by 0 and the other parity
by 1. Use $Z_j$ for this sign and $X_j$ for interchange in this
basis. This notation is local to this calculation. In particular
$Z_j$ measures the eigenbasis of the original parity mixing.
Use a real convention for the two spinors so the original
diagonal parity matrix interchanges them.

Compare the two relative signs in
$(|0\rangle\pm|1\rangle)/\sqrt2$, where the numbers label ten-bit
words. Every measurement diagonal in the words gives identical
probabilities. The [calculation](source.py) at Level 1 with
$\lambda=1/256$ gives work 0.320368 and 0.228331 in receiver
0's tick units. With 3 in place of 1, even **all** single-mode
reduced states coincide. The work is 0.536498 and 0.536150.
The second difference requires correlations. Its size falls
below the example sampling precision below.

## The exact operator seen by this preparation

Keep one occupied parity per component and spin at A. A fixed
ordering of these ten slots identifies the subspace with ten
two-level factors. Local interchanges are even fermion operators.
The product input outside A is the settled word. Write $P$ for
the projection onto this preparation space, $M_j=|q|g_j$,
$S=\sum_j M_j$ and $L_j$ for the signed on-site Wilson entry.
In generator units let

$$
 K=\sum_j(-M_j Z_j+L_j X_j),\qquad p_j=(1-Z_j)/2 .
$$

Write $\mathcal E_0$ for the ordinary word mean and $V$ for
the off-site squared row sum at A as in the [neighbour
comparison](BANK.md). Compression of the full generator gives

$$
 P(H-\mathcal E_0)P=
 (1+\lambda S)(K+S)
 -\frac{\lambda}{2}\left(K^2-S^2-\sum_j L_j^2\right)
 +\frac{2\lambda}3 V\sum_j p_j .
$$

Scalar terms on the right multiply the identity of this space.

* The home term preserves each slot. Normal ordering removes
  its one-body square, $\sum_j(M_j^2+L_j^2)$, constant here.
  The ordinary expectation of $K^2$ is $S^2+\sum_j L_j^2$.
  Each of the three neighbour traces is $-S$, giving the
  additional $\lambda S K$ term.
* A single off-site transfer changes local numbers. Two hops
  surviving the projection must restore the same neighbour
  occupation. At A they must also restore the same component
  and spin, since the number in every slot is fixed. The
  interchange on a hop selects just the opposite parity to
  the occupied neighbour. This leaves the diagonal exchange
  term already calculated for the words. Its coefficient
  includes both directions and the endpoint shares.
* Electric prices vanish and a face shift changes the electric
  word. The counter and its uniform contact terms are constant.
  These projections do not assume that $P$ is invariant after
  release.

### Calibrate the transverse contribution

Use the [ordinary standards](BANK.md) to read
$B_j=2t_0M_j$, $S_0=t_0S$, $c=\lambda/t_0$ and the work $A_j$
of a single reversal in tick units. Also prepare the two
$X_j$ eigenvectors at A in separate standards. For these
standards diagonalize the comparison instrument in the changed
basis on slot $j$. For any probe $i$ of a different component
at 0 the only mixed term is proportional to the product of
the local means. The source change is $M_j\pm L_j$ instead
of $2M_j$. Hence the two observed phases and the ordinary
response $d_{ij}$ give

$$
 \ell_j=t_0 L_j=\frac{B_j}{2}
        \frac{\theta_{i}^{(-,j)}-\theta_{i}^{(+,j)}}{d_{ij}} .
$$

This also fixes the sign convention for later rotations.
The reader rejects unresolved denominators. The standards use
no energies of unknown preparations. At zero coupling they
cannot operate.

Put $U_j=B_j p_j+\ell_j X_j$. Expanding the compression and
using $X_j^2=1$ and $\{p_j,X_j\}=X_j$ gives the work operator

$$
 \sum_j\left[A_j p_j+
   (1+2cS_0-c B_j/2)\ell_j X_j\right]
 -c\sum_{i<j} U_i U_j .
$$

All coefficients now come from the neighbours. No numerical
transport values, tick durations or source amplitudes enter
the [inference](coherent.py).

## Sixteen settings suffice

On each independent copy choose a uniform four-bit string $b$.
At slot $j=0,\ldots,9$ use the binary inner product of $b$
with $j+1$. Zero selects $Z$, one selects $X$. Each column
is balanced and each pair of distinct columns is independent
because they are nonzero and different over the binary field.
A rotates the selected $X$ slots into the ordinary reading
basis. Give each measured minus sign bit value one.

For a $Z$ setting use twice the bit as the estimate of $p_j$
and zero for $X_j$. For an $X$ setting use twice the signed
outcome for $X_j$ and zero for $p_j$. Substitute into the work
operator. Each one-slot term has the correct expectation.
For distinct slots the basis choices have the product law,
and the measured product gives the quantum joint expectation
in those bases. Thus the average score is exactly the required
work, including for correlated inputs. No joint outcomes of
incompatible measurements on one slot enter this identity.

### How the neighbours read one copy

After the rotation every interrogation is diagonal in the
source word. A fresh receiver probe acquires its conditional
phase, is read and is restored. The other occupations remain
fixed. Conditional on a word the scores have a product law.
Tracing over the source gives a mixture with the rotated Born
probabilities, including when a reference purifies the input.
This argument permits repeated interrogation of the same copy.
Replacing the source between interrogations would generally
change the answer.

Use [doubled shifts](CLOCKS.md) through $2^{28}$ and score error
0.02 for the 380 calibration phases. The full report with
`--records` lists those phases in order. For the unknown use
the first spin of each component at each receiver. Let $d$ be
the minimum maximum-norm separation of the calibrated phase
changes over all 30 channels. Take $k=2+\operatorname{round}
(-\log_2 d)$. Use just $2^k$ and the nearest integer to
$3\cdot2^k/4$. For each of the 15 channels at both shifts
read cosine and sine separately. This gives 60 signed means.

Each of the 1024 possible words predicts a vector of those
means. Choose the closest in Euclidean distance and abstain
on a tie. If each calibration phase is accurate to $e$, the
ordinary-minus-summed response has error at most $20e$ plus
the arithmetic allowance of the word comparison. Multiply by
the Euclidean norm of the two shifts and $\sqrt{15}$ to bound
the signature error $\eta$, since chord length is at most
angle difference.

Let $D$ be the minimum Euclidean distance of the calibrated
signatures. The true mean lies at least $(D-2\eta)/2$ from
each wrong decision plane. The forecast checks that the shift
choice is stable and uses $D_{\rm ideal}-4\eta$ as a lower
bound on $D-2\eta$. With $m$ independent signed observations
per coordinate, Hoeffding's inequality along the unit normal
gives error at most $\exp[-m(D-2\eta)^2/8]$ per competitor.
Take a union bound over 1023 competitors and all copies.

### Counts and checks

Allocate 0.0025 risk to calibration, 0.0025 to word decisions
and 0.005 to the mean of the ideal word scores. Calibration
intervals pass through the score polynomial. Use half the
largest resulting width as systematic error of the midpoint
scores. Apply the two-sided Hoeffding bound to their range for
the remaining margin to 0.02. In the forecast use twice the
phase radius around ideal calibration to enclose all compatible
reported intervals. The score bound applies to the hypothetical
correctly decoded words on every trial. The union bound accounts
for disagreements without conditioning on successful trials.

Across Levels 1 to 4 and the two positive couplings the forecast
requires at most 500000 copies, each with at most 2280 signed
probe scores. Calibration adds 22040 means with 83427 repetitions
each. These large counts and the long coherent shifts are
instrument requirements. No such run has been made.

The [tests](test_coherent.py) expand the estimated score in
Pauli products and compare every matrix element on Level 1
with the compressed operator. They also project the full
Wilson blocks into occupied orbitals, check the transverse
standards and a complex product preparation, and drop the
transverse sensitivity as a control. The mean is a cost of
preparing a state on a fixed background. Proximity to a
stationary excitation, propagation, a physical clock and the
identification of any species still require separate evidence.
