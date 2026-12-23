# How far the finite effect domain reaches

[Sign records and the two blocks](SIGNED_INSTRUMENT.md) · [Operator checks](signed_instrument.py)

**2a · Conditional argument for OPH-02 on Hinge.** Allow the experimenter to request arbitrary finite adaptive sequences of the signed checks on the three neighbours of one helper. Then on two data cells any two positive complex effects with $E+F\le I$ can be approximated jointly, in operator norm, by two disjoint groups of records of one finite tree. The helper and a third neighbour serving as a flag suffice. All failure histories are included. This is a density result for the signed rule with supplied experimental control. The operator checks cover the elementary blocks. The approximation argument below is mathematical and makes no efficiency claim.

## A rotation on one or two neighbours

For a one-cell Pauli A on a neighbour, prepare a helper Z sign r, issue the product of A and helper X, then read helper Y. The last-readout calculation gives a known random rotation $(2I\pm iA)/\sqrt5$. The sign is fair and independent of the data. The helper separates after each sharp read and can be reused by reading Z. Every sign is kept.

For Pauli words A and B on distinct neighbours, use the two-check block of the [parity calculation](SIGNED_INSTRUMENT.md), replacing the two data and flag questions by A and B. Up to phase, its possible rotations are
$$
 e^{\pm i\theta AB},\qquad A e^{\pm i\pi AB/4},\qquad \tan\theta=1/4.
$$
Here the first class comes from a helper return and the second from a flip. Every fine branch has probability at least $2/25$, independent of the input, including an entangled spectator. The outcomes identify the applied rotation. A new block can start at the just-read helper Z pole.

The angle $\alpha$ with $\tan\alpha=1/2$, and likewise $\theta$, is irrational in units of $\pi$. Otherwise $2\cos(2\alpha)=6/5$ or $2\cos(2\theta)=30/17$ would be a rational algebraic integer, impossible. For an irrational angle, its nonnegative integer multiples form a dense set modulo $2\pi$. Indeed two among sufficiently many multiples lie in the same small arc. Repeatedly adding their positive-index difference sweeps the circle in steps at most the arc length, in one orientation or the other.

For a chosen angular tolerance take a finite net of such multiples with largest index N. While targeting one axis, the accumulated two-site operation has form $A^j e^{itAB}$, up to phase, with j a known bit. If that bit is one, one prescribed flip would remove A and contribute a known angle. Once the bit is zero, at most N prescribed returns with a chosen positive rotation suffice to reach the tolerance. The single-site procedure omits the flip. After any unexpected outcome the current rotation is still known. Replan from that value, without resetting either data cell. In any interval of $N+1$ blocks, success has probability at least $p=(2/25)^{N+1}$ regardless of the earlier outcomes. Stopping after M such intervals leaves failure probability at most $(1-p)^M$. Keep that event as a separate recorded result. Success and failure weights are data-independent. Hence the averaged channel can approximate the target uniformly on inputs with arbitrary spectators.

## Arbitrary unitaries on this star

These rotations generate any Pauli rotation on the three leaves to arbitrary accuracy. For a three-site word take two two-site words whose only common factor is on the middle site, choosing two different axes there. They anticommute. Conjugating the second by the first's quarter rotation gives their product times $\pm i$, with the desired middle axis. Use the preceding approximations for each of the three factors, including the inverse.

Every unitary has a Hermitian logarithm up to the usual factor of i. Expand that logarithm in the Pauli basis. Products of the small rotations for these finitely many terms converge to the desired unitary by the finite-dimensional product formula. For fixed target precision, a finite product suffices. Bound its implementation error by summing the operator norm errors on the successful histories and the failure probabilities over the gates. A separate factor of two suffices to translate operator errors into output trace-norm errors by the triangle inequality. This works on the full complex system because the Y questions give the imaginary matrix directions.

## Two disjoint readings

Prepare the flag in its measured Z pole, calling this pole zero. For $0\le E\le I$ apply the following unitary to the data and flag in that flag basis,
$$
 V_E=\begin{pmatrix}\sqrt{I-E}&-\sqrt E\\ \sqrt E&\sqrt{I-E}\end{pmatrix}.
$$
The blocks commute, so it is unitary. A sharp flag read gives effect E on the opposite pole and leaves $\sqrt{I-E}$ acting on the data if the initial pole returned. For $E+F\le I$ let $D=\sqrt{I-E}$ and $G=D^+FD^+$ with the inverse restricted to its support. Positivity implies F vanishes on the kernel of D and $0\le G\le I$. On the returning pole use $V_G$ and read the same flag. That opposite-pole effect on the original input is $DGD=F$. The two opposite-pole events are disjoint. Implement both unitaries to the chosen accuracy. All failed rotations go to the remaining outcome. The effects converge jointly to $E,F$ as their errors and failure weights tend to zero. In particular, when E is a projection, the flagged operation converges to its Lüders instrument.

On the completion the trace valuation from finite sign histories extends uniquely by continuity. One may define a limiting finite-outcome experiment by convergent effects and weights for each finite coarse record. Then equal limiting effects have equal limiting weights and the construction above supplies all coexistent pairs on this *completed* domain under the [operational quotient definition](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L127-L137). This step explicitly adds limit experiments. The executable finite question language alone lacks that universal domain. These conclusions concern the postulated signed check. They do not derive the alphabet, measurement update, or continuous limit from the neighbouring screen repairs.
