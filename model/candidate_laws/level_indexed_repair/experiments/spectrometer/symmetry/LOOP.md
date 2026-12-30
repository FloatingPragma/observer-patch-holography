# Can the final cell reading recover the paper's matter response?

**Even the entire final transformation of the installed cell is
insufficient.** Fifteen signed pulses at gateways 0, 1 and 7 can
restore all thirteen coordinates on every input while taking a
specified weak input to its orthogonal partner. The same word
gives the charged weak determinant a nontrivial relative phase.
No pulses at all give the same installed transformation.

This compares the [supplied actuator](../../../PORTS.md) of
[level-indexed repair v0.1](../../../RULE.md) with the paper's
[five-level code](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L540).
The loop is a finite calculation on two command interfaces. Ordinary
payments label doors and keep records. They do not execute this
experiment. The final law remains open.

[Integer certificate](loop.py) · [Independent check](../../../test_gateway_loop.py) ·
[Charge test on three doors](../../particle_identification/propagation/paid_returns/sign/FACE.md)

## 2a · What the two instruments predict

Give the same ordered commands to both instruments, with no reset.
For the installed response a signed exposure t at gateway i acts
by \(\exp(tX_i)\), with \(X_i\) from [ports.py](../../../ports.py).
On the weak pair it acts by \(\exp(-itQ_i)\), with
\(Q_i=(1+m_i\cdot\sigma)/2\). Choose the three weak axes in gateway
order with azimuths 0, 120 and 240 degrees and common height
\(z=\sqrt{(1-2/\sqrt5)/3}\). Their pairwise dot product is
\(-1/\sqrt5\). This chooses a basis and handedness for the test. The numerical
word uses this convention. The result below about changing gain
uses only dot products and spectra.

Repeat the three gateways five times. Each row gives the next
three exposures at the centre of a certified box. These numbers
were found by numerical search against the two specified matrices.
No observer readings were fitted.

| 0 | 1 | 7 |
| ---: | ---: | ---: |
| −1.6397729059466508 | −1.3937205958432386 | −2.5040902162467296 |
| −0.8178037665780632 | 5.509290544514195 | −1.8341447841480307 |
| 3.8414339586000463 | 6.160093616287148 | 0.10687934485937785 |
| −6.805721655616201 | −2.426430953992672 | 3.137501868296402 |
| 1.848491139992692 | 0.4420964290791211 | −1.810302659023182 |

Hold pulse five fixed. Some choice within \(10^{-10}\) of each
other printed exposure gives exactly

\[
 U=I_{13},\qquad W_{11}=0,\qquad
 \det W=\exp(-2\pi i/\sqrt{12}),
\]

where U and W are the final installed and weak matrices, with the
first pulse acting first. At the printed numbers themselves every
entry of \(U-I\) and the magnitude of \(W_{11}\) are below
\(4\cdot10^{-12}\). The exact statement concerns the nearby root.
The determinant follows because the installed central plane rotates
by \(\sqrt{12}\sum t_i\), the sum is between 1.813 and 1.814,
and every weak projector has trace one.

**Proposed reading.** Prepare the first basis vector of W and ask
whether it returns. On the exact word the return probabilities for
the empty and driven sequences are one and zero. A reader given
only U has worst absolute error at least one half. For the line
\(\Lambda^2 W\) the phase requires a coherent reference. Merely
counting population on that line gives one in both cases.
For total absolute pulse error e, telescoping the products bounds
the changes in U and W in operator norm by \(8e\) and e respectively.
Loss, calibration and reference phase need separate controls.
A reader that retains the command sequence has other information.
So does a system with additional memory between pulses.

## 1 · Why the nearby root exists

Use fourteen real residuals F. Take the twelve Frobenius products
\(\langle X_i,U\rangle\) with **all** installed generators, then
the real and imaginary parts of \(W_{11}\). All twelve coordinates
can be inspected in the calculation although only three doors
are driven. Vary the fourteen free exposures.

**Checking the centre.** Run `python -B loop.py` here with NumPy.
The checker uses integers scaled by \(S=10^{80}\), rounds products
down after summation, and obtains square roots by integer square
root. It checks the following strict bounds on the rounded values.

* The largest entry error from identity and the largest absolute
  residual are each below \(10^{-12}\).
* For the rounded Jacobian J, exact rational elimination gives
  \(\lVert J^{-1}\rVert_\infty<3\) in maximum absolute row sum.

Here is a rounding allowance for reproducing those inequalities.
The generator errors are below \(10^4/S\) per entry. In the weak
construction the inner quantity under the first square root for z
exceeds 0.03 and \(1-z^2>0.9\), so the square roots amplify the
input errors by less than four each. Each integer square root or division rounds down by less than one
unit of its output.

The installed generators have Frobenius norm below eight, the
weak generators operator norm one. The scaled exponential argument
has norm below \(7\cdot8/256<1/4\). Through degree 32 the exponential
tail is at most \(2(1/4)^{33}/33!<10^{-55}\). In operator norm each
product rounding costs at most \(13/S\). The argument error is
below \(10^6/S\). Each Taylor term error is therefore at most one
quarter of the preceding error plus \(3\cdot10^6/S\), since the
exact terms have norm at most one. After summation the error is
below \(10^{-54}\). Each of eight squarings at most triples the
error plus rounding, by comparison with an orthogonal matrix.
Each pulse error is thus below \(10^{-49}\). Products of up to
fifteen pulses and one generator insertion, followed by the trace
sums, give entry errors below \(10^{-40}\) for F and its derivative.
The derivative inserts the corresponding generator just after
its pulse.

**Existence.** Every second partial of a residual has magnitude
below 2,000. For the installed part use \(8\sqrt{13}\,8^2\)
by two generator insertions and Frobenius duality. For the weak
part use one. On the closed box of radius \(10^{-10}\) the map
\(x\mapsto x-J^{-1}F(x)\) therefore has Lipschitz bound in maximum
norm

\[
 3(14\cdot10^{-40}+14^2\cdot2000\cdot10^{-10})<0.001.
\]

It moves the centre less than \(6\cdot10^{-12}\), so it maps the
box into itself and has a fixed point. Throughout this box
\(\lVert U-I\rVert<10^{-6}\) in operator norm by the pulse bound.

**Why twelve zeros restore U.** On the central plane the principal
logarithm L of U is a rotation generator. On the other eleven
coordinates U acts by automorphisms of the angular algebra, by
the [bracket identity and decomposition](README.md). There L is
a derivation. Indeed, for two complex eigenvectors the phases
add on their nonzero bracket, with no wrap because all the angles
are small. Extend by linearity.

For clarity, project this skew derivation orthogonally onto the
inner derivations. The remainder R is also a skew derivation.
Each commutator \([R,\mathrm{ad}_x]=\mathrm{ad}_{Rx}\) is inner
and orthogonal to all inner derivations by invariance of the
skew matrix inner product. Thus \(Rx\) is central, hence zero
in the angular algebra. It follows that L lies in the span of
the twelve installed generators. The vanishing residuals give
\(\langle L,U\rangle=0\). Each real rotation plane contributes
\(2\theta\sin\theta\), strictly positive for nonzero small angles.
All are zero. This proves \(U=I\).

## 2a · Which responses survive a change of gain?

Let the installed exposure be a fixed nonzero multiple a of
the code exposure. Allow arbitrary signed real pulses on the
same three doors. Ask for the **whole action** of a continuous
finite-dimensional unitary representation of the
[paper's group](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L745)
from the final installed matrix alone. Such a decoder works for
every word exactly when both conditions hold.

1. Both special unitary factors of the paper's group act trivially.
2. On each remaining character \((\det C)^q\), with C the colour
   block, \(q/(\sqrt{12}\,a)\) is an integer.

Thus at equal gain even the charge −1 line fails. Rescaling the
central response can recover that character. For example
\(a=1/\sqrt{12}\) gives it by reversing the central angle.
Rescaling cannot recover the weak doublet. This classification
also covers finite composites acted on by the same word. A single
invariant observable of a larger representation can require less.

**Proof.** Consider the Lie algebra of the paired commands.
On the installed side the gateways generate the full algebra
[by the bracket check](README.md). On the code side the three
colour projectors are onto independent, pairwise nonorthogonal
rays, as their [frame eigenvalues](../../particle_identification/propagation/paid_returns/sign/FACE.md)
show. For two ray projectors P and Q, brackets supply
\(PQ-QP\) and \(i(PQ+QP)\), using
\([P,[P,Q]]=PQ+QP-2\mathrm{tr}(PQ)P\). Together with the three
\(iP\) these span the skew matrices in that block, since the
ray outer products form a basis. Two weak rays suffice by the
same argument in dimension two. The two simple factors have
different dimensions, so the derived projection is full.

A subalgebra projecting onto each compact simple factor can tie
two factors only by an isomorphism. Indeed the derived algebra
is a direct sum of simple ideals. For each target exactly one
ideal maps onto it, since the images are commuting ideals and
the centre is zero. An ideal supplying two targets would identify
their projected generators, preserving the Killing inner product.

* In the installed three-dimensional ideal the projected command
  axes at neighbouring gateways have normalized product
  \(+1/\sqrt5\), from the positive adjacency projector in the
  [sector calculation](read.py). Its diagonal is \(1/4\) and the
  neighbouring entry \(1/(4\sqrt5)\). The invariant Euclidean
  metric there is proportional to the Killing metric with sign
  reversed. On the weak pair the axes have product \(-1/\sqrt5\).
* On the installed eight-dimensional ideal a gateway has three
  different positive adjoint rates, with squares
  \(3-\varphi,2+\varphi,3+4\varphi\). Remove the triplet rate
  and the central rate from the [installed spectrum](README.md).
  On the code a rank-one colour projector has only one nonzero
  positive adjoint rate, from differences of eigenvalues.

Neither discrepancy disappears under a common nonzero gain.
Consequently all four simple factors vary independently. For
the passage to finite words, conjugate each paired generator by
all available words. Their span is the generated Lie algebra,
since it is stable under each generating bracket by differentiation.
Keep total code exposure as a real coordinate. The ambient group
then consists of the two installed angular factors, the code's
two special unitary factors and this real line. Remove the scalar
phases from each code block using the recorded total to make this
description single valued. The tangent span fills the group,
including the total coordinate. Products of conjugated pulses
along a basis therefore cover a neighbourhood of identity by
the inverse function theorem. They generate the whole connected
group. This uses finite words, with no bound here on their length.

At zero total, all code special unitary actions are therefore
possible with the installed matrix fixed. A decoder must kill
both factors. The remaining group is a circle via colour
determinant, whose phase is total code exposure. The installed
central plane knows that exposure only modulo
\(2\pi/(\sqrt{12}\,|a|)\), and its angular part can be held fixed
across this shift. Exactly the stated integer condition lets the
character descend. Taking that power of the central rotation
also proves sufficiency.

**Scope.** Identifying charge, spin or mass in the law still
requires a repeatable preparation and an independent response
on the same excitation. A different port assignment, intermediate
measurements, restricted words, transport between pulses or
additional active degrees of freedom change this comparison.
