# Can a distribution of waves stand still?

A signal can change its shape while retaining the same correlations.
There is an exact test of this possibility on the recorded links.
It uses only the measured transport phases. The conclusion concerns
a distribution propagated on **one common history of links**.
The charged return experiment is a candidate. The final law is open.

## 1 · Substrate

Hold fixed a sequence of the unitary shifts \(S_t\) of the
[return field](../THEORY.md). The reflection \(C\) is the
same at every comparison. For any distribution of amplitudes
with finite second moments write \(K=\mathbb E[yy^\dagger]\).
This includes a single waveform as a special case. Require the
**entire matrix** to be the same at each comparison. In the
law's temporal reference this says

\[
 K=S_t C K C S_t^\dagger
\]

for every shift in the interval.

Give every directed outer slot its sequence of consecutive
phase ratios \(z_{t+1}\overline z_t\). The inner slots share
the constant sequence one. Suppose the outer sequences are
pairwise distinguishable and each differs from the inner one.

**On a connected sphere with the Spindle turn, every such
matrix is a nonnegative multiple of the identity.** With
the Loom turn the same conclusion holds on the visible
space. Only the local differences of the two inner entries
can have an additional stationary matrix. They give zero
mean at every home and send nothing to the neighbours.

### Proof

Stationarity implies commutation with every \(S_t C\)
and hence with \(S_{t+1} S_t^\dagger\). The latter is
diagonal in the slot basis because the same swap occurs
twice. Its entries are exactly the measured ratios and
ones. A nonzero matrix element between two slots would
require equality of all their ratios. Thus on the outer
slots \(K\) is diagonal and it has no entries connecting
outer to inner slots. The inner block can still be arbitrary.

Set \(K'=S_t^\dagger K S_t\). Its outer diagonal reads
the opposite ends' values. It too has no mixed block.
The equation \(C K=K' C\) at any two outer slots of a
home equates their corresponding diagonal values in
\(K\) and \(K'\). Every entry of this three by three
part of C is nonzero. All three values are therefore
equal and the equality passes to each neighbour.
Connectivity gives one value \(c\) throughout.

Let \(u_i\) be the sum of the two inner basis vectors at
home i. The outer to inner and inner to outer blocks of
the same equation give \(K u_i=c u_i\) and
\(K' u_i=c u_i\) respectively. Hence \(K S_t u_i=c S_t u_i\).
The two vectors \(u_i,S_tu_i\) span the inner pair whenever
\(\sin\theta\ne0\). This proves the Spindle statement.
For Loom the difference of the two basis vectors changes
sign under both C and the inner swap, so the complete
step fixes it. Any positive semidefinite matrix supported
on these differences is allowed in place of the scalar
there. Conversely, all the matrices just described are
stationary.

### Would another local comparison restore a localized stationary current?

Consider any fixed local unitary comparison, the same at each
home in cyclic port order. Keep the same swaps and the separation
hypothesis. Suppose the comparison commutes with cyclically
permuting the three outer slots while leaving the inner slots
fixed. It need not be a reflection. Then there are two cases.

1. The stationary **mean powers on the outer slots** are uniform.
2. Each outer input goes to just one outer output with a phase.
   There is no coupling to the inner slots. The outer powers
   move by a fixed permutation independently of the link phases.

To prove this, the same argument gives the diagonal outer
blocks and \(C K=K' C\) by unitarity. The outer block of C
is circulant. If a row has at least two nonzero entries, every
pair of rows shares a nonzero column. Each such entry equates
an incoming and an outgoing diagonal value. All the outer
values are therefore equal by connectivity.

Otherwise the outer block is zero or a scalar times a cyclic
permutation. On the two outer directions of zero sum, cyclic
symmetry forbids a map into a fixed inner slot. Unitarity on
these directions forces the scalar to have modulus one.
The outer rows and columns are now saturated. This is the
second case. For example, reflection straight back can keep
power on a single edge. That is a fixed route with no power
response to an electric change.

Thus retuning a fixed cyclic comparison within this class cannot
give both a spatially localized stationary pattern of port
powers under the full second moment hypothesis and phase
sensitive transport of those powers. The argument does not
cover a comparison that changes with the readings, inner slots
that rotate under the port cycle or a different sequence of
links that fails separation.

## 2a · Observer measurements and effective quantum fields

An observer need not measure every entry of K. It suffices
to exclude equal sequences on the same links. The
[reader](rigid.py) assigns each complex transport the
rounding allowance e. A ratio computed by multiplication
with a conjugate has error at most \(2e+e^2\). Separate
a pair if any real or imaginary component differs by more
than twice this allowance plus a numerical margin. Leave
every other pair tied. Sorting by the first real component
and a separate search over all coordinates must give the
same count. An unresolved comparison supplies no exclusion.

## 2b · Emergent consensus universe

Any nonzero Spindle matrix passing this test gives the same
mean squared intensity at every home, including for the local
mean. A localized stationary second moment is impossible on
the tested interval. Even though a changing phase can carry
a signal, changing the local static phase conventions just
conjugates the comparison. The identity remains the identity.

This argument does not assume that a new wave would leave the
field unchanged. It applies only if that wave or ensemble uses
the actual measured links throughout the interval. A different
self-consistent field, a joint stationary distribution in which
the links vary between realizations, stationarity of intensity
alone and approximate stationarity are separate questions.
The test neither excludes all persistent excitations nor
converts the local restoring coefficient into a charged mass.
