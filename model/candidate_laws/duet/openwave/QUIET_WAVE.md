# Can a stable free Maxwell cell explain the quiet phase signal?

**A finite test rules out one interpretation of the signal at 15.**
Use the zero-current Maxwell update on one cell, one fixed step per
local mark and a fixed affine detector response. On at least one of
twelve delays its predicted probability difference must miss Duet's
by more than $2\times10^{-13}$. The test allows every stable step,
every launch amplitude and every linear combination of field components.
A quadratic detector has a separate, weaker exclusion.

[Calculation](quiet_wave.py) · [Receipt](quiet_wave.json) ·
[Law](../SPEC.md). Reproduce from the repository root with
`python -B -m model.candidate_laws.duet.openwave.quiet_wave`.

## 2a · Twelve predictions for one observer

Use [the three-triplet ground preparation](QUIET_RANK.md). Reverse
the sign in $(e_1\pm i e_2)/\sqrt2$ at 0. Keep 6 and 15 in $e_0$,
all other hands in $e_4$, single loads everywhere, blank edges and
all reserves at 3. The lottery runs freely. Observer 15 discards
$n$ marks on one chosen clock. A mark is either every question
or every ready answer. Use the same clock throughout a comparison.
After that delay score ready on the **third subsequent question**,
including waits in the count of three. Write $\delta_n$ for the
plus probability minus the minus probability. Count every opening.

Two independent bounds meet on this exact preparation.

* The [interval calculation](quiet_rank.py) gives
  $\delta_0>4.11\times10^{-10}$. No fit of a detector gain enters.
* The [loss bound](QUIET_DECAY.md) gives
  $|\delta_n|\le 11(0.999922)^n$. The five-triplet bound there
  includes two additional ground spectators. Removing their factors
  $1/\sqrt{b_0}>1$ tightens it. Traced doublets cost no factor.

In the first comparison use delays $0,N,2N,\ldots,11N$ with
$N=600\,000$. All eleven late contrasts are smaller in magnitude
than $5.2\times10^{-20}$. The result follows from those bounds,
without generating millions of contacts. These are statements about
probabilities. At a million openings per sign, the standard error
for the initial difference alone would still be about $0.00053$.

## 1 · What a free cell predicts

Test the paper's [One action and one motion](../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1509)
on a **specified** dictionary. Use its oriented face curl $K$
on 30 seams and 20 triangular faces. The dual incidence matrix
of [this graph](../candidate.py) gives one choice of orientations.
Duet's twelve pentagon updates and its scalar edge ledger by
themselves supply no evolving pair of Maxwell fields.

Assign the same step $h$ to each mark and take the homogeneous update

$$
 B'=B-hKE,\qquad E'=E+hK^\mathsf{T}B'.
$$

The [scaled wave law](../../../../Lean/Screen/ScaledMaxwellStability.lean#L383)
requires zero-current Ampère evolution. Impose the
[stable window](../../../../Lean/Screen/ScaledMaxwellStability.lean#L1999)
$h^2(3+\sqrt5)<4$ for the comparison. The exercise is conditional.
No clock in seconds or current calibration follows from the quiet
preparation. A common external drive that cancels in a linear
difference gives the same homogeneous test for that difference.

The calculation checks with integers that $A=KK^\mathsf{T}$ satisfies

$$
 A(A-2I)(A-3I)(A-5I)(A^2-6A+4I)=0.
$$

This agrees with the [face decomposition](../../../../Lean/Screen/ScaledMaxwellStability.lean#L1342).
For each positive eigenvalue $\lambda$ the singular-vector pair
evolves with determinant 1 and trace $2-h^2\lambda$. Thus there
are at most five pairs of conjugate unit roots and the static
factor 1. Repeated singular values add no frequencies. The blocks
are diagonalizable in the open stable window, and $h=0$ is static.

A fixed affine readout of the full fields has the form
$s_j=\sum_{\ell=1}^d c_\ell z_\ell^j$ on the stride $N$, where
$|z_\ell|=1$ and $d\le11$. So does the difference of two such
readings. This includes fixed finite windows and launch ensembles
with finite first moments, since each trial has the same evolution.
All coefficients are free. For a quadratic readout with finite second
moments use the unordered products of the eleven factors. Each of
the five conjugate pairs duplicates $1\cdot1$, leaving at most
$66-5=61$ factors.

### A finite return bound

Form $\prod_\ell(x-z_\ell)=\sum_{j=0}^d a_jx^j$. Then
$\sum a_j s_j=0$, $|a_0|=1$ and $|a_j|\le\binom dj$. Consequently

$$
 |s_0|\le(2^d-1)\max_{1\le j\le d}|s_j|.
$$

For example, a cell matching the first contrast exactly would
need a return above $2.00\times10^{-13}$ in the affine test.
Even allowing error on **every** contrast, a maximum absolute
error $\epsilon$ and a late Duet bound $b$ require

$$
 \epsilon\ge [|\delta_0|-(2^d-1)b]/2^d .
$$

| Fixed readout | Stride in marks | Number of contrasts including zero | Late Duet bound $b$ | Required maximum error exceeds |
|---|---:|---:|---:|---:|
| Affine | 600,000 | 12 | $5.2\times10^{-20}$ | $2\times10^{-13}$ |
| Quadratic | 1,000,000 | 62 | $1.5\times10^{-33}$ | $1.78\times10^{-28}$ |

The receipt checks both bounds with outward intervals and rational
arithmetic. A tolerance per individual probability would have
half the stated floor.

The [positive control](../test_duet.py) uses the full 50-component
update at $h=1/2$. It checks the degree-eleven polynomial by integer
matrix multiplication on four times the step. Launch the circulation
of one face with zero magnetic field. Measure the projection back
onto that circulation, normalized to one at launch. The first eleven
samples at stride 600,000 include a return larger than $1/2047$ in
magnitude. Adding a detector gain that fades by a factor 0.999922
per mark takes every late sample below that necessary bound.

## 2b · Why the scope matters

Over **all** delays even a fixed bounded continuous detector on a
finite window of this field must recur. A subsequence of the finite
vector of unit phases converges by compactness. Take differences of
widely separated indices in that subsequence. Along those unbounded
delays every phase tends to 1. Both launch fields and their windows
return arbitrarily close to their initial values. For random initial
fields bounded convergence gives the same return of the mean reports.
Since Duet's contrast tends to zero, the supremum error over all
delays is at least $|\delta_0|/2$. This argument gives no finite
deadline for a general continuous detector.

The obstruction concerns a closed cell, a common fixed step per
mark and a time-independent readout with no other evolving input.
A mixture of clock rates can dephase. Energy can leave a region,
and detectors can have their own memory. A finite early wave or a
field on another domain remains possible. Even a successful fit of
these rates would leave direction and speed untested. For OW-29,
compare two independently calibrated transverse responses at several
ranges on matched release records and check the same current and
clock in both field equations.
