# What memory does a Weave sign require?

**1 and 2a · Exact implication for the [Weave law](law.py).** Home 0
and the last home can compare a hand's sign with its preceding seam
contrasts, contact words and reset marks. For two consecutive active
writes of the kind below, arrange the conditional probabilities of
a positive sign in a table. The first three contrast bins label columns
and the next three label rows. This probability table has **rank 24**.
A local quantum memory carrying all the information across this cut
must therefore have at least five levels. A third write lets the same
readers identify the generated Lie algebra from ideal sign probabilities
under the specified angular response model.

These are implications for the probability law. Across the [eight
settlements](manifest.json) only **17** endpoint signs meet the two-write
selection. The archives do not resolve a rank or a Lie algebra by
frequency estimation.

[Exact calculation and archive reader](hankel.py) ·
[Checks](test_hankel.py) · [Generator calculation](ALGEBRA.md)

## Which observations enter the table?

Fix the opening, ballots and comparison signs. Use one home A from
opening or immediately after its reset. It makes no load change in
the first write. In the second it makes a strict repair and undergoes
no solitary transfer in either direction. Thus the same local hand
receives six pulses with no exchange or intervening read. The positive
outcome is the rank-one test along the programmed +X or +Y ray.
Both outcomes reset the hand **after** this reading. Count origin
writes in appointment order. No elapsed-time conversion is used.

This is an allowed preparation with positive probability. For a
concrete L1 example let A, B, C be homes 0, 16, 19. Take the home
indices as ballot ranks with ranks 0 and 79 exchanged. A meets B
before B meets C, A never meets C, and A has port order 5, 1, 0.
Place a double at A, a vacancy at C and singles elsewhere. Keep odd
allocations in place except to move the vacancy to B on B–C in the
first write. A remains unchanged. On the second write A–B annihilates
the opposite differences, all homes end single, and A reads without
an exchange. For three writes, prepend one write holding every odd
allocation in place.

The signed local angle is \(x=\pm\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\)
with orientation from the home IDs. The common signal cancels. Fixing
the comparison signs fixes the load path and stop. Every magnitude
still has its independent half-normal law. The neighbour receives the
opposite angle and does not send a hand back on this word. Integrate
out its signs and the other measurements. Conditioning on later
**meter readings** could destroy this argument.

For each magnitude use five disjoint intervals of positive width,
for instance the five intervals of width 0.5 between 0 and 2.5.
Each triple gives 125 bin labels per write. Every combination has
positive conditional probability. Work at fixed home, order, sign
pattern and reset conditions. No ability to program the angles is
required. Do not pool different contexts to form a single table.

## A rank proof using actual sign probabilities as the observable

Write \(q=(e_0+e_3)/\sqrt2\) and
\(C=\operatorname{diag}(1,1,1,e^{-i\pi/6},e^{-i\pi/6})\).
A write applies \(U(x)C\), where \(U\) is the ordered product of
three seam pulses. Prefix bins give mean ray projectors \(R_b\)
after the first write. Suffix bins give mean effects \(E_a\) obtained
by pulling the final positive ray projector back through the last
write. Independence across writes yields the table
\[
 H_{ab}=\Pr(+\mid a,b,\text{context})=\operatorname{tr}(E_a R_b).
\]
Both families belong to the 24-dimensional **real** space
\[
 \mathcal V=\{X=X^\dagger:\operatorname{tr}X_{3\times3}
                       =\operatorname{tr}X_{2\times2}\},
\]
using the two diagonal blocks. Both initial rays have norm squared
\(1/2\) in each block. All pulses preserve each block trace. Trace
one for the individual projectors is an affine restriction and
does not lower the linear span by another dimension.

Here is a finite check that both families span all of \(\mathcal V\).

1. Embed the [port projectors](../chime/ports.py) in five levels.
   Put \(D_{-1}=Q_p,\ D_0=I-P_p-Q_p,\ D_1=P_p\). For a pulse of angle
   \(x\), the Fourier coefficient of its conjugation at frequency
   \(k=-2,\ldots,2\) is
   \(L_{p,k}(X)=\sum_{r-s=k}D_r X D_s\).
   Start with \(qq^\dagger\). Compose three such maps in the local
   order and flatten all \(5^3\) results into rows of length 25.
2. Use the [algebraic reduction](ALGEBRA.md) modulo 101 with
   \((\sqrt5,Z,Z_*,i)\mapsto(45,5,9,10)\). The conjugation has already
   been taken in the Fourier formula. Select the first independent
   rows in order, newest frequency varying slowest, and omit the last
   diagonal column. In lexicographic order of the six permutations of
   \((0,1,5)\), the 24-row determinants modulo 101 are respectively
   **4, 35, 93, 54, 88, 70**. A nonzero reduced minor implies a
   nonzero complex minor. The block trace relation gives the upper
   bound. Locking all three pulses to port 0 gives only five Fourier
   directions since only the sum of the angles matters.
3. Averaging the five harmonics over the five intervals is an
   invertible change of basis. Otherwise a nonzero trigonometric
   polynomial of degree at most two would average to zero in each
   interval. A nonzero real or imaginary part would have a zero inside
   each by positivity of the density, impossible for five distinct
   zeros within one period. The three independent bin averages act by
   the tensor product of these changes of basis. A fixed sign reversal
   just reverses the frequencies. For Hermitian bin averages, complex
   linear rank equals real linear rank.
4. The suffix uses reversed order and opposite angles, covered by the
   same calculation. The +Y ray differs from \(q\) by multiplying the
   whole two-dimensional block by \(i\). This rotation and \(C\)
   commute with every pulse. Their fixed conjugations are invertible
   on \(\mathcal V\). No commutation with the reset or the final
   projector is assumed.

The trace pairing is positive definite on Hermitian matrices, so the
two spanning families give rank 24. For **any** model in which all
prefix dependence of the final sign passes through a single \(d\)-level
quantum memory, the same table factors through the real Hermitian
space of dimension \(d^2\). This includes general channels and binary
effects with fresh randomness. Hence \(d^2\ge24\) and Weave's five
levels suffice. A finite classical Markov memory with the same
restriction needs at least 24 states. A competing model that also
reads an old transcript, shares a persistent random seed across
the cut, or uses an auxiliary detector or neighbour memory need
not satisfy the single-memory factorization. This is a bound on
the information retained by that interface.

## Three writes identify the generators on observable probabilities

Use the three-write context above, with the first **two** writes
quiet. Keep prefix and suffix bins as before and vary the middle
triple \(x\). Write the probability matrix \(H(x)\) with suffix
rows. Restrict to an invertible 24 by 24 minor at \(x=0\).
Such a minor exists by the two spanning arguments and invertibility
of the middle conjugation. With \(E\) the selected measurement rows
and \(R\) the selected preparation columns in any orthonormal basis
of \(\mathcal V\),
\[
 H(x)=E\,\operatorname{Ad}_{U(x)}\operatorname{Ad}_{C}R,\qquad
 \partial_j H(0)\,H(0)^{-1}
     = E\,\operatorname{ad}_{iH_{p_j}}\,E^{-1}.
\]
Here \(\operatorname{Ad}_U(X)=UXU^\dagger\) and
\(\operatorname{ad}_Y(X)=[Y,X]\). The middle central phase cancels
on the right. One can select the minor from \(H(0)\) itself. No
matching of probabilities from two different stop lengths is used.

Evaluation at zero and differentiation need no observed exact zero.
Under Weave's degree-two dependence in each angle, five bin averages
per middle slot give the coefficients exactly. The function
`identify` uses the measured-angle law's bin moments of
\(1,\cos x,\sin x,\cos 2x,\sin 2x\) and interpolates the value and
three slopes from the \(5^3\) conditional probability matrices.
This finite interpolation depends on the specified frequency bound.
Arbitrary extensions between bins could have different derivatives.

The adjoint action here is faithful on the traceless block algebra.
If an element commutes with all balanced Hermitian matrices, it
commutes with every off-diagonal matrix unit by complex linearity,
so it is scalar and traceless, hence zero. In particular the **relative**
block phase remains visible. Thus taking brackets of the three
recovered matrices gives, up to one similarity, the [generated
12-dimensional algebra](ALGEBRA.md). This identifies an algebra in
the probability law. It does not identify a unique microscopic
realization or establish twelve freely chosen controls, propagation
of a gauge field or any interaction between different particle species.

## What the settled receivers actually saw

Both [receiver deliveries](../unison_dwell/read.py) must reproduce
the manifest receipts. The table includes every stop. Count each
qualifying home separately. The last column requires an extra quiet
write and thus a different gap since opening or reset.

| Settlement | Writes | Two-write signs | From opening | Positive | Three-write signs |
|---|---:|---:|---:|---:|---:|
| L1-7302 | 24 | 1 | 1 | 0 | 0 |
| L1-8302 | 7 | 0 | 0 | 0 | 0 |
| L1-9302 | 7 | 1 | 0 | 0 | 0 |
| L1-17302 | 26 | 0 | 0 | 0 | 0 |
| L2-7303 | 46 | 4 | 1 | 1 | 0 |
| L2-8303 | 934 | 2 | 1 | 1 | 0 |
| L2-9303 | 110 | 6 | 3 | 3 | 1 |
| L2-17303 | 21 | 3 | 1 | 0 | 1 |

For example, home 41 of L1-7302 reads at write 2. These counts
impose no angle bins and need not be independent. To certify five
levels empirically on a specified minor one would need simultaneous
error control. For example, if every probability error on a 24 by 24
minor is at most \(\epsilon\), its spectral error is at most
\(24\epsilon\). A seventeenth singular value above that bound would
exclude a four-level memory under the stated factorization. These
records supply no such bound.

~~~sh
python -m model.candidate_laws.unison_weave.hankel
python -m pytest -q model/candidate_laws/unison_weave/test_hankel.py
~~~
