# How many angular components and prices pass through the corridor?

**Two angular components pass at every nonzero algebraic exposure on the sharp preparation. At least 46 distinct open energies contribute to transmission.** At exposure 64 the two-basis counts certify entanglement between T and R's retained reference on successful arrivals. Those successes occur about 41 times per billion prepared pairs.

[Integer certificate and detector banks](weak_support.py) · [Independent rank, field and control checks](test_weak_support.py) · [Release and signs](WEAK_CORRIDOR.md) · [Two-port upper bound](WEAK_PORTS.md)

Use the [same contacts](WEAK_CORRIDOR.md#a-sharp-field-release) on fresh replicas at footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 and T 1553752644 compare on the same matched neutral exchange clocks. Keep the 72 simultaneous exchanges, original signed writes and electric prices. Hold magnetic advance and all other services fixed. Use the exact lower angular projection after the finite [timing return](WEAK_SPLIT.md), summing every supplier line. The price survey's finite windows are a separate reader. Success requires uniform D at R, the lower line at T and all moving relay and leaf slots vacant. Every successful word has the same field displacement.

## What the exchange clocks can distinguish

Write $H$ for the opened generator with the initial field constant subtracted. Only the two-dimensional reflection-even subspace at either end contributes. The blank at each end is invariant and each local reflection commutes with $H$. This argument assumes equal internal gains and the two fixed mouths throughout. Extra pointers resolving paths could change the coherent transfer.

Take the original and rotated sharp triples $(4,2,10)$ and $(1,3,8)$. Form their two [angular columns](WEAK_PORTS.md#two-measurements-before-release) using the numerator $\sqrt{10}A+B$, with weight one at each double position across the corridor. Average over both reflections. Call the resulting two-column arrays $X$ at launch and $Y$ at reception. No normalization is needed for ranks. Calculate

$$
 M_k=Y^\top(168H)^kX .
$$

In the 276,096 orbits, store the common amplitude per word. For each transposition from a representative into a different orbit add 84 to its diagonal and subtract 84 in the destination column. Within an orbit these terms cancel. Add the integer field price $168V$ and weight each row of the final inner product by its orbit size. Only divisors of four enter the two averages.

Reduce modulo 1009 with $\sqrt{10}\mapsto162$. The moments through order 44 vanish **in this reduction**. The next matrix and its determinant are
$$
 M_{45}\equiv\begin{pmatrix}481&109\\914&682\end{pmatrix},
 \qquad \det M_{45}\equiv382 .
$$

This also recovers the [full-word residues](test_weak_corridor.py). The following implications use only these residues.

1. The block Hankel matrix $(M_{j+k})_{0\le j,k\le45}$ has rank 92. Reversing its block columns gives a triangular matrix modulo 1009 with invertible diagonal blocks. The determinant therefore cannot vanish in the original number field. The test also eliminates all 92 rows using the moments through order 90.
2. Spectral resolution factors this matrix through the open energy eigenspaces. It needs at least 92 independent directions. Fix any nonzero two-column combination $a$ at launch. Replacing every block by $M_{j+k}a$ leaves 46 independent columns. Each distinct energy contributes at most one outer product to this smaller matrix, even with degeneracy. Thus at least 46 distinct energies have a nonzero transfer from this input to the receiving space. Both charts span their two even directions by the same nonsingularity.
3. Put $z=-i\tau/168$ for exposure $\tau$. The determinant of $Y^\top\exp(z\,168H)X$ has coefficient $382/(45!)^2$ modulo 1009 at degree 90. Factorials through 90 are units there. Thus the determinant is a nonzero exponential polynomial. Its frequencies and coefficients are algebraic by spectral resolution. Combine equal frequencies. At any nonzero algebraic $\tau$, the [Lindemann–Weierstrass theorem](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/Transcendental/Lindemann/Basic.html) excludes cancellation among exponentials of distinct algebraic numbers with algebraic coefficients. The rank is exactly two. Each diagonal amplitude is also nonzero by its order-45 residue.

These are finite generator results. They imply neither a uniform lower bound on transmission nor experimental resolution of 46 clock peaks. A common shift of the energy zero preserves the conclusions. Two angular directions alone do not describe the open dynamics by two energy levels.

## A reference at R

As in the [four-direction comparison](WEAK_FLIGHT.md#how-many-angular-components-arrive-together), coherently control the sixty proper rotations of the exact lower column. The reduced angular density is $I/4$ by irreducibility. R retains the reference and projects its conjugate Schmidt space onto the two even directions with probability $1/2$. This supplies a maximally entangled pair in the even basis. Use orthonormal charts obtained by QR from the two projected columns at each end. The control, local projectors and phase matching are supplied.

For a successful arrival the joint coefficient matrix in T rows and reference columns is the transfer in these charts divided by its Frobenius norm. This uses a pure input, no intermediate path measurement and identical outgoing auxiliary records on success. Freeze the singular bases of the calculated transfer before sampling. For $U\,{\rm diag}(s_1,s_2)V^\dagger$, use $U$ at T and $\overline V$ at the reference. Read agreement once in those bases and again in their equal sum and difference bases on separate copies. Choose the setting independently of the common arrival flag. Copying T's singular index into an unread record before either comparison is the control.

The two agreement projectors commute and their product is the projector onto the corresponding Bell pair. Its fidelity is at least the sum of agreement probabilities less one. Any mixture of product states has fidelity at most $1/2$ by Cauchy–Schwarz. This test assumes calibrated local bases and the same conditional ensemble. It is not a test of a Bell inequality.

The first two rows use NumPy 2.5.1. The next two replay the same seed with the pinned NumPy 2.3.5. Its large binomial samples differ. Both runs distinguish the coherent preparation on this comparison.

| Sharp preparation at 64 | Direct agreements | Complementary agreements | Fidelity lower bound |
|---|---:|---:|---:|
| Coherent | 2206 / 2206 | 1365 / 2257 | .54932 |
| Index copied | 2251 / 2251 | 1096 / 2251 | .43120 |
| Pinned coherent | 2223 / 2223 | 1341 / 2224 | .54716 |
| Pinned index copied | 2252 / 2252 | 1100 / 2156 | .45327 |

The [Chebyshev calculation](WEAK_CORRIDOR.md#independent-checks) gives singular values .000285434 and .0000308706. Arrival probability after preparation is $(s_1^2+s_2^2)/2=4.12128\cdot10^{-8}$ and the predicted fidelity is $(s_1+s_2)^2/[2(s_1^2+s_2^2)]=.606903$. The simulated banks use this propagation, independently sampling each setting. All failures enter the receipt.

## Replacing the sharp electric readings with a normalizable packet

A sharp transverse field is an ideal electric comparison. In the [regular representation of c4](../../../SPEC.md#declared-construction) it has no normalizable eigenvector. The following extension retains electric pricing with magnetic evolution switched off. It requires a supplied field preparation and makes no estimate of the work of squeezing or restoring the magnetic dynamics.

Let $E_*$ be the fifteen-link sharp opening. Use a smooth normalized packet with even density in the residual $u\in\ker D$ supported in $\|u\|\le r$, with $D$ the owner divergence. For a moving word $w$, let $d_w$ be its signed tree write extended by zero to other links. Every signed swap preserves $u=E-E_*-d_w$. Hence on copies with fixed $u$ the generator after subtracting their common initial field cost is

$$
 H(u)=H+{\rm diag}_w(u\cdot d_w/18).
$$

For the starting and successfully transferred materials the fields are a gradient plus $u-b/2$ and a gradient plus $u+b/2$, respectively, using the [corridor circulation](WEAK_CORRIDOR.md#a-sharp-field-release). The two gradients have equal norms and are orthogonal to $\ker D$. The paired endpoint **preparations** therefore give identical field price distributions under $u\mapsto-u$. Selecting arrivals can reweight the packet. At each fixed residual the [switch work](WEAK_SWITCH.md) has the same first two moments, since the incoming energy shifts by a scalar and the opening operator is unchanged. Averaging over the residual preserves these moments.

The tests give $\max_w\|d_w\|^2=153$. Put $L=r\sqrt{153}/18$. For fixed $u$ the first two derivatives of the propagator at $\lambda u$ with respect to $\lambda$ have norms bounded by $|\tau|L$ and $\tau^2L^2$ by the ordered integral expansion. A fixed effect of norm at most one thus has second derivative in expectation at most $4\tau^2L^2$, also with a retained reference. The linear term cancels under the even distribution. Tracing the field on the successful subspace averages these probabilities because all such words write the same displacement.

At $r=10^{-8}$ and $\tau=64$ the absolute probability change for any fixed material arrival effect is at most $\delta=2\tau^2 L^2<3.87\cdot10^{-13}$. Apply this separately to arrival of probability $p$ and to arrival with Bell projection. Their ratio changes by at most $2\delta/(p-\delta)$, giving predicted packet fidelity above .60688 with the same analysers. The simulated table remains the sharp calculation. For a meter of the actual field change widen its calibration interval from $[-2,2]$ to $[-2-L,2+L]$.

## Replay

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_support --bell`. Omit `--bell` for the fast certificate alone. The sharp banks use seed 79044661258103 with $2^{73}$ original starts per setting in $2^{59}$ blocks. Each list gives opening failures, reference rejections, missed arrivals, disagreements and agreements. Use one-sided exact binomial lower limits at tail $.01/8192$ for the four conditional proportions. Their simultaneous sampling coverage exceeds 99% conditional on the computed probabilities and ideal apparatus. [Tests](test_weak_support.py) also check a single transmitted direction. These observations constrain the selected transfer and the switch. They do not calibrate a free momentum or mass.
