# Can a family label survive all three charge readings?

**No exact partition of the four received directions survives the three local charge probes on every return to the same line.** Two of T's contacts preserve a measurable reflection sign. With the third, T sees 43,791 sign changes in 2,238,052 simulated arrivals. The general bound below applies even to a proposed label unrelated to that reflection.

[Simulation](weak_algebra.py) · [Exact algebra and independent pulse checks](test_weak_algebra.py) · [Three-contact release](WEAK_POLARIZATION.md) · [Inventory discrimination](WEAK_SURVIVAL.md)

## A charge record after arrival

On replicas of booking 79044661257994 in `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, repeat the electrically active [spin release](WEAK_POLARIZATION.md#which-observer-keeps-which-record) at exposure 38. Keep its sharp field preparation, 74 exchanges and common arrival flag. R 1553752999 recovers its uniform double and keeps the reference unread. T 1553752644 receives the minimum U,L,L doublet line at $5-\sqrt{10}/2$ neutral exchange units. The relay and leaf positions in the release are vacant on success.

The [additive current check](../ring_reference/walls/README.md) distinguishes one alternative. Relative to T's uniform D, U,L,L adds hypercharge $-1/2$, weak third component $-1/2$ and odd weak centre parity. The negative five-owner window with three colours and two L gives $0,-1$ and even parity. Both charge increments are $-e$. These representation predictions use the stated backgrounds. The three-port test asks a different question about distinguishable directions with all those readings fixed.

Stop the release. On matched copies choose one [verified contact](WEAK_PORTS.md#which-slots-are-actually-open). T and the peer exchange the two stocks, record the electric change alone and invert the exchange. Park field evolution, pricing, repairs and other contacts during this probe. Keep the angular preparation and the field signs fixed across settings.

| T port | Peer | Peer port | Outward at T on arrival, thirds |
|---:|---:|---:|---:|
| 0 | 1553752647 | 3 | 0 |
| 2 | 1553752968 | 1 | $-93/28$ |
| 8 | 1553752688 | 10 | $-75/28$ |

The reading at port 8 includes the three-third change on the path into T. T and its peer see $(+3,-3)$ exactly for L and $(0,0)$ for U or vacancy. The inverse restores both labels and the field. Copy no distinction between U and vacancy. This gives the same two branches as [the neutral charge pointer](../charge_echo/README.md) starting at zero and reading residues 5 and 0. Here the contact is deliberately exchanged. The unit echo during ordinary waits at a fixed single remains consistent with this test.

Let $P$ denote the full four-dimensional angular line and $n_j$ the L indicator at port $j$. Recheck the line after the reading. On $P$, the two maps **including** the cost of the return are
$$
 M_j=P n_j P,\qquad I-M_j .
$$
A sharp family label in this space has orthogonal projectors $F$. Keeping it on every successful return requires $(I-F)M_jF=0$ for every port. Taking adjoints gives $[M_j,F]=0$. This condition needs no preparation of a particular direction by the sender.

## Three ports suffice

Use the [unordered-pair matrices](weak_orbital.py) $h,c,z$. In zero-based pair order let $B$ be columns 0,1,3,4 of $z[10c+\sqrt{10}(10c-hc)]$. In this basis $M_j=(B^\top B)^{-1}B^\top n_j B$. Modulo 1009 with $\sqrt{10}\mapsto162$ the Gram determinant is 323. Form the words of lengths zero through three in $M_0,M_2,M_8$, shortest first and lexicographic within a length. Flatten each matrix in row order. The determinant on zero-based rows
$$
 0,1,2,3,5,6,7,9,10,11,16,18,19,20,24,28
$$
is 608 in that field. Thus the products span all sixteen matrices. Only scalars commute with all of them. The products are operator calculations. Probabilities of successive charge outcomes need the corresponding amplitudes and their adjoints.

**How much must a label change?** Put $a^2=81/6050$. The exact calculation gives $(M_j-I/6)^2=a^2 I$ and $\operatorname{tr} M_j=2/3$. In an orthonormal chart the operators $C_j=(M_j-I/6)/a$ are Hermitian involutions. The map $Q(X)=\sum_j C_j X C_j$ is self-adjoint in trace inner product. Its characteristic polynomial, up to scale, is
$$
 (t-3)(t+1)^2(5t-7)(5t^2+10t-11)(5t^2+10t+1)^2
 (25t^3-45t^2-105t+157)^2 .
$$
The test computes the polynomial over $\mathbb Q(\sqrt{10})$ with the two factors of $a$ cancelled. The scalar mode has eigenvalue 3. All other roots are below $5/2$. For the cubic, translation by $5/2$ gives all positive coefficients. Therefore for a proper nonzero projector $F$ of rank $r$,
$$
 \sum_j\|[M_j,F]\|_{\rm HS}^2
  =2a^2\langle F,(3I-Q)F\rangle
  >a^2\|F-rI/4\|_{\rm HS}^2=a^2r(1-r/4).
$$
Prepare the uniform mixture $F/r$, choose the port uniformly and count both signed outcomes. The probability of a line return **and** a changed label is the left side divided by $3r$. Indeed both outcomes have equal off-block squared norms and together give the squared commutator norm. The probability exceeds $a^2(4-r)/12$, at least .00111 for any such rank. This bound is for that mixture. It need not hold for each individual input.

## A sign that two contacts preserve

On the actual arrivals use the [two-contact reflection](WEAK_PORTS.md#two-measurements-before-release) fixing 2 and 8. Its permutation in image order is `(5,1,2,6,10,0,3,9,8,7,4,11)`. T reads the sign by coherent comparison with identity before the charge probe and again on return to the same line. Both signs count. With $F$ either sign projector, $M_2,M_8$ preserve it. For port 0 the two eigenvalues on $F$ of $F M_0(I-F)M_0F$ are $a^2/5,a^2$. Including both outcomes, every input therefore has probability .005355 to .026777 of a successful sign change. This holds with R's retained reference.

For a control change the exchange gain of both probe pulses to $1/2$ at the same durations $\pi,3\pi$. The swap coefficient at gain $g$ and duration $t$ is $(1-e^{-igt})/2$. With the pointer omitted the pulses cancel for either gain. Put $p=\sin^2(g\pi/2)$. During a recorded comparison the probability of changing the flux on L is $p$. On restoring the vacancy and line the maps become $pM_j,I-pM_j$, so the sign change rate falls by a factor four. Count both missing vacancies and failed line returns.

| T port | Gain | Arrivals | Changed sign and returned | Fraction of arrivals, 99% simultaneous |
|---:|---:|---:|---:|---:|
| 0 | 1 | 2,238,052 | 43,791 | .01830 to .02083 |
| 2 | 1 | 2,242,844 | 0 | 0 to .00126 |
| 8 | 1 | 2,242,418 | 0 | 0 to .00126 |
| 0 | ½ | 2,243,347 | 10,706 | .00351 to .00603 |
| 2 | ½ | 2,241,066 | 0 | 0 to .00126 |
| 8 | ½ | 2,240,295 | 0 | 0 to .00126 |

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_algebra`. Seed 79044661258105 uses $2^{55}$ prepared attempts per setting. The receipt includes failed passage and all sign, current and return outcomes. Apply Hoeffding radius $\sqrt{\log(12/.01)/(2n)}$ for $n$ arrivals. Counting bounds assume the calculated probabilities. The [reverse propagation](WEAK_POLARIZATION.md#reproduction-and-precision) with `--reverse` gives the same six counts and agrees on the conditional sign change probabilities within $10^{-14}$.

The probes, line filters and coherent permutation comparison are supplied. They can do work. This excludes an exact family label **within this line** preserved by the three readings. It leaves separate excitations at other energies, labels outside the four directions and labels disturbed by local charge resolution open. The [charged-lepton comparison](../../../particles/standard_model/charged_lepton_comparison/README.md) calls for independent evidence ordering species across receivers, backgrounds and motion or suitable unforced reactions. The charge algebra supplies neither that ordering nor spacetime spin, exchange statistics or a free mass shell.
