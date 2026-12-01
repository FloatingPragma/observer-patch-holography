# What the joined observers resolve of the Standard Model group

The determinant-one lift on the five-level stock has the Standard Model group with the order-six quotient. At fixed active load one, the shared reference records identify five scalar lifts. A coherent stock–vacancy comparison resolves those scalars at the same elapsed record. In that richer comparison the supplied Cayley pulses expose thirteen directions, including a determinant phase beyond the twelve-dimensional Standard Model response. [Exact replay](global_group.py) · [Complete record laws](global_group_records.json)

## The lift and its fixed-load quotient

With the vacuum phase set to one, the common write-compatible action has blocks $(1,A,B,\det B)$ for $(A,B)\in U(3)\times U(2)$. On the trace-balanced subgroup put $A=z^2 C$ and $B=z^{-3}W$, with $C\in SU(3)$, $W\in SU(2)$ and $z\in U(1)$. Then $\det(A)\det(B)=1$. Conversely choose $z^6=\det A$ for any such pair, so that $C=z^{-2}A$ and $W=z^3B$ are special unitary. The kernel of this lift is

$$
\left\langle\left(e^{-2\pi i/3}I_3,-I_2,e^{i\pi/3}\right)\right\rangle\simeq\mathbb Z_6.
$$

On the fixed-active-one instrument, a full-Schmidt-rank reference identifies its code turn up to scalar. A scalar in the trace-balanced lift is $\lambda I_5$ with $\lambda^5=1$. Thus the observed image is the canonical quotient $S(U(3)\times U(2))/\mu_5$. Its kernel in $SU(3)\times SU(2)\times U(1)$ is

$$
\left\langle\left(e^{2\pi i/3}I_3,-I_2,e^{i\pi/15}\right)\right\rangle\simeq\mathbb Z_{30}.
$$

The ordinary lift and the fixed-load image are abstractly isomorphic. On the universal cover $SU(3)\times SU(2)\times\mathbb R$, complex conjugation on $C$ and rescaling $t\mapsto t/5$ carry the generator of the first kernel to the generator of the second. The canonical quotient uses a fixed charge convention and a specific readout map. The fifth-root distinction is observable when that map includes the following comparison. [Fixed-load control and supplied pulse](CURRENT_EPOCH.md)

## A shared comparison that resolves the fifth root

Enroll the same one-stock mode on two disconnected, identical cells. Prepare the stock coherently across the active cell and a held rail. One branch contains active load one and held vacuum, and the other contains active vacuum and the same held stock. Total load and total charge are equal on both histories. The cells have identical open flight generators at each matched stop, so the spatial-mode clock factors from the active-versus-held amplitude. The common clock record reads the chart port without recording the cell occupied by the stock. Book the turn only on the active cell. Both arms have one fixed elapsed stop and the same custody schedule. Supply a terminal recombination and compare its two outcomes, once by the inverse of the initial contact and once by the calibrated SWAP-parity detector.

The element $(I_3,-I_2,e^{i\pi/5})$ gives the scalar $\eta=e^{2\pi i/5}$ on the code and leaves the vacuum fixed. It is indistinguishable from idle by the fixed-load reference. In the coherent comparison write $u$ for the active-stock history and $v$ for the held-stock history. With preparation $(u+iv)/\sqrt2$, the turn gives $(\eta u+iv)/\sqrt2$. The closing-contact probability is $(1+\operatorname{Re}\eta)/2$. The even probability in the SWAP comparison is $(1+\operatorname{Im}\eta)/2$.

| Turn on the active cell | Closing return | Even SWAP |
| --- | ---: | ---: |
| Idle | $1$ | $1/2$ |
| Primitive fifth root | $(3+\sqrt5)/8$ | $(4+\sqrt{10+2\sqrt5})/8$ |
| Inverse fifth root | $(3+\sqrt5)/8$ | $(4-\sqrt{10+2\sqrt5})/8$ |
| Fifth root with pre-read copy of the occupied cell | $1/2$ | $1/2$ |

The complementary outcome fills each distribution. The replay retains all twelve joint clock-port bins at the first quarter-period. Their marginal is the same for all turns and controls. The path-copy arm conditions on each possible occupied-cell result and then sums its two weights. It gives a fair terminal record regardless of the turn. The instrument supplies coherent cross-cell preparation, a shared port chart and a terminal recombination across the rails. It requires phase to survive the custody record. An active load or occupied-cell record during the turn would remove the comparison.

To resolve a general code matrix $U$, enroll $(|a,j\rangle+|r,j\rangle)/\sqrt2$, where $a$ labels the active rail and $r$ the held rail. Read the real and imaginary quadratures of $U_{kj}$ from outcomes in the span of $|a,k\rangle$ and $|r,j\rangle$. For each quadrature the two signed outcomes are $(1+|U_{kj}|^2\pm 2q)/4$, where $q$ is the real or imaginary part. Keep the complement $(1-|U_{kj}|^2)/2$ in each cohort. The signed differences recover $U_{kj}$ and thus its determinant. Within fixed total charge, choose $k,j$ in the same block. The source action has zero matrix elements between the distinct charge blocks.

## Determinant sanity test on the actual finite pulses

For every booked Hermitian generator $H_p$ the trace vanishes and the replay finds

$$
\operatorname{tr}H_p^3=(935+1877\sqrt5)/144.
$$

The finite turn in the declared clocked control is $K_p(s)=(I+isH_p/2)(I-isH_p/2)^{-1}$. Its determinant phase obeys

$$
\arg\det K_p(s)=-\tfrac{s^3}{12}\operatorname{tr}H_p^3+O(s^5)
$$

on the local branch near idle. The exact replay uses a signed gain of $1/16$ on port zero. Mixed-load readout of the matrix elements reconstructs a determinant different from one. The difference is a finite pulse consequence and survives while the scalar comparison is retained.

The twelve derivative directions at idle span the trace-balanced Lie algebra. Choose a sufficiently small setting with nonzero logarithmic determinant derivative. Relative booked turns $K_p(s)K_p(s_0)^{-1}$ have identity at $s=s_0$ and give a tangent with nonzero trace. The two inverse slots can be included at matched elapsed records. The generated connected response of the common pulse family on this mixed-load readout therefore contains all thirteen directions of $\mathfrak u(3)\oplus\mathfrak u(2)$. It is bounded by the write-compatible action, and the thirteen independent local directions yield an open subgroup of the connected $U(3)\times U(2)$.

The fixed-load current comparison has rank twelve because its record quotient removes the common phase. Every common block turn has a determinant-one representative in that quotient by multiplication by a scalar. The determinant-one lift with the mixed-load phase reader would be faithful. That conclusion consumes a determinant-one physical pulse constraint, and the specified finite Cayley menu fails that constraint. This group sanity test uses supplied turns and comparison instruments.

Replay from the repository root with

    python3 -B -m model.experiments.joined_seam.global_group --check
