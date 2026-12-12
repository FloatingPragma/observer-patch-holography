# Can a filled arm supply a stationary weak singlet?

**No energy line on this compensated arm is a weak singlet.** The proof uses the measured alternation of the supporting charges and the electric energy of each cut. A separate detector compares the exchange of two sites with holding them. Its odd probability distinguishes the lowest line from every weak singlet, including a control prepared from adjacent pairs.

[Pair probabilities](weak_blank.py) · [Independent integer and detector tests](test_weak_blank.py) · [Preparation and two-arm readout](MEDIUM_SOURCE.md)

## What the two observers prepare

Use the 10–11 birth, Level 4 of `20261203-electric-seams-v1`, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, the journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The archive establishes the contact. The [matched source](medium_source.py) on a replica uses the first listed word of each length on arm A and its complement on B. Use upper singles in each zero slot. Keep both collar coins. Select the zero central flux with total probability one half. Observer 10 has the arm with one and two supporting colour thirds alternately. Observer 11 keeps the other arm. The central exchange and the support contacts are parked.

The proposed blank has one weak single per site and equal numbers of U and L. It is half filled in the two weak occupations per site. The [weak complement](../../row_08/NATIVE_CHANNEL.md) exchanges U with L and vacancy with double. An added lower at U would give a double and a missing lower at L a vacancy. The reference test asks whether the initial arm itself can be stationary and invariant under collective weak rotations. These internal labels carry no identification with spatial spin.

Use the [simultaneous exchange and electric calibration](MEDIUM.md) on the tree, with a third of a neutral exchange exposure per continuing comparison of 10 and 11. The cuts fix one field word per assignment. A signed exchange permutes the dressed words with amplitude one. A quiet ordinary repair leaves both singles unchanged. The shutter settings, phase compensation, continuing clocks and simultaneous generator are supplied. Work with a common weak frame on the dressed labels. The energy comparison omits constant side costs.

## Why no line can be invariant

Number the $m=2k$ sites from one. Let $n_j$ count lowers through $j$ and let $c_i=1,2,1,2,\ldots$ be the backing charges in thirds of $e$. The two ends of each internal link record opposite readings. With the direction away from 10 the comparison is

$$
 F_j=\sum_{i\le j}c_i-3n_j,\qquad
 H=\sum_{j=1}^{m-1}\big[F_j^2/36+J(I-S_{j,j+1})/2\big].
$$

A common weak half turn $P$ interchanges U and L up to phases. It commutes with the dressed swaps in this frame. For even cuts it sends $F_j$ to $-F_j$, for odd cuts to $-1-F_j$. Thus

$$
 12(P^\dagger H P-H)=\sum_{j\ \mathrm{odd}}(j-2n_j)=D.
$$

A singlet eigenvector would have the same eigenvalue under both generators. It must be supported entirely on words with $D=0$. These number 14 of 70 at eight sites and 108 of 924 at twelve.

Raising a lower at site one to upper increases $D$ by $2k$. Every other raising changes it by less, since the first prefix contains only site one. In the total weak raising operator the outputs from raising site one therefore cannot cancel against any other term. Distinct inputs also give distinct outputs under that flip. A singlet is killed by total raising, so it has no lower at site one. Total lowering gives the same contradiction for an upper. This argument takes place in the weak representation. It needs no physical operation changing an isolated arm's charge.

The proof applies for every even length with these backing charges, every nonzero electric gain and any additional material term commuting with the half turn. A stationary density supported on singlets would have an invariant range containing a singlet eigenvector, which is impossible too. At sharp total weak projection zero, invariance under all weak rotations requires singlet support. When the electric term is removed, the normalized projector onto the singlet space is stationary under the same exchanges. This changed generator tests which term breaks the invariance.

The argument uses the full flow of $H$. At both tested gains it also holds at whole records. The largest absolute row sum is at most $268/36$ for eight sites and $420/36$ for twelve. Each unlike bond contributes $J$ to the sum in addition to the electric cost. Since $H$ is positive, its spectral width lies below the first clock alias $6\pi$ at exposure $1/3$.

## A comparison using one random pair

On fresh copies choose two distinct sites uniformly. Implement their transposition by adjacent dressed swaps along the path and retrace all except the last swap. Match the routing phases before interfering with hold. Score the odd port as one, the other as zero. Let $p$ be the mean. For two weak halves $S_{ij}=2\mathbf T_i\cdot\mathbf T_j+I/2$. Summing the odd projectors gives

$$
 \langle\mathbf T_{\rm total}^2\rangle=m(m+2)/4-m(m-1)p.
$$

For positive exchange gain the lowest line is simple and has strictly positive amplitudes. Adjacent exchanges connect all words, so Perron's theorem applies to a sufficiently large scalar minus $H$. At zero projection the squared norm after total raising equals the Casimir above. Each word admits $k$ raises and all cross terms are nonnegative. Hence the squared norm is at least $k$. The ground gives $p\le m/[4(m-1)]$, while every singlet gives $(m+2)/[4(m-1)]$. A common absolute error below $1/[4(m-1)]$ separates these predictions.

| Sites | Gain | Joint ground weight | Ground odd probability | Ground ceiling | Singlet control |
|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 0.021397 | 0.074474 | 0.285715 | 0.357143 |
| 8 | ½ | 0.030745 | 0.106428 | 0.285715 | 0.357143 |
| 12 | 1 | 0.004060 | 0.114155 | 0.272728 | 0.318182 |
| 12 | ½ | 0.007094 | 0.144134 | 0.272728 | 0.318182 |

These are calculated probabilities. The joint weight includes the source selection and an ideal projection onto A's ground line, with B unread. The control is the product of adjacent dressed singlets. The odd port is certain within a chosen singlet and has probability one quarter across two different pairs. Its weak symmetry is exact at preparation. The electric term moves it out of that space. The numerical ground calculations test the detector separately from the exact exclusion.

The result concerns this singly occupied reference with alternating fixed supports. A different compensating geometry or a vacuum that breaks the weak symmetry has another test. A common energy per load changes neither the line comparison nor the pair probabilities. The [particle and hole transfer](MEDIUM.md) measures a combined cost, leaving the two individual assignments undetermined.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_blank
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_blank.py
~~~
