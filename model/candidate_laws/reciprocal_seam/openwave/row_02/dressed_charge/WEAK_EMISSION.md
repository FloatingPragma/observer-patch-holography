# Can the charge current reach a lower line?

**Yes.** From the [weighed line](WEAK_ZERO.md) the two current probes reach weak doublets lower by **0.19445268** and **2.03689516** neutral exchange units. The charge, load and stock counts agree throughout. The angular readings change. **No lower stationary line with these stocks has the same spin-half return test** on a rotation-invariant selection. The counters measure driven transitions. Free emission into a radiation field remains open.

[Pulse and store calculation](weak_emission.py) · [Integer contractions and spectral checks](test_weak_emission.py) · [Current apparatus](WEAK_MOMENT.md)

## Two exits

Prepare A 1553752664 from zero with the intermediate singlet at footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Z 1553752996, B 1553752667 and H 1553752688 keep their reciprocal readings. Use replicas with the same supports, parked faces and inactive exterior. Supply the coherent pulse, address erasure and final selectors. The booking comes from the archive.

For one pole $x$ use the [difference of the two orders](WEAK_MOMENT.md#what-a-measures) of charge phase and edge exchange. The accepted amplitude before the terminal test is

$$
 A_x=\frac1{\sqrt{240}}\sum_{ij\ \mathrm{edge}}
 [v_x\cdot(v_i\times v_j)](n_i-n_j)S_{ij}.
$$

Use either bearing chart. Count both L and D as negative. Instead of requiring return to the original price $k=5-\sqrt{10}/2$, retain either of two three-dimensional exits. Write $i$ for U, $j,l$ for L and $D$ for the five double sites.

* The **port** exit uses unit slow port coefficients $u$ at price $(5-\sqrt5)/2$. Its amplitude is $(2u_i-u_j-u_l)/\sqrt{45360}$.
* The **triple** exit uses unit unordered triple coefficients $q$ of odd antipodal parity. Keep the price in $(3.2,3.25)$. Its amplitude is $\sum_{d\in D}(2q_{jld}-q_{ijd}-q_{ild})/\sqrt{6300}$.

Both sum to zero over the three choices of minority single. Both intertwine every permutation and hence preserve the indicated exchange prices. In the triple sector each pair sum vanishes. Summing over the third position intertwines with the pair generator, which has no eigenvalue in the interval. The norm on such columns is constant because the Gram entries depend only on intersection size. Summing the zero pair sums gives the lower-order sums too. These fix the action of each intersection matrix by subtraction from the diagonal. The integer check evaluates the norm on the alternating product of three disjoint differences and on a port difference.

## Which orientations pass?

Let $P_{ab}$ select bins $a,b$ of the 72° turn about the pole on the incoming angular four. The following effects apply to the entire service copy. Each tabulated coefficient is accurate to $10^{-14}$.

| Chart | Triple | Port |
| --- | ---: | ---: |
| Slow | $0.0027114551766254\,P_{23}$ | 0 |
| Fast | 0 | $0.0000633787012053\,P_{14}$ |

Here is the certificate. Restrict twice the triple generator to the 110 odd coefficients. The characteristic polynomial has one root in $(6.4,6.5)$ with multiplicity three, between 6.44881698370 and 6.44881698371. For this root $z$ and the square-free polynomial $p$, divide $p(t)$ by $t-z$ and evaluate the quotient at the matrix, then divide by $p'(z)$. This gives the exit projector. The port exit uses the [slow projector](WEAK_ZERO.md#preparing-the-intermediate-singlet).

The [test](test_weak_emission.py) contracts the current independently of the 83,160-word simulation. For the triple exit fix $d$ as a double. Exactly 70 fillings remain, and each spare position is charged in 35. For the port exit all 126 fillings contribute, with 70 charges at any spare position. Apply these counts to the swapped pair column and the two exit amplitudes. Keep integer coefficients of $1,\sqrt2,\sqrt5,\sqrt{10}$ after scaling the bearing weights by $5/\sin72^\circ$. Rational bounds on the radicals and the root enclose the two nonzero strengths on the indicated projections of pair 1,10 at pole 10.

The probe at the pole commutes with its fifth turn. The nonzero triple response in bins 2,3 identifies the three-dimensional output as the fast representation $3'$. The port representation is $3$. Each allowed incoming bin occurs once and conjugate bins have equal strengths by reality. Under proper rotations the slow probe transforms as $3$, the fast as $3'$. The character products $3\otimes4=3'+4+5$ and $3'\otimes4=3+4+5$ exclude the other exits in the table. The calculation checks all twelve poles. Since $P_{23}+P_{14}=I$, picking either chart with equal probability gives at least 0.00003168935 total acceptance on **every** input, even with a retained reference.

## Can any lower line retain the spin reading?

Fix the inventory at five D, four V, one U and two L. Include arbitrary spectators and weak outcomes. Below $k$ the [angular bound](WEAK_ANGULAR.md#reducing-the-other-prices-to-at-most-four-sampled-ports) excludes type four and reduces every possible price to ordered triples and unordered fours.

Keep the fixed vectors of a fifth turn. Split them by a half turn reversing the pole. From the characters, types $1,5$ each supply one positive vector, $3,3'$ one negative vector and $4$ none. The test forms these signed orbits on both samples, omitting orbits fixed with opposite signs. The matrices have sizes 132 and 132 on triples, 57 and 42 on fours. The greatest common divisor of the two signs' characteristic products for twice the price has no root in $[0,7]$. Thus a lower price cannot mix the two groups of types.

Within either group the unlike types have no vector in their tensor product. Within a single type each vector chart occurs at most once in the matrix algebra, always in its alternating part. This follows by the character formula $(\chi(g)^2-\chi(g^2))/2$ and the tensor square. Consequently on any rotation-invariant selection at one lower price the projected current in a fixed chart is block diagonal. Each block is zero or a matrix on copies times an odd-dimensional skew matrix. It has a kernel. The [spin-half comparison](WEAK_MOMENT.md#why-projection-matters) requires nonzero repeated-direction success on every input. This excludes the same full reading below $k$ on this apparatus.

## Counts and energy accounting

Seed 79044661258041 gives $2^{56}$ simulated blank starts per setting. The counters include all failed preparations and every other exit. Among 4,221,952,251,997 prepared inputs the slow pole 10 gives 8,283,690,130 triple exits. Slow pole 0 gives none. Fast pole 0 gives 267,623,431 port exits. Changing the pulse evolution to retain a copy of the edge preserves the routing and port symmetries. It removes the cross terms. Slow pole 0 then gives 361,461,519 triple and 365,306,700 port exits. The 99% simultaneous sampling radius $\sqrt{\log(64/0.01)/(2n)}+10^{-10}$ is below 0.00000102 per rate given $n$ preparations. It assumes ideal controls.

As in the [exact store comparison](../../row_13/first_change/README.md#why-the-store-must-take-the-exact-shift), one can ask whether a **supplied** store could take exactly the difference. For one selected amplitude $F$ and exit price $r$, pair the input with an empty store and the exit with a level $k-r$. On these sectors use

$$
 \begin{pmatrix}
 \sqrt{I-F^\dagger F}&-F^\dagger\\
 F&\sqrt{I-FF^\dagger}
 \end{pmatrix}.
$$

Singular value decomposition gives ordinary rotations. Extend by identity elsewhere. The block preserves the full total-energy distribution. Detuning the receiving level by 0.1 breaks commutation. This is a separate operation. The pulse apparatus does not establish a freely coupled store, a photon, a decay rate or a stable electron.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_emission"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_emission.py
```
