# Can A turn the charge current while leaving the second angular reading alone?

**Yes. On both charged lines A can turn the slow current through the registered chart angle and restore the entire fast factor.** Five coherent paths suffice. No angular sign is written into a path. Every address returns clean. The slow current alone carries a Bell correlation with R after a random physical reorientation of the chamber. This requires a complex preparation at A.

There are two distinct rotation tests. The slow action inferred from the current is projective. Its lifts of perpendicular half turns anticommute. Turning the whole chamber by ordinary permutations gives commuting words. A second current turns with it and supplies the other sign.

[Receiver and counts](weak_rotation.py) · [Exact phase and full operator tests](test_weak_rotation.py) · [Two prices without a placement filter](WEAK_INVENTORY.md) · [Comparison using a separate reference](WEAK_TURN.md)

## A common preparation for both prices

Use replicas at 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752691 entangles a private two-level reference equally with the two orders of L and a vacancy. H 1553752688 relays them to slots 0 and 9 of A 1553752664 by the [nineteen exchanges](WEAK_RAIL.md#two-paths-with-equal-exterior-records). Use the zero field-work setting. A holds the neutral alternating colour triple with D uniform before the vacancy test. Every delivered word has charge $-e$. Other services and field steps stay parked. The booking fixes the route. The coherent controls, preparations and line tests are supplied on fresh replicas.

After confirming **both** slots empty, before either insertion, A applies one phase $e^{i\pi m/4}$ according to the position of the sole negative charge D. Use $m=-2$ at 1, $-3$ at 3 and 4, $-4$ at 6, $3$ at 10 and 11, zero elsewhere. Leave no position record. This plate can do work. Keep it separate from the arrival price. A reads the four-dimensional rotation type at either 4.469746676 or 4.975783756 neutral exchange units, including both placement copies at the higher price. Report every other outcome as a refusal. Both marks precede the choice of axes. The plate and R settings were chosen by exploring the calculated correlations, then fixed before sampling.

**Why change the blank?** For either [real preparation](WEAK_INVENTORY.md#the-lowest-possible-signal-with-a-common-blank), the two arrival columns form a real matrix $M$. Every slow Pauli component $S$ in the real word basis is imaginary and skew under transpose. Hence $M^\dagger S M$ is proportional to the same input $Y$. The identity effect gives $G=M^\dagger M$. On the entangled test the reduced reference and slow density matrix therefore has only terms of the form $G^T\otimes I$ and $Y\otimes B$ up to normalization, for a single traceless Hermitian $B$. Diagonalize $B$ to obtain a mixture of products. Tracing the fast and placement factors loses all entanglement accessible to the slow reader alone. The [joint current comparison](WEAK_INVENTORY.md#read-the-charge-without-distinguishing-the-double) can use both factors.

## What rotates under an ordinary change of bearing?

Take the positive 72-degree turn $U_x$ about port $x$ in the registered slow frame. A actively permutes all twelve positions by neighbour exchanges. Include the sign of reordering the three colours. On each four the eigenvalues are $\zeta^k$, $\zeta=e^{2\pi i/5}$, $k=1,2,3,4$. In that order the slow signs $S_x$ are $+,-,+,-$ and the fast signs $F_x$ are $+,+,-,-$. The [exact algebra](test_orbital_algebra.py) gives two commuting Pauli triples. Conjugation by a proper turn carries each sign at $x$ to its sign at the image of $x$.

A can check this identification independently. Reconstruct the [two orders of charge phase and swap](WEAK_MOMENT.md#what-a-measures) over all thirty edges, marking **both** negatives. Include the imaginary quadrature and the normalized address. The tests contract on all 15,840 words and check the following coefficients of $S_x,F_x$ to $10^{-8}$ at all twelve poles.

| Price and placement | Slow | Fast |
|---|---:|---:|
| Lower | .05277205 | −.01351498 |
| Higher, symmetric | .00680291 | .00247235 |
| Higher, antisymmetric | .00136420 | .00729152 |

The two higher copies stay coherent. The turn uses no distinction between them. An ordinary chart acts on the slow subsystem as a spin rotation even with the fast factor unobserved, since its conjugation preserves the whole slow algebra. This claim also holds in the presence of R's reference.

A **fixed two-dimensional subspace** fails a stronger test. For any rank-two projector $P$ on the line, averaging $U_g^\dagger P U_g$ over the sixty proper turns gives $(\mathrm{tr}_4 P)\otimes I_4/4$ by irreducibility on each identical copy. The partial trace is positive of trace two, so the probability of remaining in the subspace averages at most one half for every input. For the span of the two received columns, a supplied projection back to that span on the entangled test gives .500000 and .376357 respectively. This bound concerns an unchanged subspace. A can track an observable through the chart without imposing that projection.

## Turn only the slow current

Require the measured slow vectors to follow $U_x$ and every fast vector to stay fixed. On one four these requirements determine the operation up to phase since the two algebras generate every matrix. To see the required phase ratios compare eigenvalues at equal fast sign. Their ratio between slow plus and minus is $\zeta^{-1}$. A real operation with positive trace must therefore have eigenvalues $e^{-i\pi S_x/5}$. Call this lift $V_x$. Exchanging the roles gives $W_x=e^{-2\pi i F_x/5}$. Multiplication gives $V_x W_x=-U_x$.

Use one address with five orthogonal paths. Prepare amplitudes $\sqrt{p_j}$ and apply $U_x^j$ on path $j=0,\ldots,4$, with matched route phases. Denote the controlled operation by $D$ and reflection positive on the prepared address by $R_a$. The compression back to that address has eigenvalues $\sum_j p_j\zeta^{jk}$. Require $a V_x$ on the four modes and 1 at zero. Fourier inversion gives, for $a=\sin(\pi/10)$ and $r=\sqrt5$,
$$
 20 p=(8,2r-2,3-r,3+r,8-2r).
$$
All entries are positive. For $a W_x$ use $(10-2r,0,2r,5-r,5+r)$ in the same units. The irrational weights matter. With rational coefficients a polynomial agreeing at $\zeta$ and $\zeta^3$ agrees at every primitive fifth root by repeated conjugation $\zeta\mapsto\zeta^3$. It cannot separate just the slow signs.

Run $(D R_a D^\dagger R_a)^2 D$. In each mode the two reflections act in the plane of the prepared address and its image. The returned amplitude is multiplied from $a$ to $5a-20a^3+16a^5=1$ with its phase unchanged. Unitarity leaves no dirty address. The code propagates all five components. The exact test reduces the interpolation and amplitude equations modulo the fifth cyclotomic polynomial. This construction needs neither a second angular carrier nor selection after the turn. It requires reversible coherent routing and reflections.

All sixty proper orientations are products of these fifth turns. The tests check multiplication by every generator, conjugation by the physical chart and all fifteen commuting half-turn pairs. Two orders of a pair give bright probability $\|(AB+BA)\psi\|^2/4$ on a unit input. This is one for ordinary permutations, zero for either separated factor on every input. The sign survives changing the lift. Indeed $p'_j=2/5-p_j$ gives $-V_x$ with the same current and order records. Five repeated turns give $-I$ with $V_x$ and $+I$ with $-V_x$. A single loop phase without a calibrated lift would be ambiguous.

## Does the isolated slow reader track R?

After arrival A physically makes a uniform random proper turn $g$ on the chamber. For setting $x=0,1$, interfere $V_{gx}$ against its inverse. The imaginary quadrature reads
$$
 \frac{V_{gx}^{\dagger\,2}-V_{gx}^2}{2i}
   =\sin(2\pi/5) S_{gx}.
$$
The attenuation stays in the score. No fast sign enters the comparison. R measures one of two normalized Pauli vectors in $X,Y,Z$ order. Use $(-3,-1,4),(4,-2,3)$ at the lower price and $(4,-1,-3),(3,2,3)$ at the higher one. After learning the price the two observers choose independently and uniformly. Add the first three product means in row order and subtract the fourth. Mixtures of local signs independent of the settings have absolute score at most two.

| Simulated comparison | Lower | Higher |
|---|---:|---:|
| Coherent slow turn | 2.0970 to 2.1083 | 2.0922 to 2.1254 |
| R copies the rail before sending | 1.0155 to 1.0269 | .7148 to .7480 |
| Fast turn | −.8267 to −.8153 | .0378 to .0710 |
| Ordinary fifth turn in the probe | −1.9614 to −1.9500 | −1.7032 to −1.6700 |
| Opposite lift | 2.0977 to 2.1091 | 2.0919 to 2.1250 |
| Exchange gain zero during probe pulses | −.0064 to .0050 | −.0157 to .0175 |
| Ignore the registered turn $g$ | −.0063 to .0051 | −.0145 to .0186 |

Seed 79044661258237 gives $2^{34}$ attempts per comparison. The slow bank has 38,047,476 and 4,423,564 arrivals. The simulation sums the sixty chart probabilities before drawing counts. Keep blocked blanks, price refusals and every joint setting and sign. For each of 56 signed means with count $n$ use $\sqrt{2\log(128/.01)/n}$, summing four radii and adding $10^{-9}$ per score. The intervals have at least 99% simultaneous counting coverage under the stated instruments. They omit apparatus uncertainty. The zero-gain control changes every exchange pulse in the probe equally, preserving routing, address and the preceding random turn.

The measurements support a transported input read through one spin-half algebra at fixed net charge. They leave the same action available on other copies of the angular four. They do not establish that physical rotations in an independently reconstructed volume act on this factor alone, that identical excitations exchange with a minus, or that either price belongs to an electron.

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$p.weak_rotation"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_weak_rotation"
```
