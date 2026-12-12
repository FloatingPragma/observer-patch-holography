# Can one fixed contact carry the charged spin reading?

**Yes. A and B recover the lowest charged line at the opposite end and a spin score of 2.7610 to 2.7640 on 4.7597% to 4.7635% of prepared trials.** A single unsteered exchange opening suffices with a stationary weak singlet at the receiver. Recording which of two singlet directions B supplied preserves the arrival rate but destroys the violation of the classical bound. The receiving preparation matters.

[Simulation](weak_species.py) · [Independent checks](test_weak_species.py) · [Three-contact comparison](WEAK_POLARIZATION.md) · [The same contact with a neutral receiver](WEAK_FAMILY.md)

## Two independent preparations

Use A 1553752664 port 8 and B 1553752667 port 10 on replicas of [booking 79044661257994](ORBITAL_PASSAGE.md#a-measured-booking-and-a-new-apparatus), `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Supply three colour thirds each at H 1553752688, Z 1553752996 and C 1553752665. Send the first two triples to A and the third to B. Add $-3/2$ thirds on the directed hexagon A, B, C, 1553752998, 1553752999, Z, A. This holds the remaining outward sums at A and B at $-9/2$ each. Every link carries the opposite reading at the other end.

A starts with U,L,L and B with U,L in uniform independent mixtures over the 660 and 132 placements. Other moving slots are vacant. Use the same two lines at both ends.

* The charged line has the [minimum projected spin price](WEAK_MINIMUM.md) $5-\sqrt{10}/2$, lower weak doublet, angular four and all-pair price 22.
* The blank is the stationary [weak singlet](WEAK_ORBITAL.md#which-charge-does-b-measure) at price 3. It has charge $-e$. Relative to it the charged line adds one load, one negative unit, weak component $-1/2$ and hypercharge $-1/2$.

Let $T$ be the third power of the positive 72° turn about the contact. Index amplitudes by $k$ when their value at the turned word is $\zeta^k$ times their original value, $\zeta=\exp(2\pi i/5)$. Use $k=2,4$. For each $k$ take the unit pair amplitude $p$ on the minimum line in that bin. At pole $x$ define

$$
 c_k(i;j,l)=\frac{2p_{jl}-p_{ij}-p_{il}}{\sqrt{66}},\qquad
 b_k(i,j)=\frac{u_j-u_i}{\sqrt{24}},\qquad
 u_j\propto p_{xj}+p_{x\bar j}.
$$

Here $\bar j$ denotes the antipode. Normalize $u$ with a positive divisor. The even zero-sum vector has the same bin as $p$. This ties each blank phase to its local charged column. The [insertion calculation](WEAK_ORBITAL.md#what-survives-delivery) gives a nonzero overlap for both bins.

Use the [signed charge currents](WEAK_POLARIZATION.md#how-to-use-charge-probes-alone-at-t) on the charged line. Choose slow $Z$ along the mouth and $X$ along the perpendicular component of the bearing of port 0. The positive turn has eigenvalue $\zeta^{-2k}$, so these two columns have slow signs $+,-$ and both have fast sign $+$. Fix their relative phase by $Xc_2=c_4$. The test also reconstructs both signs from the thirty charge currents over all 660 placements. Rephasing each $c_k$ and its matching $b_k$ together cancels in the transfer amplitudes below.

A selects $c_2$ with probability $1/660$. A controlled $X$ entangles the slow sign with a local two-level reference, giving $(|0\rangle c_2+|1\rangle c_4)/\sqrt2$. B independently selects $(b_2+b_4)/\sqrt2$ with probability $1/132$. Count both preparation costs. These coherent operations, matched exchange clocks and terminal instruments are supplied.

## One undriven wait

A and B open all sixty internal edges and the bridge together for 66 [neutral exposures](WEAK_PAIR.md#preparation-and-clocks). Park the other contacts, repairs and face evolution. No setting, slot rotation or selection occurs in the wait. Use

$$
 H=K_A+K_B+g(I-S_{AB})/2+(3n_B-9/2)^2/36 .
$$

Here $n_B$ counts L at B and $g=1$. The bridge exchange includes the signed electric translation. Its A reading changes from $-3/2$ to $+3/2$ on successful arrival. A loses one negative unit while B gains one. Interior prices and field price have the same sum at the two selected endpoints. The switch can do work. The wait and readout axes were chosen by exploring the calculated transfers.

A requires the singlet price and B the charged line. Resolve A's two signs on $(b_2\pm b_4)/\sqrt2$, **keeping both**. Each chamber's turn commutes separately with the release. Thus at B the charged output has the two populated bins of the opening singlet. Likewise A's outgoing blank has the bins of its original charged column. Define

$$
 M_{kl}=\langle b_k,c_l|e^{-itH}|c_k,b_l\rangle.
$$

On an arbitrary charged input the two accepted maps to B are $M^\top/2$ and $M^\top Z/2$. In the reference experiment A corrects the second sign by $Z$ on its own reference. The joint amplitude on reference and B is then $M/\|M\|_F$ on either sign. Success on the prepared source is $p=\|M\|_F^2/4$. Counting the occupied slots separately at A would implement another test.

After the flags choose independent fair settings. A reads the reference along normalized $(-1,-18,-9)$ or $(17,3,-9)$. B reads slow $X$ or $Z$. Use CHSH weights $+,+,+,-$. A list of local answers independent of these settings gives at most two on the same successful population. The comparison assumes the calibrated probes, with no spacelike separation claim.

| Release | Arrivals given preparation | CHSH |
|---|---:|---:|
| Ordinary, both A signs | .047597–.047635 | 2.7610–2.7640 |
| B copies its initial bin | .047610–.047648 | 1.3425–1.3455 |
| Both interiors parked | .003276–.003287 | −.5026 to −.4914 |
| Half bridge gain | .011216–.011235 | .3150–.3210 |

The ordinary bank has 76,917,821 and 76,922,725 arrivals on A's two signs. Copying B's bin leaves the rates equal in the exact law by bin conservation. Each recorded bin restricts B's final charged line to one direction, so the joint record admits a separable explanation. With the interiors parked, only L exchanged with vacancy can pass. The two placements have equal electric prices. Up to their common phase $M$ is an outer product of the local removal and insertion amplitudes times $(1-e^{-it})/2$. It has rank at most one. Repeated interaction with the chambers provides the second direction.

## How much information crosses?

For this choice of lines one **qubit** is a sharp limit on the Schmidt rank transmitted on success. Allow the four nonzero bins at each side. Each occurs once per line. A reflection fixing the mouth interchanges $k,-k$ and preserves the internal and contact terms. The formula for $u$ intertwines this reflection, so the two matched columns acquire the same phase. Rows $k,-k$ of $M$ agree, and likewise its columns. The transition on the two chambers is therefore a sum of at most two product maps, one per absolute bin at A. With independent preparations, local filters and classical reports the Schmidt rank across the cut cannot exceed two on any pure branch. The measured violation establishes transmission beyond a mixture of rank-one branches.

**The rank survives changing the duration.** The [integer test](test_weak_species.py) uses the [two-turn orbit reduction](WEAK_FAMILY.md#replay) with two U and three L. In each bin pair take moments $d_r$ of $16H$ between the displayed endpoints. Drop the column normalizations. They are nonzero factors per row or column. For $p$ apply $(\sqrt{10}I-D)C_-$ to zero-based pair column 1, then sum its five forward evaluations weighted by $\zeta^{-kt}$. Use the conjugate weights in each bra. Modulo 41 take $\sqrt{10}=16,\zeta=10$. Both roots satisfy their defining equations, with independent choices since the fifth cyclotomic field has only $\mathbb Q(\sqrt5)$ as a quadratic subfield. All constant terms vanish. The fifth derivative at zero of the determinant for $\exp(z\,16H)$ is

$$
 \sum_{r=1}^4 {5\choose r}
 (d_{r,22}d_{5-r,44}-d_{r,24}d_{5-r,42})=15\pmod{41}.
$$

Hence the determinant is a nonzero exponential polynomial with algebraic frequencies and coefficients. The [spectral argument](WEAK_LIVE.md#exact-transfer-certificate) gives rank two for every nonzero algebraic exposure. The probability and spin score depend on the duration.

**A quantitative inference from the counts.** On the pure corrected column write $C=2|\det M|/\|M\|_F^2$. The spin correlation matrix in Schmidt bases has singular values $1,C,C$. For two unit settings at B, their sum and difference are orthogonal with squared lengths adding to four. Applying Cauchy–Schwarz to their images gives the bound $\beta\le2\sqrt{1+C^2}$ on the score. Thus
$$
 \frac{\sigma_{\min}(M)^2}{2}=p(1-\sqrt{1-C^2})
 \ \ge\ p(1-\sqrt{2-\beta^2/4}) > .03298 .
$$
With a calibrated $M$, B could invert each accepted map times half the smaller singular value, using A's sign. Each inverse so scaled has norm at most one. On either result the retained column is the input times the same scalar, including any external reference. The displayed probability bound sums the two successes. The test checks the inverses separately. The score bank does not apply them or determine the singular vectors.

Like the [whole opening comparison](../../row_04/whole_opening/README.md), the inference depends on what the terminal readers resolve. Here the two observers certify exchange of the charge increment together with recovery of its spin comparison. The receiver supplies coherent angular modes, and A's final comparison erases the angular bin. The test cannot distinguish a passing intrinsic spin from information transferred by interaction with that preparation. It supplies neither an exchange statistic of identical particles nor identification of a free electron.

## Replay

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_species`. Seed 79044661258229 gives $2^{48}$ simulated attempts per bank. Keep preparation misses, arrival failures and the two A sign tables indexed by both settings and both answers. Use the [binomial interval](WEAK_FAMILY.md#replay) for arrivals. The CHSH score is the average signed product multiplied by four, with radius $8\sqrt{\log(256/.01)/(2n)}$ on $n$ arrivals. The union bound gives simultaneous counting coverage above 99% at fixed calculated probabilities. There is no model for apparatus error.

The positive generator on 425,040 words has absolute row sums below 28 from the five internal degrees per stock, one bridge and at most $9/16$ in variable electric price. Each of four bin pairs requires 15,400 orbit representatives. Center the Chebyshev expansion at 14. After order 1500 the tail is at most $2\sum_{k>1500}462^k/k!<2\times10^{-118}$. The tests check the separate internal prices, electric displacement, linear contact term and an independent short-time exponential. Floating point errors are separate from the truncation and counting bounds.
