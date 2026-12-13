# Can A receive the two charged lines without a programmed return?

**Yes, with a low success rate and a change of frequency label.** With all five contacts open, A accepts 0.4425% of B's prepared launches at the selected wait. A and B can certify eight entangled dimensions on the arrivals. On 4.94% of arrivals they disagree about which stationary line crossed. A single bridge gives zero transfer at every wait. Equalizing two field prices leaves arrivals but cuts the dimension to at most four.

[Observer records](orbital_passage.py) · [Independent propagation, signed writes and exact rank tests](test_orbital_passage.py) · [Stationary selections](ORBITAL_BALANCE.md)

## A measured booking and a new apparatus

Use `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, opening 79044661257994. The public check binds both ends of all five contacts to seven hashed material blocks. The [three hexagons](../light_balance/light.json) supply the initial balanced gradient with the negative lower L at A. Keep the six compensating colours and the other negative fixed.

| Owner and port | Peer and port |
|---|---|
| A 1553752664 · 8 | B 1553752667 · 10 |
| A · 0 | H 1553752688 · 3 |
| B · 3 | C 1553752665 · 0 |
| A · 2 | 1553752996 · 1 |
| B · 1 | 1553752666 · 2 |

On replicas H keeps the original neutral upper off its exchangeable port. Supply one more upper U at B. A and B each expose twelve slots. Each of the four neighbours exposes just the listed slot, initially vacant, even at a site with a parked colour. There are 756 ordered placements of L and U. Hold faces, further repairs and all spectator slots fixed. Supply a simultaneous exposure on B's [neutral exchange calibration](RELEASE.md#source-and-clock), matched at A. The measurements concern an open exchange apparatus. Removing every material booking gives a different [release comparison](../../row_14/released_ranks/README.md).

Start with the strict herald at A and H. Use an isolated reference at B for eight equally weighted labels $(s,j)$ with $s=\pm$ and $j=1,\ldots,4$. Prepare the $j$th orthonormal difference on $W_{10}$ for U. Deliver L over AB. Conditionally apply the corresponding [line selector](ORBITAL_BALANCE.md#what-the-charged-delivery-preserves) $P_s$ and equalize the two acceptance rates $p_s=(1+s/\sqrt2)/24$ by attenuating the plus amplitude by $\sqrt{p_-/p_+}$. Keep one common success flag. Neither the line nor the positions are copied. The eight images are orthonormal after normalization. The source succeeds with probability $p_-/2$ per strict attempt on this prepared apparatus. Disconnect the reference until detection.

Open all 60 internal edges and the five contacts together. Use
$$
 H=\tfrac{g}{2}\sum_e(I-S_e)+V,\qquad
 V(x)=\sum_{e\in A\to x} ((E_e+3)^2-E_e^2)/36.
$$
$S_e$ swaps the complete pair of slot labels, even when both slots are occupied, with the [signed link update](../../../electric.py). Here $x$ is L's holder and $E_e$ is oriented along the unique path from A, in thirds. On a tree the net signed change on each edge is fixed by which side holds L. U has no charge. Hence retaining the links coherently gives exactly this representation. Reading the path after every exchange would change it. Relative to L at A the prices at B, H, C, 1553752996 and 1553752666 are $3/28,-1/84,23/56,13/84,9/56$. The main gain is one. Halving it leaves the clock and field factor intact.

At the agreed wait close the contacts. A checks for both stocks on its two selected lines together. Success leaves every other mobile slot vacant and restores the original AB reading. Write $V_A,V_B$ for orthonormal columns of the two eight-dimensional selections. On success the joint amplitudes at A and the reference at B are the entries of $T=V_A^\dagger e^{-itH}V_B$ divided by $\sqrt{8p}$ where $p=\|T\|_F^2/8$. The program propagates A's columns and transposes because the generator is real symmetric. A separate forward matrix exponential uses a generator rebuilt from occupied neighbours.

## Certify the dimension from the records

Compare local swap signs at A and on B's reference on two independent accepted copies. The mean product reads the joint purity $u$. On fresh successes B reads its reference in the label basis and in both real and imaginary pair bases over seven disjoint matchings. The differences divided by two give the corresponding off-diagonal components. Let $m$ be the smallest eigenvalue of the reconstructed reference marginal. On other successes read the line at A and the original label at B. Count every disagreement, without filtering on the reference or direction.

For the exact density matrix, a largest eigenvalue $\lambda$ obeys $\lambda\ge u$. Its normalized eigenvector has reference marginal with least eigenvalue at least $(m+\lambda-1)/\lambda$, since the residual has trace $1-\lambda$. A pure state of Schmidt rank at most seven omits a reference direction. Its squared overlap with that eigenvector is therefore at most $1-(m+\lambda-1)/\lambda$ by projection. A mixture of such states satisfies the same bound on $\lambda$, hence $u^2+m\le1$. Exceeding one certifies Schmidt number eight for the accepted joint records under the calibrated readers. The transfer can attenuate and rotate components. This test does not certify a faithful copy.

| Wait on B | Arrivals per launch | Line disagreements per arrival | Lower bound on $u^2+m$ |
|---|---:|---:|---:|
| 1024 | .0071901 | .034169 | 1.000015 |
| 1938 | .0045879 | .039518 | 1.000015 |
| 1939 | .0044252 | .049405 | 1.000171 |
| 1940 | .0045363 | .048496 | 1.000019 |
| 1939, half gain | .0035758 | .093343 | 1.000165 |
| 1939, copy both starting positions | .0029937 | .456239 | .0924 |
| 1939, first three contacts only | .0074683 | .009042 | .99999 |
| 1939, matched B prices | .0067109 | .033369 | .99999 |

The scan over integer waits through 2048 selected 1939 for a large least marginal eigenvalue. This is exploratory. The rate at that wait is about **27 accepted arrivals per million strict attempts** including source rejection. A location copy before opening makes a mixture of products between the reference and the travelling word. Its arrivals alone would give a false impression of coherent passage.

These are generated counts with seed 79044661258009. Use $N=2^{42}$ launches for the rate, $N$ accepted copies per reference basis and disagreement test, and $N$ independent pairs of successes for the swap. Sample the misses in each bank and source rejections by negative binomial counts. No archive contains these trials. For at most 4,096 means take a simultaneous 99% radius $d=\sqrt{\log(8192/.01)/(2N)}+10^{-8}<0.000001255$, including a numerical allowance. The Frobenius error of the reference is at most $\sqrt{120}d$ from eight real diagonal and 56 complex off-diagonal entries. Use nonnegative lower bounds by subtracting this radius from the least eigenvalue and $2d$ from the swap product before squaring the latter. The coverage concerns sampling under ideal source, timing and detector settings.

## Why the contacts matter

With only AB open, rotating B by a fifth turn around port 10 commutes with the complete generator. No vector on the two B lines is fixed. Every arrival at A is fixed. Averaging over the five rotations gives zero passage for every wait. With the first three contacts a reflection fixes B's two mouths. With five, add $-3/2$ thirds around the second oriented hexagon in the table of faces, preserving all charge sums. This makes the prices at C and 1553752666 equal to $-5/56$. A reflection then exchanges those two leaves while fixing the bridge. In either reflection test the invariant subspace of B's input has dimension four. The integer tests multiply the averaged projector and check its trace. They also check the full generator symmetry.

For the ordinary five contacts replace each orthonormal basis by integer columns $[60PJ_x W_x,60DPJ_x W_x]$ using the [four difference columns and chamber operators](ORBITAL_BALANCE.md#what-the-charged-delivery-preserves). These span the two lines because the two individual projections each have rank four and $D$ separates them. Call the matrices $L,R$. In $\det(L^T \exp(z\,504H)R)$ the coefficient of degree 92 is **431 modulo 1009**. The test forms each Taylor column by integer exchange and diagonal prices, dividing by the next degree modulo the prime. Every denominator through 92 is invertible. It expands the determinant by rows using truncated convolutions. Thus the rational coefficient is nonzero. The analytic determinant has only isolated zeros, also along $z=-it/504$. This gives full rank away from exceptional waits, with no uniform lower bound on success.

## Does the charge carry a free recoil energy?

Launch a uniform mixture on either line. At half the wait apply zero or either sign of a $\pi/3$ phase to L on the A side, including A's two leaves. This changes neither the charge counts nor the electric work. Only AB joins opposite sides. Its exchange-odd probability gives the entire instantaneous work difference in neutral exchange units at unit gain. Use fresh copies and include every output. The [full-generator check](test_orbital_passage.py) recovers the work independently.

Opening the five contacts costs 1/4 on either line. At 1939/2 closing with no pulse would recover 0.42639 and 0.23913 respectively. Electric energy has changed by −0.00045 and −0.01910. Keep those changes separate. The average of the two pulse costs relative to zero is **−0.0094335** on the lower line and **+0.0084776** on the upper, each within $2d$ before rounding. All four waits give the same sign contrast.

A fixed mixture on any free positive mass shell obeys $E(p+q)+E(p-q)\ge2E(p)$ by convexity. As in the [two-push comparison](../../row_14/invariant_recoil/README.md), no calibration of opposite momentum increments makes the lower reading the entire kinetic work of one such mixture. A switch of internal energy or work exchanged with the apparatus remains possible. Replacing L by the unsplit double at equal charge leaves every exchange and flux term unchanged on this menu with repairs parked. These records establish neither an electron identity nor its rest energy.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.orbital_passage" --verify-public
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_orbital_passage.py
~~~
