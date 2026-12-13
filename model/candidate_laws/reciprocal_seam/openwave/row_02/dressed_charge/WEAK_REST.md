# Can the moving negative start at rest for every spin direction?

**Yes. Two preparations give different inertias on exactly the same scale.** At unit gain both start with an absolute current below $5.0\times10^{-7}$ contacts per neutral exchange exposure for every direction of R's reference. An electric force gives **2.0415 to 2.0645** and **2.0830 to 2.1069** neutral exchange exposures per squared contact. Both retain the spin comparison at T. Even perfect stopping and spin independence leave the preparation visible in this reading.

[Simulation](weak_rest.py) · [Independent checks](test_weak_rest.py) · [Scalar identities in Lean](WeakRest.lean) · [Force and spin instruments](WEAK_TRANSIT.md)

## Which readings set the preparation?

Use the [four alternatives and common flag](WEAK_TRANSIT.md#which-charge-sees-the-force) at 34 neutral exposures on replicas of booking 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 keeps its reference. The moving L occupies one of two links. In increasing order of the cut reading $Q=(0,1,1,2)$ the four positions are Z 1553752996 port 1, A 1553752664 ports 2 and 0, and H 1553752688 port 3. T 1553752644 keeps the complete angular line on successful arrival. Call the first and second positions **within each link** the first and second arms.

On fresh first successes, read the four frequencies. For each of six pairs read two interference comparisons with rows $(1,\pm1)/\sqrt2$ and $(1,\pm i)/\sqrt2$. Keep the other two positions distinct. The differences divided by two give the real and imaginary parts of the corresponding entry of the four-position table $\rho$. These thirteen settings use neither the reference nor a force or velocity target. The two leading eigenvectors give a projector $P$. For the exact law, $\rho=xx^\dagger$ with four rows and two reference columns in $x$. Thus $P$ projects onto all the columns R can select. No conditioning on one particular reference outcome is needed.

Supply coherent charge phases and timed exchanges during the stop. Park the other terms, including pricing. The slots form the path 26, 27, 28, 29, 30 in the [corridor](weak_corridor.py), with 28 at A port 10 empty. To mix any two, carry one next to the other by full swaps, use the adjacent exchange bracketed by phases and reverse the routing. On an occupied pair the generator is $(I-X)/2$, with $X$ the swap. Slot phases correct its common phase relative to the spectator positions. Diagonal phases and this rotation generate all two-position unitaries by Euler angles. Every exchange includes its electric translation. The path is a tree, so returning the other slots restores their writes and each final alternative has its corresponding field. No copy of an intermediate position survives. This controller can move charge and do work.

## The stopping rule

Represent the selected input by any orthonormal pair of columns $Y$ with $YY^\dagger=P$. First apply one common two-position rotation on both links. Write $L$ for the resulting two first-arm rows and $B$ for the two second-arm rows. Then mix only the second arms by a unitary $U$. In the actual input basis the current divided by gain and the electric acceleration divided by force and gain are the imaginary and real Hermitian parts of
$$
 M=L^\dagger U B .
$$
Indeed $J/g=I\otimes\sigma_y/2$ and the force contrast divided by gain measures $I\otimes\sigma_x/2$ by the [two-cut identity](WEAK_TRANSIT.md#an-acceleration-with-no-background-subtraction-fit). Every normalized combination of the columns is accessible by some reference selection. A common positive response $\kappa$ at zero initial current therefore requires $M=\kappa I$ by polarization.

Let $D=L^\dagger L$, so $B^\dagger B=I-D$. A positive response requires invertible $L,B$. From $UB=\kappa(L^\dagger)^{-1}$ obtain
$$
 D(I-D)=\kappa^2 I .
$$
The two eigenvalues $p,q$ of $D$ must coincide or sum to one, since $p(1-p)-q(1-q)=(p-q)(1-p-q)$. Conversely, if this matrix equation holds with $\kappa>0$, then $(LB^\dagger)(BL^\dagger)=\kappa^2 I$. Take $U=LB^\dagger/\kappa$, the unitary polar factor of the cross block of the rotated $P$. It gives $M=\kappa I$. This uses the measured projector alone. [Lean checks the fraction identities](WeakRest.lean).

To set $p+q=1$, turn about $(\cos\phi,\sin\phi,0)$ by the shortest angle for which the two first-arm diagonals of the rotated $P$ sum to one. The signed difference of the two arm totals varies as $h_z\cos\theta+(h_y\cos\phi-h_x\sin\phi)\sin\theta$, where $h_j=\operatorname{tr}(P S_j)$ and $S_j=I\otimes\sigma_j$. The two azimuths below were chosen after exploration. Freeze the resulting operations on independent launches. Every first success proceeds to the measurement.

## A held force and two independent impulses

Use the [same opposite field circuits](WEAK_TRANSIT.md#apply-a-force-without-shifting-the-single) and restart all 74 exchanges with electric pricing. Both calibrated forces have magnitude $1/2$. Measure the rate of change of current and separately the two charge cuts. Only after the current sign and a successful second flag undo the field bias and the stop, then release for 28 exposures. The inertia includes all first successes regardless of these later flags. The terminal spin check uses the [same axes](WEAK_TRANSIT.md#does-the-spin-comparison-survive) and both meter signs.

On independent stopped copies apply $\exp(\pm i\alpha Q)$ with $\alpha=\pi/3$. Measure the product of the two swaps $C$ and the signed current on separate banks. Only these swaps change their exchange work under the phase. On the four positions their combined work operator is $g(I-C)/2$. The field price commutes with the phase. The odd part of velocity divided by $g\sin\alpha$ and the even increase in work divided by $g(1-\cos\alpha)$ both measure $\operatorname{Re}\langle M\rangle$. These identities follow by multiplying $M$ by $\exp(\pm i\alpha)$. Residual initial current cancels in each comparison.

| Azimuth | Turn in radians | Predicted $\kappa$ | Work reading | Velocity reading | Electric inertia at half gain |
|---|---:|---:|---:|---:|---:|
| $\pi/6$ | −.578117 | .48693419 | .48693394–.48693444 | .48693412–.48693428 | 4.0850–4.1308 |
| $\pi/4$ | .346965 | .47738585 | .47738560–.47738610 | .47738577–.47738592 | 4.1661–4.2138 |

At unit gain the reference and parity signs bound **all** normalized responses by .48693359–.48693482 and .47738521–.47738644 respectively. Both force directions produce opposite displacements at .016 exposures for each stop and gain. All eight displacement intervals overlap the integrated current predictions. All 96 terminal spin groups have CHSH lower bounds above 2.111. On separate zero-wait copies marking the slot after the current sign lowers all four upper bounds below .519. Halving only the two transfer gains approximately doubles the measured inertias. Even with the gains held fixed the two unit-gain readings exclude a common inertia.

## How far does the ambiguity extend?

Consider **all** common rotations within each link followed by arbitrary unitary mixing of the second arms, with the same four-slot input and equal unit gains. Write $n$ for the original axis sent to the positive third axis by the first rotation, $S_n=\sum n_j S_j$, and
$$
 W_{ij}=\operatorname{Re}\operatorname{tr}(P S_i P S_j)/2 .
$$
Then $2D-I=Y^\dagger S_nY$. The mean square $\operatorname{tr}[(2D-I)^2]/2$ equals $n^\top W n$. The squared eigenvalue separation divided by four equals $n^\top(W-hh^\top/4)n$. The latter matrix has least eigenvalue above .00386, so the equal-eigenvalue case never occurs. Balance is exactly $n\cdot h=0$. On that plane the two eigenvalues of $2D-I$ are opposites, hence
$$
 m=1/\kappa=2/\sqrt{1-n^\top Wn}.
$$
The minimum and maximum follow by diagonalizing the restriction to the plane. Every intermediate value occurs by continuity and the polar construction. The **minimum lies in 2.04427–2.04431** and the **maximum in 2.09714–2.09718**. This range describes ideal common initial responses. Only the two reported settings were tested through the second release.

Could the observers just rephase each slot and mix the two positions at A, keeping $Q$ fixed? Write the extreme rows of $Y$ as $r,z$ and the middle rows after the changes as $u,v$. Absorb the extreme phases into the middle rows. Then $M=r^\dagger u+v^\dagger z$. Contract with a vector perpendicular to $r$ on the left and one perpendicular to $z$ on the right. A nonzero scalar matrix would require $rz^\dagger=0$ in two dimensions. The [component identity](WeakRest.lean) gives the same condition. Instead $|P_{03}|$ is .11571–.11573. Within these four positions a unitary that preserves the cut cannot do the job. The stop really changes the preparation.

## Resolution and replay

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_rest`. Seeds 79044661258161–163 generate aggregate counts with $2^{62}$ simulated attempts per bank. Use the [same finite-count, timing and propagation bounds](WEAK_TRANSIT.md#replay-and-errors). Fewer than 4096 signed or frequency means enter across both settings, so joint counting coverage exceeds 99% conditional on the computed laws. The setting choices are frozen after the calibration bank. The stated coverage concerns the measured outputs, with no error model for the supplied coherent operations.

The [Ubuntu count records](weak_rest.json) retain the refusals and all signs. Add `--counts` to print that schema. The two runs use `sixth` and `quarter` for the angles in units of π. In each current or position triple read refusals first, then minus and plus. Within each current sign the terminal table retains second-flag refusals, final failures and the four setting pairs with four sign pairs each. The [count replay](test_weak_rest.py) checks the two force ranges and all spin groups without evolving a state.

The Windows rerun with the same seeds changed 557 of 2,331 integer entries by at most four counts. All 96 terminal spin tables matched exactly. Replaying each set of counts gives the same reported intervals at the precision shown. Retain the Ubuntu counts as the reference for the aggregate draws.

Take the largest signed radius $e$ in the relevant bank. The calibration table has operator error at most $4e$ by the entry bounds. Let $d$ be the smaller retained eigenvalue of the observed table. Applying $I-P$ to the retained eigenvector equation bounds the projection of the fitted plane outside the true plane by $\delta=4e/d$. This also bounds the projector difference by the equal-rank principal-angle identity. The two-column source bounds the true rank above by two and $d>4e$ establishes rank two. Here $\delta<2.22\times10^{-6}$.

Since $\|S_n\|=1$, the errors in $h,W$ are each at most $4\delta$ in Euclidean and operator norm respectively. For the quadratic form, expand in the two projector differences and bound each trace with the other rank-two projector. Since both lengths of $h$ are at most two, $W-hh^\top/4$ has error at most $8\delta$. The sine between the balance planes is at most $4\delta/\|\hat h\|$, with $\hat h$ the estimate. Rotating unit vectors between these planes changes the fitted quadratic form by at most this sine since $0\le\hat W\le I$. Add these bounds before converting both extrema to inertias.

For the residual velocity, measure the reference along each transposed Pauli direction and the signed current $2J/g$. If $a$ is the reference vector of three means, $b$ the three product means and $s$ the current sign mean, every absolute velocity divided by gain is bounded by
$$
 \frac{|s|+\|b\|+(1+\sqrt3)e}{2(1-\|a\|-\sqrt3 e)} .
$$
This follows by bounding numerator and denominator separately for every unit reference direction. The denominator is positive in both banks.

The two stops achieve instantaneous rest along the measured cuts. They do not establish stationary residence or a free mass shell. The [returned field circuit](../enclosure/transport/README.md) independently cancels a price held by the lower throughout that circuit. Neither result fixes a material rest energy or identifies the electron family.
