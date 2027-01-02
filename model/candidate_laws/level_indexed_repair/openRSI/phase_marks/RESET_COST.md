# How much energy can W separate by resetting the predictor?

**2a · OW-03 calibration · whole Level 0, opening 5007.** In a finite autonomous description there is an exact price for the part of the evolution that W's questions can detect. It equals the largest decrease of mean energy obtainable by resetting just the degrees of freedom in the algebra of those questions. It costs at least $5\pi\hbar/T$ on the early test, even when the rest of the apparatus has arbitrarily large excitation. Here $T$ is W's duration from receipt 25 to receipt 31.

This is a conditional statement about a class of resets. We derive the division of the energy from a specified family of measurements and the free dynamics. It does not locate the degrees of freedom at W or identify a particle. A reset may require a refrigerator, a controller and a fresh memory. The decrease in the predictor's energy is a **gross energy change**. Useful work delivered to a battery needs a separate balance including the apparatus.

[Early release](../../openwave/anchor_test/full_opening/release/early/README.md) · [Six-gap theorem](SIX_GAPS.md) · [Replay](reset_cost.py)

[Adding the late questions](SPLIT.md) tests the difference of two maximum energy drops on this same preparation.

## A witness in W's book alone

Use ordinary priority, worker 35 called W, bid 3, and 96 units at each donor. After the occupied opening clears, pay 25 and then the bidder once each, clearing each time. Release at 0 and 1 together. The dates under study are on the free release before any probe.

On a copy after a marked receipt, let W wait $d$ further receipts, give three units at W, then ask whether the **second new receipt** shares its intake with another. Wait for the closing issue. For a grant immediately after receipts 25 through 36 the answers at W are

$$
 0,0,1,0,0,0,\quad 0,0,1,0,0,0 .
$$

The [reader](reset_cost.py) checks this directly from W's signed prefixes and continuations. Number the seven starting positions from $j=0$ at receipt 25 to $j=6$ at 31. For each delay $0\le d<6$, the yes answer occurs exactly when $j+d=2\bmod 6$. Thus every pair one through five positions apart has a common separating question. This witness uses no payer report from another observer.

Require a single finite predictor with a fixed Hamiltonian $H$ on the free trajectory. Use a common physical subtraction so $H\ge0$. Let $\rho$ be the preparation at receipt 25. Include all records or clocks that can convey information to the tester. Assume one fixed yes effect $M_d$ per delay on the predictor at the starting position, with no further position information supplied. A challenge can consume the preparation. The predictor's dimension, its energy, physical dates and these effect implementations are hypotheses to test. The signed answers do not measure them.

## The part of the energy that generates the questions

Let $U_t=\exp(-iHt/\hbar)$. Form the smallest unital complex matrix algebra $\mathcal C$ closed under adjoints containing

$$
 M_d(t)=U_t^\dagger M_d U_t\qquad(0\le d<6,\ t\in\mathbb R).
$$

The commutant $\mathcal C'$ consists of all matrices commuting with every member of $\mathcal C$. All translates describe the **same** free evolution followed by a question. They need not have been observed. In particular the six archived sample positions do not determine this algebra.

There is a decomposition
$$
 H=K+B,\qquad 0\le K\in\mathcal C,\quad 0\le B\in\mathcal C'.
$$

Normalize $K$ to have lowest eigenvalue zero in each central block, as proved below. Then $K$ is the **least positive semidefinite generator** reproducing the same $M_d(t)$ as operators on this space. Equivalently $B$ is the greatest Hermitian member of $\mathcal C'$ below $H$ in operator order.

**Proof.** In finite dimension one can choose coordinates in which
$$
 \mathcal C=\bigoplus_\lambda (M_{r_\lambda}(\mathbb C)\otimes I_{s_\lambda}),
 \qquad
 \mathcal C'=\bigoplus_\lambda (I_{r_\lambda}\otimes M_{s_\lambda}(\mathbb C)).
$$
Here is a derivation. Split the identity into mutually orthogonal minimal projections in the algebra. Every diagonal corner of the algebra is scalar on its projection, since otherwise a Hermitian part has a proper spectral projection there. A nonzero off-diagonal corner element, after scaling, is a unitary between the corresponding ranges by applying this fact to both squared moduli. The corner is one-dimensional by multiplying by that unitary's adjoint. Connected projections therefore group into classes with a common rank. Choosing an identification with one range per class produces all the matrix units and gives the displayed forms.

Time translation preserves $\mathcal C$. It fixes each minimal central projection by continuity, since the set is finite. Hence $H$ is block diagonal. In a block expand $H$ in a Hermitian basis of the second matrix factor beginning with the identity. Since $[H,X\otimes I]\in\mathcal C$ for every first-factor matrix $X$, all coefficients other than the identity coefficient commute with every $X$ and are scalar. Thus
$$
 H_\lambda=K_\lambda\otimes I+I\otimes B_\lambda .
$$
Move the least eigenvalue of the first term into the second. Testing on any ground vector of $K_\lambda$ gives $B_\lambda\ge0$ and, for any Hermitian $Z\in\mathcal C'$ with $Z\le H$, gives $Z_\lambda\le B_\lambda$ on the second factor.

The two terms commute, so $K$ generates all the same question trajectories. If another generator gives these trajectories, differentiation at each $t$ shows its difference from $H$ commutes with every $M_d(t)$. Positivity and the ground-vector test then put that generator above $K$. This comparison concerns the whole family of effects on all inputs. Other models fitting only the recorded answers need not give the same $K$.

Write $E_{\rm q}=\operatorname{Tr}(K\rho)$. Applying [the six-gap theorem](SIX_GAPS.md#six-arbitrary-gaps) to the evolution generated by $K$ gives
$$
 \boxed{E_{\rm q}T\ge5\pi\hbar.}
$$
The strict increase for unequal spacings also transfers. A spectator that contributes only to $B$ cannot pay this price.

## Which extra comparisons would measure it?

A reset here is a trace-preserving channel $\mathcal R(\rho)=\sum_j L_j\rho L_j^\dagger$ with $L_j\in\mathcal C$ and $\sum_j L_j^\dagger L_j=I$. Its adjoint fixes every observable in $\mathcal C'$, including $B$. Therefore
$$
 E_{\rm q}=\max_{\mathcal R}
 \operatorname{Tr}\bigl[H(\rho-\mathcal R(\rho))\bigr].
$$
The right side cannot exceed the left by positivity of $K$. Equality follows by taking the Kraus operators $|g_\lambda\rangle\langle j|\otimes I$ in each block, zero elsewhere, for a ground vector $g_\lambda$ of $K_\lambda$ and a basis indexed by $j$. This preparation discards the old first-factor information while preserving the second-factor marginal and each central probability. A single certified ground reset suffices. The drop from an arbitrary allowed reset gives only a lower bound on $E_{\rm q}$.

A finite set of comparisons also works without knowing a ground vector in advance. On copies, replace the first factor of just block $\lambda$ by a chosen unit vector $u$, acting as identity on the other blocks. Use the same energy meter before and after on matched copies, with the original Hamiltonian restored. Let $p_\lambda$ be the block probability and $e_\lambda$ its contribution to $E_{\rm q}$. The **after minus before** change is
$$
 \langle u|Y_\lambda|u\rangle,\qquad
 Y_\lambda=p_\lambda K_\lambda-e_\lambda I .
$$
The $r_\lambda$ basis vectors and the normalized sums of each pair with relative coefficient 1 or $i$ give all $r_\lambda^2$ real parameters of this Hermitian matrix by polarization. Its least eigenvalue is $-e_\lambda$. Add the negatives of the minima. If each reconstructed matrix has operator error at most $\eta_\lambda$, the total error is at most $\sum_\lambda\eta_\lambda$ by the minimum Rayleigh quotient. These comparisons require verified replacement channels, including control of energy changes outside the intended factor. Existence of matrix units alone does not supply the interventions.

**Checking closure.** With tomographically known effects and a certified dimension bound $D$, two exact positive delays $a,b$ of irrational ratio suffice in principle. Start with the algebra generated by the effects and identity. At each round adjoin both free translates of the current algebra and close under products, adjoints and linear combinations. There can be at most $D^2$ strict increases. At a plateau each translation maps the algebra onto itself by finite dimension. Its inverse does too. Integer combinations of $a,b$ are dense, hence continuity gives all real delays. Equivalently one may tomograph the original effects after the required sums of positive delays. Exact closure is an ideal calibration. Finite precision needs independent control of unresolved frequencies and almost dependent matrices.

## A sharp model and a hidden energy control

Let $h=2\pi\hbar/T$. Use six levels $hk$ for $0\le k<6$, with equal amplitudes in the initial vector. At dates $jT/6$ the six Fourier rays are orthogonal, and the seventh repeats the first. Use the projection on ray $2-d\bmod6$ for $M_d$. This gives the complete second-bit witness. The algebra contains all six rank-one position projections. One translated projection halfway between dates has nonzero overlaps with all six rays by the geometric sum. Sandwiching it between any two position projections produces a nonzero multiple of their matrix unit. Thus $\mathcal C=M_6(\mathbb C)$ and $E_{\rm q}=5h/2$ achieves the bound.

Add a second device with energies $0,bh$, $b\ge0$, prepared on its upper level. Keep the questions on the first device. The algebra becomes $M_6(\mathbb C)\otimes I$. The whole mean excitation rises to $(5/2+b)h$. Every allowed reset comparison above is unchanged. A reset dumping the second device too would overstate the price by $bh$. The [replay](reset_cost.py) reconstructs $Y$ from 36 changes in a rotated basis at three spectator excitations. This example prices the early bit. The [later report](../../openwave/anchor_test/full_opening/release/early/README.md#does-w-actually-return-to-the-first-position) separates the repeated endpoints and excludes the six-ray model for that larger task.

## Why commutation at every sampled date can still fail

Here is a second autonomous model with exactly the same early bits. Take the 18 levels $hk$ for $0\le k<18$. In a pure initial vector give each residue $r\bmod6$ mass $1/6$. Conditional on $0\le r<6$, put the following probabilities on $r,r+6,r+12$ respectively,
$$
 (a_r,b_r,c_r)=
 \left(\frac{10+r^2+6r}{72},\frac{26-r^2}{36},\frac{10+r^2-6r}{72}\right).
$$
All are positive. The first two conditional moments of $k$ are 6 and 46 independently of $r$. Write $\psi_j=U_{jT/6}\psi_0$ and $v_j=H\psi_j$. The Fourier sums of the zeroth, first and second moments give
$$
 \langle\psi_i,\psi_j\rangle=\delta_{ij},\quad
 \langle\psi_i,v_j\rangle=6h\delta_{ij},\quad
 \langle v_i,v_j\rangle=46h^2\delta_{ij}\quad (0\le i,j<6).
$$
Let $M_d$ project on the two-dimensional span of $\psi_j,v_j$ for $j=2-d\bmod6$. Consider the proposed division
$$
 B_*=\sum_{j=0}^5 |v_j\rangle\langle v_j|/(6h),\qquad A_*=H-B_*.
$$
The vectors $H^{1/2}\psi_j/\sqrt{6h}$ are orthonormal, so $0\le B_*\le H$ by sandwiching their projection with $H^{1/2}$. Yet $A_*\psi_j=0$ at **every** sampled position. The proposed hidden term $B_*$ commutes with every $M_d$ and with $U_{T/6}$, hence with every integer-step question. Those checks could assign zero excitation to the part left over at every sample.

In continuous time this fails. For instance $M_2$ projects on $\psi_0,v_0$. The vector $Hv_0$ has a component outside the sum of all six spans. Within each residue, after dividing out the initial amplitudes, vectors in that sum are affine in $k$, while $Hv_0$ gives $h^2 k^2$. Since $B_*v_0=(46h/6)v_0$ and $B_*$ vanishes outside the sum, $[B_*,[H,M_2]]v_0$ has a nonzero component there. The derivative of the translated effect already detects the problem.

**An extra test on copies.** Apply each of the six fixed effects at $T/12$ after the initial position, one per copy. Sum the six yes probabilities. The six-level model predicts **1**. In fact every description attaining the energy bound predicts the same six individual probabilities,
$$
 q_d=\frac{1}{36\sin^2(\pi(d-3/2)/6)},\qquad d=0,\ldots,5.
$$
Apply the equality case of the six-gap theorem to $K$ and purify with an idle reference if needed. The six equally weighted energy components span the same subspace as the six orthogonal positions. On this subspace each effect is the projection onto its unique yes position by certainty. The geometric sum gives the formula, and $K$ gives the same probabilities as $H$ at this delay.

The 18-level model predicts **$11617/19440<3/5$** for the sum. In fact the six spans together give exactly the affine functions on each residue separately, by Fourier inversion. At the half step the three amplitudes divided by their initial values are proportional to $(1,-1,1)$ with a common phase per residue. The squared distance to the affine plane in the conditional weighted norm is the squared second difference divided by the squared dual norm of that functional. Thus the missing probability is
$$
 \frac16\sum_{r=0}^5\frac{16}{1/a_r+4/b_r+1/c_r}.
$$
This requires access to the same physical effects at a new date. It separates these two examples. A single successful comparison cannot certify continuous closure in unrestricted dimension.

The energy of a particular resting excitation still requires a separate identification. If its rest energy is $E_{\rm q}$, a proposed de Broglie frequency $\nu=E_{\rm q}/(2\pi\hbar)$ gives $\nu T\ge5/2$. To test that premise one has to distinguish the excitation's response from the detector and donor rhythms and weigh it independently. Run **python3 -IBS reset_cost.py** for the archived witness and the finite model checks.
