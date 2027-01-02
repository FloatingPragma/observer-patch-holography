# What 25 clock preparations predict

**2a · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · Conditional calibration theorem.** Ada records the spatial fringe with the clock unread. Bo compares the same preparation in a reference with identical clock evolution on both arms. On any two clock levels, 25 pairs of contrast readings bound the error in their squared visibility relation on **every** pure preparation by [3.323 times the largest measured error](POLES.md). The elementary proof below gives five. With the [two poles added](THIRTY.md) the factor is 2.66879839 on a pair of eigenvectors. Five extra settings including the poles give the latter bound on all mixtures in that plane. The factor is independent of the elapsed-time difference. For any non-scalar relative clock unitary, a quadratic number of settings in the clock dimension identifies both interference operators up to phase and adjoint in the exact limit, even for repeated eigenphases.

[Qian's accepted result and Huang's review](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15826/) give the earlier qubit converse and point out poor noise tolerance of its separate operator estimates. See [the original proof](https://github.com/QingyunQian/OpenProblemHunter/blob/ae714becfe3a21eb1970bd3345fb0b6c653f5ff4/problems/gravitation/PC-015017-clock-visibility-rigidity/submission/solution.md). We bound the observable relation directly, then address identification. The experimental question remains open.

## Records and test

For fixed apparatus, fit the phase scan $[1+\operatorname{Re}(e^{i\chi}\operatorname{tr}\rho A)]/2$ and likewise with $B$ for the reference. Each effective contraction can include arbitrary fixed arm isometries via their overlap. Use balanced detection or calibrated unnormalized amplitudes with common scale. Input-dependent postselection or changing the apparatus between inputs can break the linear fringe model. Define
$$
 Q_M(\rho)=|\operatorname{tr}\rho M|^2,\quad
 W=Q_U,\qquad R=Q_A-WQ_B ,
$$
where $U$ is the independently predicted relative clock unitary. With equal external overlaps, the [ideal unread-clock formula](https://arxiv.org/abs/1105.4531) gives $R=0$. Unknown path phase origins cancel.

Choose an ordered orthonormal pair $p,q$ with diagonal compression of $U$. For example, take two clock eigenvectors. Let $z_j$ be the five increasing roots of $P_5(z)=(63z^5-70z^3+15z)/8$, $j=0,\ldots,4$. For $k=0,\ldots,4$ prepare
$$
 \sqrt{(1+z_j)/2}\ p+\zeta^{j+5k}\sqrt{(1-z_j)/2}\ q,\qquad
 \zeta=e^{2\pi i/25}.
$$
**Using the bounds.** For simultaneous maximum errors the [sharper pure result](POLES.md) allows 3.323 in place of five in both estimates below. The weighted estimate retains its own constant. For a diagonal compression with unequal moduli the [27 and 30 setting tests](THIRTY.md) use 2.835.

If $|R|\le\epsilon$ at these settings, **$|R|\le5\epsilon$ everywhere on their pure-state sphere**. A verified reference amplitude floor $v_*>0$ at the target bounds squared ratio error by $5\epsilon/v_*^2$. Include all measurement and preparation errors on a simultaneous confidence event. For example, absolute errors in the three squared readings $Q_A,Q_B,W$, clipped to $[0,1]$, add to the measured residual bound. A trace distance $t$ between planned and realized input changes each contraction's squared reading by at most $4t$.

To prove the bound, consider the sphere of pure inputs in this plane. Each fringe is affine in the Bloch vector before taking its magnitude. $R$ has degree at most four. Give each node weight
$$
 w_{jk}=1/[5(1-z_j^2)P'_5(z_j)^2].
$$
These weights integrate $R^2$ exactly against normalized spherical area. In fact $W$ depends only on $z$, so $R$ has azimuthal order at most two. In its square the five equally spaced azimuths kill every nonconstant order. The average is a polynomial of degree at most eight in $z$, since surviving powers of $x+iy$ and $x-iy$ pair to $1-z^2$. Five-point Gauss–Legendre quadrature now applies. Thus $\|R\|_2^2=\sum w_{jk}R_{jk}^2\le\epsilon^2$. The restrictions of degree at most four polynomials to the sphere have dimension $1+3+5+7+9=25$ by spherical harmonics. The sum of squared values of an orthonormal basis is rotation invariant, hence equals its integral 25. Cauchy–Schwarz gives the claim.

The reference floor can be certified on the same grid. If $|Q_B-r^2|\le\chi_0$ on the nodes, then $Q_B\ge r^2-3\chi_0$ everywhere by the same argument for degree two (dimension nine). For example, $r^2=0.81$, $\chi_0=0.01$ and $\epsilon=0.001$ certify squared ratio error below 0.0065 on that sphere. Using the [reference factor 1.99055120425](REFERENCE_FLOOR.md) and [3.323 for R](POLES.md) gives less than 0.00421 in this example.

For a sharper budget use $5\sqrt{\sum w_{jk}\epsilon_{jk}^2}$. The optimal pointwise bound given only interval constraints and the linear polynomial space is also finite. Let $F$ be a column listing a real basis for the space of quadratics plus $W$ times quadratics on the sphere. Minimize $\sum|c_{jk}|\epsilon_{jk}$ subject to $\sum c_{jk}F(n_{jk})=F(n)$ for the requested direction $n$. Quadrature proves feasibility by injectivity. Linear programming duality gives exactly the largest possible absolute evaluation among those polynomials passing the intervals. Contractions can impose additional restrictions.

## Identification in any finite dimension

Let $U$ have at least two distinct eigenvalues. Test every eigenbasis pair. For each pair $i,j$ of equal eigenvalue, additionally test the planes
$$
 p=(e_i+\lambda e_j)/\sqrt2,\qquad q=e_k,\qquad \lambda=1,i
$$
with one $k$ of different eigenvalue. This takes at most $75\binom d2$ preparations. If all residuals vanish and one reference fringe is nonzero then
$$
 B=bI,\qquad A=e^{i\alpha}|b|U\quad\text{or}\quad
 A=e^{i\alpha}|b|U^\dagger .
$$
This predicts the ratio on every mixed input too.

First consider any non-scalar unitary in dimension at least two and equality on all pure inputs. Homogenize and complexify. With $n=y^Tx$ and $m_M=y^TMx$ the identity is
$$
 n^2m_A m_{A^\dagger}=m_B m_{B^\dagger}m_U m_{U^\dagger}.
$$
Indeed $x=u+iv,y=u-iv$ is an invertible complex substitution and a polynomial vanishing on all real $u,v$ vanishes identically. A bilinear form of rank at least two is irreducible since any nontrivial factorization must split its two homogeneous degrees, giving rank one. Unique factorization forces $B$ scalar because $n$ divides neither unitary factor. Cancellation and irreducibility of $m_U,m_{U^\dagger}$ give the stated alternatives, including when they coincide up to phase. If either matrix vanishes, the polynomial identity forces both to vanish.

Apply this argument on the tested planes of unlike eigenvalue. Across different eigenspaces both matrices have zero cross entries. The reference diagonals agree by connectivity. The two additional superpositions force both remaining reference entries for each equal pair to vanish by polarization. Then on that equal pair $|\langle A\rangle|$ is constant, so $m_A m_{A^\dagger}=|b|^2 n^2$ there and the compression is scalar. Finally all pair readings give
$\operatorname{Re}(\bar A_{ii} A_{jj})=|b|^2\operatorname{Re}(\bar U_{ii}U_{jj})$
by evaluating the two diagonal amplitudes on a balanced superposition. Matching real Gram matrices gives one orthogonal transformation of the complex plane, hence one common phase and optional conjugation. For scalar $U$, arbitrary $A=B$ passes.

## How noise affects identification

The factor five bounds the observed relation. One may replace it throughout K by the [stronger uniform factor](POLES.md) on the same inputs. Estimating a scalar reference from the ratio alone is harder. On an eigenpair write $W=1-s^2+s^2 z^2$, $s=|U_{ii}-U_{jj}|/2>0$, $K=5\epsilon$ and $r=|\operatorname{tr}B_{\rm pair}|/2$. Throughout that Bloch ball,
$$
 |Q_B-r^2|\le 20K/s^2,\qquad |Q_A-r^2 W|\le K+20K/s^2.
$$
For Qian's $s^2\simeq0.45$ example the latter coefficient is about 227 times $\epsilon$. No inverse separation enters the pure-input residual itself. Taking $A=B=(I+iZ)/\sqrt2$ gives $\sup|R|=s^2/2$ yet every scalar reference misses some squared visibility by at least $1/4$. Even at $U=Z$, $B=rI$, $A=rZ+i\delta X$ with $r+\delta\le1$ and $r,\delta>0$ give residual at most $\delta^2$ while an off-diagonal amplitude is $\delta$.

To prove the estimates write $Q_B=r^2+2p\cdot n+n^TGn$, where $G$ is the real Gram matrix of three complex coefficients, positive with rank at most two. On $n=e_z\cos t+u\sin t$ with any unit transverse $u$, Fourier orders three and four of $R$ are $-s^2/4$ times orders one and two of $Q_B$. Each high coefficient has modulus at most $K/2$ by averaging $R$ with alternating signs on six or eight equally spaced points, choosing origin for its phase. This yields
$$
 |p_z-i p_u|\le2K/s^2,\qquad
 |G_{zz}-G_{uu}-2iG_{zu}|\le8K/s^2.
$$
The latter is the spread of eigenvalues on each meridian plane. One plane contains a kernel direction so $G_{zz}\le8K/s^2$. Every direction therefore has quadratic value at most $16K/s^2$, proving the first claim. The second holds on the pure sphere by substitution. It extends to the ball because the quadratic part of $Q_A-r^2W$ has a nonpositive direction from the signal Gram kernel and a nonnegative direction perpendicular to $z$. Along appropriate lines the minimum and maximum occur on the boundary.

## A finite error bound across many levels

If predicting coherent inputs spanning many levels, keep both absolute scans. Choose two eigenvectors maximizing $|\operatorname{Im}(\bar U_{ii}U_{jj})|$ as anchors. If this is zero choose two distinct eigenvalues. In addition to every direct pair, test $p=(e_i+\lambda e_j)/\sqrt2$ for **every** pair, $\lambda\in\{1,-1,i,-i\}$, against each anchor outside that pair. These compressions of $U$ remain diagonal. The enlarged design includes the exact test and takes at most $225\binom d2$ inputs.

Choose one common scale $r$ for all planes. For $(M,V)=(A,U),(B,I)$ separately let $h_M$ be [1.99055120425 times](REFERENCE_FLOOR.md) the largest error-inclusive $|Q_M-r^2Q_V|$ on the grid. With $L=2\sum_{i<j}|\rho_{ij}|\le d-1$,
$$
 |R(\rho)|\le (3+32L+2L^2)(h_A+h_B).
$$
This conservative bound uses the **measured** reference variation. It requires no small-gap inversion. Use the first bound for a single pure pair.

Indeed $|Q_M-r^2Q_V|\le h_M=h$ on each tested sphere by the [uniform bound for quadratics](SHARP_REFERENCE.md). The elementary quadrature argument gives three in place of 1.99055120425. It extends to the ball by the kernel argument. Polarizing with the midpoint of any two densities in one plane bounds the discrepancy of real inner products of the two fringe amplitudes by $3h$. Write $m_l=M_{ll},v_l=V_{ll}$ and $X_\phi=(e^{i\phi}M_{ij}+e^{-i\phi}M_{ji})/2$. Comparing opposite balanced superpositions to their mixture gives $|X_\phi|^2\le2h$, since $V$ is diagonal. For either anchor $k$, subtract their polarized products with $e_k$, then divide by two. At $\phi=0,\pi/2$ this gives $|\operatorname{Re}(\bar m_k X_\phi)|\le3h$, hence at every angle at most $3\sqrt2h$. If $k=i,j$ the direct pair suffices.

Each $v_l$ is a real combination of the two anchor values with coefficients of modulus at most one by maximal determinant, or of one anchor in the collinear case. The same combination of the $m$ values misses $m_l$ by at most $\sqrt{27h}$ by expanding its squared norm and using the $3h$ diagonal Gram errors. Consequently $|\operatorname{Re}(\bar m_l X_\phi)|\le(6\sqrt2+\sqrt{54})h<16h$. In $\operatorname{tr}\rho M$ the diagonal part is a convex combination of $m_l$ and the rest is a sum of $X_\phi$ with total nonnegative coefficients $L$. Squaring gives the displayed coefficients for each comparison. Sum them since $W\le1$.

## Two controls and a prospective comparison

* In the [moving-shell experiment](SHELLS.md) keep the clock at A unread and scan the reunited instruction bit. The supplied map predicts $U=\operatorname{diag}(1,e^{-i\omega(L_1-L_0)})$. At the proposed hold this is $Z$. Eigenstates retain contrast, the equator loses it and the squared ratio is $z^2$. Use a separate equal-evolution reference with the same tag overlap, verify its floor and calibrate the histories on separate localized runs. These are coherent source histories. A direct spatial test still needs two paths of the clock itself.
* For two stationary clock paths compare two hold lengths and reverse the height order with matched transport. Subtract the two eigenstate fringe arguments using stable phase origins to recover orientation when $U^\dagger$ is inequivalent. In the weak uniform-field limit the signed phase change is $\omega g\Delta z\Delta T/c^2$ up to orientation. A height-dependent detuning tracking the holds can reproduce every visibility. Bound it independently along with differential motion, trap shifts and lost overlap. The converse alone cannot identify gravity.
* [P’s comparison at intake 51](../../openwave/clock_response/paired/DIMENSION.md) motivates a separate prospective test. Restrict to counts 0 through 24. Conditional on an exact minimal closed unitary predictor with the 25 eigenphases $\zeta^l$ up to common rotation, label them $l=0,\ldots,24$. For a single step on any pair $a,b$ freeze the 25 preparations above and predict $W=1-(1-z_j^2)\sin^2(\pi(a-b)/25)$ independent of $k$. Reserve the balanced, equal-phase superposition of levels 0 and 12, with squared ratio $\sin^2(\pi/50)$, against the no-step prediction one. Also reserve the equal superposition of all levels, which predicts zero. Preparing those superpositions, preserving coherence and reading an unread-clock fringe are extra apparatus assumptions. P’s reported bit supplies none of them. The minimal predictor already fails at count 25 in the extended recurrence. A grant has no assigned duration here.

[Replay](visibility.py) with `python3 -IBS visibility.py` checks the quadrature moments, reconstructs a held-out residual, tests a repeated eigenphase loophole and checks the 25-phase forecasts. All these scans are synthetic.
