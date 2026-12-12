# Two phases distinguish a balanced release from silence

**One wait prices the whole field change. Two waits also give the magnitude of the transfer even when the first phase vanishes.** On the [balanced opening](NOTE.md) the phases on the first three waits are $0,1/54,29/486$ radians. The first two, the sign of the collar and the local contact geometry predict a change of $-1/6$ at the exterior receiver before it reports its result.

[Computation](phase.py) · [Phases](phases.json) · [Spectral check](test_price.py) · [Lean algebra](Fringe.lean) · [Earlier single-line inversion](../../../row_02/light_balance/support/fringe/README.md)

Use the two named partner pairs, stationary field and c5 blank in the [opening comparison](NOTE.md). The archive supplies the geometry and initial contact identification for release 20261203-electric-seams-v1, level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. On **calibration copies only** undo the strict opening after $n$ paired c3 records, keeping both coin values coherent. With the moved branch given factors $1,-i$ on separate copies, let $X,Y$ be the two return probabilities. Use every outcome. Define $\phi_n=\arg[(2X-1)+i(2Y-1)]$, with $\phi_0=0$. A copied path erases the fringe. Use c1 and c4 with their calibrated phase convention and no extra branch cost.

With $h=1/3$, stationary price change $S$, mode work $E_j$, stiffness $\lambda_j$ and turn $\theta_j$, the [displacement calculation](../../../row_02/dressed_charge/PATH_CLOCK.md#full-field-calculation) gives
$$
 \phi_n=-nh S-\sum_j E_j \frac{\sin(n\theta_j)}{\Omega_j},
 \quad \Omega_j=\sin\theta_j/h,\quad 2\cos\theta_j=2-h^2\lambda_j .
$$
Include any zero-frequency work with the stationary terms. Here all printed phases lie within one radian. Each contrast is nonzero. In fact $-\log|C_1|=\sum_j h E_j\tan(\theta_j/2)\le1/(12\sqrt3)$ from $\lambda_j\le9$ and $\sum E_j\le1/4$. The loss in log contrast at two waits is at most four times this. Thus both visibilities exceed 0.82.

For a shift $w$ on seam $e$, let $K=CA^{-1}C^\top$ with $A$ the diagonal face weights. The weights $E_j$ are $w^2/(2\kappa)$ times the squared projections of that unit seam on the positive modes. Expanding the three sines gives
$$
 \begin{aligned}
 -\phi_1/h&=S+\sum_j E_j,\\
 \phi_2-2\phi_1&=h^3 w^2 K_{ee}/(2\kappa),\\
 \phi_3-2\phi_2+\phi_1&=h^3 w^2[2K_{ee}-h^2(K^2)_{ee}]/(2\kappa).
 \end{aligned}
$$
[Lean](Fringe.lean) checks the finite sum identities after the trigonometric reduction. The spectral theorem supplies the two moments. No single-frequency hypothesis is used. The column $K_{\cdot e}$ uses only the two incident faces and their signed boundaries. Its squared norm gives $(K^2)_{ee}$. The [independent test](test_price.py) diagonalizes two finite extensions of each aperture, evaluates their full coherent overlaps, and checks the three phases at both endpoints of every price interval. These are computational controls for the moment identities. No replacement of the unmeasured exterior is needed for the predictions.

| Pair beginning | $K_{ee}$ | $(K^2)_{ee}$ | $\phi_2-2\phi_1$ | $K_{je}$ at receiver $j$ | Mean electric change |
|---|---:|---:|---:|---:|---:|
| 38077 | 5/4 | 8 | 5/432 | 1/4 | −1/24 |
| 77348 | 2 | 14 | 1/54 | 1 | −1/6 |

The second difference gives $|w|=3$ at both sources. The branch fixes the sign. On copies without reversal the law gives transfer probability $1/2$ and the disjoint prediction is $-h^2w K_{je}/2$. Silence and a balanced pulse both give zero first phase. Only silence gives zero second difference. This distinction persists if an extra unknown constant price on transfer adds a linear term in $n$. Such a term would spoil the work inference.

For scale, errors below $10^{-5}$ on each return probability imply complex error below $3\cdot10^{-5}$ and angular error below $4\cdot10^{-5}$ on the first two waits. The uncertainty on the phase second difference is then below $0.00012$, well below either pulse signal. Exact balance is a rational property of the prepared chart. Finite counts alone could only bound it. The [pilot trial](../../../row_27/catalogue_link/opening/NOTE.md) uses fresh copies without the inverse and tests the transfer against two other phase and bearing records.
