# Can both ends calibrate the reply with an unknown electric background?

**Yes, when the same background is repeated and the interference remains visible.** The local action coefficients agree. The return phase recovers a transfer of **1/9 per unit launch** through face 77352. A single return quadrature can be completely blind at the same setting.

[Addresses and opening](../../../catalogue/SOURCES.md) · [Echo](../README.md) · [Cut action](../../tick/README.md) · [Reader](read.py) · [Receipt](record.json) · [Tests](test_reference.py)

## Use the charged and primed copy

Use the [same two plates](../../cuts/README.md) of 77348–77458 on shot 0. Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The simulation starts after the three charging exchanges and the exterior primer. No additional archive inputs are required.

The following path uses the common owner prefix 136024. The [receipt](record.json) lists both slots and ports at every link.

| Suffix | 1580 | 1574 | 1575 | 1572 | 1240 | 1243 | 1242 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Charged label | 1 | 5 | 5 | 3 | 4 | 3 | 4 |
| After preload | 4 | 5 | 5 | 3 | 4 | 3 | 1 |

On separate calibration copies exchange along all six links and undo the first five in reverse order. Every intermediate label returns. Each link along the path records a net change of −1 in thirds. The changes on **S** (1572 → 1575) and **R** (1240 → 1243) are $u_S=+1,u_R=-1$. Full exchanges there would write $d_S=-4,d_R=+1$. Only calibration copies use this preload. Launch and blank use the first row.

## Two local order readings

Use the [one-step electric factor](../../../../../row_14/transfer_clock/README.md) with coefficient $g_j$ on contact $j$. For the full exchange X, order sign Z and $Y=iXZ$, split with $(I-iX)/\sqrt2$, wait one free comparison and recombine with $(I+iX_\chi)/\sqrt2$, where $X_\chi=X\cos\chi+Y\sin\chi$. These coherent order controls are supplied. Count exchanged order on every trial. The early arm sees the extra phase of the electric shift during that wait. For the incoming local reading E,

$$
G=\left\langle e^{-ig_j(2d_j E+d_j^2)}\right\rangle,
\qquad p_\chi=\tfrac12(1-\mathrm{Re}(e^{-i\chi}G)).
$$

Thus $(1-2p_0)+i(1-2p_{\pi/2})=G$. The preload translates E by $u_j$ exactly, so the phase change is $-2g_j d_j u_j$ regardless of the initial distribution. A fixed extra path phase cancels. The [declared factor](../../../../../../SPEC.md#declared-construction) predicts $g=h/(2\kappa)=1/108$. The changes are $\phi_S=8g_S=2/27$ and $\phi_R=2g_R=1/54$. Hence **$g_R/g_S=4\phi_R/\phi_S=1$**. This is an independent check of the coefficient used in the three-link action $3g=1/36$.

## Read the return on the sender's clock

Send on S or leave it idle. Split on R at count 1 and recombine at 2. At 1360241572 read only the mean on S at count 3. For each launch take half the difference between settings $\chi$ and $\chi+\pi$, calling it $M_\chi$. The [first return calculation](../README.md#coherent-reply-with-one-comparison-of-dwell) gives

$$
M_0+iM_{\pi/2}=-\tfrac12\eta_{RS}d_R G_R.
$$

Here $\eta_{RS}$ is the return gain. The common first-split current and any setting-independent pickup cancel. The contrast first becomes available after the return step. Dividing the complex pulse result by the blank removes the gain, visibility and static phase. The full S pulse translates the reading on R by $d_S\eta_{SR}=-4/9$ after one free record. Its phase change is therefore

$$
\psi=-2g_R d_R d_S\eta_{SR}=2/243,
\qquad \eta_{SR}=\psi/(4\phi_R)=1/9.
$$

The inference uses no reciprocity assumption. The face dynamics independently predict both gains as $h^2$. This tests one free comparison per leg after removing the one-comparison dwell. The common electric action per comparison supplies no identification of either clock with proper time.

**Controls and scope.** Require nonzero complex contrasts, matched translations with no challenge-dependent extra phase, stable quadrature calibration and unwrapped changes (for example $0<g_j<\pi/8$ and $0<\eta_{SR}<1$). Setting the first axis midway between the return phases gives identical real readings and opposite imaginary readings. Copying the order between splitters removes both. A changing phase reference can fake the inferred gain. The tests vary the background and detector coefficients independently.

For the displaced c5 reference the [variance bounds](../README.md) give local visibility at least $e^{-16(32)/5832}$ and return magnitude at least $e^{-32/5832}/18$. With $2^{24}$ independent trials per local setting, Hoeffding on eight proportions gives margin $\epsilon=\sqrt{\log(16/0.005)/2^{25}}$. With $2^{42}$ per return setting, four half differences each have variance below $20/2^{42}$. Chebyshev and a union bound give margin $\sqrt{80/(0.005\cdot2^{42})}$. Each angle difference has error at most twice the arcsine of the complex error radius divided by its signal floor. The local and echo errors are below 0.00303 and 0.00309 radians at simultaneous 99% coverage. These are forecasts. The archive contains no such count trials.

From the research repository root, omit `--full` for offline replay.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo.reference.read --verify --full
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/echo/reference
~~~
