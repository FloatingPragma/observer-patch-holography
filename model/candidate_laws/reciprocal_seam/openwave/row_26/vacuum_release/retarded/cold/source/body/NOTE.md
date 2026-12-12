# Do all sixteen stocks move together?

**Their equal-weight centre has zero initial acceleration and zero response to a common kick.** In the [90-word opening](../../../clock_pair/shield/band/NOTE.md) a moving red mark can therefore signal rearrangement inside the group. If we weight each constituent by its recoil on a separate ring, the centre moves inward when the other group starts driving in the lowest mode. Increasing the source work at unchanged addresses gives an outward change. In both experiments the other constituents move in the opposite direction.

[Paths and contacts](operators.py) · [Retarded comparison](measure.py) · [Predicted readings](readings.json) · [Independent checks](test_body.py)

## Every landing counts

A and B use the same fully enrolled regular chart, charges, minimum electric fields, c5 reference, c3 comparison schedule and two waits as the [four-word release](../../../clock_pair/shield/NOTE.md). At B, release every incident contact on the material hand with free field advance parked. Record every lower and every colour wherever it lands. Let $Y_l,Y_c$ be their respective **sums** of axial coordinates in face pitches, measured away from A. There are four lowers and twelve colours among upper singles. The released exchanges conserve those counts. The measured mean acceleration of $X$ is the expectation of $-[H,[H,X]]$ at opening, in pitches per squared exposure.

Every opening has the same sixteen non-background sites. Thus $X=(Y_l+Y_c)/16$ is constant on the opening support. The kick $e^{ikX}$ is a common phase. In the acceleration, an internal exchange cannot change $X$. Each one-hop departure has a unique preimage since its new outside stock and hole determine the reverse exchange. There is no interference in these landings. Each departure contributes its displacement times $1/2$ before the division by sixteen. Summed over the occupied set this is zero. The three neighbours of each site average to the site and internal edges cancel in pairs. This holds on every coherent or mixed opening in the 90 words and for every incoming field history that leaves the stock support fixed. A pure field step preserving stock addresses also cannot create a current of this centre on that support. This argument concerns the opening derivatives.

## A different weight for each kind of stock

Take $X=w_l Y_l+w_c Y_c$ with $4w_l+12w_c=1$ and $d=w_l-w_c$. The weights are specified before comparing A. On the colour-uniform modes the only variable axial phases arise when a lower trades places with a colour, moving half a pitch. For separate kicks $k_l,k_c$ on the two sums the measured work is
$$
 W(k_l,k_c)=W(0,0)+D_B[\cos((k_l-k_c)/2)-1].
$$
Here $D_B$ is the [signed work](../NOTE.md). The two velocity increments are equal and opposite. The isolated low mode has $D_B=-F^2/\sqrt{1+2F^2}$, hence positive axial mobility $-D_B d^2/4$ for any $d\ne0$. No allocation of the kick gives all sixteen stocks the same nonzero initial velocity. The kick is also blind perpendicular to these two parallel bonds.

Use the independently measured [ring inertias](../../../groups/SCANS.md), 12.27504 per lower and 12.03025 per colour. Dividing by their sum gives $d=0.00126528$. This transfers an isolated calibration to a new preparation. It does not establish additivity there. Both $d$ and $-d$ give positive stock weights, the same entire work curve, and opposite weighted accelerations.

## Stop the sums, then compare A

Use the [matched source contrast](../stress/NOTE.md) at A, high minus the stationary mixture with identical sharp addresses. It changes both work and $D_A$ by $s-1$, $s=\sqrt{1+2F^2}$. Also test a low-mode source driven versus idle, with signed term $D_A=D_B$. These are initial derivatives at zero source exposure rate, with a separate reference for each comparison.

In charge order $ac,ad,bd$, the full landing calculation for $Y_l$ gives the matrix
$$
 \begin{pmatrix}0&1/4&0\\1/4&0&-1/4\\0&-1/4&0\end{pmatrix}
$$
before multiplying entries by their electric overlaps. $Y_c$ gives its negative. Call the near and far complex overlaps $Z_0,Z_1$, oriented with the lower-first alternative contributing positive phase for the minimum price difference. At zero drive these are $F$ times the weighted means of $\exp(2iT Q_A^\top X d_j)$, with $X$ the cross price block, $d_j$ the half charge difference and $Q_A$ sampled at the correct sharp frequencies. At finite range adjust the common phase $\phi=-\arg(Z_0+Z_1)$ by the one-hop work minimum. Set $L_j$ to the [two-contact response](../../../clock_pair/shield/NOTE.md) before taking the real part, with $\cos\beta,\sin\beta$ replaced by $e^{i\beta},-i e^{i\beta}$. Then $Z'_j=\Delta D_A L_j/F$. Differentiating the work minimum gives
$$
 g=-\operatorname{Im}[(L_0+L_1)/(Z_0+Z_1)],\qquad
 a_{\rm in}'=\frac{d\,\Delta D_A D_B}{4F^2}
 \operatorname{Re}\{e^{i\phi}[L_1-L_0+i g(Z_1-Z_0)]\}.
$$
Each run uses the source's own sharp probabilities. The [tests](test_body.py) cross the signed amplitudes independently, differentiate the stop numerically and include the compensators in every landing.

| Spacing | Wait | Both low, drive minus idle | High minus matched at A |
|---:|---:|---:|---:|
| 32 | 334 | $+3.5074\,10^{-11}$ | $-3.9347\,10^{-11}$ |
| 63 | 392 | $+6.4417\,10^{-12}$ | $-8.0744\,10^{-12}$ |

The signs hold on all ten settings of the fine regulator. Positive is inward. The low-mode drive changes the interrogation rate of A. It is distinct from increasing A's energy at fixed address. Neither reading measures a sustained two-body orbit.

## An energy centre as a control

A second candidate is the first moment $Y=\sum_e y_e (1-S_e)/2$ of the entire exchange work, where $y_e$ is the bond midpoint relative to the centre of the four path sites. Its mean divided by the initial work $E$ is the exchange-energy centroid. This tests the exposed material generator. It omits any independent energy of the field or apparatus. For a generalized phase kick generated by $Y/E$, holding the normalization fixed, the work curvature is $-\langle[Y,[Y,H]]\rangle/E^2$.

The calculation uses integer matrices $2H$ and $8Y$ and retains all contacts incident on the opening or any one-hop landing, including their diagonals. All terms have at most three swaps. Their net electrical write between two opening charge sectors is unique. A direct connection requires at most two edges, and the difference would otherwise give a cycle of length at most five on the honeycomb. Thus the bare three-sector matrices can be dressed entrywise. A separate sparse matrix calculation checks both commutators. Before dressing, the acceleration of $Y$ is $3/8$ of the lower-sum matrix above. The curvature numerator is
$$
 \begin{pmatrix}-173/96&9/64&1/8\\9/64&-35/24&9/64\\1/8&9/64&-173/96\end{pmatrix}.
$$
Even before any reduction of the off-diagonals by electric overlaps, every row has strictly negative diagonal exceeding the other entries in absolute sum. The isolated normalized curvatures on the low, middle and high modes are −0.005514, −0.006624 and −0.005972. This particular kick supplies no positive recoil inertia. A translating packet with changing support or a different identification of total energy remains a separate experiment.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.body
python3 -B -W error -m "$p.measure" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
