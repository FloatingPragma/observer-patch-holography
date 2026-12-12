# Two matter clocks time the same two marks

**Between the first and second received marks the left hand accumulates an extra $1/84$ radian on A relative to B. The right hand accumulates zero extra phase.** The effect survives removing radiation and the interaction between the hands. A local electrical work comparison predicts it exactly. A control keeps the excess field energy and removes the rate difference.

[Computed banks](readings.json) · [Replay](read.py) · [Independent ordered products](test_hands.py) · [Finite identities](Hands.lean) · [Single-interval comparison](../NOTE.md)

## Which clocks and which marks?

Use the same [stationary A/B preparations](../../../../../row_26/catalogue_source/transfer/NOTE.md) on charged-lepton footprint **79044661257994**, release **20261203-electric-seams-v1**, run **level202-r7904**, block **1486**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1553752000 to short addresses. The records below are simulated follow-ups on the clamped three faces. Free propagation continues between bookings. Each station uses its continuing c6 records with c3 correspondence.

* **Left** exchanges 644 with 689 along 644–688–691–689.
* **Right** exchanges 664 with 968 along 664–996–1016–968.

On each path use the two approach swaps, a coherent half exchange at the end and the two inverse approach swaps. This superposes unchanged and transposed endpoint orders and restores both relays. The two paths are disjoint. Both hands split once at zero. Leave them running together without reading a branch. At the chosen stop use the [order analyser](../../../../../row_28/record_ball/capacitor/tick/README.md) on fresh copies. For a hand with dressed transposition $X$, order sign $Z$ and $Y=iXZ$, use the split $(I-iY)/\sqrt2$. Read $X$ or $Y$ to estimate $G=\langle X+iY\rangle$ from $2p_X-1,2p_Y-1$. Keep both exits and ignore the other hand's final order.

At zero and again at three send independent signs of **four turns on face 1**, the rim 664–667–665–998–999–996. For each launch pick two of the five owners other than 664 whose charges differ by one or four. Exchange them along one arc, then back along the other as in the [pilot experiment](../NOTE.md), repeating as required. The [replay](read.py) verifies a pure write $4C_1$ on every placement and all four branches of the two running clocks. It restores all tags. Reading 664's order would destroy interference. The launcher never needs it.

Before the split keep the owners' outward charge sums. They identify 31 different stationary gradients across the two arms. Within each arm group by that measured placement, hiding the original pulse labels, ages and signs. Use the same placement on repeated copies. For each hand the four pilot sign pairs give phases
$$
 \phi_{ab}=\phi-a q X_n/54-b q X_{n-3}/54,\qquad a,b\in\{-1,1\}.
$$
Here $q$ is the measured difference of the two initial endpoint charges, either $-1$ or $3$. $X_n$ is the cumulative signed pilot reading on the path before count $n$, zero for $n\le0$. Take the mean of the four phases to isolate $\phi$. Weighting by each sign in turn isolates its own pulse without needing an unmarked trial. All simulated arguments are within three radians.

| Station | First nonzero first mark | First nonzero second mark | Signed reading at either onset | A minus B in the intervening phase |
|---|---:|---:|---:|---:|
| Left | 2 | 5 | $4/3$ | $1/84$ |
| Right | 1 | 4 | $-4$ | 0 |

On each arm average the **placement phases** with their observed weights. The phase of the unsorted mean is a different reading. At count one the latter changes by +0.0038943 on the left and −0.0000592 on the right without pilots. The receipt includes the unsorted banks as well as the sorted means decoded from marked trials. The signs of the raw hands can reverse as radiation returns.

## What makes the clock change?

Let $v_i$ be the signed unit path, $g$ the preparation gradient and $M_k$ the electric response at count $k$ to an initial electric impulse with no magnetic change. Define
$$
 J_{ij}(n)=\sum_{k<n}v_i^\top M_k v_j,\qquad
 X_n=\sum_{k<n}v_i^\top M_k(4C_1).
$$
On these orders the signed-clock midpoint for hand $i$ with the other hand $j$ is
$$
 \phi_i(n)=-\frac{2nq_i v_i^\top g+q_i^2J_{ii}(n)+q_iq_j J_{ij}(n)}{108}.
$$

For the derivation compare an early transposition to a late one, with the same intervening evolution. One interval contributes $\exp[-i(2q_i v_i^\top E+3q_i^2)/108]$ by the [c4 comparison](../../../../../row_02/enclosure/transport/transfer/reciprocal/README.md). Multiply these factors in time order with the latest on the left. The free-step commutators are scalar. In detail, for $m>0$ one has
$$
 [E_m,E_0]=-6i\,U_{m-1}(I-CC^\top/18)\,CC^\top
           =54i(M_m-M_{m-1}),
$$
where $U$ is the Chebyshev polynomial of the second kind. This follows from the first step and the common second-order recurrence. Half the commutator of each pair of exponents in the ordered product therefore replaces $3n$ in the self phase by $J_{ii}(n)$ after telescoping. The stationary gradient contributes the first term. The other clock's two equally weighted initial orders give factors $1$ and $\exp(-2i q_iq_jJ_{ij}/108)$. Their mean contributes the last phase times a cosine. The c5 blank contributes a positive Gaussian visibility. Hidden opposite pulses contribute real cosines with their actual idle weights. The [calculation](read.py) checks that the combined visibility exceeds 0.70 on every tested sector through count seven. The [tests](test_hands.py) independently multiply the commutator phases and sum the two other-hand branches.

With $\Delta$ denoting A minus B, the endpoint records give $\Delta\langle q_i^2\rangle=\Delta\langle q_iq_j\rangle=0$. The two measured charge-gradient correlations give
$$
 \Delta\langle q_L v_L^\top g\rangle=-3/14,\qquad
 \Delta\langle q_R v_R^\top g\rangle=0 .
$$
The gradient is recovered from the outward sums by the stationary Gauss solution on the clamped chart. The correlations predict $n/252$ and zero at every tested count. Subtracting at the two detected arrivals gives the table. Thus the two clocks can distinguish the preparations even though every separate contact square matches.

## Calibrate the returns with three extra readings

Make one full transposition at a time on fresh copies and subtract the matched no-write electric means. Divide by the measured nonzero charge difference on each placement. Record both path sums at counts 0, 1 and 2, giving the matrices $D_k=(v_i^\top M_k v_j)$. Using the [independent mode calibration](../NOTE.md), the constant part is
$$
 R=(91D_0-144D_1+81D_2)/28
   =\begin{pmatrix}55/28&-9/14\\-9/14&10/7\end{pmatrix}.
$$
The three coefficients preserve a constant and kill the two responses with mode parameters 4 and 7. This also equals the independently projected gradient Gram matrix. The two coefficient matrices for the oscillatory terms are $W_4=(9D_1-2D_0-7R)/3$ and $W_7=D_0-R-W_4$. Run the calibrated two-mode recurrence on these coefficients, restore the constant $R$ and sum to predict all $J(n)$ from those three readings. Add $[q_i^2(J_{ii}(n)-nR_{ii})+q_iq_j J_{ij}(n)]/108$ to the measured phase. This removes the oscillatory self contribution and the other hand. The remaining signed mean rotations per comparison are

| Arm | Left | Right |
|---|---:|---:|
| A | $101/120960$ | $-83/20160$ |
| B | $-379/120960$ | $-83/20160$ |

The left sign even reverses. A common positive rescaling of that hand's fixed gap cannot produce these rates. Two controls distinguish the alternatives.

1. On separate copies send the left exchange by 644–688–664–667–666–689. The same endpoint charge change leaves its gradient overlap fixed. In one interval the extra two edges cost $-q_L^2/54$, averaging $-19/540$ on **both** arms. A multiplicative change of the local time gain would change this comparison too.
2. Give A the charge-switch distribution of B while retaining each arm's original pulse and idle probabilities. The static energy difference remains zero and the mode energy difference is unchanged. Both calibrated rate differences vanish. This control releases the eighteen local pressure cancellations of the primary experiment.

With the stated visibility, absolute error $e$ per parity fraction costs at most $\arcsin(2\sqrt2 e/0.70)$ radians per phase on the fixed branch. The difference of the two interval phases costs at most four times that amount, assuming exact weights. The printed calculations use probabilities rounded to billionths. No measured sampling precision is claimed. The analyser and coherent bookings are supplied. These matter clocks measure a real electrical work difference in the simulated protocol. A universal proper-time change and a calibrated ray bearing remain unestablished.

From RER, after the [parent replay](../NOTE.md)

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer.clock
d=$(printf %s "$m" | tr . /)
python3 -B -W error -m "$m.read" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Hands.lean")
~~~
