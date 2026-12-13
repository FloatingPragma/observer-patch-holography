# How much magnetic energy follows the moving single?

**On six contacts the square of the mean magnetic reading contributes $v^2/144$ in field work units.** Here $v$ counts signed crossings per field exposure. Different schedules give the same coefficient even when the controller work differs by a factor above fourteen. On ten contacts the contribution falls to $v^2/200$. A second negative moving the other way cancels it.

[Observer counters and work](weak_flow.py) · [Collider replay](weak_flow.mjs) · [Independent forced solution](test_weak_flow.py) · [Free field signals](../work_front/README.md) · [A stationary increment](../enclosure/README.md)

## Which stock crosses?

Take the [same endpoint selection](WEAK_SCALE.md#remove-the-endpoint-alternative) after 19 exchange exposures on replicas of booking 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 retains its reference. H 1553752688 has a negative single L across slots 3, 2 and 10. Fixing every other word also fixes the exterior electric record independently of this slot. Compare [the three archived hexagons](WEAK_GRADIENT.md#opening) on supplied copies. Their aperture file `light.json` has SHA-256 `3805cc174606dc5144b14af892abb97de165efe65ad7fb6ee3d2b8aa05956b92`.

Add 1553752000 to each number below. Follow either sequence and return to 688.

| Route | Order |
|---|---|
| One face | 688, 664, 996, 1016, 968, 644 |
| Two faces | 688, 664, 667, 665, 998, 999, 996, 1016, 968, 644 |

During the pause reserve three vacant slots at each receiver. Even at 968 at most seven other slots are occupied on the flag. Choose the vacancies according to the parked spectator placement, using a coherent control and its inverse for a superposition such as the D,U at 1016. No control reads the unknown L position.

For one crossing stage the corresponding pair at the shared mouth, use the signed full exchange and undo the local staging. Do this for all three pairs with field advance parked. Exactly one writes +3 forward, with the opposite copy at the receiver. The three unknown amplitudes move together, including their correlation with R. Compare only the change in owner charge, never which slot. All three possibilities give the same completed field write.

Store the sharp release field and supply a separate field with the same divergence, stationary gradient and [c5 fluctuations](../../../SPEC.md#declared-construction). The gradient has mean electric price $5/4$ before motion. At the end of a complete circuit restore the parked register for the second 38-exposure spin release. The other field retains its work. The exchanges, register switch, support, clock and preparation are external. The measured flight uses the face step $h=1/3$ per continuing record, with equal counts compared under c3 and c6. Bookings have no assigned free flight time. Rates are per active field exposure.

In the regular circuit move one edge before each free step. In the slow circuit move before alternate steps. For a third schedule perform all six transfers before the first of twelve free steps and repeat the schedule. In separate trials reverse the direction, move around both faces or introduce another stock in a disjoint fourth slot. For a second L transfer the fixed L at 998 to H via 999, 996 and 664 before preparing the gradient. For D bring the double at 968 via 644. For U use the neutral upper at 999 via 996 and 664. Reverse each auxiliary delivery at the end, including any field storage. With D or U moving, keep the original three-slot L at H. With two L move in the same or opposite directions. Only the occupied slots and their transfers enter the calculation.

## A finite measurement without waiting for equilibration

Let $C$ be the oriented seam by face matrix. Write $E_j$ for the electric mean after step $j$'s bookings and before free evolution, $B_j$ for the incoming magnetic mean and $d_{j+1}$ for the next booked write. Then
$$
 B_{j+1}=B_j-h C^\top E_j,\qquad
 E_{j+1}=E_j+h C B_{j+1}+d_{j+1}.
$$
The [three independent electric readings](../directed_pair/README.md) point from 968 to 644, 998 to 999 and 691 to 689. Each oriented row is +1 on its own face only. Measure each seam on fresh copies immediately before and immediately after free advance. The three differences divided by $h$ give $B_{j+1}$. These readings include no write from the next booking.

For a period $P$ of commands let $S$ advance a record index. Use weights given by the coefficients of
$$
 (1+S+\cdots+S^{P-1})\prod_{\lambda=4,7}
 \left[1+(3a_\lambda-a_\lambda^3)S^3+S^6\right],
 \qquad a_\lambda=2-\lambda h^2 ,
$$
normalized by their sum. Every weight is positive for these periods. Use precisely $P+12$ steps, including the first cycle.

Take the difference between the record and its translate by $P$. The drives cancel, and $C^\top C=7I-\mathbf 1\mathbf 1^\top$. Each free magnetic component in a mode satisfies the recurrence $S^2-a_\lambda S+1=0$ at one of the two eigenvalues. The corresponding bracket above is a multiple of that quadratic. The electric difference has zero divergence after a whole circuit. It lies in the span of $C$ and has the same two recurrences. Thus the product of brackets gives periodic filtered records, whose one-period means are invariant under a one-step shift. Averaging the update equations gives
$$
 C^\top\bar E=0,\qquad h C\bar B=-\bar d .
$$
A single forward turn on the small route writes $3C(1,0,0)^\top$ in total, while the large route writes $3C(1,1,0)^\top$. Both follow by summing signed edge records. Thus for one circuit in $P$ steps, winding vector $w$ and length $L$,
$$
 \bar B=-3w/(hP),\qquad v=L/(hP),\qquad
 W_B=\|\bar B\|^2/36=\tfrac12 m_B v^2,\qquad
 m_B=\|w\|^2/(2L^2).
$$
The inverse uses the measured electric means, duration and the number of transfers. It never uses $w$ or the moving charge to estimate $W_B$.

## Where the rest of the work goes

Use the [conserved field price](../closed_field_work/README.md) $Q(E,B)=(E^\top E+B^\top B-h B^\top C^\top E)/36$. The same covariance contributes the same vacuum term on each copy. With the positive weights above the average classical price separates exactly into
$$
 \overline{Q(E,B)}
 =\|\bar E\|^2/36+W_B+
 \overline{Q(E-\bar E,B-\bar B)} .
$$
The final term is nonnegative by the free spectral bound. For the first cycle sum the price changes across each group of bookings, including the term linear in the incoming magnetic reading. Free steps preserve the price.

| Schedule | First cycle work | Electric mean term | Magnetic mean term | Variation term |
|---|---:|---:|---:|---:|
| One crossing each step | .221431 | 85/72 | 1/16 | .378751 |
| One every two steps | .105269 | 85/72 | 1/64 | .246614 |
| Six before twelve steps | 1.500000 | 5/4 | 1/64 | 2.093696 |
| Reversed | .221431 | 85/72 | 1/16 | .239484 |
| Two faces | .576978 | 83/80 | 9/200 | .591196 |

The work column concerns one cycle from the stationary opening. The last three columns use the full weighted window. An opposite pair has zero mean magnetic term and variation .597177. Equal directions give four times the one-charge magnetic term. The response includes the mutual term. Dividing by two would misprice both pairs.

## Detector records and controls

For each signed electric mean take a fresh bank of $2^{59}$ simulated prepared spin launches and retain those at the common endpoint flag. In mode $\lambda$ put $\Omega=\sqrt{\lambda(1-\lambda/36)}$. The vacuum covariance on normalized electric and magnetic coordinates is $9\Omega$ times the inverse price matrix with diagonal one and off-diagonal $-\sqrt{\lambda}/6$. The row of a single-face probe has squared projections $1/3,2/3$ before normalization by $\sqrt\lambda$. Its electric variance is therefore $3/\Omega_4+6/\Omega_7$. Deterministic writes change only means. Draw each Gaussian mean at that variance divided by the recorded success count. Add variances with squared filter weights for the difference and divide by $h^2$. Use radius $\sqrt{2\log(8192/.01)}$ standard errors plus $10^{-10}$. Square the intervals taking zero as the minimum whenever included.

| Moving stocks | Coefficient $2W_B/v^2$ in field work units times squared exposure per squared contact |
|---|---:|
| One L | .013888872 to .013888895 |
| Slow L | .013888869 to .013888910 |
| Burst L | .013888867 to .013888907 |
| Reverse L | .013888875 to .013888898 |
| Two faces | .009999990 to .010000016 |
| Two L, together | .055555535 to .055555581 |
| Two L, opposed | 0 to $1.04\times10^{-14}$ |
| D | .013888878 to .013888901 |
| U | 0 to $9.64\times10^{-15}$ |

Use other copies for the spin measurement after a whole cycle. All three routing alternatives restore the slot and leave exactly the same field for that cycle. Hence the received amplitude is the original second leg times the selected first leg, tensored with a common field. R uses normalized axes $(2,7,2),(-4,3,-6)$ and T uses $(5,-8,-3),(-1,1,-10)$ in the [charge frame](WEAK_POLARIZATION.md#how-to-use-charge-probes-alone-at-t). As in the scale search these settings follow numerical exploration. All nine CHSH intervals have lower bound above 2.350. The one-L trial has 269,246 terminal arrivals. The [range-eight bounds](WEAK_MIDPOINT.md#reproduce-the-banks) and electric intervals have simultaneous counting coverage above 99% at the calculated probabilities. The program retains all failed preparations and arrivals. The same spin result when only D or U moves shows why the charge records are essential.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_flow --collider ../large-defect-collider` with the Collider at `a8956f0`. Seed 79044661258142. The JS replay checks the kernel and field digests, the reciprocal signs and each of the three possible moving slots. The Python calculation independently reproduces all 1,068 signed means as rational numbers before sampling. The output includes a digest per trace. Without the option only the Python calculation runs.

This resolves the energy of the **mean magnetic reading** for a specified charge circuit independently of an exchange gain. The controller supplies the crossings. No relation equates this field contribution to the [acceleration response](WEAK_TRANSIT.md) of the open release or to the rest energy of the electron.
