# Does the charged line keep the velocity of a weak push?

**The signal reverses after one neutral exchange exposure.** The initial response of the mean load agrees with an independent work measurement. At eight exposures the load and negative charge respond in opposite directions. Pushing every stock gives a larger response in the blank than in the prepared sample.

[Counts](weak_drift.py) · [Independent differentiation and controls](test_weak_drift.py) · [Launch and clocks](WEAK_FLIGHT.md) · [Phase of a whole placement](../../row_26/vacuum_release/retarded/dispersion/translate/NOTE.md)

## Two local readings

Use the [five-bridge replica](WEAK_FLIGHT.md#a-measured-source-on-a-new-background) at footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A 1553752664 prepares the angular line. B 1553752667 and its two leaves form the right side. Keep the same signed writes, exchange generator $K$ and parked electric price. Let the launch run to exposure 128 before applying a phase. The delays below begin at the end of that pulse.

With $s$ singles and $l$ lowers on the right, put $X=s/3$ and $D=l-s/3$. For the uniform spectator sum their means give the excess load and excess negative count above the blank, respectively. Their common unit is one complete transfer. At the end of a chosen delay park all edges except AB. In independent banks use the two half exchanges $(I\pm iS_{AB})/\sqrt2$. B scores only mouth 10.

| Report | Load score | Negative score |
|---|---:|---:|
| Vacancy or double | 0 | 0 |
| Upper | 1/3 | −1/3 |
| Lower | 1/3 | 2/3 |

For either $Y=X,D$, the difference of the two means divided by two is $\langle i[K,Y]\rangle$. Indeed the difference cancels the diagonal and fully exchanged terms. Only AB changes either side count, and on this exchange the other fourteen scores cancel. This measures a velocity per calibrated exposure on one cut. No assignment of positions between contacts enters.

## Two pushes with different background responses

With the other terms parked, compare each right stock of load $N$ to a parked upper from H. Coherently route the stock to the comparator by full exchanges and undo the route. On the [load contact](STOCK_BALANCE.md#what-changes-between-the-two-alternatives) of strength eight run exposure $\theta/8$ and undo the commuting exchange by completing its $2\pi$ period. Take angles modulo $2\pi$. This leaves $e^{-i\theta(N-1)^2}$ on the stock. Routing restores the tree writes. Applying this to all fifteen positions gives $e^{i\theta s}$ up to a common phase. The calibrated phase per whole transfer is $k=3\theta$. No stock label is copied.

For a second, raw push, supply a spare vacancy at H as well. A difference of the two contact phases gives $e^{ik[N^2-(N-1)^2]/2}=e^{ik(N-1/2)}$. The net phase is proportional to the **total** load $N_R$ on the right. The two pushes give identical first derivatives of the two score velocities at zero drive. To see this, project onto the uniform spectator sums with $P$. The exchange evolution preserves this subspace and so do both score operators. The first derivative against one of these observables only sees $P N_R P=(10+X)P$ by the conditional mean of the doubles. The equality need not hold for the velocity of raw load after the raw push.

The exchange work during the first push has even part $a(1-\cos\theta)$ since only AB changes $s$, by at most one. Measure its price by the odd swap frequency $p$ on AB. Thus the work curvature in $k$ is $[p(\pi)-p(0)]/18$. It is also the immediate slope of the load velocity by differentiating $e^{-ikX} K e^{ikX}$ twice. The measured interval is **.00132247 to .00132261**. Its reciprocal is 756.08 to 756.16 exposures per squared contact in unit action. It describes the initial response of this preparation.

For the raw push AB can change $N_R$ by two. With $p$ now tabulated in $k$, the curvature is $p(\pi/2)+p(-\pi/2)-3p(0)/2-p(\pi)/2$. The prepared bank gives .786755 to .786761 and the original uniform ten-double blank gives .919537 to .919543. Subtracting the blank gives **−.132787 to −.132777**. An independent count explains the sign. On exactly one single at the mouths the squared jump is one, nine times the squared jump of $X$. With two spectators the conditional probability of unequal loads is $2(9)(18)/(27\cdot26)$. Then the squared jump is four and the swap expectation is one. Hence the raw curvature is nine times the first curvature plus $12/13$ times the probability of two spectators. The blank gives $80/87$. These estimates include no electric work during the wait. The switching and contact pulses are supplied.

## Separating the parts

After the first push and a delay $t$, each velocity has odd part $\sum_{j=1}^3 b_j\sin(j\theta)$ because the four alternatives $s=0,1,2,3$ acquire definite phases. For $\theta_m=m\pi/4$ let $g_m$ be the half difference for opposite signs. Orthogonality gives $b_j=\sum_{m=1}^3\sin(j\theta_m)g_m/2$. The slope in $k$ is $\sum_j jb_j/3$. Each bank predicts the measured odd part at the withheld angle $\pi/6$ within the count intervals.

| Delay | Load slope | Negative slope |
|---:|---:|---:|
| 0 | .00132228 to .00132280 | .00088217 to .00088371 |
| 1 | −.00063092 to −.00063040 | −.00087810 to −.00087657 |
| 2 | −.00036845 to −.00036792 | −.00069440 to −.00069286 |
| 4 | −.00073439 to −.00073387 | −.00159290 to −.00159136 |
| 8 | .00047285 to .00047336 | −.00006301 to −.00006148 |
| 12 | .00169638 to .00169690 | .00164868 to .00165022 |

Only interference of the two **complete** placements $s=0,3$ enters $b_3$. It vanishes immediately because a single exchange cannot connect them. At delay four it gives −3.20 to −2.71 millionths for load and +3.31 to +4.75 millionths for negative count. Thus even the signal from these two alternatives need not give a common drift. Each alternative allows many internal arrangements. Neither selects the original angular line at the instant of the push. Halving every free exchange strength after the push gives half the ordinary delay-one slopes at delay two, distinguishable from ordinary delay two. The neutral reference and terminal exchanges remain fixed.

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_drift`. Seed 79044661258032 generates aggregate simulated counts for $2^{58}$ attempts per bank after background preparation. The comparison thins the blank to the same launch rate. Failures are the difference between attempts and the printed totals. Conditional on the retained counts, the [launch bounds](weak_flight.py) cover all means here at 99% by a union bound, with $10^{-9}$ numerical allowance. The tests propagate the four unphased columns and differentiate the generator independently. This finite release rules out a constant velocity response on these waits. It leaves the stationary energy and the identity of the electron undecided.
