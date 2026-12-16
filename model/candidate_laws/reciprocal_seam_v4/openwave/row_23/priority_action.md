# The mark forecasts a charged comparison on the original schedule

**At 200 continuing writes the colour-2 record predicts a signed order current of −.00378944.** Separate interference measurements give the same value. On copies read only for positions, the chance that the lower has passed to the left of the mark must exceed .000106 at the accuracy specified below. The calculated rate is .02601141. This test uses the raw five-write cycle throughout.

[Predictions and readings](priority_action.json) · [Replay](priority_action.py) · [All 24 priorities on five holders and the full guide](test_priority_action.py) · [Exchange action](exchange_action.md)

## 1 · Track the first neighbour

Use the compensated 1,2,5 path and oriented currents J of the exchange action. Assume each bond is active once in a repeated sweep, with no ties sharing a site. At its start each holder records which neighbour it serves first. Give its site j a weight \(x_j=+1/2\) if that neighbour is on the right and −1/2 otherwise. For species c let
\[
 P_c=\sum_j x_j n^c_j+F_c,\qquad
 F_c=\sum_{i<j}J^{c1}_{ij},\quad C=\sum_{i<j}J^{52}_{ij}.
\]
Write \(Q_5=P_5+C,\ Q_2=P_2-C\).

Flip the two weights after each contact. Each interior holder acts twice and alternates direction. Thus at **every** activation the pair starts with (+½,−½). The [two-site identity](exchange_action.md#1--a-symmetry-of-the-released-action) transports Q through this contact exactly. At the end of the sweep only the endpoints need resetting, the left by +1 and the right by −1. For s complete sweeps the measured gain is
\[
 G_c(s)=P_c(s)-P_c(0)-\sum_{t=1}^s
     (n^c_{\rm left}(t)-n^c_{\rm right}(t)),\qquad
 G_2=C(s)-C(0)=-G_5 .
\]
All symbols in this reading denote means over complete trials, with endpoint counts taken at **ends** of sweeps. It works for mixed inputs. For 5 use live minus blank throughout, since the blank has C=0. These are finite statements, including wavefronts touching the walls.

To connect to the position data, let \(I_j\) be the change since release of the lower probability strictly to the right of link j, on live minus blank. If \(a_j\) counts adjacent links earlier in the schedule, then \(x_j-x_{j+1}=1-a_j\). Summing by parts gives the raw displacement change
\[
 \Delta\bar x=\sum_j I_j=\Delta F_5+\Delta C
   -\sum_{t=1}^s(n^5_{\rm left}-n^5_{\rm right})(t)+\sum_j a_j I_j .
\]
This separates the contact current from other fringes and currents in a position reading. Translation into physical acceleration or momentum requires a separate calibration.

## 2a · Withhold the lower reports

Take the [wide pulse](../row_26/wide_push.md) at 22 cells with the even lower on 1512 and 1524 in the aligned preparation. After inverse alignment the raw lower support starts at slot 107. Level 4, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Use the same inverse preparation, width 1/80, N=960 and mark origin. The supports at release are disjoint with the lower strictly to the right, so C(0)=0. Each holder counts all five writes per sweep. Use fresh simulated trials for each stop. Leave the terminal alignment circuit out. The release, aligned launch, colour phases, continuing horizon and detectors are supplied.

* **Forecast** with only the mark's position, first-neighbour weights and 1,2 fringes. For example, each holder independently chooses X or Y fairly on the two colours, as in the [local sign test](exchange_action.md). Use fair independent signs on misses. For each i<j score the product for XY, its negative for YX and zero otherwise. The total has mean \(F_2\) because each ordered setting costs 1/4. This can be noisy.
* **Held phase.** For each unordered pair compare the two possible orders of 5 and 2 with relative phases ±i including the corresponding electric writes. Half the difference of the two probabilities is its contribution to C. This uses extra coherent apparatus. On other copies the lower score uses 51 instead.
* **Held positions.** Let p be the probability of any 2 and B the joint probability of 5 left of 2. Cauchy–Schwarz on the two order amplitudes with all unobserved records retained gives \(G_2^2\le B(p-B)\). Equivalently \(B\ge 2G_2^2/(p+\sqrt{p^2-4G_2^2})\) for p>0. These outcomes need only stock readings. A crossing at the stop need not be the first.

| Sweeps | G₂ | Held C | Lower bound on B | Held B | Raw lower shift |
|---:|---:|---:|---:|---:|---:|
| 40 | −.00378944 | −.00378944 | .00011358 | .02601141 | .01607787 |
| 41 | −.00369180 | −.00369180 | .00010780 | .02729072 | .01745711 |

Here p=.12654063. Even with errors .0001 on the aggregate gain and .001 on p at sweep 40, the weaker bound \(B\ge G_2^2/p\) still gives B>.000106. This is a resolution target. As a control use alternating site weights on the unconverted data. The two inferred gains at 40 now sum to −.002865, instead of zero. On the correct calendar the raw shift grows from 40 to 41 while the accumulated lower gain falls. The comparison fixes neither a physical distance per cell nor a time per write.
