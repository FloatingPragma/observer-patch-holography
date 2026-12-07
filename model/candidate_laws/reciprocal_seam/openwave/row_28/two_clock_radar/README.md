# How much time can pass on the reflector’s own clock?

On Level 202, observer 0 (1597151118) and its slot-zero beacon (1597151106) have seven tagged exchanges. Allow the beacon to move in any direction and to accelerate. The proper time it could accumulate between two prompt reflections still has a maximum on each specified constant-curvature geometry. Comparing the first and seventh exchanges excludes every rate **$H\ge0.05847$ per single-duty phase radian** at simultaneous 99% coverage, under matched proper-clock gains. The corresponding Level 13 exclusion is 0.05808. These rates describe candidate geometries in hand units. The physical signal, central free-clock identification, proper gains and vacuum interpretation remain premises. [Complete interval certificates](readings.json) · [Independent central and remote quadrature counts](../comoving_echo/results.json)

The useful distinction is which observer must be freely falling. The [earlier three-echo result](../free_radar/README.md) excludes rates at or above 0.00865 on Level 202 when the **reflector also falls freely**. The present two-clock upper bound admits arbitrary reflector motion. Under the stronger freely falling radial interpretation, one perfect two-reflection comparison can determine the rate. The present measured boxes actually admit every rate from zero through 0.003, even if both observers are freely falling.

## A held comparison at the beacon

Use observer 0's proper emission and return times $s_i,r_i$ and the beacon's independent local reading $b_i$ at its acceptance of that tag. Seven sends plus seven returns plus seven beacon readings make **21 raw time readings**, reconstructed from the released clock counts. Each pair of the seven exchanges yields one elapsed beacon time $b_j-b_i$. The 21 pairwise intervals share stamps. They are tested under the same simultaneous uncertainty envelope.

| Central hand and calibration | Receiver and beacon | First/last exclusion threshold | Strongest among the 21 pairs |
|---|---|---:|---:|
| Single duty with matched proper gains | Level 13, 0 and 268435456 | 0.07363 | 0.07045 (echoes 1, 6) |
| Double duty with matched proper gains | Same Level 13 pair | 0.05808 | 0.05808 (1, 7) |
| Single duty with matched proper gains | Level 202, 0 and 1597151106 | 0.07288 | 0.07288 (1, 7) |
| Double duty with matched proper gains | Same Level 202 pair | 0.05847 | 0.05847 (1, 7) |
| Double duty with gain from two earlier reciprocal brackets | Same Level 202 pair | 0.44432 | 0.19705 (2, 3) |

All thresholds are in inverse central single-duty radians. The double-duty central readings and their errors are halved. Under matched proper gains, the common single-duty calibration of the hands is independently assumed. Under the alternative calibration, use only the two earlier round trips at central versions $0,2$ and $6,8$ with beacon turns at its versions 1 and 7. If reciprocal midpoint differences furnish a valid physical elapsed-time calibration on those brackets, they give a remote gain in [0.9945630, 1.0060004] central units per remote radian. Its full interval is propagated into later comparisons starting at central version 9. The midpoint convention itself needs an optical interpretation. An unrelated clock unit or unbounded gain changes the inference. [Earlier four-station clock comparisons](../comoving_echo/shared_order/calibration/README.md)

For the Level 202 double-duty first/last pair the measured beacon elapsed time is [37.6105289, 37.6436210] radians. At $H=0.05847$ even the largest allowable elapsed time is below 37.6105231. The grid increment is 0.00001. The exclusion is a conservative bound and leaves zero admitted. The record [reader](measure.py) uses the deposited 99% envelope enlarged to 0.008273 raw radians per timestamp before normalisation. It checks all 21 pairs without counting correlated comparisons as independent trials.

## Why the limit holds without a free reflector or future horizon

Use the central geodesic observer's local radar patch of constant positive curvature. Put $c=1$ in central clock units, $t_i=(s_i+r_i)/2$ and $x_i=(r_i-s_i)/2\ge0$. The two legs must be prompt radial null signals with the same identified reflection. The beacon’s timelike path between the reflections must stay in the specified comparison geometry. Central launch and return times constrain its endpoints. They do not prescribe its intervening motion. A future horizon, an infinite continuation and a common clock origin are unnecessary.

For completeness, embed this de Sitter patch as $X\cdot X=1/H^2$ in a time-oriented Minkowski space with signature $(-++++)$. Write $u_i=Hx_i$. The time and last spatial components of $HX_i$ are $\operatorname{sech}u_i\sinh(Ht_i)$ and $\operatorname{sech}u_i\cosh(Ht_i)$. The remaining three components form $\tanh u_i\,\mathbf n_i$ for the bearing $\mathbf n_i$. The largest possible $Z=H^2 X_1\cdot X_2$ occurs at equal bearings. In that case

$$Z=\frac{\cosh(H\Delta t)+\sinh u_1\sinh u_2}{\cosh u_1\cosh u_2}.$$

For any future timelike path with proper-time unit tangent $U$ starting from $X_1$, the tangent projection of $X_1$ at $X$ is $X_1-ZX$. It is past directed and has norm squared $(1-Z^2)/H^2$ in the chronological future of $X_1$. The reverse timelike Cauchy inequality gives $dZ/d\tau=H^2(X_1-ZX)\cdot U\ge H\sqrt{Z^2-1}$. Integrate outwards from $Z=1$ to obtain $H\Delta\tau\le\operatorname{arcosh} Z$. The future timelike geodesic in the plane of the two endpoint vectors attains equality. It lies in the radial patch for the ordered separated windows tested here. An unknown bearing only reduces the right-hand side. [Timelike geodesics and the de Sitter embedding product](https://link.springer.com/article/10.1007/s10714-015-1875-7)

In radar timestamps this gives

$$\Delta\tau_B \le M(H)=\frac{2}{H}\operatorname{asinh}\sqrt{\frac{\sinh[H(s_j-s_i)/2]\sinh[H(r_j-r_i)/2]}{\cosh(Hx_i)\cosh(Hx_j)}}.$$

The flat limit is $\sqrt{(s_j-s_i)(r_j-r_i)}$. For timestamp boxes, moving both first null coordinates to their lower bounds and both later null coordinates to their upper bounds encloses all allowed reflection pairs. The proper time available to a subpath cannot exceed that of the maximising enclosing path. These corner choices therefore give a safe upper bound even when the inferred radii change across a box.

The maximising radial path lies in $ds^2=\operatorname{sech}^2(Hx)(-dt^2+dx^2)$. All these metrics admit the same radial causal paths in these coordinates. Raising $H$ strictly reduces the proper time along any timelike portion at $x\ne0$. For the noncentral endpoints here, evaluation on the higher-rate maximiser proves $M(H)$ decreases strictly. Once one rate is excluded, every larger rate is excluded. For perfect fixed readings of an independently free **radial** beacon on the same side, its elapsed time equals $M(H)$. Across nonoverlapping echo windows, $M(H)$ runs continuously from $\sqrt{\Delta s\Delta r}$ at zero to $s_j-r_i$ as $H\to\infty$. An exact elapsed strictly between those two values identifies one positive $H$, with no fitted initial velocity. Attribution of $3H^2/c^2$ to vacuum also needs the curvature and stress identification on the tested region. [Lean implications for bearing, monotonic exclusion and injectivity](TwoClockRadar.lean) · [Physical vacuum reference](../volume_readout/VACUUM.md)

## Which alternatives survive the native readings?

**One explicit free orbit per rate, fitting all seven exchanges at once.** Let $d=(5-\sqrt5)\pi/12$, the supplied single-duty appointment phase. Select the middle acceptance as $t_0$ and trial reflection events at $t_i=d\,v_i$, using its reported versions $v_i$. These coordinates exhibit compatible readings in the phase boxes. For each $0\le H\le0.003$, consider a radial beacon freely released at rest at $x=d$ at the middle event. Its geodesic satisfies

$$\sinh(Hx)=\sinh(Hd)\cosh(H(t-t_0)),\qquad
\tanh[H(\tau_B-t_0)]=\operatorname{sech}(Hd)\tanh[H(t-t_0)].$$

These follow from the timelike plane geodesic through the event with that initial velocity. Define the clock offsets at the chosen event. Use $t_i-x_i$, $t_i+x_i$ for the two central readings. To enclose the entire continuum through $h=0.003$, put $T=|t_i-t_0|$, $k=\operatorname{sech}(hd)$. Convexity of $\sinh$ gives $d\le x_i\le d\cosh(hT)$. Differentiating the beacon formula gives the uniform clock-rate bounds $k/[1+(1-k^2)\sinh^2(hT)]\le d\tau_B/dt\le1$. The resulting **whole** intervals for the 21 stamps lie strictly within their measured boxes on all four panels. The smallest interior margin on the Level 202 double-duty panel exceeds 0.0031984 radians. The replay also checks the distance formula on all 21 pairs at both $H=0$ and $H=0.003$. Even perfectly granting free trajectories and prompt light on these intervals cannot select a positive vacuum scale at the measured precision.

**No independent remote gain, no upper bound for an arbitrarily moving beacon.** Use those same raw clock stamps in their measured boxes. If the beacon's proper time per raw radian is unknown, one common gain $2/3$ permits *every* $H\ge0$ on the supported-motion branch. In units of $d$ the seven reflection sites have radius one and consecutive midpoint gaps $n=8$ or 9. Send the target through the central station at radial coordinate speed $24/25$ on its inbound and outbound legs. Waiting the remaining $n-2/(24/25)$ units at the centre gives strictly more than the desired proper time $2n/3$. Replace the wait by short radial round trips at the same speed until the entire interval is spent moving. The clock then accumulates at most $7n/25<2n/3$, since the lapse never exceeds one. Continuous variation of the wait and the round trips gives the required interval for each pair of successive reflections. The trips can be split to stay inside radius one. Piecewise timelike paths suffice; smooth turns with a retuned waiting interval are also possible because both inequalities are strict. This is a control on the need for a physical gain and a dynamical constraint. It does not assert arbitrary motion on the registered beacon. [Six exact adjacent comparisons](readings.json)

**A protocol control on the same native clock counts.** Keep the seven remote acceptance stamps fixed. Defer publication by one actual productive contact as in the [native delay replay](../free_radar/README.md). The first and last central receipts move from 11 and 63 to 12 and 64, with no change to the beacon's two acceptance readings at 10 and 62. Analysing those delayed reports as instantaneous reflections changes the apparent first/last threshold from 0.05847 to 0.03562. A trial rate 0.05 passes that one-sided ordinary check and fails it after rebooking. This identifies a detector ambiguity with observable consequences.

**A known positive control.** Supply $H=1$, two endpoint radii $x=\log 2$ and an elapsed central midpoint interval $4\log 2$. The free beacon’s maximum is exactly $2\operatorname{asinh}(3/2)=2.3895264$. Holding a clock at fixed radius gives $3.2\log 2=2.2180710$. The flat free control gives $4\log 2=2.7725887$. These are different held clock predictions for supplied geometries.

## What remains for OW-28

Two proper clocks and two prompt reflections on a qualified radial freely falling geometry could identify curvature locally. An observer's finite late-return limit cannot identify the area of a future reception horizon. The fixed screen theorem still needs the *same named observer's* measured round horizon area or its correctable capacity with the independently established area law. The separate field experiment proves late distinguishability on a frozen aperture for its specified readers and write menu. Transferring that result to observer 0's full, correctable horizon code requires a law-selected physical aperture, continuations and a two-sided capacity or an independent proper-area result. [Capacity audit](../direct_horizon_code/README.md) · [Exact remaining static premise](../CLOSEOUT_20261206.md)

From the research repository root:

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.two_clock_radar.measure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m" --archive "$archive"
cd Lean
lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_28/two_clock_radar/TwoClockRadar.lean
```
