# A delayed signal from another direction

**The first arrival hides a second optical effect.** Face 429 hears the signal from 9 after six comparisons at +30°. Two comparisons later the excess over a matched regular path comes from −12.118°. Its magnetic amplitude is 0.000001686540. Two effects add. Seventeen extra paths reach the receiver around the far side. The 36 paths through the center get an extra fifth. Changing the area rule on the same wiring removes exactly the second contribution within one counter division.

The wave has a measurable phase deflection and a delay in some bands. Both contrasts reverse sign in other bands. Observers can account for the full response using local face gains and the available routes. These records establish a delayed contribution from the five-sided geometry. They leave the identification of a gravitational lapse and its material source open.

[Readings](measurements.json) · [Late paths](late.py) · [Local calibration](gain.py) · [Finite implication](Gain.lean) · [Detector](field.py) · [Comparison](measure.py)

## One matched signal

Use the same fully enrolled Level 4 sphere and launch as [the first arrival study](../README.md). Face 9 is the six-owner station of the [matter release](../../../row_26/vacuum_release/cone/README.md) around pentagon 0. For light, compare two copies on the same sphere. Send 9 → 429 around 0 and 16 → 31 around the regular center 152. All endpoints have depth four. Each shorter rim arc has eight links. Each receiver takes its reference direction from an independent central pulse. A positive angle turns in the order of the six receiving sides.

At each sender launch a unit electric circulation followed one booking later by its opposite. Record the signed magnetic response and the incoming side readings. Reverse the transmission to check reciprocity. Work on mean records, with $10^{-12}$ counter divisions. This is a numerical calibration. The [optical resolution estimate](../README.md#relation-to-the-released-packet-and-resolution) describes the separate cost of measuring such means. The results give no single-copy sensitivity.

## Where the excess arrives

Let $A$ be the diagonal of the face areas, $J$ face adjacency and $L=6A-J$. For the first impulse alone let $b_n=9^n B_n/3$, with $B_n$ the magnetic readings. Eliminating the electric circulation gives

$$
b_0=0,\quad b_1=-A^{-1}L e_a,\qquad
b_{n+1}=12 b_n+A^{-1}J b_n-81 b_{n-1}.
$$

The leading term at a receiver counts length-$n$ walks weighted by inverse areas on entry. All lower terms use shorter walks. Up to seven links every walk to the receiver agrees between preparations, including its final side. At eight links all contributing walks lie in the first eight rings. The common direct counts still agree. Crossing the sector boundary the other way adds 4 and 13 arrivals on the two sides straddling the radial mark. Eighteen routes on each side visit the center exactly once. Each gets factor $6/5$ around 0 versus 1 around 152. The opposite launch one booking later cancels out of this difference.

| Extra signal on record eight | Side toward ring position (3,7) | Side toward (3,8) |
|---|---:|---:|
| Other way around | 4 | 13 |
| Extra from the center | 18/5 | 18/5 |
| Total in units of $9^{-7}$ | 38/5 | 83/5 |
| Measured electric counts | 1,588,971 | 3,470,648 |

The other four sides give zero difference. The magnetic forecast is $3(17+36/5)/9^8=121/71744535$. The angle is the first moment of the **difference** of two side records. Resolving a separate image from a single unreferenced signal would require additional evidence.

## Can propagation change inside the matched patch?

Each face $i$ compares its magnetic series with its neighbors. After the launch, let $d_i=\sum_{j\sim i}(B_i-B_j)$ and $x_i=-9(B_{i,n+1}-2B_{i,n}+B_{i,n-1})$. [Lean](Gain.lean) eliminates two successive electric circulations, giving $x_i=g_i d_i$. This identifies every static face gain where one contrast is nonzero, even if all the other gains also change. A common c3 step of $1/3$ and the corner rule predict $g_i=6/m_i$ for $m_i$ sides.

Use the largest absolute contrast on each face at comparisons 2 through 95 of the **same launch from 9**. Orient both readings so the measured denominator $b$ is positive, and call the measured numerator $a$. Half-division errors give the interval

$$
\frac{a-18}{b+m_i}\le g_i\le\frac{a+18}{b-m_i}.
$$

With readings through 64, eleven faces lack a resolved denominator. Through 96, all 2,562 resolve. Every interval includes the predicted gain and bounds $m_i g_i/6$ within 17 parts per billion of one under the counter model. On the Collider's equal-area control the twelve pentagons change to one and the 2,550 other faces remain consistent with one. The magnetic excess at comparison eight falls to 1,184,759 divisions as predicted from the 17 paths alone.

This test resolves static multiplicative changes in the local recurrence. A simultaneous rescaling of the booking interval and compensating change in area can leave the gain invariant. Absolute proper rates, unconstrained direction-dependent laws and a different observer dictionary are outside that inference.

## A delay with a sign change

For an analysis time $s$ and carrier period $P$ in c3 appointments use $z=\exp(-1/s-2\pi i/P)$. Remove the known signed launch spectrum from the recorded wave to get $H=\sum_{n=0}^{768} B_n z^n/(1-z)$. The group delay is $\operatorname{Re}(zH'_b/H_b)$ at receiver $b$. The phase bearing is the unsigned opening from the central pilot of the first angular moment of $\operatorname{Im}(H_j\overline{H_b})$ across the six neighbors $j$. These are coherent signal readings. Several wave paths can affect both.

| $s$ | $P$ | Delay around 0 | Delay around 152 | Difference in hand radians | Opening change |
|---:|---:|---:|---:|---:|---:|
|12|16|15.656|14.878|+0.758 to +0.797|−4.622°|
|12|8|22.149|22.485|−0.365 to −0.309|+1.889°|
|12|24|14.055|13.840|+0.197 to +0.233|−6.743°|
|24|16|16.210|14.435|+1.755 to +1.794|−5.353°|
|24|8|22.461|22.566|−0.134 to −0.078|+2.601°|
|24|24|14.766|15.228|−0.481 to −0.443|−9.257°|

The exchange hands at each end measure their own twelve-appointment intervals under the [booked one-radian calibration](../README.md#use-the-same-chart-and-name-the-signal). The quoted differences average the two directions and include the simultaneous 99% hand-count intervals. Opposite clock-origin offsets cancel in this average at a common rate. Inserting a two-appointment readout wait gives +2 in every band with unchanged bearings. With no taper, away from poles or zeros, the finite closed sphere's transfer approached from inside the unit circle is real. Its phase gives no unique sustained travel time.

### Separating returning waves

The independent transfer solves $K H=-zL e_a/3$ with $K=(1-z)^2 A+z L/9$. Removing paths beyond ring eight, then those visiting the center, gives separate forecasts. Reversing signs across a cut on the punctured chart and taking the half-sum retains even crossing counts. These operations label paths in the calculation. All measured optical histories use the complete sphere.

Match the interiors $T$ of three sectors on rings one through eight. The replay verifies the two induced 100-hexagon graphs coincide under ring coordinates, including both ports. The 43 exterior neighbors each supply their measured wave. The returning contribution on $T$ is exactly

$$
K_{TT}^{-1}(zJ_{T\partial}/9)H_{\partial}.
$$

Subtract this and its logarithmic derivative from the measured transfers. The remaining source term and operator coincide on both charts, so the confined response agrees at every nonsingular frequency. At $s=12,P=16$ both give delay 26.043 and opening 19.704°. All six comparisons agree within $10^{-5}$. This separates a common local path from returns around the defect and farther afield. The sector subtraction alone would miss any change outside that sector. The independent all-face gain comparison addresses that limitation in the specified multiplier class.

### Numerical scope and replay

For the single kick the conserved quadratic form is $\|E\|^2+B^T A B-E^T C B/3$ for seam circulation matrix $C$. The face spectrum bound $\lambda\le9$ bounds this form below by half the summed squared norms. Each kick has norm $\sqrt 6$, so the pair gives $|B_i|\le\sqrt{96(3/5)}<8$ using $A_i\ge5/6$. The [trace calculation](field.py) bounds the omitted geometric tail and counter rounding in $H,zH'$. The propagated full-signal errors are below $10^{-5}$ in appointments and degrees under those assumptions. Floating solver error is checked by independent replay of the recurrence.

Run from RER. Add `--traces` in place of `--verify` to print the counted histories. The receipt hashes each signed 64-bit little-endian array in row-major order.

```sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.optics.measure --verify
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/optics/test_optics.py
```

Run `lake env lean -DwarningAsError=true <absolute-path-to-Gain.lean>` from RER’s Lean directory.
