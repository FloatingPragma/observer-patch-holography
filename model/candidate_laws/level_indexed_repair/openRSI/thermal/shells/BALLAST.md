# Weigh a job without knowing how far it travels

**2a and 2b · OW-26 · conditional inertial test.** On the 1477 low purchase, fill one more seat at 1350. The entire next pulse from 649 is unchanged. If that job adds inertia to an isolated housing, the housing should move **less** during the same transfer. Two measurements of that motion could weigh the job as a fraction of the loaded apparatus. A second launch site tests the result with a different path and an independent displacement scale.

[Observer records at 649](LOAD_ECHO.md) · [Observer records at 2893](CROSSING_RETURN.md) · [Conserved prices](FOURTH_PRICE.md) · [Replay](ballast.py)

## What has been recorded

Use the bounded Level 202 opening, placement zero, before top-up. Each worker orders the issues between its own receipts. The laboratory supplies matched copies and the admission and clearance cuts. Each trial below uses one isolated pulse after the preparation. No payment leaves for collection. The replay checks the entire directed path and its endpoint at both priorities.

| Launch → resting seat | Preparations above low, excluding the pulse | Cases | Transfers on the pulse |
|---|---|---:|---|
| 649 → 122 | Up to two private jobs, plus zero, three or five supporting grants | 54 | 95 or 29 |
| 2893 → 3422 | Zero to two early private jobs and twenty supporting grants | 20 | 91 or 81 |
| 2893 → 3422 | Twenty grants then one of the 209 donors | 209 | 91, 89, 81 or 3 |

Each length identifies one whole path on this panel. Without support the six private choices at 649 produce **identical signed pulse books**, including the carried masks. Their extra funding makes no earlier payment and the pulse visits none of those seats. Separate assays count the reserves. A displacement detector that reads only the pulse words must give the same answer and fails the proposed test for positive extra inertia.

## A displacement reading to reserve

In a local inertial description require the housing at rest just after funding the launcher, then isolated and again at rest after clearance. Include the supports. Hold orientation and internal station positions fixed between endpoints. A freely coasting listener initially at rest relative to the housing could compare two radar ranges to a housing mark, before and after, on its own clock. Require a fixed line of sight, corrected turnaround, controlled drift and negligible measurement impulse. The signed range difference s needs only a stable gain across the comparisons using it. The listener and the two resting configurations have yet to be established.

With light speed one, let M include the launch unit and let J be the first moment of energy relative to the mark along the surveyed axis. Conservation of the [centre of energy](PAIRED_RELEASE.md) gives $Ms=J_{before}-J_{after}$ in calibrated units. Require the local price table to account for all changing rest energies, including the door settings. Let $w_v$ be the extra value of a unit at v.

**Why the pulse can be matched even with unequal prices.** On an internal payment from u to v, the payer loses $w_v$ and the receiver gains it. The pulse therefore gives

$$
s=K_{path}/M,\qquad K_{path}=g\sum_{u\to v} w_v(x_u-x_v)
$$

with local readout gain g and station positions x. Equal paths give equal K under this calibration. No contact chart length is used.

For preparation grants the endpoint total also follows without any price assumption at high holdings. Use the auxiliary table $m w_u+P_u(d)$, with $P_u(d)=E_u(1,d)-w_u$. It agrees with the measured comparison class at one unit, at two and at empty seats in their opening door. The door difference on an internal payment is $w_u-w_v$. Thus this auxiliary table telescopes through **any batch size**. At clearance the actual endpoint table agrees with it. The total above low is the sum of admission prices, plus the pulse price after the launcher is funded. This calculation does not assign a physical energy to intermediate high holdings.

## Two ways to test the calibration

**Common increment e.** Under the [collector comparison](FOURTH_PRICE.md#why-the-prices-coincide), all $w_v=e$. The path sum reduces to e times the launch-to-seat separation. Fix the gain for each launch site. At 649 read a on low alone and b with only the private job at 1350. If $M_0$ is the mass on low including the launch unit, then

$$
r=a/b-1=e/M_0 .
$$

Reserve c from 2893 with the twenty common grants alone as the third calibration. For n grants above low, excluding the pulse, predict every other reading by

$$
s_{649}(n)=\frac{a}{1+nr},\qquad
s_{2893}(n)=c\frac{1+20r}{1+nr}.
$$

That leaves **280 comparisons**. Even the 74 donors whose pulse misses 3251 must give the same displacement as the other 135. The path changes, the resting seat stays fixed. The replay checks the formulas on synthetic displacements with housing energy 41 above which each unit adds three, giving $r=3/44$.

**Unequal increments.** Use inverse displacements U at 649 without support and V at 2893 with the same twenty supporting grants throughout. Let Y mean 1350 and Z mean 1852. The U trials below all take 95 transfers, the V trials 81. With fixed gain within each route, predict a sixth reading from five,

$$
V_Z=V_{YZ}-
 \frac{U_Y-U_0}{U_Z-U_0}(V_{YZ}-V_Y).
$$

Both ratios of differences measure $w_Y/w_Z$. The [internal bounds](PRICE_BOUNDS.md) restrict this ratio independently. More generally the reader checks the following calibration symbolically for all 74 private and supporting preparations.

* In units of the 95-path K use its blank, three single private additions and the three support settings alone (three regular, three by detour, five regular). These seven inverse readings give the baseline and all 649 mass increments. One 29-path reading fixes its gain relative to the 95 path.
* At 2893 with regular support take the Y and YZ readings. Their difference relative to $U_Z-U_0$ fixes the 81-path conversion. Subtract the known Y increment to find the regular baseline. Two 91-path readings, without a private addition and with 4230, fix the last conversion and job increment. The detour increment follows from 649. Twelve readings thus leave 62 checks.

Run **python3 -IBS ballast.py**. The predictions require nonzero projected shifts and resolved denominators. An independent listener must bound path and support changes, including position changes due to loading. The archive establishes the transfer comparisons. It contains no housing displacement, absolute mass calibration or measurement of gravity.
