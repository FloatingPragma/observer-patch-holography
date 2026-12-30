# Does the common radar route have the same length on a work ruler?

**On the gravity blank, the radar ticks to B, C and D are in the ratio 1:2:3. The independently purchased work ranges from A are in the ratio 1:1.2392:1.3496.** Setting the scale at A–B fails to predict either farther endpoint on every tested mounting. The consecutive links along the route have nearly equal work lengths, which leaves a different interpretation of the radar counts open. [Test specified before the work survey](PLAN.md) · [Native books](books.json.gz) · [Common radar](../PLAN.md)

### 2a and 2b · Survey the same four stations

On each original gravity and optical flight, wait until A (…576065) has received the travelling job and its next issue would pay B (…152128). C is …364097 and D is …788032. The common radar measures departures on A’s local motor clock. On a separate copy leave the motor unfunded and place the single extra unit at A in laboratory custody. This keeps all initial tickets, masks, ready doors and the next issuing lane, and leaves every worker with at most one resident. No payment records a laboratory withdrawal. Compare the unfunded copy with four fresh copies. Each buyer in turn receives 96 grants in one batch. Allow all working stations to pay freely until clearance. The dates of these purchases are ordinals on the individual buyer and receiver books.

The gravity team's work ruler uses $C(i,j)$, the additional number of jobs issued by station $i$ when station $j$ is funded. Its squared range is $[C(i,i)+C(j,j)-C(i,j)-C(j,i)]/288$. The reader reconciles every working payment, including the marks and ordering on each bilateral contact, and accounts for every collected unit. The unfunded copy bought nothing. Returning the escrowed unit to A on that copy gave the original A→B payment. Each funded copy also got its unit back at A after the final price was recorded. The funded purchases had already changed the apparatus. [Gravity ruler](../../../../../../source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range/README.md) · [Reader](read.py)

| Original preparation | Collar | A–B, A–C, A–D | A–B, B–C, C–D | Units paid to collar per 96 |
|---|---|---|---|---:|
| Gravity, vacant C source | 14 and 18 | 196, 301, 357 | 196, 193, 191 | 0 |
| Gravity, C source directly funded | 14 and 18 | 196, 300, 357 | 196, 193, 191 | 0 |
| Gravity, donor-formed C source | 14 and 18 | 195, 302, 360 | 195, 194, 192 | 0 |
| Optical, either 1940 circulation | 3 | 193, 298, 361 | 193, 193, 193 | 95 |
| Optical, either 1940 circulation | 4 | 195, 301, 369 | 195, 195, 196 | 94 |

Both distance columns give **squared work ranges multiplied by 288**. The C source in the gravity preparation is distinct from the third radar station C. On the gravity blank, the single training value 196 predicts 784 and 1,764 if the endpoint work ranges are proportional to half the routed radar intervals. The held values are 301 and 357. Even a separate scale on each preparation fails. The optical columns depend on the computational boundary. Every listed collar payment crossed an artificial edge and none went to a physical collector. The gravity columns agree across both widths with zero boundary payments.

### Does uncertainty within a motor tick explain the endpoint discrepancy?

Assume the motor has the same uniform physical period $P$ on the B- and D-mirror copies. A’s launch has the **same fractional phase** $s$ in a calibrated motor period on both copies, including at startup. Allow the two closing departures to have arbitrary phases $b$ and $d$ within their respective ticks. The observed differences between A's two departure readings are one and three motor receipts. Hence their physical durations are $T_B=(1+b-s)P$ and $T_D=(3+d-s)P$. For phases in $[0,1]$,

$$2T_D-3T_B=P[3(1-b)+2d+s]\ge0.$$

The lower bound $T_D/T_B\ge3/2$ is sharp at positive $T_B$. With half-open bins the ratio approaches $3/2$ as $s=d=0$ and $b$ approaches one. Even if an issue could coincide exactly with either adjoining tick, the weak bound suffices. Every measured endpoint pair satisfies $4d_{AD}^2<9d_{AB}^2$. Consequently travel at a common speed **directly across those two work ranges**, plus the same nonnegative total handling time on each round trip, cannot fit the readings. Adding that common wait can only reduce the predicted ratio toward one. The experiment measures receipts; uniform periods, shared launch phase and equal handling are distinct physical assumptions. Different launch phases, endpoint-specific waits or travel along the registered route can change the comparison.

**What if the radar times a bent path?** A retrospective comparison uses the sum of the individual link lengths instead of the straight endpoint reading. Relative to A–B on the gravity blank, the resulting three path lengths are 1, 1.9923 and 2.9795. Normalizing each preparation to its own adjacent link gives 1, 2 and 3 on the narrow optical collar and 1, 2 and 3.0026 on the wider one. All individual consecutive links on these five preparations fall within 1.29% of the gravity blank’s adjacent work length. The near agreement concerns grant purchases on consecutive contacts. It supplies neither a propagation speed nor a calibration of proper time. A longer independent survey and a free probe using a different path could distinguish a metric length from a per-contact delay.

Run `python3 -IBS read.py` for the independent reconstruction and `python3 -IB acquire.py` to reacquire ten source-and-width cuts, 40 purchases and ten unfunded controls.
