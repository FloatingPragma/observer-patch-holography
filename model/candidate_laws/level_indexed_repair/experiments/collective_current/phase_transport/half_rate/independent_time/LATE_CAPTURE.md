# Predicting the next eight marks and the bill after them

**2a and 2b · OW-03 and OW-30.** On a bounded Level 202 preparation, one conversion between local work and frequency fits both single launches and a double. Changing the launch time tests that conversion. The forecast gives all eight marks in **16 of 16** later trials but the price after them in **12 of 16**. Extending the prepared region by one ring recovers the four missing prices. The flight comparisons use named receipts.

[Three-buyer job](CAPTURE.md) · [Later records](capture_late.json.gz) · [Reader](late_capture.py) · [Shorter preparation](capture_23.json.gz) · [Longer preparation](capture_26.json.gz)

## One calibration

At U interleave incoming payments $P_i,S_i$. Write 1 when C also paid in that intake. The reference word is 1010. Subtract that word at the same payer ordinals. In the [original trials](TURN_PAIR.md) the contrast from one successful launch repeats every four marks and the contrast from two consecutive successful launches every two. The reference has zero contrast.

Take $T$ as the interval between successive P receipts. The [exterior test](OUTER_PAYERS.md) makes it repeat on the original launches under the stated repeatability of the exterior passages. For physical times in the new trials assume the same positive $T$ and the same position of the S mark within it. The two gaps need not be equal. Use the lowest positive frequencies of the repeating contrasts. Let $g$ be the measured saving on the [restored local job](CAPTURE.md), in grants, and $\epsilon$ the energy assigned to one grant. Calibrate on a single launch with $g=1$ and period $2T$. The fitted action and frequency rule are

$$
\alpha=\epsilon T/\pi,\qquad \omega=\epsilon g/\alpha=\pi g/T.
$$

A second single should have the same rate and the other phase. A double should give two grants and repeat in $T$. This is an effective comparison. The absolute value of $\epsilon$, the identification of $\alpha$ with $\hbar$, the physical duration of $T$ and the choice among continuous aliases are outside the measurement.

## Delayed launch test

Move X's trigger to receipt $3n$ for $n=5,6$, or use two triggers on consecutive dates ending at $n$. Keep the opening, buyers, chart, payment rules and price conversion fixed. For each of two placements and two priorities run all four plans and the reference. Forecasts for the original radius 25 were fixed before the new acquisition in the working session. The two changes of radius were forecast after seeing its misses.

On each trial trace X → H → V → Y → D → C → U. The first two payments are the launch. From each subsequent receipt take the named payment in the first outgoing group, matching each issue to its receipt by directed ordinal. The last four link ordinals for a launch at $3n$ are $n+2,n+1,n+2,n+2$. U gets the return beside $S_{n+1}$, including both returns in each double. This identifies a path. It supplies no elapsed interval from X's local trigger to U.

Start the eight readings at $P_{n+2}$. From each of the four P marks follow U → S → U → P → U. From $P_j$ the successive link ordinals are $j,j,j+1,j+1$ and the return is exactly $P_{j+1}$. This checks four round trips in U's own order. With the calibration above each takes $T$. The receipt that ends the last trip opens the purchase after the eight readings. The same history contains the pulse, the returns and the price.

| X trigger receipts | Eight marks at U | Stop | Forecast grants spent | Spent at radius 25 |
|---|---|---|---:|---:|
| 15 | 00110011 | P11 | 1 | 1 |
| 18 | 00110011 | P12 | 1 | 1 |
| 12 and 15 | 01010101 | P11 | 0 | 0 |
| 15 and 18 | 01010101 | P12 | 0 | 1 |

The start moves one P receipt later between the two single launches. At a common start their words differ by two marks. The reference gives 10101010 and spends two grants. The four mountings repeat a design. In each, P has the same signed prefix across plans at each fixed purchase mark.

## Control the prepared edge

The processing patches keep their collars of 28 and 32. Vary only the radius of the [prepared traffic](../../probe_run.py) within them. Every trigger path, all four return trips and every eight-mark prediction agree at all three radii. On copies at $P_9,P_{10},P_{11}$ all five plans have the predicted prices throughout. At $P_{12}$ the departures at radius 25 are confined to the grant at D. The single ending at 15 and both doubles each cost one more than forecast if tested there.

* **Radius 26.** The predicted recovery occurs. All 16 delayed trials match the final price too. Extending the prepared region supplies additional initial activity. No grant is added during free evolution.
* **Radius 23.** We predicted an earlier breakdown at $P_{11}$. This fails. The prices are the same as for 25 throughout these comparisons.

Thus the earlier phase pattern alone cannot certify the remaining work at the next stop. [Moving one grant at V](ADVANCE_PRICE.md) tests why D needs that extra grant while keeping U's record unchanged through the stop. A single observer clock and local work comparison fit these measurements over a bounded window. There is no independent timing in seconds or universal assignment of a particle's energy here.

Run `python3 -IBS late_capture.py` here, or `python3 -IB late_capture.py --repeat` for the native repetitions.
