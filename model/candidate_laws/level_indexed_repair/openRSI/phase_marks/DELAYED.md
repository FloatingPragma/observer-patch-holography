# A purchase invisible to the other seven observers

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Moving one grant at 23 leaves all eight ordered contact books and every other observer's full journal unchanged. Yet on a stopped copy the same request sends a payment to 10 in one preparation and fails in the other. Even the two complete sponsor journals together fail to determine this answer once the later grant is allowed.

[Native acquisition and check](delayed.py) · [Records](delayed.json.gz) · [Two-sponsor prediction](SPONSORS.md) · [Mounted service](BEAM.md) · [Threshold preparation](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/THRESHOLDS.md)

## The paired experiment

Use the [two-reading preparation](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TWO_READINGS.md) with zero shift, direct route, gap one at 10 and threshold 114 at 8. Keep 19 and 40 registered with each other. Change only the threshold for the extra unit at 23 from **118 to 121**. A threshold is a count of 23's own receipts. The unit is admitted after the intake containing that count. The later threshold was selected after inspecting a wider grid in the fitted chart. The comparisons below use native runs under both priorities and both service traversals.

At 23, count 78 receipts from 40. Take the following payment burst, stopping before another receipt. Read $W$ as in [BEAM](BEAM.md#23s-own-measurement), receipts plus granted units minus payments. On a separate copy at this cut give 23 one mounted permission with no additional grant. End this copy immediately after the attempt.

| At 23, gap one | Early grant | Late grant |
|---|---:|---:|
| Threshold | 118 | 121 |
| Local entries completed when the grant is admitted | 238 | 242 |
| Receipts and payments at the marked stop | 120 and 121 | 120 and 121 |
| Granted units through that stop | 2 | 1 |
| $W$ | 1 | 0 |
| On the copy with permission | 23 pays 10 | Refused |

The passive records explain the result. At entry 238 there have been 120 receipts and 118 payments. Add one earlier grant. The two arms have four or three spendable units after the early grant decision. The [ordinary visit](../../service.c#L88-L115) can send at most three. Both send to 10, 38 and 40 in that order, ending at entry 241. The next entry is receipt 121, from 40. The late arm now gets its grant. The available balances and next doors agree again before either arm can pay in the next ordinary visit.

The [mounted request](../../service.c#L126-L149) tests exactly the intervening difference. On the early copy, 23's next payment is its 122nd, recorded as receipt 62 at 10. On the late copy the request returns refusal code 8 and appends nothing. The two copies have identical signed prefixes at all eight sites just before the request. With one request per setting and the two priorities, the gap-one tests give two successes and two refusals.

## What the passive observers can compare

In the absence of the extra permission, the **entire signed words of all eight observers agree** through clearance. The expanded journals of 19, 8, 21, 38, 10, 3 and 40 agree entry for entry. At 23 the sole difference is the extra grant recorded with version 239 or 243. The three spending tests at 19 agree. At 40, receipts 41 and 42 both report 38. At 19, receipt 42 reports 41. Thus both [sponsor bits](SPONSORS.md#the-matched-events) are one even on the late arm where $W=0$. This is a counterexample to extending $W=EZ$ beyond the specified panels.

**Control.** Change the six-unit instruction to give gap three at 10. Now the early and late bursts have lengths three and two. The full signed words at 23 and 40 differ between the arms under each priority. All four mounted requests are refused.

Equality of the passive records available to the other seven observers therefore does not survive every additional intervention. There is a local difference at 23 even before the intervention. Any model predicting the mounted response must retain information equivalent to that difference or enlarge the accessible records. The counts supply no probabilities for the choice of preparation.

## A two-setting source test

Let $L$ be any real prediction computed from the full passive signed histories, the seven unchanged journals and the common spending tests. It can use arbitrary joint functions, including coherent propagation inferred entirely from those inputs. If $|L-C-\lambda W|\le\epsilon$ on both gap-one preparations with the same baseline $C$, subtraction gives $|\lambda|\le2\epsilon$. The midpoint attains this bound. A source calibrated from 23's actual grant history is outside this restriction.

At the arrival from 8 on 19's receipt 42, compare [independently calibrated absorbing pressure](BEAM.md#a-source-comparison-independent-of-a-gravity-fit) on matched copies without the mounted request. Write $p=P/\omega^2$ using an independent frequency reference. Keep the detector response, frame, phase profile, direction, background and propagation calibration fixed. Let $D$ subtract late from early. A contribution determined by the unchanged inputs gives $Dp=0$. An uncompensated contribution $\lambda W$ gives $Dp=\lambda$. A difference above twice the per-reading absolute error resolves a positive difference. The extra grant and its delivery could themselves supply stress, and a varying transmission or detector response could mimic it. A difference alone cannot assign the source uniquely.

With the common collinear null stress, Einstein coupling and free-triad assumptions of the [tidal comparison](SPONSORS.md#a-tidal-prediction-on-the-same-copies), and other contributions matched, the corresponding prediction is
$$
 D\left(-\operatorname{tr}K_{\rm tidal}/\omega^2\right)=\kappa Dp.
$$
The mounted transfer measures the available issue directly. The pressure, pilot frequency and free-triad readings remain open.

## Replay

Run `python3 -IBS delayed.py` here. With simulator dependencies run `python3 -IB delayed.py --reacquire` for both service traversals and the comparison of full native journals by value. The archive contains eight passive settings and eight stopped copies. For each passive run it retains the preparation, grants, signed books, sponsor reports and journal digests, and the three spending tests. For each request it retains the grants admitted so far, all eight signed prefixes, response code, paired ticket if successful and the new entries. Its decompressed SHA-256 is `826831b5f8f8bd7679b39de27bad07aad614a97def8c9fe8fbb5a3b97069a541`.
