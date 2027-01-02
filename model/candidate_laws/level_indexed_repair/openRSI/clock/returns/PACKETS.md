# What can 21 and 38 learn from a delivered payment?

**2a and 2b · Bounded Level 202, seed 1486.** Both workers can read the excess bit reported by 19 from one identified incoming frame. At 38 it matters whether the frame is read before or after merging two counters. The same records rule out two ways of supplying the [free echo test](RADAR.md) with elapsed times. These tests use the actual payment identities and make no fit to a free echo.

## A mark both workers receive

Use the [four panels](UNEQUAL.md#the-events-to-compare), with 19 and 40 registered as readers. Write $K=42+2s$ and Z for the report at receipt K of 19 minus $K-2$. On the first 704 settings this agrees with [the separate reading at 23](../../phase_marks/FIVE.md#one-source-tag-and-six-local-marks). On the [other 288](MENU.md) use 19 directly.

Each worker counts its own receipts through admission of its one grant. Observer 21 then counts **33 further receipts**, observer 38 counts **32**. This selects local receipt $j=63+3s$ at both workers. On all 992 settings,

* 21 receives a payment from 8 carrying the marks of 19 and 40 in the pair $(K-1,K-2+Z)$. The very next entry at 21 pays 38.
* This payment, number $22+s$ on that directed contact, is the selected receipt at 38. It carries the same two marks. **They agree exactly when Z is one**, on 304 settings. On the remaining 688 the second mark is one lower.

Thus a single equality test at either worker reads the same bit without the shift, command or later report. This is one transferred comparison. It supplies no independent evidence for a pulse. At 38, applying the test to the two running maxima just after reception instead gives **656 wrong answers**. The [delivery rule](../../../service.c#L34-L58) takes maxima. It need not preserve which earlier count was carried on the last frame.

The [replay](packets.py) reconstructs the incoming marks from the signed contacts by matching directed occurrences. At each issue it copies the two latest marks. At each receipt it merges by maxima and, at a registered reader, updates its own count. All 201,792 archived sponsor reports agree. This uses the [delivered payload rule](../../../RULE.md#2b--what-the-two-readers-can-agree-on). The incoming frames at 21 and 38 are reconstructed. Their [expanded journals](../../../engine.py#L260-L353) do not contain a separate stream of those transient readings.

## An early test for per-contact clocks

Use a local clock adding an arbitrary nonnegative amount for each signed door. Allow separate prices per observer, setting and priority, independent origins and any positive unit conversion. Between two events count the entries after the first through the second. Compare only intervals with no grants inside.

At 8 put P equal to the interval between receipts **2 and 3 from 19**. In the proposed early fit this must be positive. The intervening entries are an issue to 3 and receipt from 19. The raw receipt clock already fails on the first two sends from 19 to 8. They have no intervening receipt at 19 but give a positive receipt interval at 8.

Now take three consecutive payments from 21 to 8 starting at $11+s$ on that directed link. The [reader](packets.py) verifies these counts on both priorities in every setting.

| Local interval | Second gap minus first, by signed multiplicities |
|---|---|
| Between issues at 21 | Zero. Each gap has two receipts from 8, one from 38 and one issue per door. |
| Between registrations at 8, ordinary priority | One more issue to 3, one more receipt from 19 and one more receipt from 3 |
| Between registrations at 8, reversed priority | One more issue to 3 and one more receipt from 19 |

Therefore the issue gaps agree and the registration gaps differ by **at least P**. With a fixed early total delay on 21 to 8 these are inconsistent. More generally, for the three proposed delays $d_i$ in 8's units,
$$
 d_3-2d_2+d_1\ge P,\qquad \max d_i-\min d_i\ge P/2 .
$$
Fixed issue and receipt offsets cancel. This extends the [earlier repeated-word comparison][alternate] to the calibration chain on these four panels and uses a separate positive local interval. It tests the extra assumption that the early delay transfers to all three selected flights. It does not infer their physical dates.

## A late test even with the two carried marks

Use the [tail comparison](TAIL_METER.md) on payments 49, 50 and 51 in each direction between 21 and 38. At either endpoint compare the ordered entries spanning 49 to 50 with those spanning 50 to 51, including the endpoints. The reader checks something stronger than equality of the [receipt counts](../../../experiments/tidal_shape/registration/CROSSINGS.md).

* Each event repeats six entries later with identical signed contact type and spendable balance. No grant intervenes.
* The local receipt count rises by three. Both carried marks rise by two, as do both running maxima. The three-sector clock therefore repeats its phase.

Any interval rule depending only on these local lists and invariant under these counter translations gives **equal consecutive gaps**. It may depend nonlinearly on the full ordered list within the gap, allow different sender and receiver rules and even know Z. On a positive linear tail the registered arrival as a function of issue time in proper units has derivative $Y/(Y+\delta)$ with $Y=F/b$ increasing. At least one direction has $\delta>0$ for positive separation. With constant registration within each late series, equal positive issue gaps must give **strictly increasing** arrival gaps there. This rules out the indicated clock family even on a single such preparation. Absolute readings, longer memory, varying registration or an independent oscillator change the test.

## How far back would a clock have to remember?

On the 160 [matched pairs](../../phase_marks/FIVE.md#what-distinguishes-a-bright-trial-from-its-control) changing only the first choice from read to blank, the entire signed books and local grants at 21 and 38 agree across each pair. The reconstructed incoming frames differ only at the following local receipt numbers, with $p=0$ at ordinary priority and 1 on reversal.

| Observer | Different incoming frames | Different running maxima |
|---|---|---|
| 21 | $j,j+1+p$ | $j,j+1$ ordinary, only $j$ reversed |
| 38 | $j$ | None |

Take only 50 and 51 in each direction. Their earliest endpoints have receipt count 147 at both workers. Form the product of the two registration intervals divided by the product of the two issue intervals. Origins and site units cancel. With stationary direct propagation and constant registration within each pair of flights this is one on a flat blank and strictly below one on a positive linear tail, by the same derivative test.

Suppose each worker dates each endpoint by its entire local signed history and grant record, plus the last w incoming frames and their maxima, with the same rule on both preparations. Even absolute counters and nonlinear functions are allowed. Up to separate positive affine changes of local units, the product is identical across the pair unless
$$
 w\ge147-(j+1+p)+1=84-3s-p.
$$
An interval reader that uses only frames within the interval and the preceding w receipts through its first endpoint faces the same bound. For unflipped priority these minima are 84, 75, 63 and 51 receipts at shifts 0, 3, 7 and 11. This is the exact width for a differing frame to enter at least one of the four earlier endpoint windows. It is a necessary condition for that reader to separate the preparations. A memory retaining the equality bit from j can distinguish them with a single bit. Neither remedy by itself supplies a proper duration.

Run **python3 -IBS packets.py** here. These are tests of calibration on existing records. The hypotheses connecting Z to the positive and blank profiles, the clocks, the direct flights and registration stability still need independent physical checks.

[alternate]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/ALTERNATING.md
