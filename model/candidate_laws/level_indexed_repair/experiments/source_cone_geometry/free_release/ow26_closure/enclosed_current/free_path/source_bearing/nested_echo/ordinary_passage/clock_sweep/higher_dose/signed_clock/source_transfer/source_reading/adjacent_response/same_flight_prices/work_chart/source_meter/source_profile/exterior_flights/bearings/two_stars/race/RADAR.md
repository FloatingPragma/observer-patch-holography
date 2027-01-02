# Which return brings news of the target?

**2a and 2b · OPH-09, OW-26 and OW-27 · bounded Level 202, seed 1477.** Before a probe is released, five exterior readers can predict its first contact at 16 and which reply brings news of that visit. On one source allocation the report comes back on the first receipt. On the other it comes back on the second, from a different direction. This happens at both launchers. The extra delay survives subtraction of every wait at 16. The launcher's own record alone does not reveal the difference.

[Signed probes and work bids](radar.json.gz) · [Exact comparison](radar.py) · [Native acquisition](radar_native.py) · [Test of fixed travel and handling](TURNS.md)

## A prediction from exterior readings

Use level-indexed repair v0.1 and [the three earlier openings](../README.md). From the quiet preparation grant 97 to 5. Use the weak exposure at 9 and 18, releasing the payment at 18 after its first receipt, then one at 0. At 5, 12, 25, 35 and 27 respectively use A = (3,3,0,0,0), B = (4,1,1,0,0) or the [routed replacement](../../../README.md) C = (4,0,1,0,1). A and B have the same total and first moment along the three source sites. Settle the opening. Use separate copies for each launcher **before** any alternating grants at 7 and 20.

Read the [signed boundary currents and first exit queries](../../../../README.md) at 0, 14, 27, 10 and 42. They recover the three admissions on A and B. The replay uses that result with the earlier contact and payment records to calculate successive issues on a single grant. It assigns C the A prediction as a control. The launcher choices came from tracing paths on those earlier records. The dates and contacts below were specified before acquiring the new probes. The checks use both service orders. They test deterministic consequences of the enrolled preparation.

| Launch | Opening | Arrival at 16 | First acknowledgment | First return through 16 | Transfers to arrival and return |
|---|---|---|---|---|---|
| 81, credit 22, entry 45 to 108 | A or C | 82 from 7 | 23 | 23 from 108 | 25, 34 |
| Same | B | 83 from 33 | 23 | 24 from 54 | 31, 40 |
| 33, credit 50, entry 101 to 52 | A or C | 82 from 7 | 51 | 51 from 52 | 21, 26 |
| Same | B | 83 from 33 | 51 | 52 from 16 | 21, 24 |

Match each issue with the corresponding receipt on that directed contact. The one mobile grant makes a single chain. Every predicted path agrees through its end at 118. Neither probe visits 5, 12 or 25 before the marked answer. The transfer counts identify events in the chain. With 33 paying, **24 transfers give the later answer and 26 the earlier one** on the launcher's clock.

## How to distinguish a stale report

Observer 20 starts at credit 17. Use its next receipt as a common mark. The grant passes through 37 at credit 15, then 20 at 18, then 37 at 16. There is just one visit to 20. The first acknowledgment at either launcher already reports 20 at 18 on all three openings.

Write $M_{a,b}(i)$ for the latest credit of $b$ known at receipt $i$ of $a$. Count unknown as zero. Let $u$ be the launcher. At its receipt $i$, compare

$$
  M_{37,20}\big(M_{16,37}(M_{u,16}(i))\big).
$$

Take the first value at least 18. The registering apparatus uses one even and one odd home. Separate passive registrations on matched copies give each term. The reader independently reconstructs all reports using only local order and bilateral tickets. The native check verifies unchanged ordinary histories and funding under each registration.

| Reading at the launcher or computed from the shared books | Before issue | First receipt | Second receipt |
|---|---:|---:|---:|
| Latest 20, all openings | 16 | 18 | 18 |
| Latest 16, all openings | 81 | 82 | 84 |
| Latest 20 through 37 and 16, A and C | 16 | 18 | 18 |
| Latest 20 through 37 and 16, B | 16 | 16 | 18 |

On B the 82nd receipt at 16 predates launch. Calling it fresh gives the wrong result at **both** launchers. Even the complete ordinary words of the launcher, 16, 20 and 37 agree individually across openings after the grant clears. The launcher's reports of 16 and 20 also match. The distinguishing information is in the comparison with 16's reports of 37. The rule uses the same mark on every trial.

## What survives a change of clock

Let $L$ denote issue, $F$ the first acknowledgment and $R$ the first return carrying the mark through 16. On A and C, $R=F$. On B, $F$ strictly precedes the first visit to 16, and the visit strictly precedes $R$. These statements come from the matched tickets. Let $W$ count all handling at 16 for this pulse up to $R$, expressed on a compatible time scale. On B even the entire span from the first arrival at 16 to its final issue before $R$ lies strictly inside the interval from $F$ to $R$. Thus, for **every** strictly increasing dating of the events consistent with the tickets,

$$
 \frac{R-F-W}{P}\quad
 \begin{cases}
 \le 0 & \text{on A and C},\\
 > 0 & \text{on B}.
 \end{cases}
$$

Here $P$ can be any positive earlier interval on that launcher's clock, for example its last completed receipt interval before launch. No rate or origin has to transfer between trials. The raw marked times from launch are one and two receipt ticks. The inequality after subtracting handling concerns the **excess over the first acknowledgment**. Absolute durations between runs require a calibration. A fixed increasing dating of the identical launcher prefixes does make the unadjusted marked exchange on B longer by exactly the interval between the first two receipts.

The same implication applies [after twenty pairs](SIGHT.md) with 7 launching and 18 as target. On 7's receipts 141 and 142 the reports of 18 are (103,106) when 33 paid, (105,106) when 52 paid. The first report of at least 104 is therefore late in the former case, already present in the latter. In the former, 18 first receives after 141. Subtracting handling at 18 gives the same sign test with $P=X_{140}-X_{139}$. These are earlier measurements on a different exposure.

## An angle on the actual arrival and answer

On copies stopped at each arrival and each marked answer give 2,880 units to each of the four buyers in separate continuations. A blank continuation recovers the unperturbed probe. Use the [three radial work comparisons](../sky/RADIAL.md) to predict the three remaining squared distances. Check them against the withheld cross purchases. All 36 residuals are at most 5 counts in 8,640, inside the 12-count tolerance. For the two contacts in each comparison use the cosine law with the radial lengths and the measured chord.

| Direction relative to a fixed contact | A and C | B | B predicted from the three radial comparisons |
|---|---:|---:|---:|
| At 16 relative to 7, launched by 81 | 0° | 75.28368° | 75.27335° |
| At 16 relative to 7, launched by 33 | 0° | 75.28243° | 75.29276° |
| At 81 relative to 108, marked answer | 0° | 75.46461° | 75.48519° |
| At 33 relative to 52, marked answer | 0° | 75.63670° | 75.66236° |

Zero means the same contact. These are finite work angles. The decimals give replay precision. There is no experimental error estimate for a proper angular ruler. At each launcher even the three radial readings agree across all three openings. A change in which contact carries fresh information suffices for the angle change.

## Limits and replay

The preparation selects a shared direction and an extra receipt. Routes and handling at other stations can still explain this reading. [Adding a third launcher](TURNS.md) tests that explanation under a specific clock transfer. Identifying a gravitational response requires an independent relation between this source, the propagation or free motion of a physical probe, and calibrated proper readings.

Run `python3 -IBS radar.py` for the exact replay. In the native environment `python -IB radar_native.py` repeats the passive registrations, single grants and work bids on both service orders.
