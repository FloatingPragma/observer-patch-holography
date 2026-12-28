# What does an independently funded observer learn at the shared cut?

Observer 564 receives the third enrolled mark at **entry 3980, receipt credit 1989** on both source placements. Grant it one additional unit there and observer 643 receives one additional payment from 564 on both. The amount is the same. On placement 11 this payment tells 643 for the first time which action observer 434 recorded. With the probe absent, that answer never reaches 643 before clearance. [Enrollment and controls](PLAN.md) · [Paid tickets and readings](readings.json)

**2a · The source and detector separately.** On bounded Level 202 opening 1501, match the original placements 10 and 11, including all three common source grants and the illumination at 26 and 144. Placement 10 grants one more unit to 0, and placement 11 grants it to 3. In the control neither home receives that grant. The unpowered trials on 10 and 11 reproduce the [original marked-cut journals](../README.md) at every home. In all three preparations 564 hears the same tickets for 724, 444 and 312 at its consecutive credits 1987, 1988 and 1989.

| During illumination | No switched source grant | Placement 10 | Placement 11 |
|---|---:|---:|---:|
| 564 → 643 payments without probe | 2 | 2 | 2 |
| 564 → 643 payments with probe | 3 | 3 | 3 |
| 643 heard either positive answer from 434 by clearance, without probe | Yes | Yes | No |
| Same reading with probe | Yes | Yes | Yes |

Subtract each unpowered count from its powered count. Then subtract the result on the no-switched-grant control. The source-dependent response is zero for all six directed payment counts on 564’s three contacts. For hearing 434’s report at 643, the corresponding differences are zero on 10 and one on 11. This second reading was examined after the added ticket identified its receiver. Reporter 434’s code says which local action it recorded; it can return an answer even with the switched grant absent.

**2b · Both ends of the added payment.** In every illuminated condition the additional ticket is (564, 2, 665). Observer 564 issued it at entry 3982, credit 1989. Observer 643 received it at entry 3970, credit 1984. The codes are 15 on 10 and the no-switched-grant control, and 23 on 11. Muting only reporter 434 preserves the payment, both dates and all three cut marks. The gated and credit-triggered no-switched-grant controls produce identical books. Remove the illumination and grant 564 its unit just after the common three-grant clearance, and the additional payment goes to **491**, at another local date.

This probe resolves a difference in access to a shared source report. The measured amount and the dates on the added payment agree. Testing a transverse distance, physical area or acceleration requires a calibration connecting those readings to the specified quantity on this preparation.

Run `python3 -I -S -B verify.py` to check both ends, the before-grant prefixes, subtractions and reporter controls. Run `python3 -I -B measure.py` to reproduce the [native books](books.json.gz).
