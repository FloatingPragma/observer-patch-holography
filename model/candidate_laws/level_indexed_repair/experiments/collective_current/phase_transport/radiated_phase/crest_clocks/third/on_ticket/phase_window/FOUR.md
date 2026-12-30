# Four transfers share less than one pilot period

**The rate that times a guided trip cannot also date every payment on the short train as pure travel over its measured work length.** Even the largest time per work unit allowed by this comparison is too small to account for the eight longer trips. This test distinguishes the measurement protocols. It leaves open a common physical calibration with independently measured waits or a different identification of the travelling signal.

## A second measured exchange

On the [short prompt train](../README.md), F is 62737, R is 62742 and B is the buyer 62832. F counts receipts from 63112. R counts receipts from F. Assume constant periods on this history, allowing R its own period and origin. The following entries are the same on both windows. Each match uses the ordinal along its directed lane.

| Event | Local evidence |
|---|---|
| Both requests | F pays R at entries 47 and 59 after ticks 8 and 10. R receives them at its own ticks 8 and 10. |
| First reply | R receives tick 9 at entry 50, pays F at 52 and F receives at 53. |
| Additional outward payment | F pays B at 54. B receives at 54. This is the ninth F to B payment. |
| Additional return | B pays F at 55. F receives at 56. This is the tenth B to F payment. |
| Closing tick | F receives tick 10 at 57. |

B's incoming receipt precedes its outgoing payment. The argument needs only this order. It does not assume that B is echoing a tag. The [original timing test](README.md) left those two ordinary transfers unconstrained.

Write x for the average duration of the two requests and y for the duration of the first reply. Use F periods. R tick 9 is the arithmetic mean of R ticks 8 and 10, strictly later than 9 + x because both requests left after the corresponding F ticks. This midpoint follows for **any** affine R clock. After R tick 9 the first reply and both B payments of durations u and v arrive in succession before F tick 10. Consequently

    x + y + u + v < 1.

All intervening local waits consume more time. Their sizes are unnecessary for the strict bound. As a positive control, the reader dates every tagged transfer and both B payments at 1/8 period each, using the original 17 books on both windows. It checks every order again. Giving those same legs 1/4 each fails by the strict inequality. The earlier two examples for the tagged traffic alone remain valid in their stated domain.

## Independent work purchases

Fork after the reports and let the zero purchase and each 96-grant purchase settle on the full window. The [new bids](purchases.json.gz) at F, R and B reproduce the original timing words before purchase. Removing only ink gives the same direction words with and without tags on every purchase. Both windows give squared work lengths **193/288 for F–R and 2/3 for F–B**. These are the measurements on this train. The other laboratories used their own preparations.

Test one multiplicative conversion g in pilot periods per work unit. Assume comparable pilot units across the three instruments and that each pair's work reading applies to the indicated payments in both directions. Assign the whole [1950 return interval](../../echo/aperture/README.md) to route length times g. Compare [160's optical differences](../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/joint_calibration/README.md) using its short vacant reference. Allow less than half a mark of discrepancy for each recorded total. The individual periods and marks are observations. This rounding convention and the model of elapsed time are hypotheses.

| Comparisons included | Constraint on g, endpoints rounded |
|---|---|
| 16 optical settings and eight completed trips | 0.601875716 < g < 0.627281318 |
| Also the two tagged directions, with other transfers free | g < 0.610783918 |
| Also the two ordinary B payments | g < 0.305788573 |

The 24-period trip through 189 at measured length 39.044606 gives the binding lower endpoint. A single conversion applied to F–R alone predicts 1.005231 periods for the two directions at the optical rate 0.613979. The rounding allowance permits a smaller rate such as 0.61 if the other transfers are free. Across the entire interval compatible with the long trips, the two tagged directions leave **less than 0.014585 period** for both B payments and every intervening wait.

Charging both ordinary legs at that same rate requires a combined duration for the four legs of

    2g (√(193/288) + √(2/3)) > 1.968274 periods.

There is no overlap with the measured strict budget. The reader encloses each square root using integer arithmetic at 12 decimal places. The conclusion concerns this single conversion and these timing assumptions. The 1950 reading includes service, while an issue-to-receipt duration omits the wait before the issue. The next measurement should resolve that division on the same single-unit trip, or independently identify which collective mode the optical ruler times. A particle mass, physical limiting speed and gravitational stress do not follow from the discrepancy.

[Comparison design](LINK.md) · Run `python3 -IBS scale.py` for the comparison and `python -IB acquire.py` in the model environment for the paired purchases.
