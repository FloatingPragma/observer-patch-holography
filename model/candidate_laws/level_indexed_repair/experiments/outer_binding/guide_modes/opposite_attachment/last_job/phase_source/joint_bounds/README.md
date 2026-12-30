# How far apart must the two return-time ratios be?

**The 356 return has the larger science/reference duration ratio in every allowed calendar. The greatest guaranteed lower bound on the difference is zero.** This remains true when both preparations share exactly the same clock rates and phase and both reference flights take exactly 16 periods at 195. Joining the clocks does improve the far upper bound on 356.

| Short setting | Bins at 195, science / reference | Bins at 240, science / reference | Exact open interval for the elapsed ratio |
| --- | ---: | ---: | --- |
| 356 source grants | 14 / 16 | 10 / 12 | (13/16, 11/12) |
| 358 source grants | 12 / 16 | 9 / 12 | (11/16, 13/16) |

The ratio divides two elapsed intervals starting at 195's first science receipt from 240. The second science receipt is from 242, the reference receipt from 152. Each arrival causes a purchased notice. The last relevant partner tick reached 195 before the arrival, and the notice reached 240 before its next tick. The inference assumes each observer's clock is uniform in a common affine time within that preparation. It uses no lane dates. At 356 the upper bound from 195 alone was 15/16. The start falls after 240's mark 0, science before mark 11 and the reference after mark 12. This tightens the upper bound to 11/12. [Clock instrument](../../reference/clock_transfer/README.md) · [Archived tickets](../clocks.json.gz)

## Two calendars arbitrarily close to the boundary

Use 195's period as the unit. Date its marks at integers and 240's marks at $4j/3+e$, with the same phase $0<e\le1/12$ on both preparations. Index both clocks from the last signed mark before the common starting receipt. The following dates fit every ticket.

| Source grants | Start | Second science receipt | Reference receipt | Science/reference |
| --- | ---: | ---: | ---: | ---: |
| 356 | $1-e$ | $14+e$ | $17-e$ | $(13+2e)/16$ |
| 358 | $2e$ | $13-e$ | $16+2e$ | $(13-3e)/16$ |

The difference is $5e/16$. The calendars include all handling, clock reports, relay payments and arrivals. They use the same phase on both preparations even though independent phases would be allowed. Setting $e=0$ would erase strict recorded order and is used only for the limit.

All four endpoints are sharp. For the far endpoint on 356, take 240's phase to be 1/6 and choose dates $(1/6+e,89/6-e,97/6+e)$. The ratio tends to 11/12. On 358 retain phase $e$ and choose $(1-e,12+2e,17-e)$, giving the 11/16 limit. Each preparation's admissible dates and affine clock parameters form a convex set because all order constraints are linear. Continuous variation therefore reaches every ratio between the two extremes.

Run `python3 -IBS read.py`. The reader matches every bilateral ticket, restores the uninstrumented books and dates 53 buyer marks, 40 partner marks and three arrivals. At 356 there are 788 dated or interpolated entries. At 358 there are 776. For each proposed family it verifies the strict order of every causally related pair of prescribed dates by propagation through the complete graph. Each difference is affine in $e$, so checking its nonnegative limit and its strictly positive value at 1/12 certifies the entire interval. At $e=1/1000$ the reader also executes the interpolation and checks every local step and every transfer individually. [Verifier](read.py) · [Original preparation](../README.md)
