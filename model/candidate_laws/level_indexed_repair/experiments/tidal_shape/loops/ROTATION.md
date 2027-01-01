# Three issue gaps from three pairs of arrivals

**2a and 2b · Bounded Level 202, seed 1477, q97, [B after 18 counts 57](SOURCE.md).**
Can 12 withhold all its dates? Its neighbours can recover the **sum** of three issue gaps if their clock units are comparable and each directed travel time repeats. Equal splitting would determine all six [later intervals](ANCHOR.md). The actual payment books allow unequal splitting as well.

## Read only the receivers

Use X = 27, Z = 25 and U = 5. Each row at Y = 12 starts with three units and two consecutive issues. Match each payment by directed ordinal. The numbers identify receipts on the respective books. Both issues in a row occur at the same receipt count at Y.

| Y just heard its receipt | First delivery | Second delivery | Issue gap in X units |
|---:|---|---|---|
| 226 | U225 | Z159 | a |
| 228 | X177 | U227 | b |
| 230 | Z161 | X180 | c |

Each receiver dates two arrivals. Subtract at each receiver first. Converted to X units their durations give

$$
 S=(U_{227}-U_{225})+(X_{180}-X_{177})-(Z_{161}-Z_{159})=a+b+c .
$$

To see this, replace each arrival by the launch plus its directed travel duration and the receiver's offset. Every delay and offset cancels. A unit for U could be transferred by two other matched payments between U and an already calibrated neighbour, given repeatable travel on that link. No absolute origin enters. A nonpositive sum would reject positive sequential gaps under these assumptions.

## Predict six comparisons

In the [four-link formula](../../../openRSI/switch/BYPASS.md#the-loop-formula) use Z161 and X180 as the reference pair. The gap needed is now c. With the notation there, add c to the two issue-date difference, the Z161 minus X180 difference and the negative of the route correction. This gives a duration in X units to compare against Y after a separate unit transfer. The formula carries the same net asymmetry error. No earlier Y issue date is needed.

If the gap spread is at most E, replacing c by S/3 costs at most 2E/3 since $3c-S=(c-a)+(c-b)$. Add one third of the three interval error bounds, the other timing errors and the net asymmetry bound. With only positivity, $0<c<S$. The three issue pairs use different outlets. Equal initial stock supplies no equality of their physical gaps.

## What the records leave open

The [exact check](rotation.py) uses the 241 books and the synthetic dates of the [delay control](ANCHOR.md). The three durations are 32, 40 and 60, so S is 12. Equal gaps give 28, 24, 24, 36, 32 and 32 for Y. Shift the reciprocal travel time between Y and Z by e, leaving every other observer's dates fixed. For $-4<e<4$ the earlier construction preserves the orders and gives gaps $(4-e,4,4+e)$. All six Y intervals increase by e. No change of local origins alters those differences.

This calculation identifies the missing timing comparison. The calibrated receiver durations and gap spread are still open. [A separate test at 5](PRICES.md) rules out fixed nonnegative entry prices under repeatable launch contrasts. Run **python3 -IBS rotation.py**.
