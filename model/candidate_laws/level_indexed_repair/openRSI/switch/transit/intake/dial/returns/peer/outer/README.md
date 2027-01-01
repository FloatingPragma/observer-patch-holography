# Can 96 check both returns without a time from 170?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Yes, conditionally. On the two [C purchases](../MENU.md) compare the [returns at 131](../ECHO.md) using another neighbour, 96. Omit every timing equation between 131 and 170. Eight resident books suffice to recover both ratios. The original payments remain in place. The two proofs share the same histories and the same kind of delay assumption.

Match [resident intake closes](../../../../README.md#which-comparisons-are-available) by payment ordinal. Within each purchase allow a different positive delay for each directed contact, repeated on the selected arrows. Assume constant positive conversions of local units and fixed offsets that make these comparisons consistent. No delay or conversion transfers between purchases. Delay includes handling.

At 131 compare $A=[24,28]$, $E=[54,h]$ and $T=[57,58]$, numbering lifetime receipts. All three intervals are between intake closes.

| Extra buyers on C | $h$ | $j$ at 96 | $E/A$ | $T/E$ | $T/A$ |
|---|---:|---:|---:|---:|---:|
| 12 and 50 | 56 | 92 | 1/4 | 3 | 3/4 |
| 14 and 50 | 55 | 91 | 1/4 | 2 | 1/2 |

## What two clocks can test

96[45] pays into 131[24]. The round 96[51] → 131[28] → 96[53] gives the reference $r=[51,53]_{96}$. The two later comparisons use 96[89] → 131[54] and 131[$h$] → 96[$j$], then 96[92] → 131[57] and 131[58] → 96[95]. These are two pairs of matched transfers. The intervening activity at 131 need not be an immediate reply to 96.

Subtract equal incoming delays for the first line and the reference round for the next two. In comparable units,

$$
 A=[45,51]_{96},\qquad E=[89,j]_{96}-r,\qquad T=[92,95]_{96}-r .
$$

Divide the last two expressions by the first. Each observer can compute the two fractions on its own clock. This comparison needs only repeatability on the two directions between 96 and 131. The numerical predictions in the table use further records.

**A clock that fails.** Let 96 assign the same duration to every receipt. On C/14-50 it gets $[89,91]_{96}=r$, forcing $E=0$ despite the two distinct closes at 131. On C/12-50 it gets $E=T$ in conflict with the table. No shift or positive change of unit at 96 repairs either failure under the stated premises.

## Why the numbers follow

Use 27, 44, 69, 96, 98, 131, 133 and 168. Each row in [the signed sums](sums.csv) gives the extra buyer alongside 50, an arrow $u[i]$ → $v[j]$ and two integer weights. Multiply each arrival date minus departure date by the indicated weight and add. The total weight on every ordered contact vanishes separately. Collecting coefficients at the endpoints leaves

* $4E-A$ from the early column using only 27, 44, 69, 96, 98 and 131,
* $2(T-fE)$ from the late column using all eight readers, with $f=3$ or $2$ in table order.

Both expressions therefore vanish. The [replay](check.py) checks each arrow and coefficient exactly. The sums were found after inspecting these purchases. They include payments after 131[58], so this is a retrospective check. The [service count](../../chain/README.md) separately supplies a feasible assignment. The cancellations require no equality of delays between different contacts.

**Tolerance.** Suppose the spread of delay on each directed contact in the late sum is at most $\epsilon E$. Subtract its midpoint. The absolute weights sum to 124 in either book, so $|T/E-f|\le31\epsilon$. With an additional absolute ratio error at most $\delta$ per purchase the predictions remain disjoint if $62\epsilon+2\delta<1$.

## Why seven resident books cannot force the ratio

Allow all resident comparison arrows among chosen readers except those between 131 and 170. Form the undirected graph of these arrows on individual closes. A connected component can be shifted slightly in time while leaving every selected delay unchanged. The finite strict local and payment orders still hold for a sufficiently small shift. If 131[58] and 131[57] are disconnected, shifting the former component changes $T$ by the shift and $E$ by zero or by plus or minus the shift. Since $T/E$ is 2 or 3 at the feasible assignment, the ratio changes.

Any connecting path must start 131[58] — 96[95] — 131[59] — 168[39]. Its reader set is connected by selected contacts. Starting with these three readers, add any neighbouring resident one at a time, deduplicating sets. The replay checks 1, 4, 14, 45 and 139 connected sets of sizes three through seven on each purchase. None connects the two stops. This lower bound concerns inference from the specified repeatable delays and strict orders. An independent clock at 96 could perform the shorter test above directly.

Run `python3 -IBS check.py` here. The measured inputs are signed books. Testing their physical durations still requires independent timing or a theorem establishing the delay premise. Neither a signal flight time nor a gravitational response follows from these sums.
