# What can 170 rule out before timing six payments?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Keep the order of all payments. Leave the elapsed delays of the six being tested completely free. On the base purchase the other short-wait equations require 170’s ratio to lie **strictly between 5 and 8**. No nonnegative prices per partner and direction can give that reading. One additional unit at 75 admits a ratio of 4. The difference persists even though 170’s signed entries and reports from 131 through the last pulse agree.

[Exact verifier](limits.py) · [Integer certificates](limits.json.gz) · [Purchases and local records](REPORTS.md) · [A larger set of books](WITHHELD.md)

## The comparison

Use opening A, the base and three [single additions](THIRD.md). At 170 call the elapsed intervals between credits 20, 23 and 35 $G,H$. Compare the matched payments from these stops to credits 29, 31 and 46 at 131 and the three onward payments to credits 53, 58 and 79 at 96. The entire signed histories determine order, including paths through other books. All comparable intake closes in the eleven timing books must have strictly increasing dates. Assume positive affine conversions within each purchase.

The [short-wait hypothesis](WAITING.md#what-the-observers-compare) compares positive delays between closes, including handling, only for the same directed contact, issue position and list of zero or one later payers. Use the eleven books 46, 69, 71, 77, 96, 100, 131, 135, 168, 170 and 174. Compare three choices of payments to exclude from these equalities. Every exclusion keeps the payment and its order in the record. Withholding two directions removes all payments from 170 to 131 and from 131 to 96, keeping the reverse payments. Withholding six removes just the six specified transfers.

| Purchase | Two directions withheld | Six payments withheld | None withheld |
|---|---:|---:|---:|
| Base | $(40/13,39)$ | $(5,8)$ | $13/2$ |
| S33 and S54 | $(41/17,417/5)$ | $(339/64,44/5)$ | $13/2$ |
| S75 | $(342/115,7201/115)$ | $(18/5,3224/211)$ | $(149/30,347/37)$ |

These are **all possible values of $H/G$** under the corresponding hypotheses. Parentheses exclude both endpoints. A singleton gives the only possible ratio. Individual intervals in the table are projections, so membership here does not test a complete proposed calendar.

### Two identities behind the base interval

Write $T_u(i)$ for the time of observer $u$’s close at lifetime credit $i$, in comparable units. On the base with six payments withheld, elimination gives

$$
\begin{aligned}
H-5G &=3\big(T_{100}(101)-T_{100}(100)\big),\\
8G-H &=3\big(T_{71}(85)-T_{46}(126)+T_{46}(110)-T_{71}(70)\big).
\end{aligned}
$$

The first right side uses a single local separation at 100. The second sums two strictly ordered delays with opposite directions. Both are positive. Thus the reading at 170 is constrained even without assigning a common delay to any of the six tested payments.

In each purchase, the signed entries between the first two stops at 170 contain one of each of the six direction and partner combinations. Between the next two stops the multiplicities in increasing order are 2, 4, 4, 4, 5, 5. With nonnegative prices and a positive first gap, the ratio is a weighted mean of these multiplicities. **Even prices chosen anew on each purchase cannot exceed 5.** This rules them out for the six-payment exclusion on the base, S33 and S54. On S75 the ordinary count ratio 4 is allowed by this interval test. Prices on all the other gaps are untested by that statement.

## How accurately must the other delays repeat?

Taking 170’s receipt count or total signed entries as an affine clock gives $H=4G$. Keep just that ratio. Within each retained label let the delay vary. Let $E$ be the largest range of delays within any one label. The table gives the **infimum of $E/G$** consistent with the ratio and the full signed order.

| Purchase | Two directions withheld | Six payments withheld | None withheld |
|---|---:|---:|---:|
| Base | 0 | $12/4255$ | $539/42989$ |
| S33 and S54 | 0 | $19/8123$ | $58/6073$ |
| S75 | 0 | 0 | $322/52453$ |

Zero is attained. Every positive entry must be **strictly exceeded**. If each label instead has its own unknown centre and a common allowed absolute error about that centre, halve the table entries, since the midrange is optimal. For example on the base with six withheld, allowing all ranges to reach $0.28\%$ of $G$ still excludes 4. This comparison concerns total delay. It does not apportion the discrepancy between handling and travel.

## Why the endpoints are sharp

Run `python3 -IBS limits.py`. A linear optimization suggested the witnesses. The verifier uses integers and rational arithmetic and needs no solver.

* **Order.** Carry the last dated closes encountered on each path through the signed histories, joining the sets at receipts. At a dated close record its predecessors and restart that set with only this close. The resulting graph retains every order relation between dated closes by transitivity. Discard a direct edge only if another path already implies it.
* **Bounds on the ratio.** For an endpoint $p/m$, the certificate expresses $mH-pG$ as a positive sum of strictly ordered gaps modulo the retained delay equations. The verifier subtracts that sum and checks the zero remainder. The sign of $m$ determines the side. For a singleton it checks $2H-13G=0$ directly.
* **Bounds on the range.** The verifier checks an identity for $mE-aG-bH$ with $m>0$. Its right side sums positively weighted ordered gaps and terms of the form $E+d_j-d_i$ for delays of the same label. Each such term is nonnegative. At least one strictly ordered gap has positive weight. Substituting $H=4G$ gives the strict lower bound $(a+4b)/m$ on $E/G$.
* **Attainability in the limit.** Each endpoint includes integer dates in sorted observer and credit order. They satisfy all weak order inequalities, attain the stated value and obey the required equalities or range. For exact delays mix each endpoint with a small positive fraction of the [strict unit-delay example](THIRD.md#why-two-equalities-fail). Every strict comparison then holds. Continuity on the resulting segments gives every interior ratio. For a range bound first rescale the weak dates to $G=1,H=4$. Mix instead with a strict order assignment on that same slice. Fix the three ordered stops at 0, 1 and 5 and insert the other entries in a linear extension of the signed order. This assignment has finite delay range. Its mixing fraction can tend to zero without moving the ratio. Thus the strict bound can be approached as closely as desired.

The certificate keys `pair`, `six` and `all` correspond to the columns in that order. A trailing `4` indicates a range witness. Five-number terms encode two ordered closes and a weight. Nine-number terms encode two transfers and a weight. `limits.py` reconstructs the labels, verifies the order, and checks the arithmetic against the signed books.
