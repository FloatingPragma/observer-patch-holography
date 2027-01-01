# Who paid 96 on receipt 92?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** On ten of the [198 purchases](../MENU.md), a single entry of observer 96 separates two readings. It tells 131 what 170 records at receipt 44. Under a transfer of earlier round trips it also predicts whether 131’s wait from 57 to 58 lasts two rounds or three. The first answer has a [direct registration](../meet.json.gz). The second still needs an independent duration measurement.

## The test at receipt 57 of 131

Use lifetime receipt numbers and match the [resident intake closes](../../../../README.md#which-comparisons-are-available). On these ten books 96[92] pays into 131[57]. Check who paid 96 on that last receipt. For a live test 96 could forward one bit on its payment. Here we join the two signed records after disclosure. The mark at 170 is the latest receipt count of 131 delivered there.

| Extra buyers on A or C | Sender at 96[92] | Mark at 170[44] | First reply $h$ at 131 | Predicted $[57,58]_{131}/[24,28]_{131}$ |
|---|---:|---:|---:|---:|
| 12 and 50 | 131 | 57 | 56 | $3/4$ |
| 14 and 50 or 5 and 50 | 69 | 54 | 55 | $1/2$ |
| 0 and 50 or 25 and 50 | 69 | 54 | 56 | $1/2$ |

Within each opening, **131 has identical signed entries and identical reports from 170 through receipt 57 on 0, 12 and 25 with 50**. Even retaining the whole of this information cannot distinguish the answers. The extra bit from 96 suffices. The [earlier comparison](../ECHO.md) using 170’s mark at 131[55] separates 12 from 14 but misses this control.

The comparison at 170[44] lies outside the matched past of 131[57] throughout. When its mark is 57, the payment after 131[57] reaches that very receipt. In the other eight books the two events are unordered and the mark is still 54. Thus the bit can predict an entry outside 131’s available history. It need not precede that entry on a shared time axis.

**Scope.** We selected the paths after seeing the records. The replay withholds the later paths from the calibration equations. Of 198 books, 110 contain the exact early reference paths below and ten also have the 43 signed comparisons. These ten are the domain of this test. Applying the bit outside it has a direct control. Across all 198, when 96 hears from 69 the mark is 54 in 27 cases and 57 in 83. The mark is 57 in all 60 cases with sender 131 and all 28 with sender 71. These are finite counts for the specified menu. Other calibration paths may work on more books.

## Calibrate before the later paths

All closes used in this calculation lie strictly in the matched past of 131[53]. Use separate local origins and positive constant conversions into comparable units within each trial. On the selected early arrows assume positive repeatable directed delays $d_{uv}$ from intake close to intake close. A delay includes waiting to issue, flight and handling at the receiver. No numerical delay or universal rate is given.

Write $r_{uv}=d_{uv}+d_{vu}$ and $R=r_{96,131}$. Two pairs of returns at 96 establish $r_{96,71}=R=r_{96,69}$.

| Start at 96 | Alternative middle closes | End at 96 |
|---:|---|---:|
| 51 | 71[70] or 131[28] | 53 |
| 58 | 71[78] or 69[63] | 60 |

The following four returns then measure $[45,51]_{96}=4R$.

$$
96[45]\to71[61]\to96[46]\to69[51]\to96[48]
\to131[25]\to96[49]\to69[54]\to96[51].
$$

The two ends also pay 131[24] and 131[28]. Subtraction gives the local reference $[24,28]_{131}=4R$.

Now combine the 43 early arrows listed in [the replay](check.py). For each $(a,b,n)$ add $n(t_b-t_a)$, where $a,b$ are named closes. The integer coefficients sum to zero at every close. On grouping by ordered contact the only nonzero sums are $+1$ in each direction on 170–135, 135–174, 170–215 and 215–264, and $-4$ in each direction on 96–131. Therefore

$$
r_{170,135}+r_{135,174}+r_{170,215}+r_{215,264}=4R.
$$

This calibrates a sum of two nested return trips. The proof uses no equipment at a common time and no service index. Linear optimization found the signed list after we chose the target routes. The replay checks the integer sums and every named match.

## What has to carry over?

Reserve the following disjoint set of arrows. At 170 two successive trips take this route, with $j=45$ on 12 with 50 and $j=44$ otherwise.

$$
170[43]\to135[54]\to174[35]\to135[56]\to170[j]
\to215[24]\to264[16]\to215[25]\to170[46].
$$

Both ends pay 131, into $h$ and 58 respectively. The part from $h$ to 57 follows one of two shorter routes.

* When 96 receives from 131, use $131[h]\to96[92]\to131[57]$. Set $p=1$.
* When 96 receives from 69, use $131[h]\to96[91]\to69[97]\to96[92]\to131[57]$. Set $p=2$.

If the earlier delays carry over, the long route takes $4R$, the two endpoint deliveries have equal delays and the shorter route takes $pR$. Subtracting gives $[57,58]_{131}=(4-p)R$. The ten books verify the routes. No occurrence of the later duration enters the earlier calibration.

**A weaker transfer suffices.** Let $Q=[43,46]_{170}$, $P=[h,57]_{131}$ and $T=[57,58]_{131}$ in comparable units. Let $a,b$ denote the two later delays from 170 to 131 in order. Direct subtraction gives

$$
T-(4-p)R=(Q-4R)+(b-a)-(P-pR).
$$

Only this combined error matters for the prediction. If each term has magnitude at most $R/8$, the two bands for $T/[24,28]_{131}$ widen by at most $3/32$ each and remain disjoint. An independent clock at 131 can test this without measuring one-way flight times. To locate a discrepancy, compare the two return sums at 170 and 131 and the difference of endpoint delays. Variable handling alone can change the answer. Flight and handling remain [separate questions](../../../flight/README.md).

Run `python3 -IBS check.py` from this directory. The [eight-reader comparison](../outer/README.md) reaches the two original ratios while omitting the 131–170 timing equations.
