# What six readings at 69 predict about 96

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Observer 170 identifies all 138 complete triples of onward transfers and all ten failures among 148 matched purchases. The second forecast only partly holds. With all forward timing equations withheld, delays elsewhere force both predicted ratios on 112 of 126 eligible trials. **All 126 still give a test of elapsed time.** Six readings on 69's clock would predict the fraction of the span at which 96 makes its middle reading.

[Native records](addition.json.gz) · [Acquisition](addition.py) · [Exact checks](route.py) · [Earlier four purchases](WITHHELD.md)

## First forecast, from 170 alone

Take [menu S](REPORTS.md#what-each-observer-has) on opening A after 18[57]. Add one unit at 54 to every purchase. Call this menu F. F40 includes an addition at 40, F54 gives two at 54. F base repeats S54 and F33 repeats D54. The replay checks those signed records against the earlier archives. The two forecasts were fixed before acquiring F. The correction and local tests below were found afterwards.

Register 170 with 131, 96 with 131 and 96 with 69 on separate native runs in both traversal orders. All six runs per purchase give identical signed records. Both orders also agree on each registered report. A mark records the highest peer credit delivered so far. Check payment identity separately by ordinal along the directed contact.

Apply the [three matching conditions](ELEVEN.md#the-observer-comparison) to the second, third and eighth receipts at 170 from 135 and the first, second and sixth receipts at 131 from 170. Of 161 trials, 13 lack at least one match and remain unscored. On all 148 matches each selected receipt at 170 is followed immediately by an issue to 131. At 170 take the first subsequent receipt from 131 after each issue. Check on disclosure that each is the first payment back after the corresponding receipt at 131.

For the three lifetime credits at return take the second interval divided by the first. The [earlier rule](PAID.md) predicts that the ratio is $13/2$ exactly when each of the three receipts at 131 leads on its first issue to a receipt closing an intake at 96.

| Return ratio at 170 | All three qualify | At least one fails |
|---:|---:|---:|
| $13/2$ | 138 | 0 |
| $11/2$ | 0 | 5 |
| $4$ | 0 | 2 |
| $11/4$ | 0 | 2 |
| $7$ | 0 | 1 |

This prediction uses observed counts. Its domain is checked on disclosure. It needs no identification of credits with elapsed time.

## Second forecast, without timing the forward payments

Of the 138, twelve lack the nine specified transfers between the following closes. These are F42, 44, 50, 65, 67, 92, 94, 127, 129, 139, 166 and 172. On the remaining 126 every receiver's peer mark at the indicated close equals the corresponding sender's credit.

| Observer | First | Middle | Last | How the three payments reach the next closes |
|---:|---:|---:|---:|---|
| 170 | 20 | 23 | 35 | First issue to 131 each time, closing the intake |
| 131 | 29 | 31 | 46 | First issue to 96 each time, closing the intake |
| 96 | 53 | 58 | 79 | First issue to 69 followed there by 98, then two third issues closing the intakes |
| 69 | 59 | 62 | 84 | End of comparison |

Keep the [sixteen books and short waits](WITHHELD.md#what-is-withheld). Keep all signed order. Remove **every** delay equation on 170 → 131, 131 → 96 and 96 → 69, retaining the reverse directions. On the remaining contacts consider the first three issues before another receipt, with zero or one subsequent payer in the receiving intake. Assume positive, equal times between closes for a common direction, issue position and list of subsequent payers. Use positive affine conversions of local readings within each purchase. No delay or conversion must repeat across purchases.

Write $(a,b)$ for the two elapsed intervals at 96 and $(c,d)$ for those at 69 in comparable units. We predicted that the [adjusted longest paths](ELEVEN.md#what-the-timing-assumption-buys) would give feasible dates and that the equations would force $(a,b)=(c,d)$ with $b/a=13/2$. **Feasibility passed on all 126.** The assignment gives intervals 4 and 26 at each of the four observers, unit delays on retained payments and a strict extension over all signed dependencies. It is one mathematical assignment. The stronger implication failed on 14 trials.

| F additions | Count | What follows in addition to $a+b=c+d$ | Independent intervals |
|---|---:|---|---:|
| All others in the 126 | 112 | $a=c$, both ratios $13/2$ | 1 |
| 102, 137 | 2 | $a=c$, common ratio free | 2 |
| 23, 38, 61, 88, 90, 123, 160, 205, 217 | 9 | $b/a=13/2$, ratio at 69 free | 2 |
| 73 | 1 | $d/c=13/2$, ratio at 96 free | 2 |
| 40, 63 | 2 | Both ratios independently free | 3 |

The replay subtracts delays within each retained class and reduces the four intervals modulo these equations over the rationals. The last column is their rank after reduction. Small variations in the null space preserve the strict inequalities at the exhibited assignment. Freedom here is local. Even on F40 and F63 **the total spans must agree**.

## A local correction for the middle reading

At 69 write $[i,j]$ for elapsed time on its own clock between lifetime credits $i,j$. Thus $c=[59,62]$ and $d=[62,84]$. Inspect the next signed entry after 70.

* If 70 closes the intake, set $\delta=[62,64]-[70,73]$. This covers 123 trials and every exception.
* On F164, F209 and F211 a receipt from 98 follows 70. Use $\delta=0$. The equations already force equal pairs here.

On **all 126**, reduction of $a-c$ and $d-b$ gives exactly this local difference. Consequently

$$
(a,b)=(c+\delta,d-\delta),\qquad
\frac{a}{a+b}=\frac{c+\delta}{c+d}.
$$

The second comparison needs neither a common origin nor a relative unit. For example on F40 the equations allow the two middle fractions to vary independently at a fixed total. After 69 measures its six dates, only one value for the fraction at 96 remains.

| Candidate local reading | At 69, predicted fraction for 96 | At 96, direct fraction |
|---|---:|---:|
| Lifetime receipts | $2/25$ with the correction, $3/25$ when 70 stays open | $5/26$ |
| Signed entries | $7/51$ when 70 closes, $7/51$ or $8/51$ otherwise | $9/51$ |

For signed entries on the 123 closes, 112 give first interval 7 and correction 0. Eleven give 8 and correction $-1$. On the other three the first interval is 7 once and 8 twice. Every fixed nonzero nonnegative mixture of the counters gives a weighted average of the two fractions, with weights proportional to the contributions to the total. **Even choosing the mixture separately at each observer and on each trial leaves a discrepancy of at least $1/51$**, or $2/51$ when 70 closes. This rejects the conjunction of those clock choices and the retained delay assumptions. Which premise fails is open.

## Why six dates

Consider one fixed linear rule giving all four intervals in 69's units from dates of intake closes at fixed lifetime credits there. Restrict to the fourteen exceptions, where 70 always closes. Six dates suffice by the formula. Five cannot suffice even on this subset.

1. For each trial separately reduce each local date and each target interval by the retained equations. A date absent from the equations on even one trial has a freely variable value there and must have zero coefficient unless itself required by a target. All three local target dates occur in the equations.
2. Stack the remainders across trials, one column per common credit. This tests the same coefficients on all trials. The four target columns span three dimensions. Free origins require coefficients summing to zero for each output, so the selected date **differences** must span those three dimensions.
3. Five dates give at most four independent differences. In the quotient by the three target dimensions their images must therefore lie on an affine line or coincide. At most three dates coincide. From each projected date group the other dates by proportional nonzero differences, including coincident dates at the anchor. Every line containing at least five dates has original difference rank below four. Containing all three targets plus a nonzero projected difference would require at least four. Smaller selections could be padded to five.

This minimum concerns the fixed linear reconstruction of **all four intervals**. It leaves open adaptive readings or a test of just one ratio.

## What 69 can decide before comparing the clocks

Ask three yes or no questions about the **implications** of the retained equations. Does the comparison force $13/2$ at 96, $13/2$ at 69, or a zero correction? Number signed entries after the purchase from one. Use 1 for a receipt and 0 for an issue. Take $A,B,C,D$ at entries 30, 40, 50 and 64 of 69 and $E$ at entry 146 of 96. On this menu the following tests reproduce the three answers exactly.

| Question | Yes when |
|---|---|
| Ratio at 96 forced | $B=0$ and $\max(A,E)\le D$ |
| Ratio at 69 forced | $B=0$ and $A\le C$ |
| Correction forced zero | $A\le C$ and $E\le D$ |

Five fixed samples are necessary in the following family. Allow one sample to give either a full signed entry at a fixed position of either observer or a registered peer mark at a fixed position of either mutual report stream. For each pair F178/73, F205/63, F160/203, F104/137 and F164/38 the three answers differ. The sets of positions that differ are pairwise disjoint. Each set must be sampled.

On F48 and F73 even the **whole** signed book at 69 agrees, as do both complete streams of mutual reports. The book at 96 differs only at positions 146, 147, 152 and 153. Thus a decision from these sources requires waiting at least to entry 146 at 96. On F73 the 96 ratio remains free despite the forced ratio at 69.

A different registration changes the answer. Reconstruction suggested checking 48 at 69's lifetime credit 54. [Native registration](early.json.gz) in both orders confirmed **71 on F73 and 70 on the other 125**. Use 1 for 71 and 0 for 70 in place of $E$ above. All three tests still work. They now use only records at 69 by its signed entry 64, before its last comparison credit 84. These tests classify the equations retrospectively on the eligible menu. They do not predict that an interval actually has the forced duration without the timing premise.

[A test using every peer’s gains](INCREMENTS.md) gives a sharp 20% error at both 69 and 96 on F base, even with nonlinear prices that are nondecreasing in each gain.

## Can a repeated sequence of payments time these intervals?

On F base take each observer's first interval in the comparison divided by four as its positive local unit. From the same retained equations one obtains the following readings. Start **after** the initial credit and include the final receipt. A minus sign denotes an issue. The last column before the durations gives the successive gains in the registered peer mark on the two receipts.

| Observer | Two local intervals | Signed entries on each | Registered peer | Gains on each | Required durations |
|---:|---|---|---:|---|---|
| 69 | 73–75 and 82–84 | −98, −96, −44, +44, +96 | 48 | 3, 0 | 4 and 2 |
| 96 | 69–71 and 81–83 | −131, −71, +71, +131 | 69 | 0, 0 | 2 and 4 |
| 96 | 58–60 and 79–81 | −131, −71, −69, +69, +71 | 131 | 0, 0 | 4 and 2 |

No duration function of the indicated signed sequence and peer gains can give both answers in its row. This includes any prices fixed by sign and partner. It permits a clock with earlier memory or other comparisons. In particular the mark from 48 resolves the F73 ambiguity yet its gains fail to time these two intervals at 69.

Run `python3 -IBS route.py` here. Run `python3 -B addition.py` with the native build dependencies to repeat the eight acquisitions per purchase and compare the decompressed records. A physical test still needs independently justified clock readings at the named stops and a check on the retained delays. F40 and F63 test the correction without assuming either ratio.
