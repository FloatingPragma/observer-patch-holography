# How much can the delays vary before 131's predictions overlap?

**2a and 2b · The proportion is exactly $7/270$ of the first return.** Within each of arms A and C, observers 131 and 170 can pool all their signed entries on the purchase and their complete registered reports of each other. Those records are identical for the two extra grants at 12 and 31 versus 0 and 31. Yet a network calibration that bounds changes in delivery time can force different readings on 131's clock.

Use the [bounded Level 202 q97 releases](../ECHO.md), seed 1477, after 18's receipt 57. At 131 write $[i,j]$ for an elapsed interval between the closes at lifetime receipts $i,j$. Mark the two returns by the delivered 170 credits 43 and 46. Set $E=[54,56]$, $T=[57,58]$. Measure $T/E$ with a separately calibrated clock at 131. A credit locates the event. A credit count need not measure the duration.

[Interval comparisons](comparisons.csv) · [Exact check](check.py) · [Integer dates and signed coefficients](dates.json.gz)

## What to ask the other observers

Use the [matched first-service payments between residents](../../../../README.md#which-comparisons-are-available). Compare two uses of one directed contact. The payer reports the interval between their launch closes. The payee reports the interval between their arrival closes. Match the actual payment ordinals. Convert both intervals into the same units with independently fixed rates on that book. The arrival interval minus the launch interval equals the **change** in directed delay, including handling. The two observers need no common clock origin.

For example, on A/12-31 compare $[54,57]$ at 131 with $[43,45]$ at 170, then $[43,46]$ at 170 with $[56,58]$ at 131. Each row of the CSV specifies one such comparison. Its last column multiplies payee interval minus payer interval. No row directly requests $[57,58]$ at 131. Some intervals overlap it. These are consistency checks on elapsed times. They may involve later records and do not assume 131 has all reports before its return.

Let $e$ bound the absolute difference in every listed comparison as a fraction of that purchase's reference interval. A stronger condition gives the same sharp threshold. Bound the full range, maximum minus minimum, of the delays on **each** resident directed contact separately. Neither a common delay for different directions nor a transfer of delays between purchases is needed.

## Two sharp tests

In the first comparison normalize by $E$. Write $r=T/E$. The signed payments give

| Purchase on A or C | Interval comparisons | Directed contacts used | Prediction |
|---|---:|---:|---|
| 12-31 | 25 | 19 | $\lvert r-3\rvert\le25e$ |
| 0-31 | 49 | 20 | $\lvert r-2\rvert\le95e/7$ |

The intervals first meet at $e=7/270$ and $r=127/54$. At a tested bound of $e=1/50$, 12-31 gives at least $5/2$ and 0-31 at most $159/70$. An additional absolute error strictly below $4/35$ on each ratio leaves the predictions disjoint. Include uncertainty in the rate conversions and in the reference in the respective bounds.

For the [equal changes at 131](../ECHO.md#what-the-later-exchange-forgets) take the earlier reference $A_0=[24,28]$, and now write $r=T/A_0$ and express $e$ in units of $A_0$.

| Purchase on C | Interval comparisons | Directed contacts used | Prediction |
|---|---:|---:|---|
| 12-50 | 121 | 49 | $\lvert 4r-3\rvert\le19003e/259$ |
| 14-50 | 138 | 52 | $\lvert 4r-2\rvert\le2295e/32$ |

Here the first common value is $r=2999407/4810004$ at $e=8288/1202501$, about 0.6892 percent of the reference. Only the specified local windows and changes agree in this second test. Earlier delivered marks can already differ.

## Why the numbers are sharp

For each book set $I$ to its reference, $r=T/I$ and $a$ to 3 or 2 as in the table. Write $b=1$ for the first comparison and 4 for the second. The [replay](check.py) expands the signed sum of interval differences in a separate formal variable for every close. After cancellation the only surviving expression is

$$
 m(bT-aI).
$$

The integer multipliers $m$ in table order are 1, 7, 259 and 32. Divide the sum of absolute CSV coefficients by $m$. This gives the stated slope $s$ in $|br-a|\le se$. In particular the bound uses only local comparisons and no assumed values of the two durations. For a pair with slopes $s_3,s_2$, agreement requires $1\le(s_3+s_2)e$.

For the reverse implication, the compressed file supplies one integer date for every resident close in each case. Each assignment reaches equality in the displayed bound at the common ratio. The check tests **every** directed resident payment for positivity and uses every payment on each contact to compute its delay range, even on contacts absent from the CSV. It also checks extension to **all** signed entries, including payments through workers outside the resident set. Multiply the assigned dates by one more than the number of entries. In predecessor order give each unassigned entry the first integer after all its predecessors, starting early enough to allow a full chain before the least assigned date. At assigned dates check strict order explicitly. This succeeds on all six books. Thus agreement is attained, including at the exact threshold.

To inspect the certificate, sort the closes by worker and local entry index. The date list uses that order. Sort the matched directed payments by their pairs of endpoints in the same ordering. Each weight gives a zero-based position and an integer coefficient on arrival minus launch. The weights sum to zero separately on every directed contact. The reader pairs opposite coefficients on that contact, checks the resulting CSV and independently verifies both endpoint identities. Arms A and C use the same certificate on the two 31 purchases, checked on each arm's own records.

The numbers came from two finite linear calculations. To find a slope, allow within-contact ranges of one unit and optimize the signed endpoint expression without order constraints. Use the coefficients of the resulting bound to search for ordered dates at the common endpoint. Only the integer identities and the realizations enter the proof. Run `python3 -IBS check.py` here with the standard library.

**Physical premise.** These durations are alternatives compatible with the signed records under the given calibration conditions. The measured entries identify the comparisons. Independent rates, the bound on the interval differences and a clock reading at 131 remain open. A schedule or a count of causal handoffs alone cannot establish those physical premises. The result supplies a tolerance for a clock test of metric reconstruction. It gives no acceleration or curvature from this purchase.
