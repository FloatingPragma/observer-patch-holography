# What would rule out a static comparison?

**2a and 2b · post-run deduction.** The [registered experiment](DESIGN.md) compared receipt order. Here we use the **issues** of 19 and 40. This gives a test even when neither clock has to repeat its dates on a second trial. It needs an independent upper bound on the excitation of each working instrument times its own elapsed duration.

## The measured chains

Take the original hands. Each end makes 93 issues in each trial. Read the local door number 0, 1 or 2, keeping the two outlets to the collector distinct. Every successive triple contains three different numbers. A range $u[i,j]$ in the table goes from issue i to issue j at u. Between ranges the last issue in the first range causally precedes the first issue in the next. The [check](headline.py) reconstructs these comparisons in both priorities from the orders and the two ends of each payment. It uses no comparison between different trials. The last entry of each chain precedes or equals issue 93 at the enclosing observer, and the first follows or equals issue 1.

| Trial | Enclosing observer | Ranges in causal order | Gaps at 19 | Gaps at 40 |
|---|---|---|---:|---:|
| A | 19 | 19[1,3] → 40[9,20] → 19[9,51] → 40[41,83] → 19[72,93] | 65 | 53 |
| A | 40 | 40[1,20] → 19[9,51] → 40[41,83] → 19[72,90] | 60 | 61 |
| B | 19 | 19[1,21] → 40[11,53] → 19[43,81] → 40[71,92] | 58 | 63 |
| B | 40 | 19[7,21] → 40[11,53] → 19[43,81] → 40[71,93] | 52 | 64 |

## A budget on each observer's own clock

Suppose each observer has one autonomous detector for the three door values. Require the outputs to be certain on independently stopped copies, or establish the same undisturbed marginals. Include the timing and control needed to produce the sequence. Let $E_i$ be mean excitation above the lower bound, $T_i$ the time from issue 1 to 93 and $C=2\pi\hbar/3$. The [three-reading proof](../../experiments/tidal_shape/registration/sky/TRIPLE.md#a-run-of-three-repeating-labels) bounds the duration of a k-gap range below by $kC/E_i$ for $k\ge2$. Each whole record alone requires $X_i=E_iT_i/C\ge92$.

In a static comparison let n be the positive conversion from 19's intervals to 40's, and set $r=nE_{40}/E_{19}$. The conversions and energies can differ between trials. In the first line, 53 gaps at 40 need at least $53C/E_{40}$ there, hence at least $53C/(n E_{40})$ on 19's clock. Add the 65 gaps at 19 and the strictly positive crossings. The four lines give
$$
\begin{array}{c|cc}
 & X_{19} & X_{40}\\
 A & >65+53/r & >61+60r\\
 B & >58+63/r & >64+52r .
\end{array}
$$
Multiply after subtracting the constants. For $X=\max(X_{19},X_{40})$,
$$
 A:\quad X>63+\sqrt{3184}>119,\qquad
 B:\quad X>61+\sqrt{3285}>118 .
$$
This eliminates n and the energy ratio. For example, independent upper bounds of 110 on both products in either trial would pass the two individual duration tests and exclude every static comparison under these assumptions. The numbers are lower bounds. Attainability of the joint bounds has not been shown.

**Why this matters.** Unlike a test assuming constant time per receipt, this one allows arbitrary irregular gaps on each clock. It is also sensitive to the choice of instrument. If an outside controller advances the door pointer, its cost must be covered. A reader that merges the two collector doors loses a distinguishable label. The books give neither upper budget. They also do not establish that these detectors are autonomous. Failure of the conjunction would still require separating motion, a change in clock physics and a changing gravitational comparison.
