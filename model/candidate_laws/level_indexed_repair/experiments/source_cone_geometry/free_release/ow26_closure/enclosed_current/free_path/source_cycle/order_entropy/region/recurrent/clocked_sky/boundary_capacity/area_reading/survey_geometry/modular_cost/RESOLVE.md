# Two consecutive reports reveal unlabelled preparations

**2a and 2b · OPH-15 and OW-26.** On the [continuing comparison](ROUNDS.md), suppose nobody tells 0 and the three leaves how often each opening was used. With positive independent program choices, **the law of two consecutive reports determines both the opening weights and all conditional choices**. A single report can have exactly the same distribution at two different entropy rates, even with all choices positive. With a positive stationary Markov rule for the next program, the law of three consecutive reports suffices.

These are exact population statements. One report consists of 0's first door and [six signed-entry counts](PHASE.md#two-sufficient-measurements-for-the-whole-menu). The observers compare the two ends of the first question from each leaf. A reply can arrive in the next round. The round boundaries are those of the continuing experiment. The observers keep neither the buyer's instructions nor the opening as a report label.

[Exact reader and controls](resolve.py) · [Single reports with opening weights fixed](INVERT.md) · [54 original banks](rounds.json.gz)

## How to read the earlier program

At a fixed opening $s$ let $R_i=f(s,A_i,A_{i+1})$ be the report for round $i$ with program $A_i$. Enumerate the $54\cdot6\cdot6$ comparisons by joining consecutive round segments at the proved repeatable cuts. Two properties of the measured table do the work.

* Given $s$ and $R_i$, the observers know $A_i$ exactly. Call the decoder $g_s$.
* Of 420 possible reports, 312 identify $s$ by themselves. Let $U_s$ be the set identifying $s$. Every opening has at least one program for which **every** following program gives such a report. In all, 984 of the 1,944 comparisons have this property of identifying the opening.

Select an opening once per bank with unknown probability $w_s$. Conditional on $s$ take independent draws with fixed law $q_s$. Use the distribution of adjacent pairs from the same bank, with the same opening weights. Suppose $b_s=\Pr(R_2\in U_s\mid s)>0$ at each occupied opening. Although the reports can overlap, the event selecting the **second** report depends only on $A_2,A_3$ at fixed $s$. It therefore gives an unbiased sample of $A_1$. In particular
$$
 q_s(a)=\Pr(g_s(R_1)=a\mid R_2\in U_s),\quad
 b_s=\sum_{b,c:f(s,b,c)\in U_s} q_s(b)q_s(c),\quad
 w_s=\Pr(R_2\in U_s)/b_s .
$$
Unused openings have weight zero and no estimable menu. A posterior check is that the weights recovered this way sum to one. An unobserved component giving no reports in its identifying set would leave a deficit. The condition is automatic with positive choices. For a smaller common supply of programs, making the three early choices positive suffices. Among common three-element subsets this is the only one guaranteeing the test at all 54 openings, and no pair does. This is a limit on this particular selection procedure.

The observers can now predict the probability of any finite sequence on this model, including the 33 and 7 books. Their entropy rate is the weighted sum of the single-round entropies of these inside books conditional on the opening, by independence. Omitting the opening costs at most $\ln54$ in an entire bank. These equations do not guarantee statistical accuracy for rare identifying events.

## A single report can miss a change in rate

Here is a pair of positive laws. For each opening and program form the integer $x_{sa}=23\pm v_{sa}$ with the same sign throughout. All unlisted rows of $v$ are zero.

| Opening | Late 33 | Each other program |
|---|---:|---:|
| 0112 | 22 | −2 |
| 0122 | −11 | 1 |
| 0212 | −11 | 1 |

Put $n_s=\sum_a x_{sa}$. Set $w_s=n_s^2/Z$ and $q_s(a)=x_{sa}/n_s$. The two values of $Z=\sum_s n_s^2$ are both 1,028,592. Each adjacent program pair at $s$ contributes $x_{sa}x_{sb}/Z$ to its report bin. The difference of numerators is $46(v_{sa}+v_{sb})$. The replay sums this to zero in **each of the 420 bins**. The unconditional program frequencies and the mean missed order bit also agree.

For each of the affected openings group the six integers $x_{sa}$ by the joint book at 33 and 7. The resulting masses are

| Opening | Plus | Minus |
|---|---|---|
| 0112 | 21, 21, 21, 42, 45 | 1, 25, 25, 25, 50 |
| 0122 or 0212 | 12, 24, 24, 24, 48 | 22, 22, 22, 34, 44 |

A row with masses $y$ contributes $[n_s^2\ln n_s-n_s\sum_y y\ln y]/Z$ to the rate. After multiplying the difference by $Z$, the coefficient of $\ln17$ from the two 34s is nonzero and no other changed term contains that prime. Unique factorization proves unequal rates. This establishes the need for more than one report in general with unknown opening weights. The reader recovers both laws exactly from their respective pair distributions.

## When the next choice depends on the present one

Allow a stationary first-order Markov chain at each opening with all transition probabilities positive. In the law of three reports select $R_3\in U_s$. Decode $A_1,A_2$ from $R_1,R_2$. Given $s,A_2$ the selection depends only on the future and is independent of $A_1$. Hence
$$
 B_s(b,a)=\Pr(g_s(R_1)=a\mid g_s(R_2)=b,\ R_3\in U_s)
$$
is the **backward** transition matrix. Every conditioning event has positive probability on an occupied opening. Its unique stationary law $\pi_s$ is the program marginal. The forward matrix is $P_s(a,b)=\pi_s(b)B_s(b,a)/\pi_s(a)$. Recover $w_s$ as before using $\pi_s(b)P_s(b,c)$ for the probability of a pair. Three reports can use data from four rounds. This gives a sufficient length.

Run `python3 -IBS resolve.py`. The reader also tests an asymmetric transition example with unequal opening weights and recovers all 1,944 transition probabilities as exact fractions. The probability models are supplied. Neither independence nor the memory length has been deduced from a spontaneous funding mechanism. The result gives what timing observations identify within those models, leaving physical area and acceleration open.
