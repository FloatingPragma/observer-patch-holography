# The same mean input can reverse which receipt comes first

**2a and 2b · OW-26 and OW-27 · opening 1477.** Two disjoint lotteries over recorded donors fill the same job, leave the same local book at 3251 and agree on mean input under every conservative internal pricing below. Yet **3251's nineteenth receipt precedes the mark at 2901 in 88.3783% versus 0.3930%** of the weighted trials. The difference of **87.9853 percentage points** is the largest possible on the 135 delivered cases under this matching requirement.

[Signed deliveries](CROSSING_RETURN.md) · [Work census](FOURTH_PRICE.md) · [Admissible prices](PRICE_BOUNDS.md) · [Exact reader](donor_price.py)

### What the observers can compare

Reuse the bounded Level 202 low preparation, placement zero and twenty common grants. Of 209 donors that fill the vacancy at 4230, exactly 135 give a pulse from 2893 that reaches 3251. Select only among those donors before launching. The 74 misses have no pulse interval there. The lotteries are a retrospective design on archived cases, with probabilities supplied by the laboratory.

At each intake priority the full local book at 3251 is fixed. Start at credit 18. The mark is the first subsequent receipt at 2901 along the same paid chain. Matching both ends of each payment gives three distinct routes across the 135 cases. Transfer counts identify the routes here. They carry no units of time.

| Route length | Donors | Transfers from 18 to 19, then 19 to 20 | First event | First return after the mark |
|---:|---:|---|---|---|
| 91 | 42 | 10, 62 | Mark | Credit 19 from 3434 |
| 89 | 3 | 8, 62 | Mark | Credit 19 from 3434 |
| 81 | 90 | 4, 58 | Credit 19 | Credit 20 from 3072 |

Use additive local values depending on holding and next door, transferable from the census, with conservation on internal payments. Each full worker u has one increment $w_u$ for admitting a spare unit. The one vacant donor 4230 has the same rule for its first unit by the blank assay. The measured door comparisons give $3w_u=\sum_{v\sim u}w_v$ at every worker with three internal neighbours. Allow arbitrary nonnegative prices at workers touching collection. Every such harmonic assignment is possible by the [door construction](PRICE_BOUNDS.md#which-alternatives-survive). No common collection price enters.

No payment reaches collection during the extra purchase. The mean added value summed over workers through clearance therefore matches whenever the mean admitted value matches. This includes changes in door values. Neither the spatial distribution nor the value on each trial has to agree. All donors leave the same occupied set and the same next job at 4230.

### A small comparison by hand

Draw one ticket uniformly within an arm. A repeated number means extra tickets for that donor. The three arms have no donor in common.

| Arm | Tickets | Route mixture |
|---|---|---|
| A | 3265 | Always 91 |
| B | 3448 × 3, 3086 × 3, 3263, 3635 | Seven times 91 and once 89 per eight |
| C | 3446 × 3, 3269, 3637, 2917, 2913 | Six times 91 and once 81 per seven |

The three neighbours of 3265 are 3446, 3448 and 3086. In the averaging equation for 3265, replace 3446's price by its neighbour mean. Cancel the returning term at 3265 to get B. Replacing the other two instead gives C. Thus **each arm has mean price $w_{3265}$**, even with signed prices. As a control replace one 3448 ticket in B by 3086. Every route frequency stays fixed, yet the price equality can fail, as the certificate below checks.

For B versus A the second gap is identical. One eighth of B removes just a positive return loop from the first gap, so its mean first-gap fraction is strictly smaller if directed durations transfer up to a scale per trial. With the additional [grouped echo assumptions](CROSSING_RETURN.md#what-would-the-echo-calibration-predict), the three routes give fractions $5/36,4/35,2/31$ respectively. The mean fractions then descend from A through B to C. On the maximum order contrast above, the arm more often reaching credit 19 first has a mean fraction smaller by about 0.065442. These duration conclusions still need an independent exposure measurement.

### Why the larger difference is sharp

Let J be the 135 delivered donors and $f_u=1$ on route 81, zero otherwise. For two lotteries P and Q write $q=P-Q$, extended by zero off J. Let A have one row $3w_u-\sum_{v\sim u}w_v$ for each of the 6,100 workers away from collection. Matching means for every allowed price is equivalent to $q=A^T z$ for some z. Indeed every signed harmonic price becomes positive after adding a large constant. The difference q kills constants, so it must annihilate the whole kernel of A.

Extend z by zero at the 326 remaining workers. Whenever $v$ lies outside J and has known zero multiplier, the sum of neighbouring multipliers is zero. A lone unknown neighbour must therefore vanish. Repeating leaves 125 possible rows with 161 sites in their support together with J. Let D be this reduced matrix. The exact reader checks two certificates.

1. **Upper bound.** Find h and m with $Dh=0$ and $0\le h_u-f_u\le m$ on J. Every matched difference annihilates h. Thus $q\cdot f=Q\cdot(h-f)-P\cdot(h-f)\le m$. The ticket control above changes the mean of h, ruling out universal price agreement.
2. **Attainment.** Solve the 125 equations with 31 specified lower equalities $h_u=f_u$ and six upper equalities $h_u-m=f_u$. The reader lists these settings and checks every inequality. Solve the transposed system with right side selecting m. The lower coefficients give P, the negated upper coefficients give Q. The site equations make their difference a row combination of D. The reader checks both are probability vectors and their difference on f equals m exactly.

The two rational systems certify

$$
m=\frac{143103192825237926397729838203845}{162644438981130219663045923724424}.
$$

The attaining arms use 29 and six donors. The result also holds if outgoing collection payments must have nonnegative values, since sufficiently small perturbations of constant positive prices meet those inequalities. Restricting to a single common collector value would weaken the matching requirement and change the optimization.

Run **python3 -IBS donor_price.py** here. The reader reconstructs both lotteries from the signed deliveries. This separates a causal comparison from a mean work measurement. The work scale, its identification with inertia and a prediction of free motion remain open.
