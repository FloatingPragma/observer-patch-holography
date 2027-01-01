# Two clocks with the same energy disagree on flight time

**2a and 2b · P and H on the [two Level 202 placements](README.md).** Even the least energy needed to predict P's next operation, including missing receipts, need not determine how long a payment takes. Two exact clocks cost the same and differ by a factor of two on flight. A local comparison of the first three issues would distinguish them.

| Proposed positions per contact | Successive gaps after codes 0,1,2,3,4,5 in positions | Flight d/T | Least E T/h to predict P including absences |
|---:|---|---:|---:|
| 8 | 1, 1, 2, 1, 1, 2 | 1/16 | 63/16 |
| 9 | 1, 1, 3, 1, 1, 2 | 1/9 | 71/16 |
| 9 | 2, 1, 2, 1, 1, 2 | 1/18 | 71/16 |

Here T is one proposed local contact period, h the action unit and E the mean energy **of a closed predictor above its lower bound**. Neither E nor T is measured in physical units. The first row uses the smallest equally spaced grid that fits these assumptions. No requirement to minimize the grid has been established.

## What the books require

Use the [two-observer timing test](../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/TWO_RETURNS.md). Keep its assumptions for this comparison. Each observer puts its three issues at phases 0, u, v. Possible receipts are at r, s, t in order. Omit an absent receipt. Use the same increasing phases and period T for P and H across both placements, with free origins. Their direct payments have equal flight d in each direction and no recording wait. Other payments take at least d. Every local step takes positive time. This is a hypothesis about P and H alone. Imposing these phases everywhere has already failed.

Let $g_0,\dots,g_5$ be the six positive intervals to the next phase, including the wrap. On the first placement P issues to H at u and records H at s. On the second those phases are v and t. Both H readers receive P at s and pay P at phase zero. Adding the two legs on each placement cancels the origins.

$$
2d=2s-u-T=t+s-v-T,\qquad
g_1=g_4,\qquad 2d=g_2+g_3-g_5 .
$$

A single recorded turnaround supplies the next constraint. At P = 662994 operation 3 (code 2) pays S = 662829 at operation 1. S pays back at operation 2 to P's operation 4 (code 3). Thus $g_2>2d$ because S needs positive time between its receipt and issue. In particular

$$
g_3<g_5<g_2+g_3 .
$$

Equal gaps would assign $d=T/12$ and leave **zero** time for S. Allowing a shorter flight on that branch would change this test. For a grid with integer gaps, $g_5$ and $g_2$ must each be at least two. The [checker](clock_budget.py) enumerates every possibility through nine positions. Only the rows in the table survive.

**Sufficiency on all the records.** For each row set P's origin to zero and H's to $u+d-s$ or $v+d-s$. Give a reported leaf receipt that reaches H at contact k the date $(k-3)T+s$. Use the [payment order extension](../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/two_returns.py) to assign the remaining dates and check each inequality. The six original releases give 1,056 direct payments through turn 88 and 144 leaf reports at periods 8T and 4T. The [sixteen repeated-grant releases](pause/README.md) give another 3,328 direct payments through turn 104. These latter records supply no extra leaf marks. All three rows pass on every release, with 427,034 internal payments checked through settlement per row. This test uses the existing archives and supplies no new physical timing datum.

## A budget restriction without a grid

Suppose a closed quantum predictor gives the right code with certainty when queried on a fresh copy at any **actual** operation in one book. Require a fixed measurement, the same preparation for all queries on that book, a time-independent Hamiltonian bounded below and no additional inputs. No assumption about returning to the same internal state is needed.

All six rotations of the word 012345 occur on every tested P and H book. For example at H = 662999 they begin at local operations 25, 26, 27, 28, 9 and 10 on the original releases. Thus every choice of one gap to omit gives six different sharp answers over the remaining five gaps.

Use [the sharp-answer theorem](../../../../../../../../../collective_current/phase_transport/paired_clock/three_axes/contacts/SPEED.md) in units of h/E. Write $e=ET/h$ and let m and M be the smallest and largest gaps in these units. Every five-gap span costs at least $25/12$. Summing the six inequalities gives $e\ge5/2$. Omitting the largest gap gives $M\le e-25/12$.

The turnaround at S already requires unequal gaps. At the end of a run of smallest gaps one smallest gap touches a strictly larger one. The theorem for **three unequal-spaced answers** gives $m+M>1$. Hence

$$
e\ge5m+M>5-4M\ge5-4(e-25/12),\qquad e>8/3 .
$$

This excludes a budget at or below 8/3 for that whole account. It does not identify an energy of the signal. The physical laboratory receives new inputs from its neighbours.

## A stronger question at P

At each of the six proposed dates ask for the operation code, or a distinct answer if there is no operation. P can check omissions retrospectively between its successive triples of issues. There is **no query** at the other, unused grid positions. Use 64 contacts starting at 25 on the original releases and 33 on the repeated-grant releases. For each preparation the full answers repeat every eight contacts. The checker finds distinct answers separated by every lag from 1 through $8N-1$ grid positions, for each row of size N. Both answers in every pair use dates inside the recorded interval.

For the same closed predictor assumption, distinct certain answers mean orthogonal supports. Undoing a common evolution forces the energy characteristic function to vanish at all those lags. The [uniform moment inequality](../../../../../../../../../collective_current/phase_transport/paired_clock/three_axes/contacts/../../return_phase/ENERGY.md) with $8N$ positions and spacing $T/N$ gives

$$
ET/h\ge (8N-1)/16 .
$$

For attainment take $8N$ equally occupied consecutive levels starting at zero with spacing $h/(8T)$ in a coherent superposition. Every $T/N$ the state reaches another orthogonal Fourier position. Assign each position its recorded answer and assign any outcome to unused positions. One fixed measurement suffices. The construction is per preparation. A common apparatus can keep the choice of preparation in separate copies of the same levels. The answer labels and duration model are supplied, so the result prices an exact predictive description. It does not derive that description from the law.

The two nine-position examples even admit identical energies **and level populations**, with different readouts. For the weaker task at H, simply predicting the code at actual operations, nine equally spaced Fourier positions in T suffice for both, each with $ET/h=4$. The [earlier price for two branch bits](pause/PROOF.md) has fewer questions and cannot be used for this task.

## Can one fixed reader implement both clocks?

Yes, with a cost in distinguishable preparations. Hold T, the Hamiltonian and the detector fixed. Change only the initial preparation. Take the four different relative phases from one through four grants at F. On each placement use P's complete intakes 33 through 96. Each preparation requires a single sharp answer to whichever one of the six questions is asked at the proposed dates. Give no separate instruction to the reader about the grid, phase or query date.

| Proposals to support on one placement | Minimum predictor dimension |
|---|---:|
| Eight positions, four relative phases | 256 |
| Either single nine-position proposal, four relative phases | 288 |
| Both nine-position proposals, four relative phases | 576 |

For each program (grid and input phase) take the states at all 8N equally spaced positions during the first eight contacts. They include positions with no query. Any two different entries in this list have a common future delay that gives different certain answers. To see this, order their two position numbers and let j be the difference. The [check](clock_budget.py) finds a queried position t in the second eight contacts of the first program and t+j in the second or third eight contacts of the second. Their answers differ. The two elapsed intervals from the chosen starts are identical. This check uses both orders of the programs and includes j = 0 for distinct programs.

Different certain answers imply orthogonal supports. A common unitary preserves that orthogonality on going back to the chosen starts. Counting these positions gives the lower bounds without assuming the hidden state returns. A separate Fourier clock of 8N positions for each program, with the fixed measurement acting on each copy according to its recorded answers, attains them. Taking the direct sum leaves the minimum mean energy per preparation unchanged.

Consequently the two nine-position clocks can share a Hamiltonian and a measurement at equal energy, but a common fixed reader needs twice the dimension to support both through its initial preparation alone. This is a conditional memory requirement. The existence of two descriptions of the books does not require an observer to implement both.

## How much excess delivery does each clock require?

The timing team identified five payments in the ordinary release at P = 662994. The [reader](clock_budget.py) verifies these links on the [original books](books.json.gz). Each number is an operation on its own book, counting from one. U is 663003 and V is 662996.

    H51 → V32 < V33 ← U34 < U35 → D50 < D51 ← F47 < F48 → P56

Write S for the sum of the four strictly positive intervals marked by <. Let $W_{AB}$ be the time from the indicated issue at A to its recording at B in excess of d. All five excesses are nonnegative by the flight floor. If all flights last d these are waits. Otherwise an excess can also reflect longer travel.

On the proposed clock, H51 is at $11T+u+(u+d-s)$ and P56 at $10T+t$. The difference less d is $g_1-g_0$ by the direct payment equations. Tracing the displayed path backwards on two links gives

$$
W_{UV}+W_{FD}=S-(g_1-g_0)+W_{HV}+W_{UD}+W_{FP}.
$$

The first two grids have $g_1-g_0=0$. The third has $g_1-g_0=-T/9$. On **every** grid at least one of U to V and F to D must have positive excess. On the third, at least one exceeds the floor by **more than T/18**, a whole direct flight. A uniform bound of one extra direct flight on each link would exclude this grid. It would not establish that the other two meet the bound.

Suppose instead all deliveries have exactly the same duration d. Then $g_1>g_0$. Since $g_1=g_4$, two more grid positions are needed. The only ten-position candidate has gaps $(1,2,2,1,2,2)$, $d/T=1/20$ and $S=T/10$. This calculation gives necessary conditions for that stronger assumption.

There is an independent conditional cost. At V, U, D and F the respective pairs of codes are (3,4), (0,1), (4,5) and (1,2). If a separate closed predictor at each station gives those two different answers with certainty, the two-answer bound gives

$$
S/T\ \ge\ \sum_{i\in\{V,U,D,F\}}\frac{1}{4e_i},\qquad e_i=E_i T/h .
$$

On the ten-position candidate with identical delivery, at least one of the four budgets must therefore reach **10**. These predictors are distinct from P's predictor. Applying its budget to those stations requires a further premise.

## A local way to separate the three accounts

At H compare the span from the first issue to the second with the span from the second to the third, using an independently calibrated interval standard. The ratio is 1, 1, 2 down the table. Compare the next gap from code 2 to code 3 on a turn with that receipt, in the same units of the second-to-third gap. This gives 2, 3, 2. Counting the payments in each gap cannot measure those ratios. A sharper test of this clock must supply an interval reading, a justified restriction on its dynamics, or a different observable that the three accounts predict differently.

Run `python3 -IBS clock_budget.py` here for the records, lag witnesses, grids and complete payment checks. The [interval certificates](../../../../../../../../../collective_current/phase_transport/paired_clock/three_axes/contacts/speed.py) verify the unequal-spacing inequalities separately.
