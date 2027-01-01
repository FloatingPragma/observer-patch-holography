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

## A local way to separate the three accounts

At H compare the span from the first issue to the second with the span from the second to the third, using an independently calibrated interval standard. The ratio is 1, 1, 2 down the table. Compare the next gap from code 2 to code 3 on a turn with that receipt, in the same units of the second-to-third gap. This gives 2, 3, 2. Counting the payments in each gap cannot measure those ratios. A sharper test of this clock must supply an interval reading, a justified restriction on its dynamics, or a different observable that the three accounts predict differently.

Run `python3 -IBS clock_budget.py` here for the records, lag witnesses, grids and complete payment checks. The [interval certificates](../../../../../../../../../collective_current/phase_transport/paired_clock/three_axes/contacts/speed.py) verify the unequal-spacing inequalities separately.
