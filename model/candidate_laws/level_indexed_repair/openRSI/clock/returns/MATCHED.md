# A return with changing relay times

**2a and 2b · Level 202, seed 1486.** Allow the delays at 8 and 21 to change after every response. If a second preparation gives the same local records and keeps the same indexed delays, observer 19 cannot set a new extreme of relative delay on triple $T+2$. This also gives a bound on how much the timers would need to change to conceal a proposed pulse.

## What transfers

Use the [same priority test and four returns](README.md#paid-comparisons). For each of 88 bright settings take two controls on each priority separately. One switches the command and retains the choices. The other retains the command and clears the first choice, using 011 in place of 100 on the panel with only those alternatives. The tag changes from one to zero. The [reader](read.py) checks **352 comparisons**. At both 8 and 21 the complete signed book and all local grants agree in each comparison. The books at 19 can differ.

Keep the simultaneous intakes, eager spending, initially ready 8 and priority-independent dates of the [timing hypothesis](README.md#what-the-dates-mean). Use comparable units with arbitrary time origins. Handling, recovery and directed flight times may depend on the local signed histories, the payer set, grants or burst size, with one condition. At corresponding steps on the three links and two relays used below, use the same offsets in both preparations. A timer sensitive to a further payload or to the arrival dates themselves need not transfer. The books alone do not impose this condition.

## The comparison

Write $\Delta_i$ for the bright date of triple i at 19 minus its date in the control. For each of the four rows $(l,a,b,j)$ of the return table, including the last with $j=T+2$,
$$
 \min_{i<j}\Delta_i\ \le\ \Delta_j\ \le\ \max_{i<j}\Delta_i .
$$

Indeed, the response of 8 at intake i is the later of triple i plus flight and handling, and its preceding response plus recovery. By substitution it is a maximum of earlier or current triple dates plus offsets. The return from 21 at l fixes its corresponding payment date from triple l and the two flights to 8. The next two responses at 21 have inputs from 8 at a and b. Substituting twice and applying the tie at j writes the date of triple j as a maximum of terms $s_i+C_i$ with $i<j$. All offsets are identical between preparations. Taking the difference of the two maxima proves both inequalities. This uses no regular period or equality between the two origins.

In particular two different constant periods before the mark would already violate the comparison at $T-9$. If the control stays regular and the bright chart intervals are never shorter, a strictly longer interval from $T+1$ to $T+2$ would set a new maximum. This excludes [the supported oscillator under the positive pulse](README.md#a-proper-oscillator-would-miss-the-return) even for these history-dependent relays, provided the stated transfer holds.

## How much timing change could hide a discrepancy?

Keep the flights matched. Put $L=T-2$. Let $X_L$ be the response date at 8 and $Y_L$ the date at 21 of the payment received alongside triple L. Let the handling and recovery offsets after these anchors differ by at most $\epsilon$ each. Form
$$
 d=(\Delta X_L,\Delta Y_L,\Delta_{T-1},\Delta_T,\Delta_{T+1}),\qquad c=(4,2,4,3,2).
$$
Then
$$
 \min_i(d_i-c_i\epsilon)\le\Delta_{T+2}\le\max_i(d_i+c_i\epsilon).
$$
Each entry of c counts the longest path of responses from its input. The three successive responses at 8 lead to the final handling at 21. The first of the three can also feed the earlier handling at 21 and one more recovery. The previous payment at 21 crosses at most its two recoveries. Each maximum preserves the largest upper error and the smallest lower error. Thus a record excess D above all five input differences costs at least $D/4$ in some timer.

Four is sharp for this local equation. Take period four, unit flights and handling, and recovery four at both relays. Set $s_L=0$, $X_L=2$, $Y_L=0$ and use identical dates through triple $T+1$ at 19. Increasing the next three recovery times at 8 and the last handling at 21 by $\epsilon$ shifts the required return by $4\epsilon$. This example tests the equation, leaving the remaining laboratory constraints to be checked separately.
