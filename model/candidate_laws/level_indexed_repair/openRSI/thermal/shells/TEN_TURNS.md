# Two local stops test the clock windows

**2a and 2b · OW-27, with the same timing question for OW-26.** Would an independent clock counting one turn per three receipts certify the proposed [six fringe windows](SIX_FRINGES.md)? On trial 3 that tracker would have to lose or gain **more than ten turns** relative to at least one local receipt count, even if its final total were within half a turn. This is a conditional prediction for an independent clock. The delivered reports establish the order used in the test.

[Signed books](crossed.json.gz) · [Exact check](ten_turns.py) · [Other timing tests](BILL_PULSES.md)

## A comparison inside the exposure

Use the first four trials of the [seven purchases](SIX_FRINGES.md#three-equalities-at-21) on bounded Level 202 opening 1486, separately at both priorities. On trial 3 grant $(240,240,150,410)$ at $(3,10,8,23)$. On their own books count from first clearance. **At receipt 132, observer 40 already has report 249 from 19.** Subtract 19's opening count 121. The signed paths confirm that receipt 128 at 19 is in its past. In particular 19's receipt 126 precedes 40's receipt 132.

On matched copies measure the accumulated turns of two local transitions from the matched start to these stops and to the matched end. Include whole revolutions. Assume uniform phase advance in each observer's proper time, stationary comparison of the two clocks throughout a trial, and the same causal order. Allow an unknown wait from either last receipt to its closing cut. Let $s$ be 19's total turns divided by 40's on trial 3. For the interior advances $a,b$ at the two specified stops, order gives $a<sb$. This uses no bound on the time to deliver a report.

For trials 0, 1 and 3 let the end readings lie within half a turn of $(36,100),(44,100),(60,100)$ respectively. Let $q_j$ be the squared turn ratio. Under the [stationary progression](SIX_FRINGES.md#three-equalities-at-21),

$$
s^2=q_3=3q_1-2q_0 \le C=3(89/199)^2-2(71/201)^2
=\frac{560791681}{1599920001}<(16/27)^2.
$$

If both readings track their receipt triplets within $d$ turns, $42-d\le a<sb\le s(44+d)$. Consequently

$$
d>\frac{42-44\sqrt C}{1+\sqrt C}>10.01871561.
$$

Even adding 0.0006 to C for a progression residual still forces **more than ten**. For example, a lab verifying both interior advances within nine turns, with all errors included, would reject the joint assumptions. For a tracker read at every receipt, use 19[131] before 40[136]. Replacing 42 and 44 by $131/3$ and $136/3$ gives **10.56975607** as a strict lower bound with zero residual.

## How much does order alone force?

Both lower bounds are sharp to $10^{-8}$ turn for the first four signed histories with the stated progression and windows. Put $q_0=(71/201)^2$, $q_1=(89/199)^2$ and continue the progression. Take 40's totals to be $100.5,99.5,100,100.5$ and 19's to be those numbers times $\sqrt{q_j}$. Limits at window edges can be approached from the interior.

For each trial place the matched cuts at fractions 0 and 1 of the comparison interval. At a tested receipt i the local turn reading must lie in $[i/3-d,i/3+d]$. Divide this interval by that station's total advance. Process the signed postings in causal order. Place each just above the greatest of zero, its lower bound and the dates of its predecessors. The [reader](ten_turns.py) uses rational enclosures and a step of $10^{-16}$. It verifies all upper bounds at the displayed decimals plus $10^{-8}$, including every handoff, with room left before the closing cut. It does this separately for tracking every third receipt and every receipt.

This construction proves feasibility for the order comparisons. No transition frequency, physical duration, free clock, optical contrast or measured bearing was inferred from the assignment. An independent phase reference could still meet the final windows by departing substantially from the receipt dial in between. Run **python3 -IBS ten_turns.py**.
