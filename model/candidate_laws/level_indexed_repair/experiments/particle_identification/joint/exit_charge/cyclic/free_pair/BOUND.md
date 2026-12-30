# Can relative delay alone carry the rotations of the cell?

**A fixed passive guide can preserve a gap or reflect it. On a finite set of gaps it cannot permute them in a cycle of length greater than two.** This limits an interpretation of the [two-payment signal](README.md) on level-indexed repair v0.1. The final law remains open.

The [general timing bound](TIMING.md) covers more arrivals. Preserving all eight stopped answers through passive commands takes at least eight slots.

## 1 · A bound for any fixed guide

Use the alternating lanes of the service rule, any fixed cyclic hands and fixed opening balances of at most one. Two unmarked units enter at fixed ports. Only their arrival times vary, by whole lane periods. Use the same contacts, hands and balances at each new copy of the guide. Allow loops. Require the runs to finish. Match an output by address and receipt number, with that receipt present throughout. Compare two such outputs by their signed separation, or take its magnitude.

Delay the second input by $s$ service halves, with $s$ even and positive. Each matched output moves later by between 0 and $s$ inclusive.

1. At every service cut, the earlier experiment has admitted at least as many inputs at each station. Induct on the cuts. After a visit the total issued by a worker is the smaller of its previous total plus three and the positive part of its initial stock plus cumulative receipts less one. Both expressions are monotone. Between visits the issued total stays fixed.
2. The issues at every worker follow a fixed cyclic list. A longer prefix includes at least as many payments to each neighbour. Thus the same comparison holds for all incoming counts at the next cut, including in the presence of feedback. The earlier experiment reaches each numbered receipt no later.
3. Delay **both** inputs by $s$ instead. Before the inputs no one can pay. By lane periodicity this moves every receipt by exactly $s$. The experiment that delays just the second input lies between these two.

Subtracting the two output shifts bounds the change in their separation by $s$. Taking the absolute value cannot increase the bound. Equal shifts of the inputs are irrelevant. Thus the response is nonexpanding in the signed input gap. For an unsigned input fix the order or require the same response for either order. The proof uses service order on the law. It does not give the observers a duration.

On a common finite gap alphabet a permutation has a positive power equal to the identity. No distance can shrink at any step, since it must return to its original value. A distance-preserving map of a finite subset of a line either fixes the two endpoints or swaps them. Distances from an endpoint determine every other point. The only possibilities are identity and reflection. On the prepared alphabet $\{0,4\}$ the [I and X guides](layout.py) attain both.

## 2a and 2b · Consequence for the sign

For the [eight source preparations](PLAN.md) the two stopped drives in execution order give

$$
U=(4,3,7,2,0,1,5,6),\qquad V=(6,7,4,5,3,0,2,1)
$$

in image lists starting at zero. Direct composition gives $(UV)^2=U^3=V^3=(4,7,5,6,0,2,3,1)$. In particular the square sends 0 to 4. On the interval alphabet every reversible UV would square to identity. A representation by such gaps therefore has to identify these two openings. The detectors distinguish those openings in a release, so a reversible implementation of the drives by that gap alone fails.

This is a test of a proposed carrier. It leaves open more than two arrivals, variable input ports, retained local records, active references and changing apparatus. In particular a station can already distinguish opposite first payers at T. That comparison uses information discarded by the gap. A charge assignment or a spinor response needs its own test.
