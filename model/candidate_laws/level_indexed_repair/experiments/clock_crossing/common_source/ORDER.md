# Two distant buyers with the same local response

**Level-indexed repair v0.1 · 1, 2a and 2b · Complete Level 0.** The final law remains open. On the [first opening](PLAN.md) we noticed that buyers 22 and 24 spend the same 6,480 units and give 3 exactly the same six totals. The seventeenth payer differs. The [continuing test](ORDER_PLAN.md) asks what survives when the buyer changes without resetting any station.

## What the totals can identify

Take $N=(6,12,0)$ and let $F$ be the remaining workers, including 3. Use closed purchases and the [local matrix](PROOF.md). For a distant deposit vector $f$ supported on $F$ away from 3, the incoming counts at 3 are the turns at its neighbours. Eliminating $F$ from $Ld=f$ gives

$$
d_N=J_{NN}q,\qquad q=A_{NF}L_{FF}^{-1}f.
$$

This is the response to an equivalent mixture of inputs on the three neighbours. To see the sign, place absorbing doors at $N$ in the linear calculation. $L_{FF}^{-1}f$ is nonnegative by the minimum principle. The flux $q$ into those doors plus the flux collected elsewhere equals total funding. Nothing here assigns an individual issue to a particular deposit. No modified graph is used to generate a receipt.

Observer 3 can solve for $q$ from its three totals using the measured matrix. The [reader](order.py) checks this against elimination on the complete graph for all six other distant calibration purchases. All six mixtures have three positive components. For buyers 22 and 24 both calculations give

$$
d_N=(1938,1425,1560)^T,\qquad
79q=(138240,52920,62046)^T.
$$

The mixture is in units of the linear response. Fractional entries are no claim that the law admits fractional grants. A useful distinction survives. A single nearby deposit gives just one nonzero entry. Inferring a particular distant site generally requires more information.

## Why more scalar propagation steps do not help

Let $v=e_{22}-e_{24}$ and $A$ be unweighted working adjacency. Multiplying seven times on the archived graph gives zero on 3, 6, 12 and 0 at each power from zero through six, and the full vector identity

$$
A^7v=10 A^5v-29 A^3v+20 Av .
$$

Thus every polynomial in $A$ sends the difference to zero at those four readers. This includes the grounded static inverse by invertibility and Cayley–Hamilton. It also covers observations of a linear recurrence with identical initial conditions and identical source histories except for the buyer location, if each update combines earlier signals by polynomials in $A$. Induct on the update count. Local decisions from the four predicted signals cannot distinguish these two inputs. At 21 and 9 the entries of $Av$ already have opposite signs. The exclusion is local. Oriented door dynamics, a nonuniform medium, extra freedoms at the source and general nonlinear fields need separate tests.

## The records that distinguish them

Use the original cold copies to test the equal initial condition. In one continuous experiment per opening, follow the whole-sphere repair through each settlement without replacing the hands. Each purchase restores the hands by the [return argument](INTERVALS.md). The response at 3 always contains 4,923 receipts and 1,641 issues through each door. Slice the receipt stream there, ignoring issue numbers, grants, labels and service order. On the four fresh openings show the receiver one purchase from 22 then one from 24. Save just the first differing ordinal and the two payer names there. Apply the rule to each of four further purchases.

| Opening | Ordinal | Buyers reported in order | Correct using only the original receipt 17 rule |
|---|---:|---|---:|
| 63427, earlier copies for calibration | 17 | 24, 22, 22, 24 | 4 |
| 63440 | 2 | 24, 24, 22, 22 | 2, two undecided |
| 63441 | 1 | 22, 24, 24, 22 | 2 |
| 63442 | 3 | 24, 24, 22, 22 | 4 |
| 63443 | 6 | 22, 24, 24, 22 | 2 |

All 20 reports agreed with the donors. On the fresh openings alone the earlier rule got ten right, four wrong and two undecided. The placement and funding protocol are supplied. These are deterministic repeated purchases. The four checks within one opening share the same door preparation. The public schedule is absent from the decoder. A first difference in local credits gives no time of flight. To transfer this reading to an unknown opening without teaching the two examples would require a new prediction.
