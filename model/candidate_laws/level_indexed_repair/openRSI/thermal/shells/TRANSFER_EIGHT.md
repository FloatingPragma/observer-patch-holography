# What can 40 have heard by receipt 142?

**2b · bounded Level 202 opening 1486.** On an [eighth preparation](SIX_CUTS.md#where-the-early-prediction-fails) two numerical tables fitted on the [seven](SEVEN_PLAN.md) each fail a comparison **inside the first purchase**. Even choosing a fresh constant conversion between local units and independent origins cannot save either table. The test uses the delivered marks at both priorities. It is retrospective.

| Frozen prices | Comparison at 40 | Latest possible count from 19 | Delivered |
|---|---:|---:|---:|
| [Six preceding advances](SIX_BITS.md) | 142 | at most 169 | 170 |
| [Phase and arriving advance](WHOLE_HOLD.md) | 151 | at most 190 | 191 |

Use command, route and shift zero, thresholds 113 and 118. Supply grants $(520,381,96,6,3,34)$ at $(3,10,8,21,38,23)$. Number receipts from first clearance. Write $f_i$ for the latest count from 40 at receipt i of 19, subtracting 122, and $g_j$ for the latest count from 19 at receipt j of 40, subtracting 121. Both comparisons concern $g$. The [archive](six_cuts.json.gz) has 198 and 153 receipts per purchase on this preparation.

[Refitting all sixteen prices](REFIT_EIGHT.md) gives a separate test requiring matched periods and two registered clearance orders.

## Three delivered comparisons

Write the local sums of the frozen prices as $a_i$ at 19 and $b_j$ at 40. A stationary comparison preserving causal order dates the receipts by $\lambda a_i+c$ and $b_j$ with $\lambda\gt 0$. The origins and conversion are free. Allow any relay delays consistent with the order.

| Prices | $i$ | $j$ | $k$ | $\ell$ | $m$ | $n$ | $L$ exceeds | $U$ below |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Six preceding | 35 | 34 | 88 | 61 | 170 | 142 | 1.00308 | 0.99809 |
| Arriving | 83 | 58 | 167 | 139 | 191 | 151 | 1.47378 | 0.96158 |

In each row $g_j=i$ and $f_k=\ell$. Thus 19's interval from $i$ to $k$ strictly contains 40's interval from $j$ to $\ell$. If $g_n\ge m$, 40's interval from $\ell$ to $n$ strictly contains 19's from $k$ to $m$. Hence

```math
L=\frac{b_\ell-b_j}{a_k-a_i}<\lambda< \frac{b_n-b_\ell}{a_m-a_k}=U .
```

The intervals are incompatible. The [replay](transfer_eight.py) verifies $g_n=m$ and all three directed paths on the signed books. The first path from 19 to 40 goes through 8, 3, 10, 23 for the first row and 8, 21, 38, 23 for the second. Both returns go through 23, 10, 3, 8. Both final paths go through 8, 21, 38, 23. No clearance order or travel time enters.

* For six preceding advances the price through $n$ is known at 40 by $n-1$. Prices at 19 use only phase. Use the published seed and the full exception word. All 13 price slots already occur in the seven. On this purchase the three-bit shortcut changes only the gap ending at 34, which cancels out of the test.
* For arriving advances the bound in the table uses the recorded gaps. To predict without the last reading, keep only 19 through 167 and 40 through 150. Give 19 the cheapest allowed price at each later phase and 40 the most expensive possible price for 151. Even then $U\lt 1.12090$. Hence the final report is excluded before pricing it from its answer.

If every gap can vary independently by a fraction $e\lt 1$, feasibility still requires $L(1-e)^2\lt U(1+e)^2$. With the observed inputs, at least one price must change by more than 0.124% for the first table and more than 10.63% for the second.

## Two controls and the scope of the test

For each $(p,q)=(20,19),(59,57)$ use [one price per receipt and another per count advanced](DARK_HOLDS.md). Put $A=198p+153q$, $B=153p+198q$. The dates

```math
B[pi+q(f_i+2)],\qquad A[pj+q(g_j+4)]
```

respect the signed paths through **all six purchases**, at both priorities. At purchase $h$ the last receipts at both endpoints have date $hAB$. The replay propagates the latest preceding dated event in local and matched payment order, checking strict separation at every next dated event. To date all remaining events use the latest inherited date plus a sufficiently small positive multiple of topological rank. Use the preceding terminal date as a lower bound at the start of a purchase. The finite positive gaps leave room for every posting and clearance between purchases.

On the seven, relays with unrestricted delays cannot give an extra test of the [six-advance fit](SIX_BITS.md) by their order alone. Within each purchase the records propagate the latest endpoint counts along each local and payment edge. By induction, a directed path from a receipt forces at least its count at the destination. Thus checking all positive carried comparisons, local order and the separate clearance orders already checks every path between dated endpoints. The same extension argument applies. The [controller comparison](ONE_BOUNDARY.md) already separates the arriving-advance fit on the seven if the stops are included.

The eighth preparation tests transfer of these two **numerical** calibrations. It leaves other prices, variable conversions, the physical clock and the square-root target itself open. There is no new elapsed-time or phase reading here.

Run **python3 -IBS transfer_eight.py**.
