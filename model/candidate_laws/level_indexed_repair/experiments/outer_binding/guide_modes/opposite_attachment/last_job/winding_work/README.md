# Six buyers can price a circuit while one job moves freely

On bounded Level 202, six observers priced two baskets of ordinary work while a job released by 195 travelled around them. On the held 653-grant opening, their first basket went from six grants **more expensive** than the second to twelve grants **cheaper**, then back to six grants more expensive. All six neighbouring circuits showed the opposite three-grant change and recovery. The released job received no further funding. Each buyer made its purchases on a separate restored copy. [Locally frozen forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/57bc6e1b56d496adc0ae98a4c063727e1cd50f57) · [Signed sales and free flights](sales.json.gz)

### What the six observers bought (2a)

The circuit is 419→482→555→632→559→486→419. Each seller bought six successive transfers and counted how many fresh grants it had needed when each of its two circuit neighbours received a second payment. The first basket adds the six prices towards the previous neighbour. The second adds the six towards the next. The same six sales at each station give both prices. All six sellers’ signed issues match their payees’ receipts.

| 419’s free-flight receipt, 653 opening | First basket | Second basket | First minus second |
| --- | ---: | ---: | ---: |
| From 356, first receipt | 33 | 27 | +6 |
| From 486, second receipt | 23 | 35 | −12 |
| From 482, third receipt | 35 | 29 | +6 |

The price difference changed by **−18** between the first two receipts, then by **+18**. Individual bills could still differ when the difference returned to its earlier value. Each seller also bought on its **own** precomputed local issue-or-receipt count on an independent run. The second row used local counts 3, 4, 4, 2, 4, 4 in the listed order. This gave exactly the same signed sales as the copies taken at 419’s second receipt. All eighteen comparisons across the three rows agreed. [Local purchase checks](local.py)

### What persists after free repair (1, 2b)

The [original 354 release](../README.md) revealed the circuit. The registered prediction then used the surveyed source and payment rule to choose four higher doses before collecting their new sales. Dose 653 returned to 419 on transfers 30, 78 and 84 and ended at 470 after 119 transfers. For both 354 and 653, the six neighbouring price differences changed by +3 apiece while the central difference fell by 18. All seven differences returned exactly to their first-receipt values on the third. The 355 job gave 419 only one receipt. Its 66 transfers and the 354 job’s 82 transfers carry identical net directed current on every edge over the completed releases.

The other held doses tested the final difference on the central circuit. Relative to their own opening, 584 gave **0**, 650 gave **−12** and 664 gave **+9**. The last two jobs finished in the passive collector. Local sellers could still measure a price change after the job had left. All seven forecasts agreed on all 21 cuts, including in the reversed service enumeration. [Numerical predictions](forecast.json) · [Cut and control definitions](PLAN.md)

On these one-job cuts every seller holds at most two units. The second use of a door at rank `r` costs `5 + r − stock` fresh grants. Subtracting two such bills cancels the stock. Each directed payment changes their difference through the advance of the paying door. Summing the six measured changes gives minus three times the number of directed steps around the circuit, with steps in the opposite direction subtracted. The [previously tested reciprocal work meter](https://github.com/FloatingPragma/observer-patch-holography/blob/f11e5b592ca81e6c185ad659f6f28dadbd0ed373/model/candidate_laws/level_indexed_repair/experiments/particle_identification/propagation/ordinary_front/single_issue/absorbers/recombine/circulation/reciprocal_work/README.md) supplies this finite implication. Here the circuit, its reversal and the prices came from a freely moving, independently priced job. Identifying a magnetic moment or intrinsic spin would still require an independent coupling and calibrated rotation on the same excitation.

Run `python3 -IBS read.py` to verify each bilateral free transfer and the 3,024 purchases per enumeration against the frozen predictions. With the native dependencies, `python3 -IB acquire.py` reproduces the complete archive and `python3 -IB local.py` buys on the six sellers’ own records. Archive SHA-256: `5c97d903e7a82b6b00cf06fbd21e606e4e788c9acb418d981c6a42b0636a5214`.
