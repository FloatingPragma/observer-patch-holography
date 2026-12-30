# Which of two four-contact paths measures longer?

**The ordering reverses as the observers increase the number of grants they spend on the same ruler.** On the complete Level 202 quiet-exterior preparation, the left side reads larger at 4,096 grants. The right side reads larger at 16,384. An independent finite proof predicted that the right side must read larger at 2,097,152, for any common set of starting doors on the specified collector roster. The held purchase confirms the sign and all three predicted intervals. [Prediction entered before the held purchases](PLAN.md) · [Analytic certificates](PROOF.md) · [Purchase reader](measure.py)

## 2a · The observers’ measurements

Use left observer **65266**, centre **65180** and right **64128** from the [three phase-reader experiment](../../spatial/README.md). Keep their contact paths, prepared traffic and quiet exterior fixed while changing the buyer and budget. On separate copies, each observer buys N extra grants and waits for clearance. Compare each observer's recorded departures with its departures on a zero-purchase copy. If Cᵢⱼ counts the extra issues at i when j buys, the comparison for i and j is (Cᵢᵢ+Cⱼⱼ−Cᵢⱼ−Cⱼᵢ)/(3N). The grants the buyer supplied enter its departure count. Replacing all departures by incoming receipts shifts every off-diagonal reading down by exactly 2/3 and misses every held interval. The measurement uses local payment totals. It requires no synchronization between the three observers.

| Grants per buyer | Left–centre numerator | Centre–right numerator | Outer-pair numerator | Common denominator |
| ---: | ---: | ---: | ---: | ---: |
| 192 | 755 | 747 | 962 | 576 |
| 4,096 | 16,046 | 16,045 | 20,641 | 12,288 |
| 16,384 | 64,181 | 64,185 | 82,568 | 49,152 |
| 2,097,152 | 8,215,016 | 8,216,003 | 10,568,510 | 6,291,456 |

The [192-grant experiment](../collars/README.md) follows the same grants and buyers. At 4,096 grants we also ran the ordered repair service. The reader checks all three buyers' incoming payloads against the corresponding payers’ issues and checks the outgoing counts against the independent settlement totals. The higher-budget counts use the reference law’s legal queue of payments and its equality of final per-door totals across legal clearing orders. The ordered histories of the highest-budget run were not acquired. The numeric prediction concerns the counts. [Ordered books at 4,096](ordered-4096.json.gz) · [Reference-law purchases](purchase.py)

At radius 220 the high-budget runs lost **22, 21 and 25** payments to the artificial edge for the left, centre and right buyers respectively. All three local comparisons already equalled the radius-300 values. At radius 300 every payment reached a genuine working neighbour or collector, and the most distant home to issue was at radius **246**. With one resident and no extra funding outside the prepared region, the identical sequence is legal on the full sphere and leaves it cleared. This proves the finite observations on that full-screen preparation. Work supplied to a different exterior can change finite prices. [220-contact comparison](purchase-2097152-220.json.gz) · [300-contact comparison](purchase-2097152-300.json.gz)

## 2b · A prediction independent of the starting directions

The rule also bounds what the three observers would read at large budgets on the ordinary full-screen collector roster. Use both lanes, physical addresses and the protected homes of placement one. Start each buyer and its blank from the same preparation, with a resident at each working register and no further input. Extra legal traffic before a purchase may be cleared first. The limiting squared work distances lie in these outward-rounded intervals.

| Pair | Lower limit | Upper limit | Allowance to add at each end at finite N |
| --- | ---: | ---: | ---: |
| Left–centre | 1.3057309 | 1.3057606 | 116/N |
| Centre–right | 1.3058870 | 1.3059191 | 121/N |
| Left–right | 1.6797768 | 1.6798996 | 232/N |

At the largest enrolled budget the side intervals are disjoint. A network of actual contacts within 72 steps suffices to certify this order even though some of the purchased payments travel more than 200 steps. The bound uses the rule for the collectors on the complete sphere beyond those 72 steps. The result gives a common work calibration for a test of phase against distance. The two side ranges cannot both equal one value at that budget. Treating their square roots as Euclidean, the three ranges form a strict triangle. Identifying physical wavelength still requires a tracked mode and an independent relation between these prices and distance in its observer reconstruction. [Finite proof and scope](PROOF.md)

Run `python3 -IBS measure.py` for the exact acceptance tests and priced readings. Run `python3 -IBS read.py` to print the nested bounds. The [proposal code](propose.py) uses SciPy to find trial vectors. The standard-library verifier accepts the stored certificates using integer and rational arithmetic. The [native purchase runner](purchase.py) takes a budget and radius from the table and the [ordered run](ordered.py) checks the 4,096-grant payloads.
