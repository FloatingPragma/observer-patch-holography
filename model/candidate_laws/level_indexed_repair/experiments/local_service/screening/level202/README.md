# Two waiting observers on the bounded Level 202 patch

Observers 0 and 5 identified which **one of 6,424 forwarding stations** had been funded, using just two receipt counts. The readings **(9,545, 1,848)** select station 3. **(9,530, 1,788)** select station 7. The identification works with the dose withheld and every initial door direction left unknown. It assumes a single funded site, the previously measured contact roster, a cleared opening and the stated waiting apparatus.

| Funding (withheld from the reader) | Forecast at 0 | Forecast at 5 | Gate closing credits (0, 5) | Remaining dose interval from both counts |
|---|---:|---:|---:|---:|
| 16,384 at 3 | 9,526–9,565 | 1,832–1,866 | (11,501, 3,784) | 16,349–16,416 |
| 16,384 at 7 | 9,512–9,551 | 1,772–1,806 | (11,486, 3,724) | 16,348–16,415 |

Both clocks began these exposures at their own readings, 1,956 at 0 and 1,936 at 5. When 5 spent its stored excess first, 0 gained **1,275** or **1,235** further receipts. Given 5's captured stocks, the forecasts were 1,245–1,304 and 1,204–1,263 respectively. Opening 0 first instead delivered **6,356** or **6,346** extra receipts to 5, inside 6,326–6,383 and 6,316–6,373. In each case the remaining gate's cumulative count agreed exactly with an independent exposure in which it alone waited throughout. The blank gave zero at both gates. [Measured books and intervals](readings.json)

## Preparation and prediction

Observers 0 and 5 agree to retain incoming work. In separate exposures, the laboratory funds one of 0's two other neighbours, 3 or 7, with 16,384 ordinary units. Which donor was used, and what can the observers predict if one of them resumes paying?

The calibration precedes every new grant. We regenerate the canonical 202 patch, placement 1, seed 1499, stock 4, reversed incoming priority, then repeat the registered funded flight and let it clear. The resulting opening matches the [published postflight](../../../../observer_trials/README.md). At each of its 6,426 working sites the books identify the three contacts. Opposite sides match on all 6,639,699 prior working tickets. The smallest directed working-side sample has eight payments. The collector previously received 19,300 payments through 430 outlet doors. Each working site has one resident. Its last issue identifies its next cyclic door. The count forecasts permit **every** opening door. No extra calibration release has to complete whole turns.

The source is the only site externally funded in each new exposure. The laboratory holds the registered stations' issues and schedules each other payer through its ordinary next door until the released work clears. The gate order specifies which withholding instruction ends first. Reopening spends the excess at that gate and supplies no further work. There are two joint runs with opposite reopening orders, plus each gate waiting alone, for each donor. A zero-dose exposure checks the apparatus at rest.

## Finite bound on every forwarding site

Let the original collector have value zero. With a specified set of waiting gates, give the counted gate value one and every other waiting gate zero. The unique interior harmonic function with these boundary values is denoted by $h$. The [published integer Green columns and positive barrier](../../../../observer_trials/data/green-certificate.json.gz) refer to the graph reconstructed from the earlier books. We combine the two rounded columns so the **gate boundary values are exact**. For a single gate we divide its column by the value at the gate. For two gates we invert their two-by-two matrix at the gates. The reader checks a positive determinant and both boundary values with integer arithmetic.

Write the resulting array as $z/d$, let $L=3I-M$ count all physical doors, and put $r=\max_{v\ {\rm forwarding}}|(Lz)(v)|$. The archived barrier $w$ is positive and $Lw\ge\beta=268435454$ on the original working set. On the forwarding set, retaining the old neighbour values of $w$ at the new gates still gives that inequality. Applying the maximum principle to each sign of the residual gives
\[
 |h(v)-z(v)/d|\le r w(v)/(d\beta).
\]
The exact gate and collector errors are zero. This certifies every site, including sources other than the two enrolled here. With both gates waiting, the largest value error is below $4.05\times10^{-11}$ for either field. The reader propagates both endpoint enclosures to an upper bound on $D=\sum_v\max_{j\sim v}|h(j)-h(v)|$ over forwarding sites. A complete set of three issues at any such site has zero net effect on weighted holdings. A one- or two-issue tail contributes at most that site's term in $D$. In the joint exposure $D$ is below 20.029 payments at 0 and 17.284 at 5. For $N$ units released at $s$ and counted gate receipts $C$, $|C-Nh(s)|\le D$. The grant, conservation, ordinary cyclic issues, working-site clearance and gate boundary condition are exactly the premises checked here. [Finite counting theorem](../TwoGateCount.lean) · [Exact integer verifier](forecast.py)

## Withholding both the donor and the dose

The reader receives just two waiting-gate counts and the statement that exactly one forwarding station was funded. It tries every one of the 6,424 possible donors. Suppose a site's harmonic value at one gate is in $[a,b]$, with $a>0$, and the observed count is in $[l,u]$. Any compatible positive integer dose must then lie between $\max(1,l,\lceil(l-D)/b\rceil)$ and $\lfloor(u+D)/a\rfloor$. Intersect the necessary intervals from both gates. For an exact observed pair put $l=u$ at each gate. A surviving interval can contain unrealizable doses. Exclusion of every other site establishes the donor when the true source is in the stated class.

This distinction can be predicted **before any new grant**. Across the entire two-gate forecast rectangle for donor 3, the only site that survives is 3, with a necessary dose between 16,316 and 16,451. For donor 7, only 7 survives, between 16,317 and 16,451. Gate 0's predicted counts overlap between the two exposures. Both sources have the same graph distance from each gate. Several funded sites or a new outlet roster would give a different inverse problem.

## Which records are compared?

**2a · Observer measurement.** The count is the increase of each waiting observer's receipt credit during that gate exposure. Its three payers match payloads and order on each corresponding door. Two local end credits delimit the same controlled funding exposure; they do not measure elapsed time between observers. All sites' six direction counts, actual words from each gate and every immediate neighbour, the source funding version and gate closing credits are preserved. Only the two gate totals enter the source test.

**2b · Shared events.** All working contacts have matching issue and receipt totals in each clearance. The detailed gate neighbourhood books also identify each gate ticket by payer, door and order on that contact. Endpoint work and per-door totals agree with both single-gate schedules after the final reopening. Other stations' within-exposure order is outside the compressed archive. A native rerun recreates their full words in memory. No common clock is supplied by a schedule.

The counts constrain the site of paid funding and redistribution on this finite instrument. Establishing an electric response still requires an identified mobile charge, physical separation or range, mechanical work or force and an independently fixed coupling. The mounted withholding operation and funding are parts of the apparatus. The patch is a bounded preparation with outlets.

Run `python3 -IBS read.py` for a cold standard-library check or `python3 -IB acquire.py` for a complete native reacquisition including the previous calibration. [Compact paired records](books.json.gz) · [All measured and forecast counts](readings.json)

A two-donor control reproduces the first pair of counts exactly. For the second pair, a finite bound requires at least 12,355 units to have entered at 7, even with arbitrarily many other donors and unknown dose. [Multiple-donor control and bounds](mixture/README.md)

With the same apparatus, 0 can read its two incoming contacts separately. Its own journal then gives a lower bound on the funding at a specific neighbour for both the original exposure and the imitation. [Local payer counts and control](payer/README.md)

All 62 conserved ternary stock-and-door inventories on these same contacts assign zero to the original donors 3, 7 and 18. In a new five-unit test, positively, negatively and neutrally assayed sources give both waiting observers identical paid receipts and work. [Source sign and transfer control](source_assay/README.md)
