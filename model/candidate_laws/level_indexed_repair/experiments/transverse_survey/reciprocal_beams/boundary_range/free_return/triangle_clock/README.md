# Which clock is being compared when a payment comes back?

On a bounded Level 202 opening, observer 13 funded 128 ordinary single units, one after the previous unit cleared. Observers 13 and 47 received **285 and 222 payments**. When 47 funded the next 128 on the same bank, they received **218 and 280**. The two observers stayed at the same contacts. Moving the source changed the ratio of their receipt counts in the direction predicted by the contact graph. [Registered source swap](SWITCH.md) · [Paid journals](switch-books.json.gz) · [Counts and predicted rates](switch-readings.json)

| Screen | A and B | Receipts at A and B when A pays | Receipts at A and B when B pays next |
|---|---|---:|---:|
| Complete Level 3 | 0 and 134 | 239, 190 | 188, 264 |
| Complete Level 4 | 0 and 518 | 292, 234 | 232, 307 |
| Bounded Level 202, opening 1503 | 13 and 47 | 285, 222 | 218, 280 |

Reversing the order gives the same direction on all three banks. Both orders end with identical cumulative counts at the two owners for each screen. The predictions concern credits per admitted unit. Interpreting a credit as elapsed physical time still needs an independent observer calibration. A proposed gravitational clock measurement would have to separate any effect of the source's gravity from the arrival traffic the clock counts.

A [three-neighbour count](traffic_control/README.md) predicts the receipts at 51 even while its book and all internal transfers are hidden. A [two-target experiment](ranging/README.md) lets 47 recognize both responders on its own marked clock and test whether a return measures physical range.

## The timing comparison that fails at one credit

Follow one freely moving unit. When 13 issues it and 47 later receives it, the two journals put those events in causal order. An arrival back at 13 gives another comparison in the opposite direction. Try to describe the dates with a stationary affine calibration of each local clock. Give each observer an arbitrary positive rate, a free choice of origin, and a window of width w measured in its own credits for every event stamped k, from k to k+w in that calibration. Allow all nonnegative propagation and service delays. No elapsed time is taken from the simulator.

On opening 1503, placement zero, three flights alone exclude w=1. On grant 41 a departure at 13's credit 1982 precedes a receipt at 47's credit 1916. On grant 56, 47's credit 1951 precedes 13's credit 2005. On grant 5, 47's credit 1837 precedes 13's credit 1917. For r the fraction of the two proposed credit durations contributed by 13, eliminating the clock origins gives **w≥35−58r and w≥144r−79**. They meet at r=57/101, w=229/101, about 2.27 credits. The reader checks a common offset against every enrolled same-flight comparison at this infimum. Any required positive transit duration raises the lower bound. The proof uses the order of actual single-unit transfers, with no assumption about the clocks at the intervening homes. [Three flights and their ticket identities](comparison.json) · [Exact elimination](affine.py) · [Lean proof](Clock.lean)

All six enrolled clock pairs on all 80 source preparations fail the one-credit test. Even the smallest required width is 20/19. A test using only the duration of a return enclosing a span on the other clock detects none of these exclusions. These infima concern individual pairs and the registered within-flight precedences. A whole spacetime with every observer and physical distance would have more constraints. The order of the original receipts remains consistent. [Protocol](PLAN.md) · [Paired flight verifier](read_triangle.py) · [Every optimum and witness](triangle-readings.json.gz)

## A coarser clock comparison that does hold

47 has its own sequence of funding marks. The single surplus and its paid chain identify which launch supplied each receipt. On this reciprocal three-door graph, the long-run receipt count per grant at each named observer is fixed by the contacts. For 13, 47 and 51 the rates per grant at 47 are respectively **1.7111, 2.2012 and 1.6668**, each certified within 0.000076 of the unrounded central value. This conclusion permits irregular gaps between receipts. The empirical range of deviations on 1501/0 failed on every held 1503 placement for four of the six observers. The finite bound from the payment rule covers every enrolled flight and makes a prediction for any subsequent dose in the same single-source regime. [Exact error budgets and held checks](rate-readings.json) · [Cold verifier](count_rate.py)

For observer j set the collector potential to zero. At a working home u let g(u) equal the mean over its three contacts v of 1{v=j}+g(v). The finite grounded graph gives a unique solution. Around every full door turn the three differences 1{v=j}+g(v)−g(u) sum to zero. At any prefix, at most two unmatched terms remain per home. A two-term remainder equals the negative of the omitted third term. Summing over the actual transfers telescopes: after n clearings the credit count at j differs from n·g(47) only by this bounded remainder. While one unit is still at h there is also the term −g(h). This extends the earlier two-issuer calculation to the incoming clocks and the still-moving unit. [Earlier native share measurement](../../../../../../observer_trials/README.md) · [Rotor-walk discrepancy theorem of Holroyd and Propp](https://arxiv.org/abs/0904.4507)

The numerical certificate uses integer potentials in units of 2⁻⁴⁰. For n working homes every entry of the inverse grounded Laplacian lies between zero and n. Indeed a unit injection has its largest potential at the source, and the drop across any edge is at most one: a cut between its endpoint potentials carries at most the unit injected, with all crossings down the potential. A simple path to the collector has at most n edges. A maximum equation residual ε therefore changes each potential by at most n²ε. The verifier checks reciprocity, connectivity to the collector, residuals and the three-door remainder with integer arithmetic. The supplied opening and the location of the source specify this rate; varying the source gives the independent comparison in the table. [Certificate data](potentials.json.gz) · [Numerical witness generator](propose_rates.py)

## How large could the triangle be on the same free flights?

47 can follow a paid unit through both 13 and 51 and back to itself. A sequence of genuine returns in one flight bounds the sum of the distances between the visited vertices by the signal speed bound c times the duration on 47’s clock. Multiple journeys bound different sums of the three sides. On 1503/0 two windows give 1,3,1 traversals of the respective sides within three credit bins and 2,0,2 within two. Adding a third of each inequality bounds the entire perimeter by **5cT/3**, given a stationary triangle and an upper duration T for each of 47’s credit bins. This needs no stationary calibration for the other two receipt clocks. [All window constraints and finite certificates](triangle-readings.json.gz)

For a Euclidean triangle of perimeter P, its area is at most P²/(12√3). If this triangle is the whole physical common face on the free-flight histories, and the measured count entropy and fixed-volume stationarity apply there at t=½, the odd-minus-even mean area must be ln(3)/(2η). Applying the caps separately to the eight odd preparations, with nonnegative even areas, gives the following necessary calibrations.

| Bounded Level 202 opening | Lower bound on η(cT)², approximately |
|---|---:|
| 1499 | 4.92 |
| 1500 | 4.87 |
| 1501 | 5.58 |
| 1502 | 4.94 |
| 1503 | 4.18 |

The previous 4.13 floor used separately primed relays. The new test uses ordinary free discharges from the original four-source clearing. On 1503 these are the same first 64 discharges in the independent clock, work and detector-area history. Applying the caps to a varying effective geometry still requires the distances to remain stationary during the respective windows, the speed bound, the complete proper face identification and the physical first laws on those preparations. The count-entropy maximum with the early-work fraction held fixed leaves the work-changing direction open. [Exact source-group bounds](comparison.json) · [Same-bank area and work](../../six_receivers/clock_area/README.md) · [Which entropy is stationary?](../../six_receivers/clock_area/work_equilibrium/README.md) · [Direct return-work ruler](resistance/README.md)

### Does choosing the largest possible triangle give the required response?

For each placement, fit the largest Euclidean triangle consistent with all of 47's return times. Express areas in units of (cT)². At the reference source mixture the entropy prediction requires the odd preparations to have **larger mean proper area** than the even ones when η is positive. On held opening 1503 the largest permitted triangle instead gives a mean difference of **−0.00369424**. Combining completed returns across separate grants on 47’s clock gives **−0.00303011**. The second comparison requires stationary sides between successive grants as well. Each difference has a certified error below 0.00000002. [Area certificates](area-certificates.json) · [Results by opening](area-results.json)

| Bounded opening | Odd minus even, within a single flight | Odd minus even, also using successive grants | Necessary η(cT)² from the successive-grant areas, rounded down |
|---|---:|---:|---:|
| 1499 | −0.00503333 | −0.00066106 | 5.40 |
| 1500 | −0.00066106 | exactly 0 | 5.00 |
| 1501 | exactly 0 | exactly 0 | 6.21 |
| 1502 | −0.00342996 | −0.00342996 | 5.51 |
| 1503 | −0.00369424 | −0.00303011 | 4.74 |

All five openings exclude identifying the maximum area with the physical face for either window convention, independently of the value of positive η under those first laws. Where the first enclosures included zero, the even and odd groups have the same multiset of maximum areas exactly. [Exact equality proof and replay](EQUALITY.md) A smaller area may still satisfy the bounds. The last column applies to **any** compatible physical triangle under the same premises: even if its even-preparation areas approach zero, its mean odd area must be at least ln(3)/(2η).

This gives the next ruler a quantitative target. On 1503, subtract its independently measured area from the maximum allowed for each placement. In the within-flight comparison the even group’s mean shortfall must exceed the odd group’s by **at least 0.00369422 + ln(3)/(2η(cT)²)** in normalized area units. A common offset or a common positive rescaling applied to all maximum areas cannot supply the required sign. [Finite implication](Clock.lean)

A common *smaller* ruler can pass every timing bound with either sign. Give each odd placement an equilateral triangle of side cT/3 and each even placement one of side cT/6, on all five openings. Substituting those sides satisfies every return inequality in both protocols. Swapping the labels also passes. One third is the sharp common side cap for each group, reached on 1501/4 and 1501/5. The first assignment gives an area contrast of √3(cT)²/48, which meets the entropy target at the **chosen** calibration η(cT)²=8√3 ln(3). These are compatible triangle assignments on the timing records. The independent ruler must decide between them. [Replay both choices](equal_sides.py)

For semiperimeter differences x, y and z, Heron’s formula reads A²=(x+y+z)xyz. Each lower certificate is a feasible triple. For any feasible alternative, take the ratios of the four positive factors to those at the certified triple. Their product is the squared-area ratio. The arithmetic–geometric mean inequality bounds that product by the fourth power of their arithmetic mean. Nonnegative rational combinations of the return inequalities bound that mean for every feasible triangle. An exact reader checks both certificates on every placement, including the degenerate boundary by continuity. [Verifier](max_area.py) · [Registered comparison](PLAN.md)

Run `switch_native.py` with the simulator interpreter and `-IB`. The readers `read_switch.py`, `count_rate.py`, `read_triangle.py`, `compare.py` and `max_area.py` run with standard Python and `-ISB`. Rebuilding the rounded potentials with `propose_rates.py` and proposing area certificates with `max_area.py --record` use NumPy and SciPy. Check `Clock.lean` in the repository Lean toolchain.
