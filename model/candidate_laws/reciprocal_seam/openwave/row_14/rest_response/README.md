# What work remains after moving the nine out and back?

**[What does the whole separated product cost?](../common_rest/README.md)** On the 80-owner sphere, put the compensating charge at least four contacts away. No placement of three connected product triples matches an available energy of the isolated neutral preparation. With two contacts of clearance a control succeeds. For the connected and one-gap layouts the cheapest product at four contacts costs over 0.02190067 more than the full neutral mean. At three contacts the sign reverses. The whole price includes the companion, leaving the isolated rest masses unresolved.

**On every simple path tested, the neutral preparation leaves more energy in the free field when the clocks average away interference between successive moves.** On the original holders the gap is +.266693, independent of where the companion sits. Both preparations still pass two tests of joint support. With just one record between the moves on each leg, 24 paths reverse the sign at full preparation duty.

This is a response to moving the group. The [opposite whole stationary ordering at four contacts of clearance](../balanced_shell/README.md) still holds. A free rest-mass ordering remains open.

[Exact comparison](compare.py) · [Joint tests](joint.py) · [Results](result.json) · [Independent propagation](test_compare.py) · [OW-14](../../solutions/row_14.md)

## One translated copy and one closed experiment

Use the [same two commissioned openings](../separated_clock/README.md#one-reference-for-the-whole-transition) with the full and half preparations. The Level 1 chart and contacts are from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Only the geometry comes from the archive. These are exploratory calculations on the [registered field and exchange rules](../../../SPEC.md#declared-construction).

Take a directed simple path x₀,…,x₁₀. On its first ten holders prepare the alternating triples, including the original distribution of the gap. Call the ten signed outward sums qᵢ in raw thirds. N has six colours, one upper and two lowers. P reverses the weak labels at the same ranks. Their companions are upper and lower respectively, at any one fixed holder off the path. Other sites are vacant. The total charge of each preparation vanishes. Start each sharp word in its stationary electric gradient with the moving modes in the common vacuum. As before, these openings, the charge table, synchronized comparison counts, controllers and detectors are supplied.

**First reading.** On fresh sharp copies put the same labels on x₁,…,x₁₀ instead. Hold the companion fixed. On all 105 seams compare the two stationary readings and sum the squares of the differences divided by 18. Average over charge patterns **after** squaring. This price G measures the change in the field. It differs from subtracting the prices of two stationary fields.

**Second reading.** Instead of preparing the second copy, shift the first one by registered full exchanges, starting at link 9 and ending at link 0. Each exchange receives into a vacancy, even on a branch where the moving entry is itself a vacancy. At the turn all nine occupied ranks have moved by one contact. Reverse the exchanges in order 0,…,9 with the field running forward throughout. Every stock, including the gap, returns to its original holder. After the last exchange remove the controls. Each participant counts comparisons on its continuing record. All 36 single or vacancy services are quiet. The field may still oscillate at every later record.

On matched runs count the [above-vacuum field energy](../../row_13/work_record/energy_reference/README.md#the-field-price-has-a-spectrum) with and without the excursion. Equivalently measure the moving occupations with weights 2ω and sum their means. The stationary gradient is identical before and after the excursion. Thus the entire excess R is energy left in the freely evolving transverse field. This identifies the field part of the work. It does not price the external controller. The c5 quadratic is conserved during the free wait. Its use as an energy meter does not assume it generates every discrete step.

## Why neither response depends on the companion

Let D be the signed owner-by-seam incidence, C the oriented seam-by-face matrix, A the diagonal face areas. Let L⁻ denote a grounded inverse of DDᵀ. The transverse projector is Pₜ = I − DᵀL⁻D. Write bᵢ for the unit vector on path seam i oriented forward. The outward electric pulse at that exchange is −qᵢ bᵢ, and the reverse exchange writes its negative. The longitudinal response follows the changes in the local outward sums exactly, since DC = 0.

For the translated copies the stationary difference is the gradient projection of the sum of the ten pulses. In the round trip their sum vanishes. For each moving mode the transverse pulse rotates between exchanges. The timing rule below makes the average inner product of any two different pulse contributions zero. With expectation over the original inventory the exact identities are

    G = E ‖(I − Pₜ) Σᵢ qᵢ bᵢ‖² / 18
    R = 2 Σᵢ E(qᵢ²) bᵢᵀ Pₜ bᵢ / 18 .

For G take the difference of conditional mean fluxes on repeated copies of each sharp pattern before squaring. Squaring single vacuum readings would include their variance. Each expression involves only measured changes in balanced arms. No division of a boundary link, subgroup choice or charge-dependent reference enters. Changing the companion's site changes a common gradient that cancels in each experiment. The formula for R also shows what the mean energy alone misses. A classical mixture of the same words gives the same price.

## A finite clock calibration

Between successive exchanges draw independent positive integer counts. Keep the same timing prescription on N and P, with no dependence on the charge word. To select the counts, remove the constant root 1 from the characteristic polynomial of I − A⁻¹CᵀC/18. Write χ for the resulting degree-26 polynomial. For the 26 moving modes the roots are cos θ, where one c3 update rotates the circular quadratures by θ. Use the coefficients of

    z (1 + z)⁶⁷ (2z)²⁶ χ((z + 1/z)/2)

as relative probabilities for the exponents 1 through 120. The code checks integer positivity after clearing denominators. In this family 67 is the first power with every weight strictly positive. The polynomial vanishes at both rotations exp(±iθ) of every moving mode. The mean rotation is therefore zero. Independent waits multiply the means. The same two-pulse cancellation results in the limit of independent uniform counts from 1 to M as M increases. The finite rule reaches it exactly on this chart. It cancels the mean field between kicks while retaining the mean squared field.

This comparison tolerates a small timing error. Suppose each independent wait has mean rotation of modulus at most ε on every moving mode. The interference term at lag k is bounded by twice εᵏ times the sum of the individual pulse prices by Cauchy. For N and P together this sum before projection is 2(24+15)/18. The gap error is at most (26/3) ε/(1−ε). At ε = 1/4000 the error is below .002168, smaller than the least full-duty margin. This bound assumes the same calibrated geometry, openings and energy meter.

**Control.** Retain the random count at the turn, and put just one count between successive exchanges within each leg. Now the cross terms on a leg remain. For pulses k records apart their transverse Gram matrix is Tₖ(Y)Pₜ with Y = I − CA⁻¹Cᵀ/18 and Tₖ the Chebyshev polynomial. Reversing the leg gives the same quadratic. The checker evaluates both legs by exact rational recurrence. The independent test propagates the signed electric and magnetic fields separately through every turn count.

## Results and the stationary counterexample

All 20,128 directed simple paths of ten links admit a fixed companion at least four contacts from the whole route. On 4,530 paths the distance from the fifth occupied rank to every holder agrees with the path ruler for every gap, both before the displacement and at the turn. These preserve the [original neutral profile](../released_ranks/README.md#what-is-released), including the positive centre and negative outer shells. The extrema below cover **all** paths. Counts refer to directed paths, with no population interpretation.

| Duty | N minus P in G | N minus P in R | Negative with one count on each leg link | Of those, profile preserved |
| --- | ---: | ---: | ---: | ---: |
| Full | +.360779 to +.574499 | +.002982 to +.392970 | 24 | 12 |
| Half | +.375257 to +.564012 | +.023782 to +.378648 | 4 | 2 |

On 12–16–0–3–1–25–66–67–65–26–60 the full-duty gap in R changes from +.002982 to −.024237 in the control. The signed profile survives. This example was selected after the survey.

On the [original ten](../separated_clock/README.md) in reverse order, extend through 5. The opening weights are reflection symmetric. At full duty G differs by +.454412 and R reads .762325 on N and .495632 on P. Compare three receiver choices on exactly those holders.

| Fixed companion | Clearance | Whole stationary gap | Closed excursion gap |
| --- | ---: | ---: | ---: |
| 78 | 2 | +.002991 | +.266693 |
| 12 | 4 | −1.453566 | +.266693 |
| 67 | 6 | −.488386 | +.266693 |

There is no contradiction. The stationary price includes the cost of closing the positive group's field on its negative companion. This cost returns unchanged at the end of the excursion. A free rest comparison would have to identify the portion accompanying the moving nine by an independent physical law. The measured excess here remains in the field **after all the holders have stopped**. Choosing that excess as a rest energy would even give opposite answers on the same holders at two clock settings.

## Can observers still identify the group?

On separate copies retain the timings, including one last independent wait after return. Compare the [two terminal permutations](../released_ranks/README.md#two-terminal-tests) with idle at two pointer angles. Sum the absolute interference signals per final word and per timing before averaging. Assume coherent bookings, no copied route labels, a parked field during analysis and full support checks. For the same three selected charge patterns as the earlier meter, the rank permutation has 12 supported pairs and the gap slide 24. In each pair at least one recombination is missing for every proper split, so mixtures of independent fragments on that support give zero.

For one pair let δ be the difference in the initial ten raw charges. The forward and reverse pulses give mean squared transverse separation at most 2‖δ‖². The terminal permutation restores the longitudinal difference. Its electric shift on the path has components given up to sign by successive prefix sums of δ. Its squared norm adds an upper bound on the terminal transverse contribution. The cross term vanishes in the timing average because of the final independent wait. Denote the resulting bound by B. The [vacuum overlap](../../row_13/persistent_comparison/README.md#why-the-bounds-hold-for-every-recorded-wait) and ω > 1 on this sphere give mean visibility at least exp(−B/72) by Jensen's inequality. Each selected pair contributes its common word probability times that visibility. The calculator rounds down using (1−B/(72·128))¹²⁸.

Across both duties and both preparations the rank score exceeds .000405 and the gap score exceeds .001091. These are ideal joint probabilities on repeated copies. Discarding which timing was used before comparing the complex signals can lose the lower bound. The tests establish joint support on this instrument. The price alone does not establish it.

**OW-14 remains Partial locally, expected 🚧.** Remove the bookings and keep the same calibrated stocks. A phase kick diagonal in their positions commutes with every free position comparison on this inventory. Neither sign of kick changes a rank's position probability at any wait. The next missing comparison is a nonzero free response of the identified group with an independently calibrated momentum and energy relation. The booked excursion does not supply it.

## Reproduce

From the research repository in the model environment, optionally append `--archive` and the mounted release's `observations` directory to the first command. The manifest and complete enrolled graph are checked. All signs and extrema in the receipt use integer or rational arithmetic.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.rest_response
python3 -B -m "$m.compare"
python3 -B -m unittest -v "$m.test_compare"
~~~
