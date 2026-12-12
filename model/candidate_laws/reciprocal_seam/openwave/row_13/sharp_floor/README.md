# How much work does it take to separate three identified groups?

**[Can ordinary repairs form both charge patterns on the same nine holders?](../field_tags/README.md)** Two ordinary repairs on six prepared colours give the same three identifiable groups without delivery bookings. Half the copies are neutral and half positive. A distant pulse tells which transfer occurred at 32 but cannot reveal the total charge. All four outcomes keep the nine together under isolated exchanges on disjoint contacts. A controller can extract work and split the positive example in two moves. Wider isolated operations can also separate the nine.

Two prepared sets of nine holders each keep three charges and their colour correlations through every allowed free wait. **Every separation by individual whole exchanges has a positive peak cost** even if observers let the three groups dissolve. The least increase is **1/18 neutral** and **0.00822475774 positive**. One occupancy report distinguishes a neutral control that comes apart for free despite matching every electric reading.

Neutral fragments can finish at the original work if they lose their group identities. For the positive preparation even a lower final price is possible. The peak during exchanges and the final energy of fragments answer different questions.

[Neutral source](source/README.md) · [Positive source](positive/README.md) · [Distances and transfer](result.json) · [Search](floor.cpp) · [Checks](test_study.py) · [Inequalities](Gap.lean)

## What the observers do

Use the complete 80-owner, 105-contact Level 1 enrolment of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the contacts. These are calculated follow-ups under the [electric rule and c2–c6](../../../SPEC.md#declared-construction). Each holder records occupancy and sums its outward electric means in thirds. Facing signs cancel. Compare sharp preparations above the same transverse vacuum. Each observer counts continuing records under c3 and c6. Distance counts enrolled contacts.

| Core | Groups, weak holder first | Companion | Cuts in thirds | Work |
| --- | --- | --- | --- | ---: |
| Neutral | (0,3,16), (9,6,37), (8,4,11) | 38 upper | −1, −1, +2 | 1/3 |
| Positive | (30,31,69), (49,46,51), (71,34,68) | 39 lower | +2, +2, −1 | 0.938991644 |

Start with two doubles and six prepared colours at their balanced stationary field. Temporarily move colours to admit two strict services. Restore the colours and deliver the neutral partners by booked exchanges. Both lower charges stay on **1/4** of trials given the services, prepared colours and timing. Keep every collar on that outcome. The receipts include the other outcomes. Adding one face step in the neutral preparation preserves all charges while adding 31/87 to the squared transverse displacement.

On fresh copies compare three internal colour pair exchanges and two exchanges of pairs. Five certain odd outcomes identify the supplied grouped determinant in the tested colour space. All singles and vacancies are quiet after the bookings end. Free field comparisons preserve the stationary readings and act alike on the colour alternatives. Light flavours and the origin of the preparation remain open.


## What if the three charges must remain identifiable?

Require three disjoint, internally connected triples, each with two colours and one weak holder, with the three cut values in any order. Allow all regrouping and any exchange score. Count components among the nine holders alone. With the companion at least two contacts away the least stationary work is as follows.

| Core | Together | Two components | Three components | Fixed stations where together costs less, ties, costs more |
| --- | ---: | ---: | ---: | --- |
| Neutral | 0.333333333 | 0.369585374 | 0.407490265 | 80, 0, 0 |
| Positive | 0.461263376 | 0.461263376 | 0.485723101 | 1, 19, 60 |

Compare each fixed station with the cheaper of the two splits. The neutral launch beats every qualifying split by over 0.03625204. The positive minima tie even at the same station 74. With a three-contact exclusion the positive two-component minimum is already cheaper. The [table](result.json) includes each minimum distance, witnesses and reversals. The last column compares only stations allowing all three alternatives. At larger exclusions even the neutral sign can reverse at particular stations. These are exploratory choices.

The [exact enumeration](study.py) takes all 183 connected triples. Choose three disjoint ones, distinguishing the minority and ordering the other two by index. Choose the weak position in each and one of 71 exterior stations. This gives 4,521,579,975 possibilities per sign. The C++ loop sums three self prices, three cross prices and the interaction with the probe using signed 128-bit integers. Each scaled inverse entry is below 10²⁴ in magnitude and the absolute charge sum is 12. Every intermediate fits. Python reconstructs all 4,312 reported winners from the direct quadratic form, component counts and distances. An independent incidence solve checks the published minimizers. Ties keep one witness.


## Why a neutral split costs more

Let D take outward sums and F be the least squared electric gradient with DF = q. By the [field identity](../unconditional_breakup/PROOF.md), 18W ≥ ‖F‖². Let ℓ mark the two lower holders. Each has charge −3. With r = F + Dᵀℓ,

    ‖F‖² = 12 − ‖Dᵀℓ‖² + ‖r‖² ≥ 6 + ‖r‖².

In a neutral split take the component containing the +2 triple. Its total charge is +1 or +2. No exterior lower touches it, since any such contact would join the components and the companion is upper. The outward correction Dᵀℓ at its boundary is nonnegative. The sum of Dr there is positive. Dr is integral and balanced, so distinct owners have residual divergences at least +1 and at most −1.

If they are nonadjacent their incident squares sum to at least 2/3. If adjacent, call the shared reading t outward from the positive one. For t ≤ 1 the two remaining pins on each side together contribute at least (1 − t)². The shared pin adds t². For t > 1 that pin alone suffices. Thus **W ≥ 13/36** on any simple graph of degree at most three. The [Lean proof](Gap.lean) checks the integer-scaled inequalities given the cut and incident accounting. The graph supplies that accounting.

### The same two readings as in OW-23 give the exact price

The [charge calibration](../../row_23/charged_standard/README.md) gives a sharper argument on this sphere. If ‖Dr‖² ≥ 4 then ‖r‖² ≥ 2/3 by adding the three-pin bounds at all owners, counting each edge twice. Otherwise the balanced, nonzero integer vector Dr is a single unit difference. The least squared current for that difference is the effective resistance. Among 3,160 pairs [the minimum](dipole.py) occurs at **37 and 78**. Its value 0.652536733957 is below 2/3. Dividing by 18 gives the observed **0.0362520407754** excess. The winning neutral split has precisely this residual and six lower boundary contacts. The price is attained.

For positive groups even a connected layout must pay at least that excess on this graph. Fewer than six lower boundary contacts already force 18W ≥ 7. With six contacts and zero residual, the two lowers must each have three distinct colour neighbours, with none shared. No two neighbours of the companion can lie in one connected triple that excludes it. Their only common neighbour is the companion itself and they are nonadjacent. So each triple contains one tip of each star. The triple containing the core lower forces two tips from opposite stars to touch. The centres are then three contacts apart. At all 242 ordered pairs of such centres the best matching that includes a touching pair has maximum distance three or five. It would need to be at most two. This excludes zero residual. With the companion allowed to touch, the winning positive connected and split layouts both realize the same −1 at 37 and +1 at 78.


**An exterior check.** On independent copies of the four minima allowing contact with the companion, prepare the combined gradient with extra colours at 77, 19 and 45 and a lower at 71. Exchange 77 with the vacant 79 after any free wait. Observers see 0.025098219 on the connected neutral copy and 0.037771099 on the other three. The difference agrees with the earlier OW-23 visitor response to 37–78. This test resolves exposure to that residual. The positive tie shows why this reading alone cannot tell the groups are together.

## What if the groups dissolve?

Follow the original nine by their exchanges and allow any number of free comparisons. Measure the excess over release after each booking. A first exchange with unequal charge shifts the oriented reading by Δ = qᵦ − qₐ. Its increase is (Δ² + 2ΔFₐᵦ)/18. Earlier equal-charge bookings and free waits leave the stationary field unchanged.

* **Neutral.** At 1/3 the only nonzero means are the six unit spokes from the two lowers. Each unequal move costs at least 1/18. Holder 8 has just two neighbours, both occupied by colours. No equal-charge move can separate this nine. The very first move 4→7 attains the bound and disconnects it. Continue by exchanging 4–8, 4–7 and 7–5 in the same booking block. The work in eighteenths follows 6, 7, 7, 6, 6. Two four-holder groups and one isolated upper remain. The three original connected triples are lost.
* **Matched control.** Start instead with (0,3,16), (9,11,37), (7,4,6). The colour pairing changes and 7 replaces 8. Occupancy at 8 suffices to tell the sources apart. All electric means agree. Moving 7→5 separates the nine at zero cost. Across all 460 neutral minimum groupings, 44 prevent such an escape even with mobile probe. They represent 38 of 428 distinct occupancies. Nineteen of 278 electric maps admit both behaviours.
* **Positive.** Both uppers are enclosed. The [eighteen possible changes](positive/result.json) include motion of the probe. The cheapest, 34→35, immediately separates a holder. In contrast the lowest connected positive example with two-contact exclusion loses cohesion at zero work. A positive barrier belongs to the specified preparation.

A [97-exchange transfer](result.json) carries the original neutral nine to nine different holders with probe 38 fixed. A tree contains both sets of spokes. On that tree the change of divergence fixes the entire current. The labels arrive in order, and the field returns to the exact new stationary gradient at 1/3. Work reaches 80/18 along the way and the nine separate in transit. This tests recovery of the readings elsewhere under control.

**OW-13 stays Partial, expected ⚠️.** All prices are simulated conditional mean field work. The controlled comparisons omit the controller and material energy. Costs of small positive peaks require resolution finer than the claimed margin. The calculation leaves open autonomous motion and stability of both identified composites below unrestricted breakup thresholds. No isolated rest mass or intrinsic change in coupling follows.

Run from the research root with a C++17 compiler supporting 128-bit integers. Omit `--mounted` to use the local receipts. The two source pages include the native column replays.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_13/sharp_floor
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.sharp_floor.study --mounted
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$p"
lean +leanprover/lean4:v4.29.1 -DwarningAsError=true "$p/Gap.lean"
~~~
