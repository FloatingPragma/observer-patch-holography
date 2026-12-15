# Who pays when the contacts change?

**A receiver can measure the extra work at all four changes of partners after an end pulse.** On one charged preparation its uncorrected loss even gives the wrong sign. A coherent calibration fixes the mean. A separate finite construction can supply the work throughout the run with a bounded error. Both instruments are supplied.

[Calculated readings](switch_receiver.json) · [Calculation](switch_receiver.py) · [Checks](test_switch_receiver.py) · [End pulse](matched_receiver.md) · [Signed calibration](receiver_scale.md)

## 2a · Compare the same holders one sweep apart

Use the [N and P mobile guides](../row_14/mobile_charge.md) from holder 1557806147 to 1557806862, with the left companion 1557806145 parked. The path and priorities come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Keep the exterior fixed, faces parked and all electric writes. The inventories and two low stationary duration lines per guide are supplied. Compare each line and their equal sums with relative factors 1 and i.

Each holder counts continuing records including waits. After A and B the end holders 1557806850 and 1557806862 couple their CL and LC orientations to the matched contact R at angle t as in the [pulse experiment](matched_receiver.md#one-local-exchange). Record R's loss Wᵣ. Compare t with a blank at zero on fresh copies. Continue C, D, A, B to the next C boundary. Include every attempt, regardless of the split reading. The [active price](../../SPEC.md#switching-contacts) in angular units per record is

    H_M = Σₑ Eₑ²/108 + 2g Σₑ in M Pₑ,    g = π/4,    Pₑ = (I−Sₑ)/2.

S is the full exchange with its write. The parked contribution cancels. Multiply by six for bridge work. Each visit preserves its own price, so the pulse minus blank change at the next C equals Wᵣ plus the sum Wₛ of four switch contrasts. The aim is to read Wₛ from receivers independently of those endpoint measurements.

Measure each outgoing link turning off and each incoming link turning on in separate trials at that boundary. Stop at the selected toggle, with no earlier meter on the guide. There are 18 toggles. **Four suffice for the difference.** The pulse acts only on the end pair. Through C (4,8,0), D (3) and A (6,2) no exchange connects this pair to the rest. Then B (7,1,5) reaches seat 7. Operations on disjoint supports cannot alter the complementary marginal even with initial entanglement. Thus keep 8 off at C→D, none at D→A, 7 on at A→B, and 7 off and 8 on at B→C. The omitted links can have nonzero work on either arm.

## 2a · A calibrated terminal meter

Resolve the unordered pair and boundary cuts only at the stop. These sectors respect both local prices. If the squared internal cuts differ by d, put the larger first. Subtract the common mean electric price. The waiting and active matrices are

    H₀ = (d/216) Z,    H₁ = H₀ + g(I−X).

X exchanges the orders with the write. At d=0 use even and odd exchange sectors for both readings, including any multiplicities. A fixed even word contributes only the even sector. Use replicas supporting both signs. This assumes the [common angle and electric coefficient](receiver_scale.md#2a--calibrate-the-receiver-separately) and calibrated coherent comparisons across the two levels.

Write aᵢ and bⱼ for the old and new local prices in increasing order. Supply three replica contacts with old, new and new generators. Prepare the first in the equal positive sum of its two levels and the others in levels 0 and 1. Change one new replica to old as the material changes from old to new. On the admitted inputs use

    |aᵢ⟩ |aₗ,b₀,b₁⟩  ↦  Σⱼ ⟨bⱼ|aᵢ⟩ |bⱼ⟩ |[a]ᵢ₊ₗ,b₁₋ⱼ⟩.

[a]ₖ denotes a fixed product of two old replicas with k high answers. At a shared k the two columns are orthogonal by the basis change. Each branch has the same total price on both sides. The full endpoint spectra agree by permuting the assignments, so the isometry extends within total price sectors. At a fixed even word only the even material line is used. For a restricted material sector an unused copy of the complementary material level can be supplied for the extension. The map preserves the occupied sector.

Read k on the old replicas and infer j from the complementary answer on the last one. The bank's initial mean is (a₀+a₁)/2+b₀+b₁. The final price is 2a₀+k(a₁−a₀)+b₁₋ⱼ. Their difference L is a loss statistic. The meter changes the material. To infer the work of an unmetered switch, tally instead

    T = b₀−a₀ + 2(b₁−b₀) 1[k=1,j=1] − 2(a₁−a₀) 1[k=2].

At k=1 the alternatives add coherently, giving half the untouched bⱼ probability. The total rate of k=2 is half the initial a₁ probability. Thus the mean of T is exactly the initial expectation of H_new−H_old, even for a mixed input correlated with other holders. An independent check is ±2g times the odd frequency on the untouched pair, positive for entry.

Reverse the relative phase of the first replica. The raw losses L₊ and L₋ retain respectively plus and minus half the initial off-diagonal contribution in the old basis, with the full diagonal contribution in both. Consequently (3⟨L₊⟩−⟨L₋⟩)/2 gives the same answer. Using T unchanged at the reversed setting fails on the charged line-one whole exchange.

## 2a · What changes sign?

All entries below are pulse minus blank on line one. The last column uses the independent guide readings. The agreement of Wᵣ + Wₛ with that column holds within 10⁻⁸ before display rounding on all 24 settings.

| Guide | t | Wᵣ | Calibrated Wₛ | Raw L₊ sum | Next C |
|---|---:|---:|---:|---:|---:|
| N | π/2 | .144904 | .125844 | .020017 | .270749 |
| P | π/2 | .211495 | .115373 | −.026138 | .326868 |
| N | π/16 | −.005148 | .012809 | .006433 | .007661 |
| P | π/16 | −.003663 | .011055 | .005344 | .007391 |
| N | −π/16 | .016178 | −.003230 | −.004910 | .012948 |
| P | −π/16 | .019763 | −.002273 | −.007334 | .017490 |

For whole exchange the minimum Wₛ on the two-line family exceeds .088 on N but lies between −.013 and −.012 on P. The total next-C gains exceed .198 and .175 respectively. The charged line-one switch sign does not extend to every coherent preparation.

In the receipt, `stops` holds plus and minus replica phases, then L and T for the four preparations. Encode each bounded outcome v as a hit probability 1/2+v/8. Frequencies use trillionths. `odd` gives the direct control. `controls` gives whole-exchange line-one joint rates for the first 8-off meter by d and phase, rows j and columns k. Allowing .00001 absolute error per hit rate including preparation costs .00064 per contrast across four toggles and two arms. The [four-setting reconstruction](receiver_scale.md#precision-and-scope) costs at most four times this in operator norm. Add .000037 per setting for Wᵣ under its own calibration. The total minima still exceed .195 on N and .172 on P. These are required sensitivities with exact switch couplers and level assignments.

## 1 · Could a single finite store actually supply the work?

The terminal experiments use fresh trials. A different supplied apparatus can pay throughout a run without intermediate readout. Give each link a separate ladder per distinct local price λ including the electric term, with price λ per rung. Prepare each in the same coherent packet on L interior rungs with two empty rungs at each end. Its amplitudes are

    √(2/(L+1)) sin(πj/(L+1)),    j = 1,…,L.

Assume compensated phases and no other bank evolution. Let T_M raise by one the ladder selected by each link's price projector in matching M. The nine selections commute because active pairs are disjoint and all other electric cuts are unchanged by their writes. For M→N apply T_N† T_M on inputs whose rungs are at least one step from either end. On padded inputs this returns the old price and withdraws the new price. It intertwines the endpoint totals H_M + bank and H_N + bank. To implement the partial map unitarily include distinct, equal-cost matching flags. Exchange the admitted M subspace with its image at N, use the inverse on that image and leave the complement alone. Use the scheduled pair of flags at each change. Only the composite switch must conserve the total.

Each free turn commutes with its own T_M. Hence the full run telescopes to T_end† U T_C, with U the unmetered guide evolution. No ladder ever needs a displacement beyond the padding. Use the initial mean and one terminal bank reading. For input ρ just after the pulse the mean loss equals

    tr(H_end U Λ_C(ρ) U†) − tr(H_C ρ),

where Λ_C traces out the bank immediately after the initial controlled raise. This follows from total conservation and commutation of the last shift with the last price. The packet overlap with its one-step translate is c=cos(π/(L+1)), by the sine recurrence. Distinct prices shift distinct ladders, so each link leaves its diagonal blocks intact and multiplies the others by c². Thus Λ_C is a mixture with weight c¹⁸ on the identity and the remaining weight on a channel. Since the cuts have magnitude at most six and at most three pairs are active, the nonconstant guide price lies in [0,9×36/108+3π/2] within [0,8]. The bias on the **pulse minus blank** bank loss is at most

    16(1−c¹⁸) < .00136    for L=1023,

independent of the number of switches. This bounds mean bias. It gives no sampling precision for one broad bank reading. The test simulates nine changes with one detuned link and L=7. The nine-link result is a finite implication under the stated supply assumptions.

The comparison prices the material and the matched exchange on a specified schedule. It leaves the source of the clock, switching controls, replica preparation and recovery of the bank open. Neither construction derives such a bank from free v4 motion. No minimum cost to escape, rest mass, or identification of active price with the [duration reading](slot_floor.md) follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.switch_receiver"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_switch_receiver"
~~~
