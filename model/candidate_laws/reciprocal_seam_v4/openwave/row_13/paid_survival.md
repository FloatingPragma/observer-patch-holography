# What does a second check of the gap cost?

**When both endpoint tests succeed on at least 99.9% of attempts, the supplies must deliver a positive peak mean payment on both guides, even if a colourless fragment alone breaks away.** The second test uses four more continuing records. Up to three records leave an inexpensive alternative on P.

[Simulated records](paid_survival.json) · [Calculation](paid_survival.py) · [Checks](test_paid_survival.py) · [Single check](paid_breakup.md) · [Two-triple reliability](split_reliability.md)

## 2a · What the holders measure

Use the [mobile guides](../row_14/mobile_charge.md) from 1557806147 through 1557806862, companion 1557806145 parked on the left. The path comes from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These follow-ups use supplied preparations and apparatus. Keep the fixed exterior, parked faces, all electric writes, six positives, two lower and one upper weak on N, one lower and two upper on P, and one vacancy. Keep the full colour singlet sector.

At any visit boundary of either low pair allow one controlled preparation conserving guide plus supplies. Repeat the preparation on independent copies.

* Ask the [gap question](singlet_cuts.md) at release on one ensemble. Require an interior vacancy and a nonempty singlet on each side. Accept all six positives on one side or alternating colour triples on opposite sides. Ignore identity and position within each answer.
* On another ensemble ask only after four continuing records including waits. Run A, B, C, D cyclically from the chosen start, without intermediate marks. Stop before the next switch. Require the stated probability separately at both endpoints, counting every attempt.
* Compare the [combined supply loss](paid_breakup.md#2a--pay-the-pulse-and-the-switches) on independent trials stopping just before each of the four visits, including the switch due there. Take the largest of the four means. A visit preserves its own active price. Thus adding the incoming mean h to that debit gives the largest active mean. Units are radians per continuing record, omitting the unchanged parked term.

| Guide | Free peak, every age and offset | Required peak | Required peak mean debit from h |
|---|---:|---:|---:|
| N | < .986 | > 1.877 | > .890 |
| P | < 1.263 | > 1.294 | > .030 |

The free ceilings cover any mixture or superposition of the two calibrated lines, by the [four probes](split_mark.md). Peak debit means a maximum of expected payments at specified stops. It leaves open the net cost after paying back the supplies at a later stop.

## 1 · Why the extra comparison works

Let V have the 360 alternating triple columns and all 1,080 colourless-fragment columns, Q = VV†. Let U be the complete four-visit evolution. Pull each active price back to release through its unmeasured prefix, then average with weights (3,5,2,0)/10 on A,B,C,D in every starting order. Call the result H. D still runs. The calculation checks for each of the eight cases

    V† [ H + 5 U†(I−Q)U ] V ≥ d I,      d = 2.12 N or 1.50 P.

The penalty enters only the inequality. It bounds how cheaply a launch can pass the later test. Weights and penalty came from exploration. Cholesky factors after subtracting an extra .0002 have absolute residual row sums below 10⁻⁹. Assume total assembly and numerical error below .0001 in operator norm. Electric price never exceeds 199/108. Each active link costs at most π/2, giving 0 ≤ H ≤ (199/108 + 2.7π/2) I < 6.1 I.

Use the [finite switch supply](switch_receiver.md) fresh at release with a guarded sine packet on 262143 rungs for each distinct total price per matching. Put c = cos(π/262144). The initial raise and final lowering each change the untouched packets by at most √(2(1−c)) in vector norm. Intermediate operations cancel because each visit commutes with its own price projectors. Thus the final vector differs from unmetered motion with untouched stores by less than .000025. The final lowering preserves the active price. Tracing the initial raise dephases with weight 1−c², changing each price mean by at most 8(1−c²) < 10⁻⁸.

Purify the actual release x, including pulse supplies. If each physical miss rate is at most e = .001 then ‖(I−Q)x‖ ≤ √e. The unmetered final miss amplitude from Qx is at most 2√e + .000025 by the triangle inequality. Apply the bound above to Qx, then use the triangle inequality on √H x.

    √⟨H⟩ ≥ √[ d(1−e) − 5(2√e + .000025)² ] − √(6.1e).

The peak dominates this weighted mean. Square the positive right side and subtract the switch bias and .00012 price allowance to obtain the table. In an experiment the stated success rates would have to be lower bounds after detector errors and sampling uncertainty.

## 2a · Controls that distinguish the extra record

On P start at B. Just after B place the vacancy at position 7 counting from zero, with only weak members at 8 and 9. Undo B to specify the release. Every such preparation passes the gap test at stops 0 through 3. B can exchange 7 and 8, C can exchange 8 and 9, and D is remote. A can bring a positive across the gap. Among the 105 directions use a lowest vector of the weighted price with weights (449,104,0,447) on B,C,D,A. The resulting prices are 1.221547, 1.224722, 1.034166, 1.222522. The gap frequency after A is **.566294**.

The [two supplied pulses](paid_breakup.md#2a--pay-the-pulse-and-the-switches) can prepare this target from a known pure P input with free B reading above 1.261. Including preparation error .00001 and a separate pulse store, the vector error stays below .000035 at release and .000060 through the switches. Nominally certain stops miss with probability below 10⁻⁸. The peak including allowances stays below 1.226. Thus even checking all three earlier stops cannot force a positive peak debit uniformly with this detector and these four price stops.

For positive controls write C for a positive in a pair of alternating triples, L and U for the weak members, W for L on N or U on P. For starts B or C arrange LU0WCCCCCC just before A. For starts A or D arrange CCCCCCL0UW with the inverse of link 7 applied just before B. The script undoes preceding visits to find the release. All eight launches pass at every stop ideally. Their peaks exceed 3.317. The receipt gives probabilities, electric means and prices in billionths. Each visit lists the mean of the sum of squared electric readings divided by 108, then odd frequencies. Add π/2 times their sum to the electric term. Allow .00002 per component within the .00012 price tolerance. Independent [receiver](switch_receiver.md) checks reconstruct successive price differences from two raw hit rates per toggle via 8(p−1/2) and (3L₊−L₋)/2.

These comparisons permit recapture, changed fragments and interference between stops. They cover vacancy-separated singlets on this guide. Touching groups, permanent escape, preparation and reset of the apparatus, identification of constituents and a rest-energy scale remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.paid_survival"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_paid_survival"
~~~
