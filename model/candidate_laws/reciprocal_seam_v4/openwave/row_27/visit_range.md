# Two checks of the range along a monitored guide

**A visitor's return time and a count of which holder sees it first give the same range.** With 45 as the unit, the 35 range is 2. Even a short record bounds it between 1.830 and 2.138 at the stated resolution. That excludes using this reading as straight distance on either proposed ruler. The guide measures travel along the contacts.

[Calculation](visit_range.py) · [Receipt](visit_range.json) · [Direct propagation and controls](test_visit_range.py)

## 2a · A held comparison on four position reports

Use the [seven named observers](../row_26/path_volume.md) of Level 202 r13952, entry 1235, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups on the registered contacts with the [balanced exterior](visitor_balance.md). X here is **1370899760** at 3. The extra spoke in the separate [colour trial](spoke_trial.md) is at 4.

Prepare the six neutral holders with three upper labels, plus a single colour visitor at X and zero active fields. Start as in [the five positions](../row_26/path_memory.md). Each holder counts continuing writes, including waits. At 57,60,63,66,69 sharply record the position across all seven holders. Match by trial and appointment. Use [the deposited transition probabilities](../row_26/path_memory.json). The test separately propagates the first four readings from the exchange generators. Keep all trials. For example the first position is 4 or 5 with respective probabilities .16772 and .11806 on the matched plus arm.

* **Calibrate at 4.** Given 4 at 57, seeing 5 or 6 at 60 gives the transfer probability on 45, p = .49999627. Seeing 3 instead has probability (1−p)q, giving the transfer probability on 34, q = .49999627. This uses the contact order 45 before 56 and 34. There is no need to assume equal rates.
* **Hold out 5.** Given 5 at 57, score a win if 3 occurs before the next 5. The prediction for indefinite continuation is 1/(1/p+1/q−1) = .33333002. Through 66 the win rate is .32812150. Only unresolved histories then at 4 can still win. From 6 one must report 5 before progressing, since 56 comes after 45. Including all unresolved 4s gives .34374698 as an upper bound. Through 69 the bracket tightens to [.33202787,.33593430].

Write o(z)=(1−z)/z. For eventual win probability z, the predicted range ratio is o(z)/o(p). With total absolute error .005 on each of p and the two conditional endpoints through 66, taking worst corners gives [1.830,2.138]. Include denominator uncertainty and require resolved first-position rates. These are probability targets. No detection efficiency or sample size was inferred from the registration.

## 1 · Why one return clock agrees with the count

Extend the same monitoring by whole periods. In the [one-period reduction](../row_26/path_memory.md), every route between given positions is unique if allowed. Its squared amplitude is scalar on the other letters. Each period acts on position probabilities by a sequence of symmetric edge mixes with move chances 0 < pₑ < 1, each edge of a tree used once. Thus the same transition table applies even given earlier outcomes, on every neutral input. The following means are predictions from that table, without treating the five recorded positions as complete excursions.

Start on seeing i. Let Tᵢⱼ be i's mean elapsed time until seeing i again **after** a j report, and Tᵢ its ordinary mean time to the next i. Compare after the records are shared. Both intervals use i's clock only. For i ≠ j,

    Dᵢⱼ = Tᵢⱼ/Tᵢ − 1 = o(Pr[j before next i]) = Σ(path i to j) o(pₑ).

**Proof.** Use periods temporarily. The chain is finite, irreducible and doubly stochastic. Let y count expected occupations from i up to but excluding the first j, and W advance column probabilities. Then (I−W)y = b = eᵢ−eⱼ and yⱼ=0. Adding the reversed trip gives a constant vector, equal at i to yᵢ. The mean round trip is therefore n yᵢ for n sites. One ordinary recurrence has the same balance with exactly one i, hence mean n. By renewal yᵢ is the reciprocal of the win probability.

Orient edges with incidence columns dₑ and process y through one period. At each edge subtract dₑ fₑ, where fₑ = pₑ dₑᵀ(y−Σ earlier dₐ fₐ). Since Σdₑ fₑ=b on a tree, f is the signed unit path. Multiplying these equations by fₑ/pₑ and adding gives

    yᵢ = bᵀy = Σ fₑ²/pₑ + (‖b‖²−2Σ fₑ²)/2.

This proves the identity. Fixed offsets and fixed positive duration per period, even different at each station, cancel. The reciprocal return means at i and j before normalization predict the relative duration scale of their clocks. Their ratio must close around a triangle. That interpretation requires stable rates, matched appointments and complete monitoring. For equal write units the predicted ordinary recurrence is 21 local writes.

**Order control.** At X compare tours first visiting 2 then 4 then X against 4 then 2 then X, ignoring intervening visits. In ordinary recurrence units their means are 4.000045 and 5.000045. The difference is exactly −1 for any positive mixing rates below one. To see this, let K invert I−W on zero-sum vectors with zero on constants. The mean i→j divided by n is −eⱼᵀK(eᵢ−eⱼ) by the same balance. The tour difference is the cyclic sum of dᵢᵀ(K−Kᵀ)dⱼ with dᵢ=eᵢ−e₃ for X,2,4. The edge equations give dᵢᵀK dⱼ=1 when i is later than j, zero when earlier. The order is X,2,4. Reversing the service order in a mathematical control changes the sign and preserves every D. No spatial loop is needed.

## 2b · Which geometry survives?

**Held depth check.** Divide every D by o(p) from 4 alone. The resulting matrix, decoded from the position table without using the guide edges, has integer entries to within 10⁻¹¹. At successive nonzero depths the populations at X, 3 and 4 are (1,2,2,1), (3,2,1) and (2,3,1). These agree with the separate [matched consultation counts](../row_26/interval_phases.md). Each active transfer sees the same absolute price detuning in this zero-field launch, so the additive clock range counts links in this calibration. The records share the schedule. Their agreement does not calibrate the reporting density or identify elapsed time with the earliest front.

The [field ruler](guide_scale.md) gives 35/45 = √3. The [colour boxes](spoke_projection.md) give less than 1.71. Neither equals the visitor range ratio times the same unit conversion on both legs. Even a common single-valued conversion from D alone cannot reproduce the field table. The equal three-link D values for 14 and 25 correspond to field squares 7 and 4.

The reading can still be an additive relay range on either geometry. A change in per-contact scattering would change it. Changing just the neutral input changes the probabilities at 57 but leaves the conditional ranges and clock predictions fixed. [Skipping an intermediate observation](../row_26/path_memory.md) already breaks the common transition law. This comparison establishes neither a proper time unit nor a null path, gravitational redshift or bending.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.visit_range` from RER.
