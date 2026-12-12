# Which charge placement costs least when a visitor comes closer?

**[What changes when one pair reads a record later?](../scale_response/README.md)** Stagger two readings by one record. At six records the measured phase in the simulation changes from −0.017861 radians to +0.017861 when the order reverses. Reading together hides the effect. Both pair comparisons recover one relative strength across 26 frequencies. The detector catches a deliberately increasing strength. A change confined to stationary prices could escape this test.

**At four of 66 addresses a different charge placement wins.** One reference gap and three incident field readings predict the winner. A second observer can reverse a real exchange in another pair and find the corresponding price jump. Keep the charge placement fixed or average over all first work reports and the extra response disappears.

[Calculation](study.py) · [Reports](result.json) · [Independent checks](test_charge.py) · [Row target](../../solutions/row_23.md)

## What observers compare

Use the [positive visitor preparation](../price_spectrum/README.md) on complete Level 1 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive identifies observer 0's chart of 80 holders, 105 links and the three strict contacts. The experiment below calculates a follow-up on that chart. This is exploratory. The pilot included the crossing before the full set of checks.

Use the [declared law](../../../SPEC.md), calibrated stationary gradient, zero magnetic centre and transverse vacuum. In thirds, place +1 at 0,2,4,5,6,7,8,9 and the visitor at 56. Each fresh preparation varies only the visitor's address among the 66 available sites and adjusts its incident gradient. Put a double of charge −3 opposite a vacancy at each contact A (1–3), B (10–11) and M (25–66). Other holders carry neutral upper singles. Keep both coin outcomes. Each three-bit word has probability 1/8. A one places the lower charge at the second end.

Let the holders count 13 ordinary records or any fixed wait, with no fresh service or intervention. At the appointment read the three placements and the total c5 work above the common vacuum. On **all** B=1 results book one reverse swap at B, then read work again. Compare two bills.

* Subtract the lowest first reading with B=1 from that with B=0.
* Among the lowest first B=1 reports, record the least second reading minus the first. This is the field work of reversing the exchange. The booking apparatus is supplied.

## Forecast from the reference alone

By the [work decomposition](../../row_13/work_record/energy_reference/README.md), work starts at
`W(q) = qᵀGq/18` with the grounded graph inverse G. Radiative additions are nonnegative, with [first quantum above 2.1472](../../row_13/radiation_exchange/PROOF.md). A transfer adds uᵢ, +3 at the first and −3 at the second address. On independent copies read each incident gradient change between j and 56, divided by three, giving `dᵢ = uᵢᵀG(q(j)−q(56))/9`. Expanding the square yields

    W_b(j) − W_000(j) = W_b(56) − W_000(56) + Σ bᵢ dᵢ.

At 56 the first two charged alternatives are 110 and 111, separated by δ = 0.02930406. Direct exact repricing of all eight words at every address confirms that 100 stays lowest with B=0. With B=1 the winner changes from 110 to 111 precisely when h = −d_M exceeds δ. Reversal then ends at 101 instead of 100. Write C = W_111 − W_110 − W_101 + W_100 = −0.04111039 at 56. Relative to 56 the two bills therefore change by

    difference of lowest readings     −d_B + max(0, h − δ)
    reverse swap at the lowest work   −d_B − C × indicator(h > δ).

Both also have the same direct calibration −d_B from reversing at fixed A and M. Divide each change by that calibration. On the unique shortest path from 56 to 66 the last two legal placements cross the threshold.

| Visitor | Links to 66 | h | First ratio | Reverse ratio |
|---|---:|---:|---:|---:|
| 56 | 7 | 0 | reference | reference |
| 40 | 6 | .001827 | 1 | 1 |
| 44 | 5 | .004883 | 1 | 1 |
| 47 | 4 | .010991 | 1 | 1 |
| 46 | 3 | .017100 | 1 | 1 |
| 64 | 2 | .032656 | 1.37394 | 5.58668 |
| 67 | 1 | .048212 | 2.24594 | 3.70900 |

## Can the instrument resolve it?

For seam impulse J the [quantized flight](../../row_04/quantum_flight/PROOF.md) gives no-radiation probability exp(−Σμ), with μ = (rᵀJ)²/(36ω) on each normalized transverse profile r. Free waits preserve the counts. Per launch the chance of each first edge is 11.395–12.5%, then 96.388% for the reverse edge conditional on the first. Even retaining radiation, compare independent 111 and 110 draws. Before the switch the chance that 111 is cheaper is below 4.5% because 110 must radiate. After it the chance exceeds 91.7% because a quiet 111 suffices.

The squared impulses total at most 27 + 9 and each ω exceeds one. Thus each required joint edge has probability above exp(−1)/8 > 1/24. At 320 independent launches per placement the chance of missing any edge across both banks is at most 1056(23/24)³²⁰ < .00129. Assume projective work reports with absolute error ≤10⁻⁵ per work or incident reading. Group repeated minima within twice that error. Competing group edges differ by over .003, while forecast differences cost at most five errors and measured bill changes four. Ratios are central predictions. These are sensitivity estimates, without sampled trials.

## Scope and controls

Only 45,64,65,67 switch. Address 28 is also one link away and stays on 110. Move the compensating +1 from 9 to 12. The same incident calibration now faces a gap of .05922820 and no placement switches. For a selected first edge the mean reverse bill including radiation is 1/2 − E₁₀,₁₁/3. Its change retains the jump. Averaging over every B=1 first report removes the jump because the projected transverse mean vanishes and the admitted charge weights stay equal.

The gap selects a real change in the lowest charge report. A classical lottery over the same sharp placements and radiation records gives identical results. This establishes neither spontaneous screening nor an intrinsic spatial scale for the same charged probe. Fixed-word interactions retain unit relative gain. No grade change follows.

## Replay

From the repository root run

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.charged_edge
.venv/bin/python -B -m "$m.study" --archive
.venv/bin/python -B -m pytest -p no:cacheprovider -q --pyargs "$m.test_charge"
```

Omit `--archive` for the checked local copy. Tests reconstruct fields by removing circulation from tree flows and propagate independent modes for up to 1024 intervals. In the receipt integer work, incident and probability readings use 10¹⁰ units per one. Ratios, sites, distances and the first quantum are unscaled.
