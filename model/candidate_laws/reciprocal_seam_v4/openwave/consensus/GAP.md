# What does opening a gap cost?

**The same price appears in a phase comparison and in the work reconstructed from the electric readings.** In two prescribed placements the first change of active contacts contributes exactly zero *difference* in switching work between the separated and joined copies. A single terminal phase setting then distinguishes the electric effect that [early load readings](../local_energy/BINDING.md) barely resolve.

This is a controlled separation on the [registered path release](../../SPEC.md). The preparation, coherent routing and reference are additional apparatus. All probabilities below are predictions. No archived observer made these new comparisons.

## One cut, two lengths

Use the [457 holders](../local_energy/binding.json) in path order from index zero. Start the [signed ten](../../research/common_source/README.md#what-is-supplied) at 347 through 356, including the companion. Take the earlier even minority amplitudes (−1,2,−1)/√6 separately for N and P. Use all colour and weak orders of those preparations. Take zero exterior and park face motion. Owners 1557804404 and 1557804372 read opposite signed fields at the sixth cut. Call the left reading F in thirds.

On a fresh launch, place a coherent control in equal arms. In the second arm move the first six seats left by d = 12 or 113 through vacancies, retaining their order. This can use successive booked nearest-neighbour transpositions with the corresponding electric writes. Start each participating owner's continuing comparison count at the agreed release event. Respect the [registered priority order](../local_energy/binding.py) across the whole path. Stop after one or two matched counts. Undo the routing on the second arm, then at the original left cut owner read the control in the plus/minus basis. Record minus as the odd result. No comparison identifies the arm in flight.

This assumes controlled swaps, a coherent record returned to that owner, identical reference phases and no residual route record. Staging and retrieval are outside the counted interval. Their own duration, work and possible phases need separate calibration. The count-zero arm must give zero odd probability. Deliberately copying the arm gives one half. A phase drift tied to the hold could imitate the signal. No instantaneous remote operation or shared clock zero is assumed.

## Why the switch cancels in the difference

The [contact audit](gap.json) finds identical active bonds inside each six-site interval starting at 347, 335 or 234. In local indices the first matching uses 1–2 and 3–4, the next uses 0–1, 2–3 and 4–5. Neither matching crosses either end. The right fragment sees the same contacts in both arms, including its encounter with an exterior vacancy. All other empty contacts contribute zero exchange work. These locations were chosen for this property.

Identify the two arms by the booked translation T. Every active swap intertwines with its corresponding swap, including the electrical shift. The translated internal cut fields are identical by prefix charge balance. The extra d cuts each carry F. For either matching M, with G denoting the [registered generator](../../SPEC.md#the-local-comparison),

    T† G_M T − G_M = d F² / 108.

Here the equality is on the corresponding occupied supports, including the reachable vacancies. F commutes with both generators there. Before and after the switch the gap adds d⟨F²⟩/18 in the work convention 6G. Subtracting these differences gives zero extra switch work, even if each separate copy incurs work. Separate terminal copies can read the signed fields and swap signs directly, without an arm control. At the third matching bonds across both ends of the original six become active. This argument stops before that visit.

For n = 0, 1 or 2 matched counts, inverse routing therefore leaves relative phase exp(−i n d F²/108) on each cut sector. The minus probability is the mean of sin²(n d F²/216), including every launch. Removing the electric price while retaining all exchanges gives zero. The [independent sparse replay](test_gap.py) evolves both arms through the actual matchings, checks recombination and compares the four work differences bracketing the two visits.

| Preparation | Mean F² | Added work, d = 12 | Odd at 12 | Odd at 113 |
|---|---:|---:|---:|---:|
| Signed N | 1.5 | 1 | .010665 | .333268 |
| Signed P | 3.5 | 7/3 | .103028 | .334045 |
| Quartet | 9 | 6 | .229849 | .999984 |
| Neutral split | 0 | 0 | 0 | 0 |

Both odd columns use **one** matched count. For the quartet put three colours at 350–352, a lower at 353 and leave the other seats vacant. The neutral split places three colours, two uppers and a lower in the first six, with the remaining three colours and lower on the right. It has the same inventory as the ten. The earlier [released neutral opening](../../research/group_records/SEPARATION.md) illustrates why a possible zero-price sector matters. At two counts the quartet at 113 falls to .000066. A small single phase signal can hide a large cost.

## Reconstructing the cost without fitting a mass

On each signed ten the enumeration gives F² = 1 with probability 5/6 and either 4 for N or 16 for P with probability 1/6. More generally permit any mixture or coherence on the three squares 1, 4, 16. The two one-count odd frequencies and normalization determine their probabilities. The [response matrix](gap.py) has determinant magnitude above .26. Its inverse gives approximately

    ⟨F²⟩ = −.06941051 + 21.61991528 p₁₂ + 4.01727340 p₁₁₃.

With exact calibration the error is below 26ε for frequency errors at most ε each. This inversion assumes the specified three squares. Adding an unknown neutral component leaves three equations for four weights. The direct signed field test remains available. The phase reading also needs the declared unit and exposure. The zero-price control is a forward comparison, outside the inverse calibration.

The measured quantity is a finite change in generator price at an imposed separation. No independently calibrated reservoir supplies the actual cost of the booking. The result gives neither the least-cost path to free fragments nor persistence under later exchanges, and it assigns no rest mass to an isolated nine. The row 04 proof and row 13 assessment remain unchanged.

## Replay

Release `20261203-electric-seams-v1`, Level 202 run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From RER, omit `--mounted` for the deposited wiring.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.gap --mounted
    .venv/bin/python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_gap.py
