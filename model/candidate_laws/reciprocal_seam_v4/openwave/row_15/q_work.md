# Equal mean switch work leaves a measurable difference at Q

**2a · The two exchange signs together predict the next Q reading.** At angles −π/12 and +π/12 the high event has probability 1/4 and 3/4. The mean price of each active contact agrees. The variance of the combined exchange price triples.

[Calculation](q_work.py) · [Predictions](q_work.json) · [Six-word replay](test_q_work.py) · [Q source](../row_26/q_release.json) · [Second preparation](q_switch.md) · [Two-visit test](q_flip.md)

## What matches

Use the [Q release](../row_26/q_release.py) on Level 202 r3000 in release 20261203-electric-seams-v1, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. A,B,C,D (1597177764, 1597177784, 1597177736, 1597177739) count BC, then AB and CD together, including waits. Faces are parked during those counts. The preparation and detector are simulated follow-ups.

Letters name the two lowers, with colour 1 elsewhere on these four. Launch cos θ AD + α sin θ BC with |α|=1 and the matching electric readings. Put s = sin(2θ) Re α. Both words have identical middle labels within each word. The first exchange costs zero. The four reachable words AD, AC, BD, BC have electric readings (1, ±2, ±2) in thirds on BC, AB, CD. The squared sum is always 9 on the panel and 16 including the fixed exterior. In [work units](../../SPEC.md#switching-contacts) the panel electric term is 9/18.

Changing only the sign of θ is a phase −1 on positive A. It commutes with the entire BC generator and preserves even the **joint signed electric distribution** until switching. A phase i is a control. Changing |θ| generally changes the initial signs. After the second count each end link is individually balanced, but ⟨E_AB E_CD⟩ = 4s.

## What differs

On fresh copies at the switch, compare the full exchange signs X on AB and Y on CD including electric updates. Each mean vanishes and XY interchanges AD with BC, giving ⟨XY⟩ = s. Both commute with the second generator on this four-word support. For n odd signs its exchange contribution is 12g n, g = π/4, with

    Pr(n=0,1,2) = (1+s, 2−2s, 1+s)/4.
    Mean = 12g,      variance = 72g²(1+s).

Switching on adds 12g on average. Parking removes 12g. A sharp terminal word read preserves that mean even if taken before parking, but removes the sign correlation and resets the variance to 72g² for a fresh price read. These are moments of the active generator. A classical history of work payments is a different measurement.

Use the ordinary terminal word handoff, then one field write. At Q (1597177412 → 1597177456) AC and BD give ±2/9 and stored face quantity 4/81, while AD and BC give zeros. On the **supplied coherent product-only** instrument just after BC, the + outcome leaves AD + BC and the − outcome AD − BC, up to normalization whenever present. Each resonant turn is proportional to I + i Swap. Their product sends the + combination to AC + BD up to phase and preserves the − combination up to phase. This proves the perfect binary prediction and the same high rate (1+s)/2 without the instrument. No intermediate charge reading is needed.

* Resolving the total price instead separates the ++ and −− components of the + outcome. Each then gives high with probability 1/2, while the − combination remains intact. The high rate falls to (1+s)/4.
* Resolving both signs separately gives high with probability 1/2 for every input. Forgetting the records afterwards cannot recover coherence. The i control also gives 1/2 without a meter.
* Continuing to a third BC count instead of the field handoff adds exchange mean 3g(1+s) on activation. Only AC and BD have unequal middle labels and their BC exchanges lead outside the four words. Moving the return from DE to DL instead changes the first Q mean by +1/324 at unchanged panel prices.

A product-sign rate error ε carries to 4ε/81 in the first Q mean for the specified return. Errors below 1/8 per binary rate suffice to distinguish either real arm from the i control. The comparisons assume matched phase, exposure, sharp handoff and field calibration. Controller preparation, phase control, monitoring and reset costs are unspecified. Every branch has the same inventory, so any additive rest price per label contributes only a common phase. Even the full price distribution here gives no bound on the [N/P rest offset](clock_split.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$m.q_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_q_work"
~~~
