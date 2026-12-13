# Can a collision weigh two neutral packets?

**One contact makes charge separation visible and converts exchange energy into electric energy.** The field gains 0.44359668 bridge work units on average. Turning the contact on and off supplies exactly this mean gain. These records can calibrate a change in interaction energy. They leave the price per stock undetermined.

[Predictions](collision.json) · [Pair calculation](collision.py) · [Full path test](test_collision.py) · [Collider replay](collision.mjs) · [Registered comparison](../../SPEC.md#the-local-comparison) · [Separated fragments](BREAKUPS.md)

## The two observers and the four preparations

On the [457-holder path](../local_energy/binding.json), place two adjacent packets on indices 157–161 and 162–166. Supply vacancies elsewhere, zero exterior and the signed prefix charge for every oriented cut. Each packet contains an alternating three-colour combination C C C, a neutral upper U and a lower L. Choose **A = U C C C L** or **B = C C C L U** independently for each side. Both packets have zero net charge and squared flux sum 14 regardless of orientation. The total inventory matches the compensated ten of the two signed sources. The preparation is different, with no claim of free formation or stability.

Start at the agreed release. At the first matched continuing record of each holder the only active contact touching these ten sites joins **1557806331** and **1557806329**. The packets start in contact. This tests one encounter, with no incoming speed or asymptotic scattering assumed.

These two holders compare opposite electric readings F and −F in thirds. Because both outer cuts remain zero, these are also the net charges of the left and right packets. On separate fresh copies measure the odd frequency of the calibrated whole exchange, including its electric write. Use the same detector before and after the visit. No colour name, intermediate result or success filter is required.

| Packets | Contact | Nonzero F on left | Probability of separation | Odd before | Odd after | Mean field gain |
|---|---|---:|---:|---:|---:|---:|
| A B | L C | 4 | 0.49904627 | 0.5 | 0.45293293 | 0.44359668 |
| A A | L U | 3 | 0.49969808 | 0.5 | 0.47349019 | 0.24984904 |
| B B | U C | 1 | 0.49999627 | 0.5 | 0.49705271 | 0.02777757 |
| B A | U U | — | 0 | 0 | 0 | 0 |

Subtract the L U and U C gains from L C and add back U U. The remainder **0.16597007** excludes a sum of two independent end contributions to this field reading. It includes the quadratic field price. It says nothing by itself about an additional force. The initial electric prices coincide. The initial exchange price is zero on U U and 6g on the other three arms.

## What the two detector settings establish

Each of the 36 colour orders has the same endpoint charges. Different orders retain orthogonal spectator words and return the same local statistics. The [full path test](test_collision.py) keeps all signs and amplitudes. Write f for the transferred charge in thirds, g = π/4 and χ for the coefficient of F² in the generator. For distinct endpoints the two diagonal elements are g and g + χf², with both off-diagonals −g. Removing the scalar part leaves a matrix whose square is w²I. Thus, with p the probability of charge separation and o the odd frequency,

    w² = g² + (χf²/2)²
    p = (g sin(w)/w)²
    2g (o_before − o_after) = χ f² p.

The last equality follows from the same fixed generator throughout the visit. At the registered χ = 1/108, multiplying both sides by six converts to bridge work. The mean gain f²p/18 equals the loss in the odd bank. The two means come from incompatible terminal settings. No individual event carries both readings.

Given the rate and this generator family, use the **L U** readings to infer χ = 1/108 and predict the **L C** probability and odd frequency without readjustment. This is a consistency check of calculated responses with a declared parameter. Removing the field term still gives a charge transfer half the time for L C, but the odd frequency remains 0.5. An absolute error below 0.02 on each terminal odd frequency would separate these predictions. This is a resolution target.

## Which energy paid?

For a controlled pulse, compare an idle generator with the same field term before and after the live visit. The mean changes in the generator price at the two switches in work units are +12g o_before and −12g o_after. On L C this gives +4.71238898 and −4.26879230. The sum equals the entire electric gain. This accounts for the cost of switching that coupling. The registered next matching can activate other edges and has its own [switch terms](../../SPEC.md#switching-contacts). No physical controller or external heat bath was simulated.

Every allowed exchange preserves each stock count. Adding any sum of prices per stock to the generator contributes the same common phase to every branch at fixed duration and inventory. Every distribution above, including the two switch differences with the same added term on idle and live generators, survives that change. The packets can acquire opposite charges without any stock disappearing into radiation. This leaves open a gap between collective modes of equal inventory, which need not cancel like a common price. For rows 13–15 the test establishes neither persistence below breakup nor a mass ordering or absolute mass.

## What ran in the Collider

The replay uses LDC's native Level 202 enrollment (seed 2026120202), checks all nine reciprocal links and obtains the charged swap columns directly from its WebAssembly module. The registered v4 exponential is evaluated in [the replay](collision.mjs). The separate LDC **continuous_repair** kernel is also run on this same central pair with blank marks. It gives zero charge transfer on all four occupied settings. A lower beside a vacancy gives **0.49969808** in both implementations. The common control verifies a live port. The occupied readings distinguish the interactions.

The archive supplies wiring and priorities. All packet readings are simulated follow-ups. Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. LDC WebAssembly SHA-256 `2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916`. Run from RER, omitting `--mounted` for deposited data.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.collision --mounted
    .venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_collision.py
    node model/candidate_laws/reciprocal_seam_v4/openwave/consensus/collision.mjs ../large-defect-collider

The optional comparison uses the Collider research checkout with `science/reciprocal_seam_v4/kernel.mjs` at `69fb94858c87b18d19a3b7fa2e59ebe1752f9728`. Without `--pilot` only registered v4 runs and the continuous field of the output is null.

    node model/candidate_laws/reciprocal_seam_v4/openwave/consensus/collision.mjs ../large-defect-collider --pilot
