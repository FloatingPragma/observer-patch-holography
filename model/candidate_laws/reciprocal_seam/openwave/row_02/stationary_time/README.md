# Can two local field clocks weigh the stationary negative single?

**The two clocks distinguish a one-update delay. At matching waits they report the same count.** Starting both together changes their readings by a predictable amount. These calculated records give no differential proper time with which to price the charge.

Use Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. At [footprint 79044661257994](../catalogue_balance/SUPPLIER.md) only A acquired the terminal pulse hand. Its exposure words 98 and 182 date two settings. Neither B nor H acquired that hand. This test uses two free field responses on matched replicas, without a pulse sequence during the wait.

## Two local readings

A (1553752664, slot 2, port 0) reads its outward electric change towards H (1553752688, slot 0, port 3). B (1553752667, slot 0, port 3) reads towards C (1553752665, slot 1, port 0). The peers see opposite signs. Use the [eight complete faces](../catalogue_balance/LISTENERS.md) and oriented edges of the same aperture. Start with the negative single parked at A or delivered to B. Keep the neutral partner at H. The controls send the unsplit double to B, or send the neutral single with the negative at H. Stop before any B to C swap. Hold the material fixed.

At launch, subtract an unmarked copy from each marked copy with the same incident field and material transfers. On the first copy mark the two faces at listener 1 with magnetic fields −1, +1. On the second mark those at listener 3 with −1, +2. Their corner counts are (6, 6) and (12, 6), so each mark has zero total magnetic flux. No electric change is imposed. Let the field evolve under the declared chart and step h = 1/3. Each recorded difference is in thirds of e.

| Mark | A after one | B after one | A after two | B after two |
|---|---:|---:|---:|---:|
| A side only | 1/3 | 0 | 10/27 | −1/27 |
| B side only | 0 | 1/3 | −2/27 | 10/27 |
| Both | 1/3 | 1/3 | 8/27 | 1/3 |

With one mark per copy, each local sequence is 0, 1/3, 10/27. Absolute error below 1/54 in each difference resolves all three counts. Reading B one update early gives a detectable difference. With both marks, the two separate responses add exactly. B then gives the same reading after one and two updates. The apparent difference between sites comes from the neighbouring signal. All four material preparations agree.

## What the field can time

Write C for the oriented seam by face matrix, D for the diagonal of six divided by the corner count and m for the magnetic mark. The [free step](../../../SPEC.md#electric-seams) is linear. The difference begins with zero electric field, so the first two electric differences are h C m and 2h C m − h³ C D Cᵀ C m. Each term at a measured seam requires only its two complete rims and the marks on their neighbours. All marks are inside the chart and the omitted marks are zero. The two expressions give the table independently of the common writes and any matched background. This proves the insensitivity of the differential reader on these preparations. It does not predict an unmarked background beyond the aperture.

On a path with the same neutral partner and a vacancy on the unused arm, the [rest-action implication](../energy_exchange/README.md#reunite-the-two-alternatives-of-one-native-birth) would give a corrected action difference of the lower’s excess above vacancy times the difference in proper durations. That requires separately calibrated proper durations and an independently read action after subtracting field and apparatus phases. Under the equal-count convention the two durations agree, so every excess gives the same zero contrast. Outside that convention the [clock calibration](../../../CLOCKS.md) is missing. No mass, including zero, follows.

[Collider replay](clocks.mjs) · [Independent face calculation](compare.py) · [Record](readings.json) · [Controls](test_compare.py)

From the research root with the sibling Collider checkout and archive mounted, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.stationary_time.compare ../large-defect-collider --verify
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/stationary_time
~~~
