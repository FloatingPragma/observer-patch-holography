# Two mass ratios give one neutral test

**The two trial lower gaps miss on opposite sides.** For the held nine and its companion the neutral price difference would require an electron rest reading between .07487 and .12405 radians per four counts under the additive hypothesis below. The two independently probed lower modes give about .05002 and .15004 on the proposed common clock. Neither identification works. The mobile price difference even has the wrong sign.

[Receipt](mass_ratios.json) · [Decoder](mass_ratios.py) · [Checks](test_mass_ratios.py)

## The comparison

The [NIST 2022 CODATA table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) gives neutron/proton 1.00137841946(40) and proton/electron 1836.152673426(32). Without a kilogram, a Planck time or any mass fit, the two together require

    C = (neutron/proton − 1) × (proton/electron) = (m_n − m_p)/m_e
    2.5309878 < C < 2.5309894.

Here each input ranges over one quoted standard uncertainty. This rectangle is a sensitivity test without an assumption of independent errors or a joint confidence claim.

Test one assignment. On [held N](nine_meter.md) let the nine contribute the neutron rest energy and its parked upper contribute uE. On held P let the nine contribute the proton rest energy and its parked lower contribute the electron rest energy E, all in four-count units. Allow any 0 ≤ u ≤ 1. Require additivity up to a common offset, including equal residual binding and apparatus contributions. For the two **complete neutral** prices,

    G = N − P = (C − 1 + u) E.

Both the offset and any compensating reassignment proportional to charge cancel, as in the [companion test](companion_gap.md). E has to be fixed independently of the accounting split. The equation is necessary and insufficient for both mass ratios. A successful difference would leave the absolute proton/electron comparison open.

## Independent readings and a held sign

Use simulated follow-ups to release `20261203-electric-seams-v1`. The [Level 202 held records](nine_meter.json) and [mobile control](../row_14/mobile_charge.json) share manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From fresh copies before each of four continuing writes, waits included, sum mean squared cut in thirds divided by 108 and active odd rates times π/2. Include the parked link once. On the selected lowest held lines G is .189704. Allowing .0001 per price gives [.18950, .18991]. On all mixtures of the two selected mobile lines per class it gives [−.53239, −.38893]. These are distinct preparations.

Independently use the [six Level 1 holders](../row_02/three_cells.md) 36, 39, 37, 78, 20, 23, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. At zero cell momentum let rᵢ be the three all-attempt central projection rates at 37 and 78 after two continuing counts. On the short positive branch take

    E = 2 acos √[(3 Σ rᵢ − 1)/2].

The factor two matches two such sweeps to four counts. Equal time per count across the guides and the interpretation of the half-gap as rest phase are hypotheses. With 10⁻⁸ absolute error per rate the squared cosine varies by at most 4.5 × 10⁻⁸. The analogous upper reading is below .000425. The test permits the much wider upper range above.

| Prepared field f | E | G/E on held lines | Required residual in measured minus predicted N−P price |
|---|---:|---:|---:|
| −1 | .050015 to .050019 | 3.7886 to 3.7970 | ≥ +.0629 |
| 0 | .150041 to .150044 | 1.2629 to 1.2657 | ≤ −.0398 |

An unknown positive multiplier on E could make **one** field fit. The first requires a multiplier above 1.496, the second below .827. Even allowing separate upper fractions, one common conversion cannot make both fields supply this reference.

For a separate **phase** test, suppose the complete rest difference instead advances the [last holder's fringe](nine_meter.md#one-terminal-reading) by G per sweep. At holder 1557806862 read lower rates a,b,c,d for P factors 1,−1,i,−i at counts 3 and 7. With Z = (a−b + i(d−c))/2 the prediction is Z₁ = exp(iG) Z₀. Use only count 3 to calibrate Z₀. For either short lower gap all predicted angles lie between .0765 and .380 radians. Even with 10⁻⁶ error per input rate, d−c at count 7 must exceed .00111. Its [recorded value](nine_meter.json) is −.000186051 with allowance ±.000002. Adding full turns to the predicted advance cannot fix this sign. This second test requires phase coupling. The stationary duration reading alone does not imply it.

## What remains

These allowances are conditional numerical sensitivities. Neither the cross-guide clock ratio nor the assignment of the lower, upper and two nines to free rest energies is established. An independent measurement of the lower and upper at matched exposure and the change in work on separating each companion would test the missing terms. The [three-member flight](../row_13/core_flight.md) distinguishes touching and separated launches at the **same** initial price. It supplies no proton or neutron identity, free mass standard or common rest preparation. These tests exclude the stated assignments. The identity, common ordering and two absolute mass readings required across OW-13 to OW-15 remain to be established.
