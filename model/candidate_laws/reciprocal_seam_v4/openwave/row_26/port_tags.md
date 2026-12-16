# Three independent tags at H and P

**H and P recover a two-write half trip with no common clock origin.** Changing the charge preparation changes the electric background. The signed timing stays fixed. This is a control for the [crossed tags comparison](crossed_tags.md).

[Predictions](port_tags.json) · [Calculation](port_tags.py) · [Tests](test_port_tags.py) · [Earlier mirror experiment](../row_27/paired_returns.md)

## 2a · Which signals count

Use H **1549354375** and P **1549354416**, port 8 at each, in the Level 202 fork of `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202. Manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The replay uses the saved [contact registration](../row_27/fork_light.json) and [additional ports](../row_27/aperture_clock.json). The timing readings are simulated follow-ups.

Take the [GH preparation](../row_27/aperture_delay.md), DG, GH, HV twice. At six retain the changes on HG and HV in thirds. Keep all three branches and hold the charges. Start separate field counts with one free step per local write. H adds two independent fair signed flux kicks at its marks 0 and 1. P adds an independent third kick at 0, before either incoming response. No mirror acts. On fresh copies read the electric change at one chosen mark, before any kick there. Average across all eight sign choices, weighting by the sign of the tag being tested. A first response is the first nonzero coefficient in these means.

H's tags appear at P at 2 and 3. P's tag appears at H at 2. All three coefficients are **1/54**. Indeed the first transfer between the port vectors vanishes, and the second is 1/54 in either direction. Linearity removes the other two kicks and every initial background in the signed mean. Only the first two steps after the relevant launch need chart coverage. Absolute error below 1/108 per signed coefficient resolves the onset by a midpoint threshold.

Without sign weighting P at 2 reads .01859320 on the reference with distinct GH colours one third of the time and .01836247 for distinct GH colours. The difference survives .0001 error per mean. No sampling precision is assumed.

## 2b · Clock controls

Let H display sends a,b and reception c. P displays send d and receptions e,f. Compute

    Z = (f−e)/(b−a),       T = [(c−a)+(e−d)/Z]/2.

For stable affine clocks Z is the P rate divided by the H rate. The separation of the two launch origins cancels in T. It gives half the sum of the two direct delays in H units, with equal outward delays on H's two tags.

| Display or control | H | P | Z | T |
| --- | --- | --- | ---: | ---: |
| 7+3n, −5+2n | 7,10,13 | −5,−1,1 | 2/3 | 6 |
| P sends at 1 | 7,10,16 | −3,−1,1 | 2/3 | 6 |
| Same wait hidden | 7,10,16 | −5,−1,1 | 2/3 | 7.5 |
| P rate up 5% | 7,10,13 | −5,−.8,1.3 | .7 | 6 |

At fixed clocks both log changes on switching GH are zero. The stopped handoff, field calibration, interventions and displays are supplied. The comparison establishes no link to surveyed radial stations, proper time, the compact pulse or a response of propagation to moving matter.
