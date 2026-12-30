# Forecasting the stop and reading the inlet price

**Six-payment calibration runs predicted every payment on 1,320 seven-payment probe flights.** The preparations cover all 330 ways of spending seven grants among C, W, M, J and K, on four Level 202 openings. Three of the second stops were known from the [preceding experiment](../README.md). The forecast included the other 327 mixtures on each opening before their native acquisition. A second instrument recovered the input price on all 1,320 trials from the stop and the next paid doors at nine stations. [Frozen forecasts](forecast.json.gz) · [Held flights](seven.json.gz) · [Fresh reports](inverse.json.gz)

## 2a · A forecast using only stopping sites

Use the 1940 pulse, the opposite pulse with reversed receiving priorities, the blank and a local replacement. Give the field six grants in one batch, let it clear, then release one probe from C = 32674321. After that probe stops, take independent copies and release one unit at each inlet in turn and at L = 32674326. Each working receiver identifies its incoming credit and payer. Releases are separated by clearance. Counts of transfers order a flight and supply no duration in seconds.

Suppose a seven-payment mixture adds a grant at inlet i to this reference. On the reference, i and L singly stop at two distinct vacancies. In either order both vacancies must fill. To see this, release i first. Its vacancy fills and stays occupied. By exchanging the order, the same argument applies to the L vacancy. Exactly two new units are available. The second flight in the first order must therefore fill the original L vacancy. This argument applies whenever both independent stops are working vacancies. The [legal-order proof](../../../../charge/transfer/second/extension/continuous/whole_current/three/pointer/zero/README.md) gives the same cleared bank and ready doors when i is instead admitted in the original field batch before C.

Use every possible choice of the removed inlet i. Distinct stops alone forecast 223 of the 330 seven-payment stops on each opening. All forecasts agree where several choices qualify. Unconditionally using L's outcome on the first lower-dose candidate gives the correct stop on just 53 trials. The 107 mixtures for which this inference is silent can still give a sharp prediction on additional readings. [Six-payment reference histories](six.json.gz)

## 1 and 2b · The complete path through the same calibration

On two copies of each opening give two grants per working home within ten contacts of the strip, first to one purchasing lane and separately to the other. The first paid door and the number of initial issues, one or two, measure each of 214 opening door settings and holdings. On each reference use its six-input records, the C flight and the i flight. By clearance these measure the cut required for the seven-input flight from L. Every worker touched by funding, payment or receipt holds one when it clears. Its latest paid door determines its next one. Where that worker has yet to issue, use its measured opening setting. With one surplus there is one next payer until the first vacancy or physical collector. These readings predict each next payee.

The [forecast program](forecast.py) uses only the [opening survey](survey.json.gz) and the six-input calibration. It checks that every choice of i with sufficient local readings predicts the same full path. The frozen compressed file had SHA-256 `1c456eeb31bad55181997192264c4cfcf19cb0be102828f401fbe21112c94eff` before acquiring the seven-input table. Decoding the independent issued and received words reproduces all 1,320 ordered paths. Both the reference and held acquisitions agree at the two physical collar widths. The preparation and local observations supply all model parameters used in the routing forecast.

## 2a · How much the stop tells its observer

Give the five direct inlets their previously measured ordinary prices 1, 3, 8, 21 and 55. The 330 programs give nine different second stops. Each stop in the table has several possible prices even with a certified seven-grant budget.

| Previously identified preparation | Inlet price | Second stop | Distinct prices giving that stop | Minimum to maximum |
|---|---:|---:|---:|---:|
| B | 144 | 32674399 | 34 | 15–331 |
| U | 146 | 33360951 | 66 | 21–195 |
| D | 143 | 32674371 | 82 | 82–297 |

For a control at exactly equal price, five payments to C and two to M cost 21 and end at 33360951. Seven to W cost 21 and end at 32674399. Thus neither the second stop nor the original scalar price alone determines the other on this family.

After the second catch, let nine observers each receive two test grants and report only the first door they pay. These nine directions and the positive second stop recover all 330 recipes, hence their prices. The decoder uses reference data to predict the nine readings for each candidate, with the actual recipe withheld from the lookup. The panel was chosen after examining the stopping records and before acquiring the fresh nine-station reports.

Within the 214 surveyed workers, nine is the minimum size of a **fixed panel of single-door reporters** when the second stop is known. The [finite check](decode.py) examines pairs of recipes with the same second stop and different prices. Eight reporters are individually forced. For each, a pair differs in its fresh door report only there among all 214 candidates. Another pair agrees on all eight. The ninth report resolves the surviving ambiguity. The argument permits any nonlinear combination of stop and door reports. Different questions, retained records and adaptive inquiries could have a different minimum.

## 2a · A test of the dose boundary

Permit six or seven grants with the same three releases (field, C, L). Four pairs of different prices now have an identical nine-door response and stop. Three confuse a six-input with a seven-input field. The fourth confuses two six-input fields. For example, sending one grant to J and five to K at a price of 296 gives the same reading as seven to K at 385. This is a measured failure of using the seven-input lookup outside its domain.

Across all 540 six- or seven-input mixtures those are the only price ambiguities in the reconstructed door reports. Three further workers, 32674326, 33360944 and 32674404, suffice to distinguish all four pairs. The [matched control](mixed.py) measures all twelve doors and the stop on both members of each pair, on all four openings and both collar widths. Once the nine-door result is known, a single appropriately chosen extra report on a matched copy would suffice for each ambiguous pair. No opening or observer clock is rescaled.

This calibration measures a source's inlet price from its consequences on the free probe and its surroundings. It establishes which released configurations the named observers separate and which readouts alias them. Electric coupling and mechanical momentum of a specific travelling excitation require their own comparisons.

## Replay

Run `python3 -IBS forecast.py`, `python3 -IBS read.py`, `python3 -IBS decode.py` and `python3 -IBS mixed.py` here to check the forecasts, independent paired tickets, inverse calibration and mixed-dose controls. In the law environment run `python -IB survey.py`, `python -IB acquire.py`, `python -IB inverse.py` and `python -IB mixed.py --native` to reacquire both physical widths. [Test plan](PLAN.md) · [Opening books](survey.json.gz) · [Mixed-dose books](mixed.json.gz)

[Catch, relaunch and signed source](relaunch/README.md). One of three guide orientations sends the third flight back through the signed preparation. In the other two, all twelve flight records agree for opposite signs.
