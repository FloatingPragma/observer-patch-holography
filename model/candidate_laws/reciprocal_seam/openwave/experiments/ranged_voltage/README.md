# Can light arrivals predict a voltage?

**On this camera the earlier station can read the higher voltage.** On the rank-49 preparation, owners 1557804903 and 1557806199 receive the first nonzero signal at optical appointments 9 and 12. Their calculated voltages against owner 1557806151 are 1.22791034 and 0.89551611 whole-charge potential units. Even allowing either appointment to move by one, the order stays fixed. Any voltage increasing with this range must miss at least one of these two readings by **more than 0.16619711**. This is a limit of this particular range instrument on a finite camera. A different physical radius or a field with angular dependence remains possible.

[Exploratory design](DESIGN.md) · [All receiver readings, quiet outcomes and bounds](receipt.json) · [Calculation](survey.py) · [Control tests](test_survey.py)

## Which stations compare what?

The [source camera](../../row_04/phase-aperture.json) is the radius-24 opening of Level 202 run `level202-r7904`, release `20261203-electric-seams-v1`. The mounted and [repository](../../../runs/level202-r7904/manifest.json) manifests have SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. All identifiers are offsets. The archive fixes the contact and wiring. Voltage and pulse measurements are computed comparisons on commissioned replicas of this opening.

* At the registered encounter of 1557806150 and 1557806151, the negative unit settles at 1557806150 on the selected sharp branch of probability ½. Use the [52 balanced preparations](../../row_20/CAMERA_VOLTAGE.md#does-the-voltage-follow-inverse-distance) with three positive thirds each. The original enrollment groups 4, 8, 9, 13 and 17 select addresses only. Each responding owner compares its two-terminal reading to 1557806151. Voltage here means the calibrated signed seam sum with unit weights in the electrical network. The script repeats the 52 preparations and solves the exact rational voltage, checking every deposited group mean before subsetting.
* On matched replicas send the [signed loop](../../row_29/WAVE_RECEIVERS.md) around face 67 and compare with a parked copy. Its original compensators at 1557806149, 1557806194 and 1557806195 differ from the triples selected at 18 enrolled contacts in the voltage preparations. The transfer to these 52 preparations follows because all new compensators lie off the circuit, the carried charge passes only neutral stocks there, and the circuit restores every stock. The signed difference is the same three thirds around the rim. Field evolution is linear with fixed incidence and no later material current. The loop has zero divergence and leaves each calibrated voltage unchanged. This reasoning transfers the pulse contrast only on the frozen 188-face opening. Opening more faces changes the propagation.
* A receiver uses the first contrast among its instrumented incident faces other than the launch face. Each face integrates signed reports on its six edges. The smallest face number breaks ties. No voltage enters that choice. With incidence matrix C and K = CᵀC, a positive circuit gives B₀ = 0, B₁ = −K e₆₇ and Bₙ₊₁ = (2I − K/9) Bₙ − Bₙ₋₁. The script checks all 188 first signed readings and the three threshold crossings through appointment 32 by integer arithmetic. Every response matrix is a polynomial in symmetric K. A matched signed loop on a receiving face would give the same response back to face 67. A prompt reply under that additional actuator assumption would therefore double the one-way time. This one-way comparison has no reply. The [two-way follow-up](return_pair/README.md) uses a moving stock to send the answer. Reporting, trigger and turnaround delays must be independently measured or removed before using a real echo.
* The [separate material hand](../../row_27/quantum_transfer/SPECTROSCOPY.md#which-optical-frequencies-can-the-two-stations-resolve) at the source contact gives 0.299985823–0.300017039 radians per exposure from the simulated count bank at its stated simultaneous 99% coverage. Assigning the same positive exposure per optical appointment throughout this camera is **supplied**. This uniform factor cancels from both comparisons exactly. Station-specific rates, a distance zero shift, missed first arrivals and detector latency can change them. These are conditional flight labels. A scheduler index alone gives no elapsed time.

## Can the reader tell the shapes apart?

The ideal instrument labels 340 of 894 owners in the electrical component, including the two central stations set to zero. Of 141 selected stations it resolves 85. The others remain in the receipt as missing. Take the mean of each candidate shape on the individual positive labels t in a group, using x = −1/t or x = ln t. Rescaling t by one common positive number rescales x in the first case and adds a constant in the second. The fitted prediction is unchanged in both cases.

Use only groups 4 and 8 to fix the offset and scale. At any other group i the forecast is V₄ + (V₈ − V₄)(xᵢ − x₄)/(x₈ − x₄), with means throughout. These historical groups are withheld from this fit only. The logs are bounded by reducing to [1,2], expanding twice the inverse hyperbolic tangent of (r−1)/(r+1) through power 47, and bounding the remaining positive tail by its geometric majorant. The table rounds the enclosed differences. Positive means the measured voltage exceeds the forecast.

| Address group | Responding / total | Mean voltage | Excess over inverse | Excess over logarithm |
| --- | ---: | ---: | ---: | ---: |
| 4 | 7 / 9 | 0.604797 | calibration | calibration |
| 8 | 18 / 21 | 0.890017 | calibration | calibration |
| 9 | 20 / 26 | 0.929992 | 0.021835 | 0.004827 |
| 13 | 21 / 38 | 1.051339 | 0.116786 | 0.077721 |
| 17 | 19 / 47 | 1.174796 | 0.211134 | 0.104375 |

Both planted profiles recover their own answers within one billionth and reject the other on at least one withheld group at every threshold. Removing the pulse leaves no labels. Doubling the common time unit leaves all reported bounds unchanged. On the actual preparations **both shapes miss every held mean**. A threshold of 1/100 leaves only 71 selected owners, with signed logarithmic discrepancies −0.022902, −0.005379 and +0.006649. The corresponding largest strict inversion still requires more than 0.13604635 error at one station. For any two observations with earlier voltage v above later voltage w, a nondecreasing fit with uniform error ε would require v−ε ≤ w+ε. The receipt maximizes (v−w)/2 among pairs more than two appointments apart. The bound is sharp for that witness pair alone. No probabilistic survey fit or universal rejection of a radial field follows.

## Which premise is still missing?

At appointment 4, treating all unlabelled sites as outside yields 24 crossing seams. Moving just the adjacent unlabelled owner 1557806161 inside gives 25. Every measured label and the placement of every compensating charge remain fixed. These are two ways to complete missing labels, with no claim that either is a physical metric. Treating silence as a definite exterior would itself add a convention. Thus the pulse reports alone leave the crossing count of a physical layer undetermined. The [layered Gauss theorem](../../../../../../Lean/Screen/LayeredDiscreteGauss.lean#L271) further requires quadratic shell counts and uniform outward flux. A count does not establish those hypotheses by itself.

This is an exploratory check on **OW-20**. A focused follow-up for this reader is a two-way comparison at precisely the two witness sites, with measured turnaround and local clock transfers and a sensitivity check on the first signal. A reversal of their corrected order would remove this particular obstruction. OW-21 and OW-29 still need an independent common speed calibration. OW-26 and OW-27 still need the response of proper geometry to a weighed source. No strength, mass or grade follows here.

## Replay

Run from RER with Python, NetworkX, NumPy and SymPy. The verification reads committed files and reuses the published portfolio, voltage and face enumeration routines. The integer pulse reconstruction and interval comparison are separate calculations. The tests also reconstruct held contrasts from rounded per-station readings with decimal logarithms.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.ranged_voltage.survey --verify
python3 -B -m pytest -p no:cacheprovider -q model/candidate_laws/reciprocal_seam/openwave/experiments/ranged_voltage
~~~
