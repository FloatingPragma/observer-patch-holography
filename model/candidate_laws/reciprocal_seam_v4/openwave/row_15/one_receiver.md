# Can one holder read the collective motion?

**At three delays one yes/no question suffices for the entire two-line preparation.** Holder 1557806862 asks whether it has the upper. Its predicted frequencies at counts 0, 36 and 72 recover the input and predict a different charge and colour measurement at count 94. The change of the upper rate also discriminates between two proposed actions for the motion.

[Raw frequencies](one_receiver.json) · [Native motion](one_receiver.py) · [Recovery and forecast](test_one_receiver.py) · [Independent timing arms](relative_clock.md) · [Closed comparisons](closed_turn.md)

## One local clock

Use the [same two lines A and B](../row_13/steady_pair.md), from holder 1557806147 through 1557806862 with no vacancies, fixed exterior and parked faces. Four continuing counts including waits make one sweep for each holder. The Level 202 contacts are from radius 7,904 of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Stop a fresh copy for each binary reading. The test has no intermediate measurements, reference arm or discarded outcomes in flight.

For calibration launch A, B, (A+B)/√2 and (A+iB)/√2. From the four resulting rates a,b,x,y at sweep n, let Hₙ have diagonal a,b and upper off-diagonal x−c−i(y−c), with c = (a+b)/2. At release the diagonal is (.1905344,.0987793) and the off-diagonal is −.0299376−.0907281i. This signal is large enough to recover phase. Dephasing the equal sum leaves rate c = .144657 independent of delay.

## Source action and its control

Let U be the ordered product of the four registered exponentials, including the electric waits. The source selects the two simple sweep lines as [checked by reflection](../row_13/steady_pair.md#selecting-and-checking-the-two-lines). Write their multipliers as exp(−iqⱼ). In their span remove the common phase of B and put δ = qₐ−qᵦ modulo a turn. One effective Lagrangian on the matched sweep coordinate s is

    L = (i/2) (a† da/ds − (da†/ds) a) − δ |a₁|².

Variation gives i da/ds = diag(δ,0) a. At integer s this gives the exact relative propagation. For offset r inside the next sweep, use the first r ordered source operations on the two columns with the same coefficients. The effective interpolation between integer sweeps is a choice. Adding a scalar or independent integer turns leaves these endpoint frequencies unchanged. This small action makes no assumption of a universal time coordinate or a continuum field limit.

The ratio of the two off-diagonals H₁[0,1]/H₀[0,1] measures exp(iδ) and gives δ = .23328419. Even without the i preparation, successive differences d₀,d₁,d₂ of the first four equal-sum rates satisfy (d₀+d₂)/(2d₁) = cos δ. The sign requires a calibrated orientation. The script propagates separately with the native charge and colour gates. The two-column action predicts all four calibration rates at nine sampled delays through 27 sweeps within 10⁻⁷ on the stored numerical bank.

| Upper probability on the equal sum | At count 36 |
|---|---:|
| Native visits | .238097 |
| Relative phase action | .238097 |
| Exponentiate the two-by-two sum of visit prices | .066276 |
| Keep just its stationary diagonal | .071163 |
| Dephase the input | .144657 |

The [balanced-clock experiment](relative_clock.md) also excludes a common signed share of the 45 local terms as the source of this frequency. The [closed comparison](closed_turn.md) tests why the visit sum misses it.

## Predict the other holders' reports

Use a separate input (3A + (−2+2i)B)/√17. Withhold it from the reconstruction. The last column of each receipt row contains its upper frequency. Write ρ = (I + uX + vY + wZ)/2 for the three unknown coefficients of the preparation in the two-line basis. At each of 0, 9 and 18 sweeps, subtract tr Hₙ/2 from the observed rate. The linear equation for (u,v,w) has row

    (Re Hₙ[0,1], −Im Hₙ[0,1], (Hₙ[0,0]−Hₙ[1,1])/2).

The smallest singular value exceeds .079. With three independent rate errors bounded by ε and exact calibration, the vector error is below √3 ε/.079. With errors ε in all the calibration rates too, each reconstructed Hₙ has operator error below 4ε by row sums. Use 5√3 ε divided by the measured least singular value if the true input lies in this family. Three settings are minimal for arbitrary mixtures with only one binary rate per setting.

Advance by 23 sweeps and use the [charge calibration at offset two](../row_14/steady_charge.md). This predicts the following direct count-94 scores using only earlier frequencies. Electric entries are the mean charge in thirds per release with zero assigned to misses.

| Outcome | Three signed groups and correct end label | Centre | Inner five |
|---|---:|---:|---:|
| N | .129574 | .061319 | −.170288 |
| P | .033737 | .022590 | .035779 |

All six forecasts agree with direct propagation to within 2 × 10⁻⁷ on the numerical bank. This tolerance compares deterministic calculations. In an experiment, errors in δ also grow with delay. At 3 × 10⁻⁶ error per calibration probability, the two off-diagonal errors are each below 12 × 10⁻⁶ against modulus above .095, giving angle error below .00026 and accumulated error below .006 at 23 sweeps. The preparations and delays were selected during exploration. The receiver identifies collective motion within the tested family. Neither line fixes a species or its rest energy.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.one_receiver"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_one_receiver"
~~~
