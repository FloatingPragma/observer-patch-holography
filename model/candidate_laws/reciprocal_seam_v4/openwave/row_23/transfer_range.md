# Can a calibrated transfer spectrum predict a distant response?

**Two preparations with the same complete transfer spectrum give opposite signals eight links away.** Even the mean charges at every holder, the local action readings, the mean price on entry to B for each pulse setting and the nearest receiver's signal agree within the stated resolution. The remote difference first appears after eleven continuing records. Waiting changes which amplitudes interfere at the remote receiver.

[Probabilities](transfer_range.json) · [Calculation and preparation weights](transfer_range.py) · [Checks](test_transfer_range.py) · [Two transfer spectra](scale_probe.md) · [Local work](../row_15/nine_cycle.md)

## 2a · A common clock and launch

Use the same stationary N preparation and [held nine](../row_15/nine_meter.md) on the ten from 1557806147 to 1557806862. This is a simulated follow-up on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep all electric writes and waits, zero exterior, parked faces and exchange 8 held. The receipt lists the full calendar. Omit 8 from C. Count four matched records per ABCD sweep on each holder.

Use a classical lottery over ages j from 0 through 47. Run the N line for 47−j sweeps, apply a supplied full exchange S on the last link including its write before A, and then run j sweeps. Read the requested outcome on 1557806862, holder 9. Keep lower or colour according to the chosen experiment. Unsuccessful attempts score zero. The exchange, clock alignment, act of reading and phase interventions are supplied instruments. The source controller knows the age. Receivers are given the common pulse origin and the requested channel, without the age label. Earlier records could reveal the age.

The two lotteries per channel are the integer rows in WEIGHTS, normalized by their respective sums. Let x be the N line, v the component of Sx at the requested companion and V the held sweep on that sector. Apart from an overall phase each output is Vʲv. In particular, the unnormalized complex return after n sweeps relative to the N multiplier λ is

    ⟨Vʲv, (V/λ)ⁿ Vʲv⟩ = ⟨v, (V/λ)ⁿ v⟩.

The right side is exactly the [two-sign measurement](scale_probe.md) on a separate N launch. Thus its whole spectral distribution and the independently corrected frequencies survive every lottery. The sector weights are .06964196 for lower and .78041378 for colour. Every effect commuting with V has the same frequency, including every bin of a conserved duration price. The argument allows degeneracy.

## A pulse and an independent range comparison

At holder 8 (1557806850) multiply the upper component by exp(iφ) just before A. On fresh copies after two further counts ask holder 7 (1557806851) whether it has an upper. In separate trials ask holder 0 (1557806147) after ten or eleven. Record the joint frequency with the requested companion outcome per original attempt. Define the signal as the rate for +i minus the rate for −i. Each entry below is per million attempts.

| Channel | Lottery | Near signal | Far at eleven | Far rate at φ = π/4 |
|---|---|---:|---:|---:|
| Lower | A | −13046.43 | +264.65 | 17120.34 |
| Lower | B | −13046.43 | −264.65 | 16933.21 |
| Colour | A | −210169.09 | +1512.13 | 202316.49 |
| Colour | B | −210169.09 | −1512.13 | 201247.25 |

The [order of visits](../threshold_readout/reciprocal_clock.md) fixes the earliest possible effect. The phase commutes with all electric waits and every active exchange except 7. Further turns can extend its influence only along adjacent links since each exchange changes only its own cut. To reach 0 the links from 7 down to 0 must act in order. Their earliest counts are 2, 5, 6, 7, 8, 9, 10 and 11. The matrix-free check gives zero contrast through count ten for all 48 individual ages on both channels. In a changed evolution suppress exchange 4 on count seven while keeping its electric wait. The far contrast vanishes at eleven. The unpulsed far probabilities at ten and under blocking can distinguish the lotteries. Only the pulse contrast must vanish there.

For any such rate R the upper projection at 8 gives just two amplitudes. Thus R(φ) = a + b cos φ + c sin φ. In the stored order +i, −i, +1, −1 write the four rates as p,q,r,s. The remaining comparison at π/4 must give

    (r+s)/2 + (r−s+p−q)/(2√2).

The last column checks this on an extra pulse omitted from the search. This checks the phase dependence on the same preparations. It supplies no new source scale.

## One extra local reading resolves the ambiguity

On fresh copies at count ten without a pulse, holder 0 already distinguishes the lotteries. The two joint rates are .01681126 and .01639974 for lower, .19270030 and .20119932 for colour. The pulse has yet to arrive. If the source uses an unknown mixture with weight t on A and 1−t on B, its unpulsed rate r gives t = (r−r_B)/(r_A−r_B). Predict the eleven-count signal by the same mixture of the two calibrated signals. Measuring the unpulsed rate at eleven instead fails since those two rates agree to the precision shown.

At absolute error ε = .00001 per frequency the weight error is bounded by 2ε/(|r_A−r_B|−2ε), below .052 for lower and .0024 for colour. Clip the inferred weight to [0,1]. Including calibration of both endpoint signals, the forecast errors are below .000048 and .000028 respectively. This recovers the response only within this two-lottery family. It requires repeatable source statistics and separate copies to avoid disturbing the eleven-count trial.

## Matching the probe and the action

On fresh copies before the pulse compare the upper and lower probabilities at each of the first nine holders. These determine colour probability by subtraction from the common channel total. Also compare each of the first eight squared cuts in thirds divided by 36 and each odd full exchange probability including writes. The last cut is fixed by the companion. Together these determine the mean action for any first matching among links 0 through 7 in the [registered generator](../../SPEC.md#the-local-comparison).

The pulse commutes with A. The same comparison can therefore be made immediately before B. Compare the total squared cuts divided by 172 and the mean odd frequency over B's three active pairs at that stop, for each phase on fresh copies. The [active price](../row_15/nine_cycle.md) per original attempt there is

    (172/108) electric_B + (3π/2) odd_B.

The price changes with the pulse. At any one setting the two lotteries agree. The same holds for the change from no pulse, so different average inputs to B cannot explain the reversal. This comparison leaves the controller's full cost and the subsequent switches open.

The lotteries were chosen **after** exploring the guide. For each channel maximize the smaller of A's far signal and minus B's far signal by linear programming. Variables are two probability vectors on the ages. Match the incoming profiles, squares and odd rates above, B's total electric reading and its odd means, the four near rates and the +1 and −1 far rates at eleven. Round weights to units of 10⁻¹¹ and normalize. The checks need only these fixed preparations. No optimality is claimed.

The matched entries in the computed joint probabilities agree within 10⁻⁹ including rounding allowance. For a sensitivity test allow 10⁻⁵ absolute error per reported frequency with exact preparations. Two readings then agree within .000021 on the matched settings. The mean B price error per branch is below .000064 radians per original attempt. Each signed signal costs at most .00002 error. The two opposite far signs survive, as does the direct difference at π/4. This is a resolution requirement on computed probabilities. Matching the listed moments to finite precision does not identify all incoming correlations.

The charge and energy records constrain these preparations, but a scale comparison still needs the relative phases or the timing distribution of the release. The earliest pulse arrival measures a causal delay on the supplied guide. It gives neither the velocity of a free bound body nor a mass, a physical core radius or a running coupling.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.transfer_range"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_transfer_range"
~~~
