# How much of the ordering can the companion explain?

**A single companion price cannot give the same intrinsic gap on the held and mobile preparations.** The mobile N minus P gap is smaller by at least .5784 radians per four counts, independently of that price. Assigning the measured terminal field to either side preserves the opposite orderings. A further unknown price per unit charge could change the sign assigned to a nine while leaving every complete observation unchanged.

[Arithmetic and controls](test_companion_gap.py) · [Mobile records](../row_14/mobile_charge.json) · [Held records](nine_meter.json) · [Reconnected records](nine_balance.json)

## The difference the holders can measure

Use the [mobile launches](../row_14/mobile_charge.md) and [held launches](nine_meter.md) on the Level 202 radius 7,904 path, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The wiring is archived. The experiments are simulated follow-ups. The held nine occupy sites 0 to 8 starting at 1557806147, with 1557806862 holding U for N and L for P. The [reflection and calendar check](other_end.md) gives the same stationary readings with the companion on the left at 1557806145. There it can stay for the comparison with nine mobile members and one vacancy on 0 to 9.

On fresh copies before each of four visits including waits, add mean squared flux in thirds divided by 108 and each active odd exchange rate times π/2. Use the stationary prices on the selected lines. Keep the parked link, whose contribution is zero on N and 1/3 on P. Call the complete N minus P gap G.

| Stationary duration per four counts | N | P | G on lowest lines |
|---|---:|---:|---:|
| Held | 3.153180 | 2.963475 | +.189704 |
| Mobile | 3.006056, 3.068161 | 3.457296, 3.538245 | −.451240 |

Let C be any common price of the L companion minus the U companion, including whatever share of the terminal field is assigned to them. Then the assigned active gap is G + C on both apparatuses. Subtract the two gaps. **C cancels exactly.** On the lowest lines the result is −.640944. On all mixtures of the two stationary lines per mobile class the four pairwise differences bound it by convexity. Allowing .0001 per price gives

    −.7223 < G_mobile − G_held < −.5784.

This excludes a decomposition into a single intrinsic N minus P difference and a single additive companion difference. The mobile lines are reselected. This comparison does not isolate the work of unlocking a vacancy, momentum, or a common rest preparation.

If assigning only a fraction α between zero and one of the observed terminal field to the companion, C = α/3. Every mobile stationary gap stays below −.0555, every held gap above .1895. On [reconnecting](nine_balance.md), the full stationary difference exceeds .0425 with the reported .0007 error per price. The measured terminal field and exchange contributions to it are each negative even with these errors. Removing any fraction of either keeps that difference positive. The reconnected labels name **launches**. The first restored exchange changes the charge on the first nine in over 42% of trials for each. There is no fixed companion to subtract thereafter.

## An ambiguity invisible even to the phase comparison

Write Q for charge in units of e. Consider reassigning −ξQ per four counts to any part, with the complementary assignment on the rest. Every complete guide here is exactly neutral on every layout. At each visit the additional terms −ξQ/4 sum to the **zero operator**, including on coherent combinations and during reconnection. All whole-guide propagators, work readings and their derivatives are unchanged. This is a freedom in splitting a total. The local cut and odd meters still give their specified values.

For example, put the full parked field on the companion. Its assigned difference becomes 1/3 + ξ because L has charge −1. At ξ = 0 all mobile active gaps are negative. At ξ = .20 even the smallest exceeds .0009 after allowances. More generally C ≤ .3889 makes every mobile gap negative, while C ≥ .5326 makes every mobile gap positive. The sign change is an attribution control. No new term has been added to v4.

For a direct check, use [the last holder's clock](nine_meter.md#one-terminal-reading). From L rates a,b,c,d on the equal sums with factors 1,−1,i,−i form Z = (a−b + i(d−c))/2. At zero background Z advances by −.012761 radians per held sweep. The reassignment adds +ξ to the active N minus P phase and −ξ to the companion phase, cancelling even before reduction modulo a turn. The test checks all five delays at both measured backgrounds. The short phase gap and the positive duration gap remain different.

## The missing calibration

Within this additive model a separate determination of C relative to a fixed work standard would suffice to assign an active gap. For example, suppose a calibrated local exposure can vary the companion's own elapsed duration by t sweep units relative to the active nine, leaving the active preparation and analyser unchanged. Require an independently verified coupling to the **entire proposed local energy**, with known terminal field and switching phases removed. At zero background on the held pair, the additional residual L price ξ would give

    Z(t)/Z(0) = exp(−iξt).

At t = 1, ξ = .20 raises the plus-i port by more than .00144 per attempt relative to ξ = 0 at the calibrated zero-delay origin. A single duration leaves aliases of 2π. The phase slope near zero would fix ξ in this class. An imposed L phase can test the detector sensitivity but would merely supply the answer. Neither the unequal exposure nor its coupling is established by these records. A pure convention has no measurable phase. The proposed test would distinguish physical extensions that couple differently to the local clock. Identifying either active price with a free rest mass would still need an independent rest calibration and control of the preparation dependence above.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_15.test_companion_gap
~~~
