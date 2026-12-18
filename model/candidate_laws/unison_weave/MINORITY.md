# The last isolated vacancy or double

**1 and 2a · Can the receivers follow one load difference and detect its contribution to the field?** On the four 320-home Weave spheres the recorded contact paths predict a measurable rate increment. Keeping the gaining home's sign in that prediction beats giving those moves the ordinary Arc impulse. One history contributes **1,277 of 1,307 moves**. Without it the remaining comparison still distinguishes the sign rule, with much poorer precision on its gain.

[Weave plan](PLAN.md) · [Acquisition](law.py) · [Path and score reader](minority.py) · [Every trail and receipt](minority.json) · [Independent checks](test_minority.py)

## One identity up to a measured endpoint

Homes 0 and 79 or 319 compare their sealed copies of the active history. Use the appointments and three ordered contact records at each home. Count each origin's active writes starting at one. There are no launches. The contact order within a write matters, since a difference can move several times before that write closes. No delivery version contributes a rate sample.

Choose the scarcer of vacancy (0) and double (2) at initialization. Choose vacancy on a tie. Every ordinary transfer moves one difference and preserves both counts. A contact between opposite differences removes one of each. No comparison creates new differences. Thus the chosen count stays at most the other count. At the first **opening of a write** with exactly one of the chosen type, its location is unique and no like encounter can erase its identity. At each contact it either stays, changes homes or disappears together with an opposite difference. The latter event ends the track and leaves only one type or none at the stop. This is a finite identity statement about the signed deviation from one. It gives no identity for an individual unit inside a double.

The receiver follows every eligible write, including the last. The stored trail gives the first location, a list of successive destination homes in each write, and the opposite partner on disappearance. An empty list is a write with no ordinary move. Several removals can occur in a single write, so a history can have no eligible opening. It remains in the panel with zero information. We count ordinary moves only in the tested signal. The terminal removal remains in the background force. A first write lacks a previous rate and would not enter the increment score. All counted moves in these panels had a previous rate.

## Comparing a prediction with the meters

Let J on an edge be the recorded change of load at the lower-numbered home. In Weave multiply each J by the measured sign of the home gaining a unit in that contact, including a removal. A vacancy moves in the opposite direction to the unit. Use the one sign from the end of the three contacts even when the unit moves on. The [instrument](../unison/candidate.py) takes this read before the first field kick. The signed input rule is declared. In [Tide](../unison_tide/law.py) J enters directly. In both cases let F be the transpose of the calibrated gradient G applied to the resulting edge vector.

Let B stack G and the pin rows mI. Use the opening averages of the two seam reports and the opening pins to form the position estimate \(X_t=B^+Y_t\). The middle rate is \(r_t\). Define
\[
 K_t=G^T\operatorname{diag}((d_{t,i}+d_{t,j})/2)G+m^2I,
 \quad M_t=h(K_{t-1}+K_t)/2,
 \quad g_t=r_t-r_{t-1}+M_t X_t,\quad t\ge2.
\]
Here \(h=s=1/3\), Weave uses unit exposures, and Tide uses its [opening rule](../unison_tide/read.py). No measured position or rate sets a coefficient. These are separate laws, with separate histories.

Condition on the openings, appointments, comparator contrasts, resulting transfers and active hand signs. The equal-precision opening difference cancels the common signal and is independent of the mean error. The signs depend on these contrasts and the private instrument. Neither the signs nor the load stop depend on the remaining Gaussian errors. Thus this conditioning preserves their laws in the ideal instrument. A physical device with correlated read errors could invalidate the calculation.

Between the two rate reports the closing and next opening kicks use the same position. Substitution cancels that position, including the accumulated earlier signal and displacement noise. The increment has mean \(F_t\), with error
\[
 \eta_t-\eta_{t-1}+\xi^c_{t-1}+\xi^o_t+M_t\nu_t .
\]
The independent rate errors have covariance \(I/(2s)\), each half recoil \(s B^TB/4\), and each opening estimate error \(C=(s B^TB)^{-1}\). Adjacent increments share a rate error with opposite signs. No quiet or cold initial field is assumed.

## Two scalar comparisons

For the **movement** test take v to be the contribution to F from all ordinary moves of this tracked difference in the current write. For the **sign** test in Weave take v to be that contribution minus its prediction with the same J and the private multiplier set to +1. The sign test changes only moves with a negative multiplier. For a candidate coefficient a the mean is \(F_t-v_t+a v_t\). A coefficient of one gives the stated law. Zero deletes the tracked moves in the first comparison and leaves their ordinary Arc impulses in the second. In the movement comparison −1 reverses those impulses. Every other transfer remains as recorded in each comparison.

Set \(v_1=v_{T+1}=0\) on each trial. Use the sums
\[
 I_v=\sum_{t=2}^T\|v_t\|^2,\qquad
 S=\sum_{t=2}^T v_t^T(g_t-F_t+v_t),
\]
\[
 V=\frac{1}{2s}\sum_{t=1}^T\|v_{t+1}-v_t\|^2
 +\sum_{t=2}^T\left[\tfrac{s}{2}\|Bv_t\|^2+(M_tv_t)^TC(M_tv_t)\right].
\]
The projected score S is Gaussian with mean \(a I_v\) and variance V. Add the three quantities over independent bookings before taking the ratio. The estimate is \(S/I_v\) with standard error \(\sqrt V/I_v\). The tables show separate conditional 95% intervals and \(S/\sqrt V\) against zero. These projections share errors and cannot be added as independent evidence. The JSON also gives scalar normal log likelihood ratios and the unadjusted projection divided by the noise scale. The latter includes the background contribution \(\sum v_t^T(F_t-v_t)\).

## Weave on the eight planned settlements

| Panel | Eligible writes | Moves | Negative signs on moves | Movement gain [95%] | Against zero | Sign gain [95%] | Against zero |
|---|---:|---:|---:|---|---:|---|---:|
| L1 | 20 | 21 | 11 | 0.952 [0.195, 1.709] | 2.46 | 1.161 [0.594, 1.728] | 4.01 |
| L2 | 870 | 1,307 | 993 | 1.029 [0.929, 1.129] | 20.19 | 1.028 [0.968, 1.088] | 33.66 |
| L2 without 8303 | 22 | 30 | 22 | 1.604 [0.923, 2.285] | 4.62 | 1.410 [1.036, 1.785] | 7.38 |

L1-9302 had no eligible opening. In [L2-8303](records/L2-8303/) the unique vacancy is already present at opening 87 and continues until the terminal contact in write 934. In the sensitivity check without this trial the sign estimate lies **2.15 standard errors above one**. The stated calibration therefore misses that smaller comparison's individual interval. This check is descriptive and reuses three of the same trials. No correction for multiple comparisons is included. Every stop remains in the main results.

## Earlier Tide controls

These are retrospective tests on the [first Tide panel](../unison_tide/manifest.json) and its [separate panel](../unison_tide/repeat_manifest.json). They involve no sign modulation. The comparison was developed on these records. The results are separate from Weave's forecasts.

| Tide panel | Eligible writes | Moves | Movement gain [95%] | Against zero | Against one |
|---|---:|---:|---|---:|---:|
| First eight | 141 | 201 | 0.679 [0.435, 0.923] | 5.45 | −2.58 |
| Separate eight | 582 | 880 | 0.973 [0.857, 1.089] | 16.47 | −0.46 |

The first panel prefers a smaller gain than specified. Both distinguish the predicted direction from zero. Ignoring the other impulses in the raw projection gives 5.41 and 16.47 noise standard deviations respectively. That comparison has no zero-mean null without accounting for background overlap.

## Interpretation and checks

The measured path provides the test direction. This is a comparison of a known source with an independently noisy meter, without blind localization by the field alone. Its support is a finite contact path of a load difference before disappearance. The agreed response is compatible with an imposed impulse in a monitored Gaussian scalar. It establishes no separate matter pole, stable free particle, charge unit, transported quantum memory, physical trajectory or clock in seconds. The recorded order and an assumed angular chart alone cannot supply those comparisons.

From the theory repository root run

    python3 -B -m model.candidate_laws.unison_weave.minority
    python3 -B -m pytest -q model/candidate_laws/unison_weave/test_minority.py

The [tests](test_minority.py) reconstruct signs from the gaining endpoint, exercise a tied opening through annihilation and check a Tide trail. A direct affine propagation of all independent noise columns and warm input coordinates verifies the projection and the full adjacent-error variance.
