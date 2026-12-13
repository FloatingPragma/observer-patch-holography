# Can the catalogue receiver predict a change of direction at a different station?

**Yes. Two stored counts on face 75 predict which way the pilot changes at face 69.** The first changed contact there faces 72. The original pilot arrived from 147. A single time shift, gain or common temporal filter cannot produce these two histories. A controlled return from the meter on 75 explains both. Reversing that control reverses both the delay and the turn.

On two other patches [the same assisted source](broadcast/NOTE.md) changes a disjoint clock and a pilot. A [four-owner comparison](material/NOTE.md) lets the same stocks evolve through two exposures with no programmed return. A [single strict opening](opening/NOTE.md) changes the remote readings even at zero net field cost.

A [four-path comparison](geometry/NOTE.md) removes separate station filters. The local change in the stocks predicts what remains. A second pilot bypasses that change and reaches both listeners.

Two [electric contact records](geometry/echo/NOTE.md) predict the input to either material site before any exchange. A third recovers the individual pilot counts.

Use the [clock survey](geometry/survey/NOTE.md) to predict the return and the [two-direction comparison](geometry/survey/aperture/NOTE.md) to distinguish a change in resolution from a changed first arrival. [Two disjoint clock contacts](geometry/survey/late/NOTE.md) also recover the stationary work.

The [powered oscillation](geometry/rates/contact/NOTE.md) changes the local charge response. [Reassigning the pulse signs](geometry/rates/contact/paired/NOTE.md) reverses the displayed turn and lag at unchanged reply. A [joint check](geometry/rates/contact/port/NOTE.md) applies through any finite wait.

A [fourth input](geometry/survey/inputs/NOTE.md) distinguishes two sensors that agree on three independent signals. The [closed contour](geometry/contour/NOTE.md) gives a conditional prediction for calibrated light paths.

[Reading and replay](read.py) · [Records](readings.json) · [Independent checks](test_link.py) · [Finite algebra](Taps.lean) · [Photon comparison](../../../particles/observer_census/free_modes/photon/DIRECTION.md) · [Flight clocks](../../../particles/observer_census/free_modes/photon/FLIGHT.md)

## What the stations do

Use the [catalogue's charged circuit](https://ldc.floatingpragma.ai/particles-bosons.html#signed-flight), Level 202, radius 7,904. The archive identifies the contacts and the rank-49 source. Every experiment below is a simulated follow-up. Release is **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The two older receipts and the 103 connected faces are pinned by digest. No inference here depends on a quiet witness identifying a travelling particle. The experiment follows an independently reversed electric signal.

| Observer | Face | Comparison |
|---|---:|---|
| 1557806150 | 67 | Activate either direction of the original three-unit circuit with equal weight or leave it parked. |
| 1557807073 | 183 | Independently launch the pilot in either direction. The pilot stays the same when the source is switched. |
| 1557806168 | 75 | At local appointment 13 use the lower stock and vacancy of the calibrated detector. Keep both exits. |
| 1557806162 | 69 | Read each of the six oriented electric contacts on separate copies and compare signs with the other end. |

The four rims and the original balancing stocks are disjoint. On faces 75 and 183 put the same neutral word of three colours, upper, lower and vacancy in rim order. Use the same parked charge reference in each contrast. Fixed neighbour exchanges bring the lower and vacancy to the first two positions, complete the lap and restore all stocks. The replay checks the 26 exchanges and their inverse, including every seam write. The free propagation of the difference is independent of the common opening. At the meter, remove the deterministic parked phase on calibration copies. The supplied controls must preserve that phase convention on all signal copies.

Use the [two-gap hands](../../row_29/wave_clock.py) with different origins and one exposure per reference interval at the two launches, two at the meter and receiver. All four recover labels 0 through 20 from simulated local clicks. Calibrate the gain at zero and one and check it at three. The last observation uses the full 40-pulse range of the receiver calibration. The release marks and pairing of free advances to reference intervals are supplied. The hands do not establish elapsed proper time across the four sites. The choices of pilot, receiver and observation windows are exploratory.

## Predict the entire returned signal from the earlier detector

Take half the difference between the two pilot signs, averaging over the two source signs when active. All records used for timing and direction below refer to this signed mean. Opposite pilot launches cancel any additive signal due to the source alone. There is no sorting on an exit.

The previous [binary readings](../../../particles/observer_census/free_modes/photon/direction.json) used 4,194,304 trials per setting. The lower meter's parked count was 3,598,152 and its cosine count with the source was 3,450,425. Convert each count to a mean $X=2n/N-1$. These are $0.71573257$ and $0.64529085$, with simultaneous allowance $0.00205796$ on each from the earlier experiment. Reversing the source preserves the cosine. The calibrated positive pilot alone contributes $B_p=52376310170/282429536481$ on face 75 at 13, recovered by integrating the six signed electric readings. No pilot activity was present in those older counts.

Use a balanced two-path controller with one arm performing the same three-unit winding. In that basis let $W=\operatorname{diag}(e^{-i\alpha},1)$ with $\alpha=3B/18$. Apply $W$, mix the two arms by $\exp(i b\sigma_x/2)$, then undo $W$. Both exits of the equal input give the column
$$
 y=\tfrac1{\sqrt2}\big(c+i s e^{i\alpha},\ c+i s e^{-i\alpha}\big)^T,
 \qquad (c,s)=(\cos(b/2),\sin(b/2)).
$$
The mean added circulation is $3i\,y^\dagger\partial_\alpha y=3cs\sin\alpha$. This is the change of the generator conjugate to the loop phase in the two-exit comparison. The meter does not change the magnetic reading at the encounter. Take the pilot-odd part using the sine difference identity. For $b=\pi/2$ the predicted electric write is exactly
$$
 j=\tfrac32 X\sin(B_p/6).
$$
The replay also integrates the two actual [Collider exit amplitudes](https://github.com/muellerberndt/large-defect-collider/blob/2c6342f6717bbaa5da949ca62cedbbd6eed61146/science/gateway_clock/gateway.py) over the calibrated Gaussian blank using all four sign combinations. Its writes are $0.03318471$ and $0.02991691$. The forecasts from the earlier counts are $0.03317771$ and $0.02991239$. This identity applies to displaced copies with matched incident noise and no other later interactions. The coherent controller and its mixing angle are supplied.

## A two-contact test independent of an angular convention

The [Collider field reader](../../../particles/observer_census/field/replay.mjs) checks both ends of every contact on each count. At face 69 call the direct pilot history $E$ and the measured response to a unit circuit at 75 after count 13 $R$. For this calibration divide the three-unit response by three. Free propagation is linear in the means even after the meter. Each receiver history is therefore $E+jR$.

Use rim slot 4 facing 147 and slot 2 facing 72, with slot zero the first edge in the stored receiver cycle. The direct history first reaches slot 4 at one with value $1/3$. Slot 2 first changes at two. The return first reaches slot 2 at 14 with value $1/9$ and slot 4 at 15. Write $*$ for convolution starting at zero, $Y$ for the parked-source pilot and $Z$ for the activated-source pilot. [Lean](Taps.lean) checks the finite algebra
$$
 \left[Y_4*Z_2-Y_2*Z_4\right]_{15}
 =(j_{\rm on}-j_{\rm park})[E_4*R_2-E_2*R_4]_{15}
 =\frac{j_{\rm on}-j_{\rm park}}{27}.
$$
Any two common causal time filters applied to a single underlying two-contact history give zero by commutativity. This includes a common lag and arbitrary pulse shaping at one fixed linear input. The older counts predict **−0.00012801 to −0.00011387**. The direct value is **−0.00012103**. Even an error of $10^{-7}$ per signed electric sample costs at most $32(4\cdot10^{-7}+10^{-14})$ since all tap magnitudes are below two. This is a required sensitivity, with no such sample bank claimed. The control filters include an exact two-count delay and a signed four-lag distortion. A direction-dependent transfer or a second emission path can pass this test.

## Timing and bearing at one station

At the receiver write $e_{i,t}$ for the pilot-odd outward reading along rim edge $i$, oriented in cycle order. Integrate $B_{t+1}=B_t-\sum_i e_{i,t}/3$ from zero. The calibrated arrival statistic is $\sum_t t B_t^2/\sum_t B_t^2$ using the receiver hand labels. The sub-count change describes a centroid. No individual click resolves a fraction of a count.

For each shared side the opposite face's aligned magnetic signal is $B'_{\rm peer}=B'-3(e'_i-e_i)$ where a prime denotes the next count. The [half-seam energy ledger](../../../particles/observer_census/free_modes/photon/FLOW.md) gives the oriented transfer of this coherent mean signal
$$
 J_i=\sum_{t=0}^{T-1}\frac{(e_{i,t}+e_{i,t+1})(B_{t+1}+B_{{\rm peer},t+1})}{12}.
$$
At the three shared sides $i=2,4,5$ facing 72, 147 and 70 take the argument of $\sum_k J_k e^{i\pi k/3}$ over those slots. This is the direction of net transport across active contacts. The six equal azimuths are the local display convention. The comparison measures a turn of the coherent signal on that display. It omits incoherent energy and is sensitive to reflected waves.

| Activated minus parked, through count 20 | Forecast from the older counts | Direct comparison |
|---|---:|---:|
| Centroid, local reference intervals | +0.0010147 to +0.0011408 | +0.0010786 |
| Direction, microradians | +215.93 to +242.74 | +229.51 |

The raw centroid moves from 13.518670 to 13.519748. The two weighted time sums and the real and imaginary parts of the angular sum are quadratic in $j$. For each pair $x,y$ the replay bounds $xy'-yx'$ over the full write interval, now using a prime for differentiation. Both signs are strictly negative. The endpoint forecasts propagate only the earlier simultaneous 99% sampling allowance. The pilot calibration, ideal electric means, clock labels, chart and apparatus settings are held fixed. Independent checks use the exact face recurrence, the receiver's local turns and the two half-seam assignments.

**What the comparison decides.** Removing the mixing gives zero change in both quantities. Reversing the mixer gives −0.0010834 intervals and −235.21 microradians. Through count 16 the original controller gives +0.0001796 and −12.73 microradians. The direct pilot's first arrival is unchanged. In particular the later centroid and changed direction distinguish a real additional path from common filtering, yet a controlled return fully accounts for them. This test establishes neither a gravitational clock shift nor proper delay and bending on a common inferred geometry. The catalogue's classical field alternative for the measured means remains viable. An independent exterior comparison without the returning controller would have to distinguish those explanations.

## Replay

From RER with the adjacent Collider checkout and Node available, omit the archive option if the release is unmounted.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link
d=model/candidate_laws/reciprocal_seam/openwave/row_27/catalogue_link
python3 -B -W error -m "$m.read" --verify --archive
python3 -B -W error -m pytest -p no:cacheprovider -q "$d"
file="$PWD/$d/Taps.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$file")
~~~
