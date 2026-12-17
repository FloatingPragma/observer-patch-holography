# What returns after a remote pair tags the passing pulse?

**A records a round trip of 5.656854 sweeps.** The two separate one-way readings from A to B and B to A each give 2.828427. In the same units, two home pairs locate all six pairs on a line up to translation and reflection. Applying this return to the [modular tests](cut_clock.md) reveals two timing errors. They nearly cancel on short comparisons and add on both long ones.

[Tag signs](cut_flight_signs.json) · [Reader](cut_flight.py) · [Results](cut_flight.json) · [Finite identities](CutFlight.lean) · [Full exchange and pulse checks](test_cut_flight.py)

## 2a · One exchange appointment

These are simulated follow-ups with the same two [colour guides](../../openwave/row_28/guide_current.md) as the [clock comparison](cut_clock_signs.json). The associated [Level 202 launch group](../../openwave/slice202/receipts/level202-r13952/manifest.json) uses release `20261203-electric-seams-v1`, run `level202-r13952`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The placement of the launch group comes from the archive. The paths and coherent preparation are supplied.

Call the pairs starting at taps 1542, 1546, 1610, 1674, 1738, 1802 on the 3088-holder E path A, B, C, D, F, G. A and D each launch the equal positive profile on their two taps in superposition with the blank. Each sweep takes two continuing records per holder. Of the n+1 boundaries through sweep n, choose one uniformly. The relay pair books a full exchange and a minus sign on colour 2 at both ends, without a free step in between. A port half turn supplies the sign in a basis with that port’s positive colour ray labelled 2 and a perpendicular ray labelled 1. Swapping complete stocks is independent of that basis. The reference is unchanged. Sign orientation, booking and a calibrated phase between launches are supplied.

At each readout choose either home tap uniformly. On fresh copies record the two quadratures, with and without the remote intervention. If p and q are the plus probabilities, the home amplitude is √2 [(2p−1)+i(2q−1)]. Include appointments before the signal can arrive. Let U(n) be (n+1)/2 times the untagged minus tagged result.

**A prediction from two separate launches.** On the pair, the difference of identity and minus exchange is twice the projection onto the even pilot. Thus U(n) is the convolution of outbound and reverse amplitudes. This uses an actual intervention on the travelling mark. The [test](test_cut_flight.py) replays each appointment separately through nine sweeps on a shorter sector with the same complete causal cone. At A the change from the B tag first occurs at sweep four.

## 2b · Distances measured by two homes

For h(j)=max(0,1−((j−48)/48)²)⁸ form the burst V by convolving h with iⁿU(n). The complex centroid is Σ nV(n)/Σ V(n) through n=770. Subtract the launch centroid 48 and take the real part. This weights nonnegative elapsed lags of records from separate trials. For the independent one-way measurement apply the same filter to each directional E or D amplitude from the original tap data. No geometry enters these operations.

| Relay | Round trip from A, sweeps | Round trip from D, sweeps |
|---|---:|---:|
| A | n/a | 186.676190 |
| B | 5.656854 | 181.019336 |
| C | 96.166522 | 90.509668 |
| D | 186.676190 | n/a |
| F | 277.185858 | 90.509668 |
| G | 367.695526 | 181.019336 |

Use A as origin and D positive. Each half echo from A leaves two positions. The D half echo selects between them by at least 5.65 sweeps. The six positions in order are 0, 2.828427, 48.083261, 93.338095, 138.592929 and 183.847763. Both bearings along this line are measurable. An acoustic or optical interpretation of any other direction needs its own comparison.

**What fixes the speed?** For cell displacement d≥1, use the [even-pilot resolvent](../../openwave/row_28/guide_current.md). At z=iq with 0<q<1 its denominator is 1+q²−q+q cos k in cell momentum k. The Fourier coefficients of the reciprocal are (−R)^|d| / [(1−q)√(1+q²)], where R+1/R=2(q+1/q−1), 0<R<1. This follows by multiplying the Fourier series by the denominator. Multiplying by the numerator leaves the same factor in both directions,

    A_d(z) = [(1−i)/2] [(1+z)/√(1−z²)] (−R)^d.

The derivative pilot D multiplies this expression by 1+(R+1/R)/2 at d≥2, since its two signed copies have Fourier weight 1−cos k. This factor has vanishing log slope at q=1. The leading E factor has constant modulus at z=iq. Write q=exp(−s), R=exp(−u). Then sinh(u/2)=√2 sinh(s/2), so du/ds tends to √2. The real part of z times the logarithmic derivative gives the centroid in the damped limit. Each leg contributes √2 d sweeps. The earlier contact at four for B and the round trip 4√2 correspond to different measurements.

The finite burst includes neither damping nor a fitted velocity. Its ten delays agree with 2√2 d within .0000002 sweeps at simulation precision. The absolute peaks lie within .51 sweeps of that rule. Removing the carrier iⁿ changes the B value to about 390. The centroid is specific to these signed weights.

**Does the scalar comparison have the same timing?** Apply the same burst filter to the product of the E and D responses at each lag, as in the ordered scalar comparison. The [same-tape control](test_cut_flight.py) gives 3.352105 sweeps at B and .437555 at A. Even subtracting the local value gives 2.914550, over .086 away from either individual pilot. The two carrier transmissions establish a common speed on the two paths. They do not establish that the scalar product propagates at that speed.

**Resolution.** Allow 10⁻¹⁴ per terminal probability. The amplitude difference with its appointment factor has error at most 4(n+1) times that tolerance. Convolve this bound with h to obtain errors eₙ. For complex centroid z, the propagated error is at most Σ |n−z|eₙ / (|Σ Vₙ|−Σ eₙ). This is below .000011 sweeps for every entry. This budget assumes fixed pulses and counting calibration. It makes no claim about the feasibility of that sample precision.

## Which readout agrees with the modular motion?

Use field 0 and anchors 01234 in the [chart](SIX_CUTS.md). Take the [same test](cut_clock.py) y on 640 coefficients after the modular moves. Weight the retagged AB burst with y by convolution. Read the centroid through 770 and subtract the original burst centroid, adding the common half-bin offset. For untruncated convolution this simply reads the launch centroid of y. On all ten comparisons the finite difference from that centroid is below .00001 sweeps. The subtraction tests transport and finite-window loss. It cannot certify a clock by itself.

Separately evaluate the signed marker T from the two tap groups on the actual modular test y and on a control p obtained by directly dilating the initial window by the proposed factor λ. The latter uses the hypothesis only to distinguish two errors. With initial test h₀ the discrepancy separates exactly into T(y)−T(p) from the modular shape and T(p)−λT(h₀) from reading the ideal shape at the remote taps.

| Cuts | Proposed λ | Ratio using the tagged return | Shape error in sweeps | Marker error in sweeps |
|---|---:|---:|---:|---:|
| 7 to 4 | .647043 | .632578 | −1.55566 | +1.56612 |
| 4 to 0 | .272708 | .320883 | +5.36821 | +3.32487 |
| 7 to 0 | .176454 | .251487 | +8.36855 | +3.80822 |

On 7 to 0 over 52% of the sum of absolute modular test coefficients lies beyond the ideal support. The two errors have opposite signs for each of the eight short comparisons. Multiplying the seven successive ratios using fresh bursts gives .161905. The corresponding signed timing marker gives .176212. A common proper light clock would require a reason for selecting one reading and for identifying those events with the cuts. These results establish a travel calibration for a selected on-path signal in sweep counts.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/cut_flight_signs.py --rer . --verify
.venv/bin/python -B -m "$m.cut_flight" | cmp - "$d/cut_flight.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_cut_flight.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/CutFlight.lean")
~~~
