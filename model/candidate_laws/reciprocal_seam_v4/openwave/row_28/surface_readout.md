# Can a timed return deliver the predicted field comparison?

**Yes, with a supplied delay controller and independent triggers.** The measured slope is 1.99989 in both field settings. Reading an earlier sign on the very same inputs gives 2.99981. Both answers can be constructed under the same law. The result discriminates the two apparatus choices and leaves their physical selection open.

[Settings and responses](surface_readout.json) · [Detector](surface_readout.py) · [Checks](test_surface_readout.py) · [Prior comparison](field_contrast.md) · [Field derivation](current_field.md)

## 2a · How to make the comparison

Use [group 4077605815](../row_26/member_duration.md), radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The six homes in order are 1359201938, 1359201939, 1359201950, 1359203431, 1359201945 and 1359203430. Keep the same exterior and separate incoming field panels 0 and −1. These are simulated follow-ups on that placement. The long colour paths are separate prepared apparatus. No archived event connects them.

1. On fresh launches homes 0,2,3 monitor their lower flags. Use the [four odd words](local_gain.md) `0,70,350,770` with the calibrated matrix fixed in advance to recover X=(m,r) in at most three sweeps per attempt. The monitor keeps coherence within each unresolved flag answer.
2. For each unit direction ν set the guide stop to the nearest sweep to N(m−r·ν). Only differences between the two settings enter. For a negative difference interchange the order of the operators. Neither holder waits a negative time. One sweep on a guide costs its holders two continuing records, including waits. The transfer of a preparation reading to a delay setting is supplied.
3. Use the [four colour taps](guide_current.md) on each of two independent paths. Measure the ordered return W at the indicated lag. Take the adjacent lags with weights (1,2,1)/4. This also equals the covariance of (J(n)+J(n+1))/2 on the two ends.
4. Independently for each endpoint run the [six-return monitor](return_limit.md) on another launch. Count 1 for odd 02 at the sixth return and 0 otherwise. Each gap is capped at 256 sweeps. A timeout contributes zero. Weight each signed comparison by the product of the two endpoint bits times four. This includes every attempt. In expectation each gain G is twice the endpoint click rate. The multiplier sets units, motivated by the limiting click rate m/2.

The detector reports πN² times the angular mean of the weighted returns. In the normalization of the [scalar field](current_field.md) this targets 4π² times the field covariance. The power of N converts from sweep to delay units. The detector never divides a reading by an inferred separation. The simulation propagates the guide amplitudes and uses Born means, with endpoint clicks evaluated by linearity from four stored pilot rates. The tests check the latter independently by applying six capped return maps backwards through all launches on the line. The protocol uses repeated preparations and variable stop settings, outside the [fixed-copy limits](../row_26/finite_scores.md).

## The held settings

Take X=(.5,0,0,0), u=(1,0,0,1/2) and compare X with X±su for s=.2,.1,.05,.025. Include the earlier seventh setting +.025 and its mirror. Use N=2560 and 32 equal midpoint bins in the polar cosine. The absolute lags range from 33 to 760 before smoothing. Let Sₛ and Δₛ be the sum and difference of the two answers R(+s),R(−s). Compute U=S₀.₁−S₀.₂ and T=3Δ₀.₂/(.2 U). The earlier prediction for the seventh reading is (S₀.₂+21U+8Δ₀.₂)/2.

| Field | T with six returns | T with immediate 02 | T without triggers | Seventh | From first two pairs |
|---|---:|---:|---:|---:|---:|
| 0 | 1.99989128 | 2.99981386 | 0 | −560.25775 | −559.73016 |
| −1 | 1.99989132 | 2.99981386 | 0 | −560.25759 | −559.73000 |

The centred continuum prediction is −.5(.5±s)/(.75s²), hence T=2 and seventh −560. At simulation precision the maximum relative error against that curve is below .000546. The extrapolation misses the seventh by .000943 in relative terms. The held odd and even residuals are about −.00494 and −.04629. **This mesh misses the earlier .0005 absolute precision target.** Its distinct slope result uses the finite comparison as recorded. A [second timing rule](refined_lags.md) resolves the extrapolation at the specified numerical precision on these same settings. Using two equal E pilots makes the positive-lag comparison imaginary instead.

## 2b · Ten paired directions and the common origin

Repeat the [ten probes](ten_rays.md) at step .2 with N=2048, 16 Gauss–Legendre latitudes and 32 equally spaced longitudes. Interpolate a fractional lag between adjacent stops with their linear weights before the angular sum. One common uniform offset per direction, added to every requested stop before taking its floor, realizes these probabilities for all pairs simultaneously. Independent offsets at the two ends would have a different law.

At simulation precision each component of the recovered interval matrix is within .00044 of 4η in the normalized chart. The contraction −g⁻¹(d log G,d log G) is .99993053 and .99993024. As a separate control fix r=(.05,0,0) and compare m=.4 with .6. Reversing only the second angular convention changes −5.99957 to −7.99954. The two holders must agree on the direction labels even for identical spatial preparations.

The slope is insensitive to a common gain multiplier. Halving each G divides the inferred curvature coefficient by four. For a physical interpretation one must fix a common length, independently identify the events and show which field actually couples to the gains on their clocks. The [pulse test](../row_27/angular_pulse.md) distinguishes this angular comparison from an elapsed flight between observers.

## How precisely must the rates be known?

Keep the calibration matrices and preparation design fixed. Allow absolute errors 10⁻⁸ on each of the four word rates, 10⁻⁶ on each endpoint click rate and 10⁻¹⁰ on each guide sign rate. On the line the coordinate bound of 1226 times the word error leaves each stop within a quarter sweep of its nominated integer. The two pilot amplitudes have error bounds 4 and 4√2 times the sign tolerance respectively. Expanding the product gives absolute reading errors below .006 and fractional errors below .00004, with |δT| below .001 for the six-return comparison. This is additional to the finite errors above.

For the ten interpolated pairs tighten the word tolerance to 10⁻¹⁰. The lag can shift by at most 2N(1+√3)·1226·10⁻¹⁰. The [checks](test_surface_readout.py) bound the resulting change using the largest adjacent slope of the four possible interpolation knots, then add the sign and trigger errors. Every pair reading changes by less than .0001 in relative terms. These are sufficient resolution budgets, with no claim of sample feasibility, calibration uncertainty coverage or independent proper time.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$m.surface_readout"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_surface_readout"
~~~
