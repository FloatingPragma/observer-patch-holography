# Does the electric price still change after removing the measured motion?

**The transfer signal varies nearly 39-fold. The recovered price is 1/108 in all nine comparisons.** A second detector reads the exchange sign on the same contacts. Together the two readings cancel the moving charge’s response, including its transient after release. A control that raises only the short-wave price is resolved. Alternating that increase in time breaks the prediction even at the same mean price.

[Direct releases](inverse.py) · [Readings](inverse.json) · [Independent two-word visits](test_inverse.py) · [Frequency calibration](README.md) · [Spatial calibration](../probe_scale/README.md)

## Two stops on a single contact

Use the same Level 1 path 2 → 5 → 7 → 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The priority and bypass checks are the [same as for the static price](../probe_scale/README.md). The preparations, isolation and alignment of the continuing records from release are supplied.

Prepare the lower at the four possible locations with equal coherent amplitudes, accompanied by its link readings and three identical colours. Start with the balanced circulation (1,0,−1) and add a signed unit circulation u on one link using its exterior bypass. All settings retain the same stocks, launch amplitudes, wiring and calendar. Within each release the bypass readings remain fixed. In sweep n starting at zero, the middle contact runs from local count 2n to 2n+1 and the two outer contacts from 2n+1 to 2n+2.

Just before and just after a visit to link j use separate copies to measure

* p, probability of a negative report at the right endpoint,
* o, probability of an odd sign of the full exchange, including the electric write.

Let D be the diagonal price with the lower on the right minus that on the left. The two-word block conserves its generator and probability. Its changing part in the mean generator is D p + 2g o. Indeed if the lower lies elsewhere these endpoints have identical colours and zero odd signal. Within the block the other simultaneous contact acts trivially. Thus for after minus before,

    2g Δo = −D Δp.

This holds for every incoming coherence or mixture. No assumed single line, stationary population, successful hop selection or fit to a relaxation curve is needed. A nonzero Δp suffices for a signed price. At zero Δp the identity determines no price. Erasing the four locations into a uniform mixture at release gives this failure at every visit. Any unitary preserves that mixture.

## Why the frequency dependence cancels

Form P(ω) and O(ω) by averaging Δp and Δo respectively with weights exp(iωn) over sweeps n = 0,…,11. Use the three independently predicted angles of the [balanced experiment](README.md), in radians per sweep. These are fixed filter choices for the displaced trials. Their actual spectral lines need not coincide with the filters.

For a constant D, **every** common linear filter gives −2g O/P = D wherever P resolves. Conversely, testing all independent filters is equivalent to testing the original proportionality sample by sample. A few filters can miss a change. With the middle probe increased by one, the middle-link transfer magnitudes at π/6, π/2 and 5π/6 are .0280451, .00072435 and .00444241. The same three ratios give D = 8/108. At the first two visits Δp is −.011784 and −.036850. The price is already accessible on this short record.

Now suppose the internal price is Eᵀ K E plus a fixed linear term and a common offset for each setting. K is symmetric. A rightward change of lower position increases Eⱼ by four. Therefore

    D(u) = D(0) + 8 K u
    K eᵢ = [D(+eᵢ) − D(−eᵢ)] / 16.

Infer those columns from the measured ratios independently at each frequency. Use the neutral standing-wave basis Q from the [ruler](../probe_scale/README.md#which-comparison-sets-the-scale). First take the ratios on each link. Only then rotate the matrix to read 108 Qᵀ K Q at π/4, π/2 and 3π/4 per link. The registered process returns the identity at each frequency. The measured motion accounts for the frequency contrast in this observable.

## Controls and a held comparison

The following two altered generators are detector controls. The short control adds (q₃·E)²/432 in every visit, where q₃ is the shortest wave. The switching control alternates zero and twice this addition on successive sweeps. Starting without the addition makes its first sweep agree with the registered release. The three comparisons require the same endpoints and sign analyser.

| Trial | First two middle prices for u = (0,1,0) | Scaled short-wave entry at π/2 per sweep | Largest held odd error |
|---|---|---|---:|
| Registered | .074074, .074074 | 1 | < 10⁻¹³ |
| Short | .083333, .083333 | 1.25 | < 10⁻¹³ |
| Switching | .074074, .092593 | 1.1949 + .1534 i | .000448 |

For the static short control the other two diagonal entries are one and there is no mixing. The complex value in the switching control signals failure of a static interpretation. A programmed time dependence need not be a frequency-dependent interaction.

For the held trial use u = (1,1,−1). Estimate one real K from the first frequency, taking the real part of each column. Estimate D(0) from the mean real price over the six unit settings there. Give the predictor the held **transfer** changes only. The resulting −D(u) Δp/(2g) predicts all 36 held odd changes for either static generator. They are measured independently on the direct release. The largest error of the time-varying control appears in the table. The primary calculation uses the registered [sector evolution](../../dynamics.py). The test uses direct two-by-two rotations.

With exact g and Q, absolute error ε on each frequency of a binary outcome gives at most 2ε on each filtered difference. If |D| < .12 and |P| ≥ m, the price error is bounded by (2g+.12) 2ε/(m−2ε). At the first two middle visits m = .0117 and ε = .00001 suffice for errors below .003. For the full array m = .00025 works. Taking ε = 10⁻⁸ gives less than .006 error per scaled matrix entry, using a factor 108/8 for the two signs and at most three for spatial rotation. These are required resolutions on model probabilities.

**Scope for [OW-23](../row_23/README.md).** This comparison can recover an effective diagonal price acting on the two measured words with a common calibrated exchange g. It rules out a change of that price in the tested class on this guide. The signed ratio also shows why an onset in polarization alone can carry no residual price change. An environment retaining its own energy or a changing exchange generator need not obey the block identity. This test supplies no claim about all dressed interactions, the lightest charged excitation outside the preparation or a physical running threshold.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.inverse"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_inverse"
~~~

Add `--mounted` to the first command to verify the Level 1 archive.
