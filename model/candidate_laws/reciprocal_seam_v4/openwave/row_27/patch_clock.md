# Three local clocks and a change of source they miss

**Observers 0, 16 and 12 recover the same oscillation from their own colour repeats.** Replacing a sweep with two waits shifts the signal. There is also a direction in which the conserved material reading and the whole entropy derivative change while every difference between two exchange routes stays fixed. One absolute repeat measurement resolves that direction.

[Calculation](patch_clock.py) · [Frequencies](patch_clock.json) · [Independent checks](test_patch_clock.py) · [Reference and first law](../row_26/patch_charge.md) · [Timing by dependencies on a different chart](common_time.md)

## What the three observers do

Use the Level 1 primary chart of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart supplies the two contacts in priority order, A on 16–12, B on 0–16. The primary home loads at 12,16,0 are 2,1,0. **The pulse experiment is a simulated follow-up.** It uses the supplied three colours, one per holder, a lower held at 3, and fixed fluxes −1 and −2, exactly as in the [modular comparison](../row_26/patch_charge.md). Each observer counts continuing records from the agreed release, including waits. No clock offset between archived and prepared events is inferred.

Allocate two initial counts either to two A visits or to two waits. Relative to their common electric phase the two visits implement the colour swap A. Continue with B,A,B,A,… and label these visits j = 1,2,… . The terminal visit ends at local count j+2. On separate trials each active observer compares its own colour immediately before and after the terminal visit in the same basis, averaging four bases. No earlier record of a colour is made. Every trial counts. For either member the [repeat identity](../consensus/duration_source.md#two-ways-to-weigh-the-same-release) gives odd probability p = 3−4r from repeat frequency r.

The observers compare Dⱼ = 4(r_wait − r_visit). Holder 16 measures every lag. Holder 0 measures the odd lags and 12 the even ones. The two arms, fresh copies, basis choices and knowledge of which visit to sample are supplied. This is a clock assembled from frequencies over trials. No observer continuously reads the same oscillating sample.

| j | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| D at the reference | .056399 | −.084599 | .070499 | −.021150 | −.038775 | .079312 | −.080193 | .040978 |

## A rate each can infer locally

Take four consecutive readings in **that observer's series** and form their three successive differences x,y,z. The cosine per sampling interval is (x+z)/(2y) when y is resolved. At the reference 16 obtains −3/4 per count. Independently 0 and 12 each obtain 1/8 per two counts, equal to 2(−3/4)²−1. This measures a discrete rate with the usual sign and whole-turn aliases. It puts no seconds or Planck calibration into the fit. For example, 16 can predict all the remaining stops from the first four.

The [conserved duration identity](../consensus/duration_source.md#what-the-action-predicts-independently-of-entropy) gives a constant plus a sinusoid of cosine −3/4 for each arm's next odd frequency. The constants may differ, since the pulse can itself change the conserved mean. Successive differences remove them for **every** input. Doubling the interval gives the outer observers' recurrence. The test checks the corresponding full operators by integer products of the two swaps.

At absolute error ≤ .00001 in every repeat, each successive difference has error ≤ .00016. On the first four readings |y| exceeds .154 at 16 and .100 at each end. Thus a cosine c shifts by at most (1+|c|) .00016/(|y|−.00016) < .0019. These are tolerance conditions on probabilities. Sampling precision is not presumed. In the held control, replace visits 3 and 4 by waits while retaining the count labels. At lags 5 and 6 each end's contrast differs from the unstalled prediction by more than .100. The instrument resolves lost exposures. Agreement requires no remote tag transmission between 0 and 12. Both contacts include 16, so this is not a light travel time.

## Separate the clock from the source

Write S,L,H for the stationary branch weights of the [three-branch experiment](../row_26/patch_charge.md), uniform on each branch. Let r₀ = 1/√7. On this family the pulse gives

    D₁ = 3r₀ (L−H)/2,    D₂ = −3D₁/2,
    Q = p = (L+H−r₀(L−H))/2.

For the first identity the contrast operator is A Y A−Y, with Y = (I−B)/2. The outer odd probability is 3(L+H)/2−2p by the sum of the three signs, so subtracting p gives D₁. For the second identity, the two arms at the first B visit are related to the normal stationary input there by opposite half exchanges on A. The difference is a commutator with A. Its diagonal vanishes in the stationary branch basis there, so it has zero conserved mean. Its odd contrast for the preceding A sign is zero. The same recurrence now gives D₂. The numerical checks include an input for which one cannot drop the constant.

Consequently a first pulse difference and a separate unpulsed repeat give L−H = 2D₁/(3r₀) and L+H = 2p+2D₁/3. This compares the logarithmic gain ln(L/H)/(πr₀) between the two mixed branches with the pair prediction. It tests a further premise besides finding the oscillation.

| Supplied trial | Q | D₁ | Mixed-branch gain in nats per relative radian |
|---|---:|---:|---:|
| Consistent reference | .223876 | .056399 | .350187 |
| Same adjacent pairs, altered weights | .223876 | −.000295 | −.001960 |
| Increased Q | .263876 | .056399 | .299493 |

The second row is the independent rival in the modular comparison. The last gain uses the changed reference and is not a new whole first law. Equal weight per admitted channel gives L=H and no pulse clock.

## An exact limit on geometry from such comparisons

Move the weights by t(−2,1,1). The third row takes t=.04. This changes Q by t, hence the relative duration response by πt per sweep. At the consistent reference the whole entropy slope is 2s per unit t, with s ≈ .550073. Yet **all** the Dⱼ are unchanged. To see the stronger statement, let Pₛ and Pₘ be the full symmetric and mixed projectors of dimensions 10 and 16. The variation per unit t is

    Z = −2 Pₛ/10 + Pₘ/8.

Every colour exchange and electric wait on this preparation commutes with Z. For any two such routes U,V and the same terminal measurement E, including a repeat instrument, the derivative of their probability difference is

    tr E (U Z U† − V Z V†) = 0.

This also covers random routes. It excludes neither coherent interference **between** routes nor intervening colour measurements or replacements. On the admitted stationary family the null direction is exact and one-dimensional since D₁ already detects every change of L−H. An unpulsed repeat changes by −t/4, or −.010 at the tested step. Absolute joint records contain information discarded by route differences.

If both volume and area are reconstructed solely from these differences and unchanged clock labels, then this is a fixed-volume direction with zero area slope. Such a reconstruction cannot cancel the nonzero bulk slope at the reference under [fixed-volume entropy stationarity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L292) with only a fixed area coefficient. A physical ball, permission to vary it this way, and the identification of this entropy as its bulk term would all need separate support. No proper volume, curvature, gravitational redshift or gravitating mass is measured by this clock alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.patch_clock"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_patch_clock"
~~~
