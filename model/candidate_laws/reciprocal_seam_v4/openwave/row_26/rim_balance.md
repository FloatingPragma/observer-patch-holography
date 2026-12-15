# One light survey for two entropy regions

**Compare clocks at every inward crossing and at one random mark per light path.** These readings suffice to compare both areas and both volumes if the regions share a static section, the light paths cover it and local clocks measure proper intervals. This removes the slower probe and the need to reconstruct an interior radial profile. The clocks and path coverage are open physical premises on v4.

[Control values](rim_balance.json) · [Calculation](rim_balance.py) · [Independent shell integrals](test_rim_balance.py) · [Source readings](matched_sources.md)

## 2a · A sign to predict before the survey

Use the [nine-holder clocks and preparations](nested_screen.md), Level 202 radius 3000, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. On fresh copies G records switches on visits 2–3 and B on 4–5, including waits from the common release comparison. Use the [two-class register](class_screen.md). On the [opposite dial](matched_sources.json) the measured unresolved entropy slopes in nats per dial unit are

    Z′G = −Z′B = (3 ln 3 / 10) (900029 / 121529856) = .00244084…

The logical slopes are their negatives. If each volume is stationary, the boundary premise ηA′=Z′ predicts a positive log slope for the area ratio GHI over BFA, even with different positive constant gains. The one-sided controls predict one zero area slope each when their volumes are stationary. Equality in magnitude still needs independent calibration. These are derivatives on the same admitted variations as in [the two-source test](matched_sources.md), including its condition on realizable fixed-volume tangents.

## 2b · Which records would settle it?

Independently identify regions GHI and BFA, including all boundary components, on the same static rest section. Freeze membership before revealing any switch frequencies. In units with light speed one, write the static line element as \(N^2(-dt^2+h)\) with optical spatial metric h. Choose a rim of proper area A₀ with N=1 enclosing both regions strictly in its interior. Use a marked emitter array there, uniform by area and with inward directional density cos θ / π per solid angle.

Send two pulses along the same spatial path. At each crossing or interior sample, an observer at rest compares the interval between arrivals with the emission interval on the rim clock. After delay corrections the ratio in proper units is N, independent of clock origins. For raw rates \(g_x,g_0\) in ticks per proper time the recorded ratio is \((g_x/g_0)N(x)\). Calibrate that relative rate independently. Comparing matched stations across drives cancels stable rate factors but yields only \(N_{\rm drive}/N_{\rm reference}\). The weights still need the reference lapse.

Follow a ray until its first rim exit. Require transparent, reciprocal propagation and coverage in both directions of almost every interior optical position and direction. Let L bound the flight duration in rim time. For either region record two scores, retaining every miss.

* X is the sum of N² at **every inward crossing** of the region, including re-entries. Count zero if none occur.
* Draw a mark uniformly in [0,L] independently of the flight. Y is L times N³ at that mark if the ray is then inside the region, zero otherwise, including after exit. The mark is at optical elapsed time from launch. A calibrated prompt reverse echo can locate such a mark by its half-return time. Sampling with that measure along the ray is a supplied capability.

Then for arbitrary piecewise smooth regions, including overlapping ones,

\[
 \mathbb E X=A/A_0,\qquad \mathbb E Y=4V/A_0 .
\]

**Proof.** In the static model null rays follow unit-speed h-geodesics. The geodesic flow preserves optical position and direction measure. At a transverse surface, the normal speed supplies the factor cos θ as in [the crossing test](interface_exits.md). Following each inward rim crossing for its whole flight therefore supplies \(dV_h\,d\Omega/(\pi A_0)\) in expectation per launch. Backtrack to the preceding rim hit to see that each directed interior element occurs exactly once. The inward angular integral at the surveyed boundary is π. Multiplying by N² converts optical surface area to proper area. The random mark estimates the path integral of N³ on the region. The full angular integral is 4π and \(N^3 dV_h=dV\). This extends the [spherical clock integral](chord_survey.md) to one survey of both regions. No prescribed dimension follows from the test.

Use an independently stable A₀ or normalize both means to the inward score of a fixed reference surface strictly inside the rim. Volume comparisons across drives also require stable rim time units. On the opposite dial a shorter control is possible **if independently** \(V_G(t)=V_B(-t)\). Then a zero log slope of the ratio of the two Y means forces both volumes stationary. The X ratio tests the predicted sign. The exchange of colour readings does not imply this geometric symmetry. Without it, a common volume change escapes the ratio. If volumes change, use the two-direction determinant in [matched sources](matched_sources.md) with the stable reference.

## What a clock mistake would hide

Use an optical Euclidean ball of radius two, target radius one and y equal to squared optical radius. Keep the rim clock fixed and continue the following interior profile smoothly to N=1 near the rim.

    N³ = 1 + α(5y−3)/2 + β 5(1−y)/2 + γ y(1−y)² .

Every setting has identical rim travel times and exit bearings. For the control amplitudes in the receipt the profile is positive. Direct integration gives

    4 E X = (1+α)^(2/3),    3 E Y = 1+β+8γ/105 .

The calculation instead launches chords with impact density b/2 on [0,2], uses L=4 and integrates the marked readings. The stored sampled score is Y/4. At α=.2 alone, X rises from .25 to .28231 with V fixed. Taking one point uniformly in each **hit** chord and averaging N³ without the residence weight falsely indicates a 3.33% increase. At β=.2 alone the volume rises 20% with unchanged X. At γ=.5 alone even the centre and target rim clocks remain unchanged, yet volume rises 3.81%. More generally a positive bump vanishing at any finite list of sampled shells defeats those clocks. Random sampling requires support throughout.

For relative clock error ≤ε, inflate point weights by factors between \((1-ε)^j\) and \((1+ε)^j\), j=2 or 3. Include sampling, alignment and coverage errors separately. With total log-ratio error e per arm and third derivative bounded by M the slope error at ±d is at most e/d + Md²/6. A finite interval containing zero cannot establish an exact null.

The [paid tracer alternative](../../research/paired_ends/paid/VOLUME.md) also shows that a position-dependent rest energy can imitate a lapse. These clock comparisons must be independent of that energy. The [three return clocks](../row_27/aperture_clock.md) can compare continuing write rates at H, P and R under reciprocal timing assumptions. They do not sample the two regional boundaries. The [native wait comparison](../row_27/singlet_clock.md) on the singlet itself supplies no proper clock at a traced crossing. No v4 proper volume, gravity strength or attraction is inferred here.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.rim_balance` from the repository root.
