# Can the relay read the clock too?

**2a and 2b.** On the [same 195-count settlement](records/series/), each of homes 0 and 15 can assign a phase to its own outgoing and incoming signals using only its local field columns, the agreed launch version, the detector calibration and a previously measured delay of 51. The phases agree approximately over the common range. The one-way predictions depend on the range calibration, and the two calibrations give opposite model rankings.

[Reader](neighbours.py) · [Measurements](neighbours.json) · [Five trips](RADAR.md) · [Tests](test_neighbours.py)

## Two tails at one home

The [quiet cylinder kernel](LATITUDE.md) at angular separation χ has denominator proportional to √(cos u − cos χ + i0) just inside the first front. Continue the branch along increasing time until the second front. The retarded impulse response, proportional to minus twice the imaginary part, is proportional to

    (cos χ − cos u)⁻¹ᐟ²,       χ < u < 2π−χ.

At optical ages η and η+π, with χ < η < π−χ, the squared responses a² and b² are proportional to 1/(x−cos η) and 1/(x+cos η), where x = cos χ. A common amplitude cancels in

    Z = (a²−b²)/(a²+b²),     xZ = cos η,
    L = −atanh(xZ) = log tan(η/2).

This derives a local estimator for the chosen [modular coordinate](INTERVAL.md). The atanh conversion is a decoder choice. It does not establish that L is proper time. A uniform optical coordinate acos(xZ) describes the very same amplitudes.

Home 0 averages the closing pins on 163 and 166. Home 15 does so on 408 and 415. Each pair is in that home's own received corner columns. The sum cancels antisymmetric probes by reflection. Take the same 25-sample Gaussian of width 4 as the [phase hand](RADAR.md). At an actual write the later filtered value uses the 25 most recent readings, the earlier value uses the corresponding readings 51 local writes earlier. Estimate x = cos(πt/51) using the first positive rate crest age t of the same pair after the clock launch, with the [same marker](TRANSIT.md). No angle from the chart is substituted. The two ages are 2.067 and 5.843 writes. This experiment uses full enrollment and the known correspondence between source counts, sufficient history, one clock preparation, an assumed antipodal delay and common gains across the two samples.

For an exploratory comparison pair other addresses by the same reflection, keeping one copy of each pair and each fixed corner except the launch site. Use all with a rate crest within nine writes, on the earlier-sample ages 14 through 34. Some of these pairs need exchanged reports. The two named homes can read their pairs locally. The common reference for the following errors is the single closing signal at corner 0, with x=1.

| Reading on 25 pairs or fixed corners | RMS phase difference | Largest | Nonincreasing increments out of 500 |
| --- | ---: | ---: | ---: |
| Paired, with measured angles | 0.0153 | 0.0399 | 0 |
| Paired, omit angle | 0.0630 | 0.2135 | 0 |
| First member alone | 0.5867 | 2.9341 | 74 |

The durations at homes 0 and 15 were 1.5202 and 1.5235. Over all pairs the range was 1.4737 to 1.5351. The uniform-mode log ratio aligned to the filter centers differs from the source phase by 0.0621 RMS. Smoothing, common illumination and the antipodal calibration can bias all the local assignments together. The 500 increments share inputs and overlapping filters.

## Signals in both directions

For each of the five probes take L from the transmitting home at emission, the responding home at its threshold and home 0 at its return threshold. This includes the final response at write 195. With χ an assigned one-way separation and y=exp L, a prompt null leg on the proposed comoving chart predicts

    L′ = log[(y + tan(χ/2))/(1 − y tan(χ/2))].

Use that expression unchanged in both directions. A uniform clock at unit speed predicts L′=L+χ. Fix the angle first from the difference of the two independent radial ages. This assumes collinearity of the dipole midpoints with the original launch. As a sensitivity check also convert the first differential probe's own threshold duration. The latter uses one of the ten legs being scored.

| Range convention | χ in radians | RMS phase error, de Sitter | RMS phase error, constant duration |
| --- | ---: | ---: | ---: |
| Initial radial crests | 0.23259 | 0.03581 | 0.02952 |
| First differential threshold | 0.18480 | 0.02813 | 0.04975 |

The first convention agrees closely with the independent chart placement of the dipole midpoints. Every predicted de Sitter leg is then longer than the actual reading. The second convention favors the de Sitter formula but disagrees with the chart. A crest of a large clock pulse and a threshold on a differential signal have different travel and processing delays. The [separate crest study](CRESTS.md) tests that difference. These records do not select physical curvature.
