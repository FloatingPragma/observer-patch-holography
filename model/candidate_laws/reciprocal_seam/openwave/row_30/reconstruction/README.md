# Wavelength and arrival time in the reconstructed observer history

A receiving observer learns where a sharp load originated, its value, and the first local version at which the fact arrived. Comparing the reciprocal gateway records of nearby observers supplies an independent chart of the sources. This experiment asks whether the timing of a long-wavelength feature in these records can be predicted at another wavelength and on another sphere. It also checks a separate calibrated clock signal against receivers from another preparation.

## Spatial reconstruction

Choose the registered central observer on the Level 202 radius-3,000 slice and native receiver 1,048,575 on the complete Level 13 sphere. Give each gateway link unit length and place the three incident links 120 degrees apart in cyclic slot order. Propagating the frame across each reciprocal link gives a single planar chart on each radius-160 neighbourhood. Every closure checked agrees exactly. Each chart contains 38,641 sites. This is a ruler constructed from hardware connectivity and a specified equal-link interpretation. Independent radar ranging would be needed to express its coordinates in an observer's physical spacetime.

The Level 202 receiver's archived journal provides all 36,811 first arrivals through version 160. Regenerating them from mutually enrolled comparisons reproduces every origin, sharp reading and arrival version. The same first-arrival rule applied to the Level 13 receiver produces 36,502 origins through version 160. The Level 13 acquisition is a reconstruction from complete-sphere material records authenticated by the v3 identity receipt. Its radius-160 domain fits entirely in shard zero. A supplier path with at most 160 hops stays within this domain on both carriers. [Archival receipts and numerical results](results.json)

For a chart wavelength λ, each observer can project the arrived source locations onto plane waves with wavenumber 2π/λ. Averaging the projection over all directions gives the weight J₀(2πr/λ) at measured chart radius r. At each journal version n, average these weights over the distinct origins newly received. This normalization counts each origin once and removes the change in shell population. Linear interpolation between consecutive values of opposite signs locates the first downward zero. The wavelengths belong to the spatial analysis of the records. The procedure applies no coherent drive and makes no assumption about the mass of a load.

| Wavelength in chart links | First downward zero, Level 202 | First downward zero, Level 13 |
|---:|---:|---:|
| 96 | 48.848 | 49.004 |
| 160 | 80.389 | 80.530 |
| 224 | 111.782 | 112.135 |

An affine fit to the two shorter wavelengths at Level 202 predicts **111.930** for the longest. The differences are 0.149 journal versions on the same carrier and 0.205 on Level 13. The Level 202 wavelengths were chosen after inspecting that archive. The Level 13 comparison carries the selected wavelengths and the Level 202 coefficients across carriers without adjustment. The precision shown describes numerical registration of a feature between discrete versions. It does not resolve fractional proper-time ticks.

The correlation of chart radius with arrival version is 0.99709 on Level 202 and 0.99774 on Level 13. Reassigning the recorded versions among the sources within each sharp-load class preserves its spatial distribution and number of reads per version. The respective correlations become −0.00334 and 0.00700. Vacant and double-load cohorts also yield comparable crossings. The response therefore measures the motion of the front carrying source information. A front traversing successively larger chart radii can produce this wavelength scaling through the spatial projection alone. The arrival zeros do not establish a resonance of a freely propagating matter excitation, a rest mass, or a velocity in units of the observer's local physical clock.

## Independent clock check

The native booked clock has two phase-sensitive readouts. Fit its angular frequency on the registered branch using the 2,273,398 held-reference outbound bookings in the Level 202 core. The measured value of 1.382059 radians per native exposure predicts both quadratures across four exposures for 12,831 formed-pair bookings on the Level 13 shard. All eight fractions lie within the simultaneous 99% counting allowance for independent detector draws at fixed settings. The transferred clock model gains 47.92 in log score over the best constant probability for each quadrature fitted directly to the Level 13 counts. These are local booked clock hands pooled by a common recharting and exposure convention. No clock hands sampled the central arrival front at its sequence of versions. Combining the clock frequency from these separate appointments with the spatial wavelengths in the first test would require a measurement connecting the two to one freely propagating mode. [Clock instrument](../../../v3/clocks/UNITS.md)

## Reproduction

From the RER repository root, use Python 3.11 or later, NumPy and SciPy:

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_30.reconstruction.arrivals /path/to/level202-r3000/material /path/to/level13 --verify
~~~

The Level 202 directory contains the public native material files. The Level 13 directory supplies its manifest and records/00000.jlh. Pass the v3 material identity receipt with --identity if the local checkout lacks that file. Run without --verify for every count, load-specific crossing, control and digest. [Level 202 slice](https://floatingpragma.ai/experiments/lss202-data.html#reciprocal-seam-v3) · [Level 13 shard](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/records/00000.jlh) · [Level 13 manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/level13/manifest.json) · [v3 material identity](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/level13-material-identity.json)
