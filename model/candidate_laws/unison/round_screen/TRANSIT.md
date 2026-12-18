# One launch, 641 station times

**2a · Signal propagation and 2b · Comparison of local clocks.** On each of the three large [Arc preparations](PLAN.md) the antipodal station records the leading positive rate peak at **write 51** and the first positive position peak at **write 54**. A timing rule fixed on other stations predicts the first marker to within 0.34 writes on every held station, but misses the antipode by almost two writes. It matters which part of the pulse a clock uses.

[Reader](transit.py) · [Station readings, controls and receiver hashes](transit.json) · [Detector tests](test_transit.py) · [Clock proposal](CLOCK_LIMIT.md)

## Who sees the marker?

Home 0 launches one recorded positive momentum impulse of 262,144 at corner 0 in the first opening kick. Each corner's holders keep its rates and position readings. Choose the lowest numbered holder as the named station. Count one active local write for each completed pass. The shared opening and pass agreement align these counts for this measurement. No propagation speed is needed to align them. The repeated preparations stop at 220, 98 and 167 active writes, respectively. Homes 0 and 1279 reconstruct the reports from their delivered packets and agree on all three active digests.

The [detector](transit.py) receives one station's rate series at a time. It takes the first peak above or equal to 512, strictly higher than the preceding sample and at least as high as the next. At a peak in write j with samples a,b,c in successive writes, report j and a quadratic interpolation

    age = j − 1/2 + (c−a)/(2(2b−a−c)).

The half count places the rate halfway between the pass's opening and closing. It is a convention for this split instrument. A completed crest requires the following sample, so a peak at 51 is established locally at 52. The receiver learns it later. A delay inferred from this maximum on the same saved run is retrospective. An online test can fix it on an earlier preparation.

The threshold is a development choice after inspecting the antipode and even corners on the first sphere. The lowest selected peak across all runs exceeds 3,733. Thresholds 256 and 1,024 leave every selected count unchanged. A separate detector takes the first closing-position peak at or above 64 in the recorded pin units. Every station resolves both markers on these strong launches. The median closing marker on the held stations follows the interpolated rate by about 2.82 writes. Neither maximum dates the first detectable precursor or a causal front. This study has no matched launch-off history to estimate a false alarm rate.

## Which times are predicted?

Only after extracting the times does the reader use the [round chart](geometry.py) to assign central angle θ. No radius, dispersion relation or predicted arrival gate enters the detector. The analysis fits age = bθ through zero on the 320 non-source even corners of seed 1804. It obtains b = 16.72809 writes per radian. The 320 odd corners other than the antipode are held out from the calibration. The antipode was examined separately at the outset. This is an exploratory station split on known preparations. The chart also supplies geometry to the law, so the comparison tests propagation on that geometry.

| Seed | Angular RMS | Without interpolation | Fitted chord | Shuffled angle | One common time |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1804 | 0.1043 | 0.3189 | 2.837 | 17.015 | 11.235 |
| 2804 | 0.1037 | 0.3150 | 2.837 | 17.016 | 11.236 |
| 3804 | 0.1038 | 0.3170 | 2.837 | 17.015 | 11.236 |

All errors are root mean squares in active writes. The chord uses 2 sin(θ/2) with its own scale fitted on the same stations. The shuffle permutes the angular forecasts once. The common-time forecast uses the training mean. Many even and odd stations lie on equal-angle rings. As a further check, train on just the 163 even stations through π/2 and extrapolate to the 143 odd stations strictly beyond π/2. This gives 0.2394, 0.2373 and 0.2376 writes RMS.

Among 50,295 held pairs at distinct angles, the longer trip has the earlier marker in 36, 36 and 37 cases. None of the 48,781 pairs with gaps above 0.05 radians reverse order on any run. Across preparations the held stations' individual maximum-minus-minimum age ranges have median 0.0060, 95th percentile 0.0202 and maximum 0.0571 writes. These are descriptive repeat differences. Neighbours share a wave and the repeated launches use the same mesh. The pair count is no independent sample size, and interpolation does not confer sub-write physical clock precision.

| Corner | Reporting home | Angle in radians | Peak write on 1804 | Interpolated age | Closing crest |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 8 | 0.554 | 10 | 9.422 | 12 |
| 17 | 84 | 1.017 | 18 | 17.117 | 20 |
| 35 | 532 | 1.571 | 27 | 26.327 | 29 |
| 31 | 660 | 2.124 | 36 | 35.457 | 39 |
| 27 | 776 | 2.588 | 44 | 43.157 | 47 |
| 59 | 770 | 2.888 | 49 | 48.403 | 52 |
| 3 | 640 | 3.142 | 51 | 50.611 | 54 |

The last station illustrates the uncertainty in converting a finite-band marker into an antipodal flight time. The angular extrapolation is 52.553 writes. The interpolated rate peaks are 50.6115, 50.6120 and 50.5985. That discrepancy far exceeds the repeat variation. Keep both observed markers when testing a delayed clock. The station histories alone supply no physically calibrated lapse, mirror echo or curvature.

From the repository root, run `python3 -B -m model.candidate_laws.unison.round_screen.transit` to check the saved receipt or add `--write` to regenerate it.
