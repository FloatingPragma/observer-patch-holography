# Do positive reports sit closer to the other charges?

**On both camera layouts the answer changes with the wait.** After the neutral launch, pick a charged holder uniformly and read the charge within a chosen range. The mean is positive at every nontrivial range at counts **4 through 10** and negative at every such range at counts **20 through 25**. This holds without picking a central observer. The same reversal at counts 8 and 22 survives a separate comparison on the original neutral nine, even allowing observers to change their choice of companion.

[Calculation](shape.py) · [Predicted readings](shape.json) · [Independent detector](test_shape.py) · [Strict preparation](../../research/repair_geometry/SIGNALS.md#what-geometry-selects) · [Possible group assignments](../../research/observer_clock/GROUPS.md)

## Who can repeat the comparison?

Use the overlapping camera layouts of [opening 79044659050731](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044659050731) and [opening 79044659195276](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044659195276). These are two readings of one local source. The release is `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [wiring and priorities](../../research/repair_geometry/contacts.json) use the original bounded window. No later charges are read from the archive.

On fresh copies, use the two strict pairs 1553016910–1553016911 and 1553065092–1553065136, keeping the original six seeded colours. At 1553016911 read the neutral upper initially for N or the lower for P. Each choice occurs with probability one half in the preparation. The other pair retains its strict opposite signs and electric writes. Use the ten occupied holders, zero exterior, parked faces and the full registered contact order. Both layouts include the two triples touched by the same second strict pair. The [receipt](shape.json) lists every holder. Each counts continuing records from release including waits. There are five counts per sweep on I and six on II. No measurement is made during a flight.

Use the [calibrated echo ranges](../../research/observer_clock/echo.json) on separate copies. A sender counts its own complete sweeps before the first return of a tagged reply. This gives the integer tree distance d between the two holders. No calibration tag is left on the charged run. The [transfer test](../../research/observer_clock/GROUPS.md#does-the-range-carry-over-to-these-charged-releases) checks the range to all nine receivers from one marked origin. The other distances here use the unchanged enrolled tree and calibration. They are detector distances, with no inferred metres or three-dimensional scattering angle.

## A signed comparison at every range

On each terminal copy the ten holders report their signed outward sums in units of e. Six reports are +1/3, two are −1 and two are zero. Let S contain the eight nonzero reports. Choose j uniformly in S. Compare the sum of all charges at distance at most r from j. Equivalently add the signed electric reports across the boundary of that ball. Internal readings cancel. Include every launch. Averaging over all possible choices of j in the recorded trial gives the same result.

    Cᵣ = mean of (1/8) Σ_{j in S} Σ_i qᵢ 1[d(i,j) ≤ r].

At r = 0 and r = 7 this is zero. The intermediate readings measure proximity to the observed charges, independent of orientation. More precisely Cᵣ equals twice the difference of two cumulative probabilities. Choose a positive or a negative report uniformly within its sign and independently choose j uniformly in S. Compare their range with r. There are two units of positive charge and two of negative charge, so the statement holds also when the two choices coincide.

| Layout and count | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| I, 8 | .07720 | .22313 | .26453 | .27539 | .19398 | .12291 |
| II, 8 | .05498 | .12366 | .14667 | .16504 | .14622 | .11516 |
| I, 22 | −.00272 | −.01218 | −.02496 | −.03865 | −.02574 | −.01687 |
| II, 22 | −.01609 | −.03801 | −.06099 | −.07443 | −.06929 | −.03605 |

The smallest of all 84 means across the two early windows is .0096576. The largest of all 72 late means is −.0013848. Absolute error below .0013 e per reported mean would resolve every sign at these predictions. The windows were selected after inspecting the simulation. These are numerical results, with no archived resolution claimed.

Any nonincreasing weight K(d) gives the signed mean Σᵣ (K(r)−K(r+1)) Cᵣ by expanding it in balls and using neutrality. Hence **every such comparison with K(1) > K(7)** gives the early sign and then its reverse. Refining or broadening this class of probes cannot keep the positive result at both times. The mean in the complementary shell is always its opposite. A uniform zero response gives zero throughout. Uniformly permuting the six positives and two negatives among the same eight reported positions also gives zero at each range since the conditional mean charge at every position vanishes. Both controls distinguish a signed profile from density alone.

## An independent readout without drawing a centre

After the range analysis, reserve a second detector for a numerical cross-check. Root the calibrated tree at 1553016904 with sign +1. Each edge independently flips its incoming sign with probability 1/4. Call the resulting signs sᵢ. The holders need only compare two sums on a terminal copy. Multiply the signed charge sum Σᵢ sᵢ qᵢ by the signed occupancy sum Σ_{j in S} sⱼ and divide by eight. This is a randomization of the detector, requiring no applied force or changed flight.

A common path cancels in sᵢsⱼ. Each remaining edge contributes mean 1/2, predicting the weight K(d) = 2⁻ᵈ, independent of the root. The test enumerates all 512 masks directly and checks the prediction from the six range readings at all 38 stops. It builds each active gate separately by matrix exponentiation and starts from the sharp colour words and strict weak sign. This validates the calculation with a different readout of the same simulated releases. It is no independent physical acquisition.

| Layout | N at 8 | N at 22 | P at 8 | P at 22 | N at 8, companion exchange off |
|---|---:|---:|---:|---:|---:|
| I | .076322 | −.005505 | .04403 | .00460 | .02380 |
| II | .046712 | −.016275 | .00436 | −.01593 | −.00855 |

The P column includes the negative companion, so it describes all charged replies on that preparation. The control disables only the exchange with 1553016911, keeping its electric term and the calendar. At count 8 on II the measured sign changes. At the same stop, copying the internal weak choice before release gives .07250 on I and .04358 on II. An opposite coherent sign gives .06868 and .04046. Thus the mask is sensitive both to preparation and to the partner’s participation.

## Which neutral nine is being measured?

The full ten includes two neutral uppers. To define a neutral nine remove one upper and include the other among the possible origins, dividing by nine. Keep the same measured ranges even when an omitted site lies on a route. For each record take the lower and higher answer over the two choices **before** averaging. At count 8 the lower mean exceeds .008 e on both layouts for each radius 1 to 6. At count 22 the separate radii need not all agree. Use the sum of the six readings, M, equivalent to the weight 7−d or the negative charge-weighted mean range, in units of e times a range step. Optimize the whole sum per record when bounding M.

For a second test insist on the original external companion at 1553016911 being neutral at the stop. Give every failed identification zero. For a third test accept only a neutral companion leaving three connected triples containing one weak label each, using the [complete placement enumeration](../../research/observer_clock/groups.py). Include every possible choice on passing records and score failure as zero again.

| Layout and count | M, either upper removed | Fixed companion contribution | Fixed pass | Three triples contribution | Three triples pass |
|---|---:|---:|---:|---:|---:|
| I, 8 | [.99115, 1.26856] | .04500 | .14837 | [.05678, .05733] | .14645 |
| II, 8 | [.63121, .88458] | .01648 | .15794 | [.03681, .03700] | .10282 |
| I, 22 | [−.28369, −.00933] | −.00488 | .18248 | [−.02026, −.01851] | .25800 |
| II, 22 | [−.45556, −.18104] | −.03187 | .17718 | [−.00991, −.00971] | .13789 |

For the fixed and three-triple columns use the nine-site convention. The intervals allow even a charge-dependent choice of companion. Requiring connected triples can itself bias a sample by charge. The uniform permutation null was proved for the eight-site comparison and cannot be assumed after such a filter.

**The size of the full signal matters.** In the eight-origin reading on I at count 8, summing over the six radii gives 1.15714. Of this, 1.06871 comes from trials where the original external holder now reads a lower, and only .04194 from trials with the original neutral nine. On II these three figures are .75173, .77612 and .01733, respectively. Other contributions can be negative. At count 22 the negative contribution comes primarily from a colour reaching the external holder. A strong signal of the complete release would therefore overstate the evidence for an intact neutral nine.

The test establishes a time-dependent signed shape on a specified source. It provides neither a persistent positive core for these waits nor an identification of a neutron and proton. The ordering on one calibrated mass scale remains open. No row grade changes here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.shape" --mounted
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_shape"
~~~

Omit `--mounted` for the deposited camera.
