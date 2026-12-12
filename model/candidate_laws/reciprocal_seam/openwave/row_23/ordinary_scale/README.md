# One ordinary launch tests 26 frequency strengths

**[Can a charge move with no change in total field work?](../dressed_scale/README.md)** Combine two ordinary openings. Either transfer alone changes the total field work. Both can occur together for zero field work in about 23% of all trials. Fluctuations in the full work readings predict all 27 rates on a held preparation. Reversing one opening moves the deepest dip from frequency line 7 to 24. All 26 calibrated strengths are equal. The measured interaction explains the dip without establishing intrinsic running.

**Two transfers look positively associated in one frequency band and negatively associated in another.** This happens for 25 of 28 pairs when the observers ask about trials with no radiation in the band. Before sorting the trials, the locations are independent. The sign change comes from adding two waves before testing for radiation.

One full-band radiation bit per trial and eight location reports fix all 26 power gains in the comparison below. **Every gain is one.** An independent work comparison gives the same answer. No return, phase mask, booked transfer or intervention during propagation enters the calculation.

[Records](result.json) · [Simulation](study.py) · [Independent replay](test_ordinary.py) · [OW23 chain](../../solutions/row_23.md#the-chain)

## Preparation and records

Observer 0’s complete Level 1 chart uses release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The enrolment is archival. These are calculated follow-ups on fresh copies. The preparation, timing, calibrated work and radiation detectors and [c2–c6](../../../SPEC.md#declared-construction) are supplied.

* Put doubles on the left and vacancies on the right of **9→37, 32→70, 18→28, 76→58, 75→73, 55→54, 60→42, 38→39, 17→19**. The receipt lists 27 balancing colours. All remaining sites carry neutral uppers. Use the stationary gradient with the common vacuum and zero magnetic centre.
* The first contact and colours 6,11,78 come from the [cheapest active opening](../dynamic_scale/README.md). The new charges change the launch price. The second and last contacts reuse the [two ordinary services](../../row_13/field_tags/README.md) with the same six colour addresses. Here every colour can be red. Only the electric readings are at issue. These copies cannot establish the previous three-group identity.
* All nine eligible services have disjoint owners. No other double–vacancy edge exists. Let every enrolled pair receive ordinary primary service in one block, without a field step inside it. Each double opens once. Later primary services are quiet. Outward sums tell each pair whether the lower moved. The nine bits give 512 equally likely outcomes, each with 512 private coin refinements.
* After 13 continuing local records compare mean whole field work above the common vacuum and stationary work from the outward sums. On matched copies the chart holders jointly return one bit to observer 0, whether radiation is absent. Retain every location outcome. Repeat the test for a band, ignoring all other bands. Further common free waits preserve all these comparisons.

The 17→19 transfer serves as a control. Its seam has no circulation, and 19 has no other neighbour. Moving the lower there adds 1/2 to both work readings and changes no radiation probability. When only the first radiating lower moves its empty probability is still **0.962443**.

This is exploratory. With those three contacts fixed we tried 3,000 greedy completions of the disjoint list on the chart, using seed 1323 and preferring a large smallest singular value of the geometry matrix below. No optimality is claimed.

## Conditioning on silence

For the first eight bits write p(w) for the probability of silence given the location word w. Both bridge values enter. For each pair i,j fix the other six bits and take

    Lᵢⱼ = log[p(11)p(00)/(p(10)p(01))].

This is also the log odds ratio of the locations among silent reports because the prior odds ratio is one. Average the **logarithms** across all 64 settings of the remaining bits. On this launch they are individually equal. Ignoring those settings before forming the ratio changes the full-band answer for 9→37 and 32→70 from −0.00133724 to −0.00133360.

| Transfers | All lines | Lines 1–8 | Lines 9–17 | Lines 18–26 |
|---|---:|---:|---:|---:|
| 9→37 and 32→70 | −.001337 | −.003344 | +.001477 | +.000530 |
| 9→37 and 38→39 | +.011280 | +.013175 | +.007978 | −.009872 |
| 55→54 and 38→39 | −.002198 | −.003499 | −.000628 | +.001930 |

Bands cover angular frequencies 0.366–0.716, 0.770–0.916 and 0.922–1.009 per local record to three decimals. No conversion to momentum is assumed. Every full-band silence probability exceeds 0.759.

## Why the signs change at fixed coupling

For oriented seam i and positive eigenmode m of K = C A⁻¹ Cᵀ, let Uᵢₘ be its normalized real profile. C is the face boundary and A the face areas. Write kₘ for the eigenvalue and νₘ = √[kₘ(1−kₘ/36)] = 3 sin φₘ. The [oscillator reduction](../../row_04/quantum_flight/PROOF.md) maps a transfer of three thirds to displacement Uᵢₘ/(2√νₘ) times a phase common to all seams on that line. Allow a power factor gₘ multiplying each such line intensity, with the stationary response fixed and no assumption on the slope.

On a given word the output is coherent, with displacement equal to the sum of its writes, freely rotated. The [primary columns](../free_response/README.md#why-the-current-does-not-follow-the-wave) preserve distinct labels without erasure. Unread coins leave the charge and count probabilities unchanged. Thus for any band

    log p(w) = − Σₘ gₘ (Σᵢ wᵢ Uᵢₘ)² / (4νₘ).

Two differences give **L = M (g / (2ν))** with Mᵢⱼ,ₘ = −Uᵢₘ Uⱼₘ and only the band’s columns included. The signs come from these products. A common coherent input adds only linear and constant terms to log p. Common independent detector background counts add a constant. Both cancel.

The same degree bound holds for any fixed schedule of independent strict writes with known individual ages, using complex rotated displacements and real parts of their cross products. On each word the photon counts factor into Poisson counts with these line intensities. This fixes the full joint law, including later conditioning on locations and counts. Higher conditional correlations need not vanish. Every third or higher **mixed difference of log silence** does vanish. Unrecorded mixtures of schedules, hidden source labels or noncoherent input radiation can violate that identity.

## Independent work comparison

Take the same 11 + 00 − 10 − 01 difference of each conditional mean work without logarithms. Call the stationary and whole differences S and T. The [stationary price](../charged_standard/README.md#which-standards-can-the-observers-compare) is qᵀGq/18 with G the inverse chart Laplacian on balanced charges. The gradient projector on the full seam chart is DᵀGD = I−UUᵀ for outward incidence D. Between distinct seams the identity drops out. Thus S = M **1**. Each photon contributes 2νₘ of conserved work. Hence

    S − T = M g.

The registered launch gives T = 0 directly. Two distinct seams receive separate increments. Differencing the whole electric square cancels both self terms, and the free step conserves the whole work. This holds even when S and the radiation-work difference are large.

**All 26 columns are independent.** Take the 28 oriented off-diagonal entries of Kⁿ at the eight source contacts for n = 1 through 26. The rational columns have rank 26 modulo 1,000,003 with all chart denominators invertible. Each column is a linear combination of the columns of M by spectral resolution. There are exactly 26 moving directions. This proves both distinct positive eigenvalues and full rank of M. An independent face calculation checks a second prime. Seven contacts give only 21 pair differences. Eight is minimal for 26 arbitrary powers from distinct-contact pairs on one simultaneous launch with one full-band setting. The bridge is an additional control.

Solve separately from full-band log odds and from the two work readings. Both agree with one within 10⁻⁹ on rounded records. Using only the full-band solution and the chart, predict the 84 band log odds. The largest error is below 10⁻¹⁰. These bands were held out of the inversion. This checks internal consistency on the same chart.

## Controls and precision

* A changed write with gₘ = 1−0.4 kₘ/(9+kₘ) keeps every outward sum and attenuates the moving displacement by √gₘ. The inferred powers fall from **0.953210 to 0.806808** on both readers. This control needs an extra transverse operation.
* Keep the write and detect each quantum with that efficiency. Every silence reading matches the changed write. The work reader still gives one. A simultaneous calibration error on both instruments remains possible.
* Trigger an extra detector count with probability 1−exp(−0.02) on odd parity of the first three transfers. All averaged pair log odds are unchanged. The largest absolute coefficient of order at least three in the expansion on products of location signs 2wᵢ−1 rises from zero to **0.01**.

Take the chart and detector model as exact. The smallest numerical singular value of M is 0.0057286. Assume a lower bound of 0.0057 for conditioning. If each probability errs by at most ε, each log contrast errs by at most 4ε/(.759−ε). Inverting the 28 entries costs at most √28 / .0057 times this bound in Euclidean norm, then multiply by at most 5.1 for 2ν. The work route costs at most 8ε√28 / .0057 if each conditional work errs by ε. At ε = 5 × 10⁻⁷ these are under .0126 and .0038. No sample at this precision was collected.

**OW23.** No hidden line-dependent power factor in this class is compatible with the exact calibrated contrasts. Neither the changing conditional odds nor the sharp preparation threshold establishes intrinsic running or an onset from the lightest charged excitation. Sector-dependent rotations, noncoherent emission, a changed clock or a different effective interaction need their own comparisons.

## Replay and data

From the research root omit `--mounted` for the bundled chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.ordinary_scale
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_ordinary"
~~~

`records` uses the first eight transfer bits as a binary index, first contact most significant. Columns give stationary work, whole work, full silence, three band silences, changed whole work and changed silence. Add `bridge_shift` to obtain the other 256 rows. `profiles` gives U at the eight contacts. `bands_predicted` uses lexicographic pairs. `parity` contains the extra-count control. Divide all readings, angles, profiles, singular values, gains and predictions by `unit`. Band boundaries are zero-based half-open intervals.
