# Two fixed clock pairs separate a source change from guide scattering

**C weighs two different pulses but records exactly the same return at the first pair of marks.** The second pair breaks that equality. Even allowing a different multiplicative gain for each pulse and each clock pair, the two responses cannot both scale with the independently measured energy. This is a finite test of identifying the bare guide probes with a particular physical scalar response.

[Calculated readings](paired_tide.json) · [Replay](paired_tide.py) · [Checks](test_paired_tide.py) · [Two response coefficients](sky_clock.md)

## 2a · Two appointments kept fixed through the launch changes

Use the [wide signed E,D preparation](mark_limit.md) on one guide pair with the same balancing exterior. C collects reports from E1542…1545 and D1542…1545 on matched fresh copies. Two continuing writes per sweep give the calibrated labels \(1/8+n/N\). The pulse centre is \(1/2\) or shifted by \(\pm1/32\). The calculation uses the coarse \(N=160\) control, three nonzero launch terms and the original turns. At \(N=960\) the same reflection proof applies. No archive clock or physical bearing enters.

C weighs each preparation on separate copies by the [clock-weighted sign agreements](sky_clock.md) with the shared hidden sign. Then use the [two interventions](mark_tail.md) with colour 3 and with the source colour 2. At the first mark take signed kicks on the taps of both paths for 3, or a kick on one and a projective reading on the other for 2, exchanging roles on separate trials. At the second mark combine the prescribed terminal signs. Keep misses and use the same tap weights in both comparisons. The appointments suggested by the parallel *Beam tag* study give

| Labels a,b | Sweeps at 160 | Sweeps at 960 | Reference radius |
| --- | --- | --- | --- |
| 3/8, 5/8 | 40, 80 | 240, 480 | 1/4 |
| 5/16, 3/4 | 30, 100 | 180, 600 | 7/17 |

Both have \(ab=15/64\), so \(T=\log(2\sqrt{ab})\) is identical on the [blank section](sky_tide.md). Both enclose all three pulses. The [first-order reading](mark_tail.md) is \(Z=4N^2ab\,\partial_t\operatorname{Im}\langle J_bJ_a\rangle\) at zero load. On one pair the derivative equals the unit-load difference from blank divided by the measured blank weight, common to all three launches.

| Centre | Energy in sign units | First Z, colour 3 | Held Z, colour 3 | First Z, colour 2 | Held Z, colour 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 15/32 | 5.83597 | −.01539563 | −.00294236 | −.03657764 | −.00679795 |
| 16/32 | 6.22503 | −.01506427 | −.00290371 | −.03611890 | −.00669498 |
| 17/32 | 6.61410 | −.01539563 | −.00288832 | −.03657764 | −.00660319 |

**Why the first response agrees exactly.** Write \(F=BA\) for the two matchings on both paths. With complex conjugation K in the colour basis, \(A^{-1}K\) reverses F. Each weighted X commutes with A because its two coefficients on every A bond coincide. Hence for sweep numbers i,j the antiunitary \(F^{i+j}A^{-1}K\) takes the real current at n to that at \(i+j-n\). It fixes the blank and reflects the real even launch primitive, reversing the hidden sign. The sign average therefore maps the early preparation to the late one for the first clock pair. Interchanging the two Hermitian currents conjugates their expectation, cancelling the antiunitary conjugation. Even the full complex ordered mean agrees at every load. Meanwhile translating the sign profile at fixed clock origin gives energy ratio \(17/15\). The second arithmetic midpoint is \(17/32\), so this reflection no longer exchanges those launches.

**Gain control.** Divide the held late/early ratio by the first late/early ratio. Every nonzero product of a launch factor and a clock-pair factor gives one. The readings give **.981632** for 3 and **.971351** for 2. The same test works directly on the blank-subtracted unit-load imaginary means. If their magnitudes in row order (first, held) and column order (early, late) are \(a,b,c,d\), an error e per difference preserves the failure whenever \(bc-ad>e(a+b+c+d)\). Both pass at \(e=5\,10^{-10}\) in the supplied units. This is a required resolution, with no shot claim. Allow separately for changed phases, unmatched settings or losses depending jointly on pulse and appointment.

For a numerical cross-check, the shared-colour one-path kernel consists of the vacuum and the symmetric two-mark part. Subtract the vacuum. For 2 and 3 one also needs the antisymmetric part. Its propagation is the exterior square of the one-mark turn because the odd eigenvalue on an occupied bond is the determinant of that turn. Thus its overlap is the two-by-two determinant of [single-pilot returns](../row_28/guide_current.md). Average the two parts for the distinct marks. The tests compare this reduction with direct distinguishable-colour evolution.

## 2b · What a common propagation account would predict

Assume the [stationary two-gain response](sky_clock.md#2b--shortest-conditional-bridge-to-gravity-on-this-family) on the empty band. Here A and B now denote the clock and length gains times the measured energy. With \(h=1-r^2\), take \(M=B+(A-B)r^2,\ D=A+2(B-A)r^2\) and lapse slope \(n=-A/(rh)\) up to a constant. Substitution in the [angular curvature identity](sky_tide.md) gives \(r^3\delta C_{\hat\theta\hat\phi\hat\theta\hat\phi}=A+B\). A canonical conformal test scalar on that geometry would have \(Z=h(A+B)/r^3\). Thus

\[
 Z_1=120D(1/2)=60(A+B),\qquad Z_2=(68/343) Z_1.
\]

No nonzero common gains with \(A+B\ne0\) reproduce the reflected first readings across the two energies. A purely conformal response \(A=-B\) predicts both zero. The bare finite values fail that test too. Contact scattering can give such finite values without any change of geometry. The [linear-probe limit](mark_smear.md) gives zero under its stated hypotheses, leaving the opposite-gain possibility.

**The missing independent clock comparison.** Let Inner at fixed areal \(u=1/4\) send two outward tags to Outer at \(v=1/2\). With stationary propagation and stable local rates through the drive, the log slope of received over emitted proper spacing is
\[
 L=n(v)-n(u)=8A/5,\qquad A=5L/8,\quad B=Z_1/60-A .
\]
No synchronization is required. In the supplied chart, launches at \(T=-.168,-.166\) fit even the translated empty shells. Blank arrival adds \(\operatorname{atanh}v-\operatorname{atanh}u\), while \(m-|X|\) remains below .45625 and \(m+|X|\) stays between .54375 and .99. These are schedules for the physical hypothesis. The current experiment has no calibrated tags travelling between these rims. Independent events, a common metric, the scalar transfer and a strength calibration still need evidence. A shared-colour kick could itself affect the source. Nothing here infers a universal force from the two clock pairs.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.paired_tide` from the repository root.
