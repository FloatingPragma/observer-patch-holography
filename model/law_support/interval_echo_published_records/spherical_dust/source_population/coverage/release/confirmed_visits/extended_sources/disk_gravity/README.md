# What a receiver in the disk plane would measure

At 4.47 kpc in NGC 2841 the measured circular speed minus two quoted errors is 294.14 km/s. The ordinary SPARC mass model gives 221.09 km/s. Even granting the overlap emitter population every angular placement at its measured radial inventory, its original common conversion permits at most **279.52 km/s** after adding ordinary gravity. This includes the extended atomic disk traced by radio emission. Nine measured radii in this galaxy exceed the upper bound. The conversion of stored overlap work into ordinary gravitating density is a physical assumption throughout this test. [Source and orbital data](../../maps.json) · [Radio apertures](radio_maps.json) · [Directional upper bounds](radio_direction_limits.json)

Two orbit observers on opposite sides of the centre give a common radial reading for an axisymmetric disk. Subtracting the acceleration of their common frame from each reading cancels in their average. At either receiver the near ray towards the centre and its opposite can have different column densities. Integrating their **signed difference** gives the apparent inward acceleration. This includes material exterior to the orbit. An exterior ring can pull a receiver outward.

## Source, gravity and orbital readings

Each ordinary annulus supplies Poisson emitters in its plane. The exchange clock, four-contact rule, 0.8 kpc detector radius and measured single-emitter retention follow the regional experiment. For a receiver at height z, intersect circles centred above its projected position with each annulus. This gives the ordinary mass in every distance bin without assigning emitters to orbital targets. The previously specified temporal response gives the stored three-dimensional density. A signed Newtonian force integration translates this candidate proper density into the circular-speed correction. One instrument evaluates the inner and outer Legendre moments. The other integrates the inward and outward columns from the receiver. Both add the signed squared-speed correction to the independent tabulated ordinary contribution. [Temporal measurement](../README.md) · [Source geometry](field.py) · [Force integrations](gravity.py)

NGC 3198 alone determines the two conversions in each fitted row. The nine other galaxies supply 332 scored radii. They had appeared in earlier comparisons. The table reports counts against two quoted SPARC speed errors per point. Shared galaxy distances, inclinations and stellar mass-to-light errors do not enter that interval. The counts measure agreement at individual radii. [Protocol](PROTOCOL.md) · [Leroy input results](scores.json) · [Extended radio results](radio_scores.json)

| Ordinary source used | Conversion | Within two errors | Too slow | Too fast | RMS error (km/s) |
| --- | --- | ---: | ---: | ---: | ---: |
| Leroy stars and gas | Original spherical calibration | 87 | 176 | 69 | 37.65 |
| Leroy stars and gas | Refit in the disk plane | 74 | 140 | 118 | 36.31 |
| THINGS H I, inner Leroy stars and molecular gas, outer SPARC light | Original spherical calibration | 74 | 172 | 86 | 33.17 |
| Same extended ordinary maps | Refit in the disk plane | 79 | 125 | 128 | 34.13 |

On the extended maps, refitting brings 30 of the calibrator's 37 radii within the interval. All 50 NGC 2841 predictions remain low. Both signed integrations give the same aggregate counts for each case in the table. Their largest pointwise difference on the extended maps is 0.26 km/s with the original conversions and 1.33 km/s after refitting. Coarse-to-fine changes are under 0.14 km/s in these cases. Independent controls reproduce the analytic Plummer sphere, flattened Miyamoto–Nagai potential and an outward-pulling softened ring. The largest absolute squared-speed error across the six control radii and both instruments is 0.000431 in the controls' unit system. [Calibration and per-ring predictions](radio_refined.json) · [Direct-potential controls](controls.py)

DDO 154 illustrates why the aperture matters. Its published THINGS image gives 82.19 Jy km/s of signed flux at the adopted distance 4.04 Mpc. Including helium gives 429.82 million solar masses of atomic gas in the positive-pixel map. Of this, 384.71 million lie outside the earlier ordinary profile's 1.46 kpc edge. Replacing atomic gas everywhere while retaining inner stars and molecular gas raises its mapped ordinary source mass from 61.65 to 448.42 million solar masses. This removes its earlier angular-bound exclusions. Its explicit disk prediction meets one of eleven speed intervals at the original calibration and zero after refitting. Each galaxy's independent signed flux, positive flux, reference flux, sky geometry and raw-file checksum are retained. A finite image and its detection threshold limit which emitters this test covers. [THINGS data release](https://arxiv.org/abs/0810.2125) · [Leroy et al.](https://doi.org/10.1088/0004-6256/136/6/2782) · [SPARC](https://arxiv.org/abs/1606.09251) · [Source construction](radio.py)

## Limits on rearranging the sources

The shell-average bound on stored density applies to any angular configuration at fixed ordinary radial inventory. The closest permitted point of each annulus also bounds the local occupancy. Inside the orbit the most favourable angular weight increases towards the receiver, so the upper construction fills a cap facing it first. Outside the orbit the bound retains all potentially inward contributions and drops outward ones. The radial integral uses rational upper sums, roots rounded outwards and an analytic positive tail. This calculation allows arbitrary independent replacement lifetimes. The fixed-conversion upper bounds exclude 43 radii on the compact profiles and nine on the extended profiles. At the respective refitted conversions they exclude 15 and zero. A loose upper bound containing an observation does not establish that a distribution attaining the observation exists. [Derivation and exact quadrature](upper_bound.py) · [Compact bounds](direction_limits.json) · [Extended bounds](radio_direction_limits.json)

For the compact profiles one can also vary both common conversions continuously. Write x for 14,214,000 solar masses divided by the ordinary mass per emitter and y for the stored-mass density divided by 16,051,000 solar masses per cubic kiloparsec. The independent A2142 aperture supplies an upper bound on y at each x under the measured-retention interval, gas clumping at most 1.69, widened gas and lensing errors, allowed displacement and a subtracted background. For x ≤ 1/16 the paired DDO 154 orbit requires xy ≥ 0.67301364 and the cluster allows xy ≤ 0.57986254. For x ≥ 64 the NGC 2841 pair requires y ≥ 0.12237732 and the cluster allows y ≤ 0.06727359. Fourteen contiguous subintervals cover the gap. On each one an orbital lower requirement exceeds the cluster upper allowance throughout. The dilute DDO 154 argument depends on its entire source lying well inside the orbit. Its direct radio image violates that premise. The continuum exclusion therefore applies to the compact source catalogue alone. [Interval certificate](joint_limits.json) · [Orbit and cluster calculation](common_scales.py)

There is also an obstruction independent of the choice of source population. With the registered ordinary force held fixed, its speed alone exceeds the measured upper limit at nine held radii (one in NGC 6946, two in NGC 5055, six in NGC 7331). For example, at 0.19 kpc in NGC 6946, even zero extra radial acceleration puts the ordinary speed 26.85 km/s above the upper limit. Any additional inward acceleration raises the discrepancy there. This statement is conditional on the adopted ordinary calibration and quoted speed errors. A locally outward pull from disk material or a change in the ordinary calibration has a different observable consequence. [Per-ring allowances](radio_scores.json) · [Finite signed-force implications](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/DirectionalSources.lean)

The local comparison still establishes a measurable, persistent overlap record on the enrolled apparatus. The astronomical test asks whether one specified conversion of those records into proper density, using an ordinary mass map, predicts the speed a distant observer infers. That conversion, the identification of the same regional stress in a common metric, and the independent astronomical emitter population remain physical obligations.

## Why the scale exclusion covers all positive conversions

At a receiver outside the compact source, a linear emitter cloud at distance \(d\) contributes a field proportional to \((1-3a_0/(4d))/d^2\). Integrating \(h(d)=\min(1,(a_0/d)^4)/4\) over the enclosed ball gives this expression by the spherical shell theorem. For \(d\ge 3a_0/2\) the field amplitude decreases and is convex. The mean at the two opposite receivers is largest for each annulus when its emitter lies at the extremal projected radius. The estimate retains the outward force in this linear comparison. To upper-bound the nonlinear force one must also allow for the outward field that saturation or repeated visits can remove.

For \(T\) appointments put \(U=\sum_i w_i h_i\), where \(w_i\) are ordinary emitter masses in units of the reference mass. A single persistent emitter has probability at least \(T h_i-\binom{T}{2}h_i^2\) of at least one report. Independent replacement can only raise it. The difference between \(TxU\) and the local paid probability is at most \(\binom{T}{2}x\sum_i w_i h_i^2+(T^2/2)x^2U^2\). The 23-site return clock gives \(\mathbb E T=L\) and \(\mathbb E T^2=L(2L^2+1)/3\). On every outward ray the distance \(r\) to the centre exceeds \(R\), and each source is within \(S<R\). Replace \(h_i^2\) by \(a_0^8/[16r^8(1-S/R)^8]\). The outward angular projection integrates to \(\pi\), and the remaining ray integral is bounded by \(\int_0^\infty(R^2+t^2)^{-4}dt=5\pi/(32R^7)\). Both loss terms are included in the dilute orbital upper bound.

At high emitter intensity, cap the inner stored fraction at one. Beyond \(H>S,R\), all single-emitter exposures on a shell lie within the factor \(((r+S)/(r-S))^4\) of one another. The common measured renewal law is increasing, concave and zero at zero, both before and after mixing over return times and Poisson arrivals. It limits the angular spread of the paid fraction to at most that factor minus one. A uniform shell gives zero force at both receivers. The residual exterior tidal weight is bounded by \(2R/(r-R)^3\), from the derivative of the inverse-square vector field along the receiver diameter. Multiplying this weight by the angular spread, which falls as \(S/r\), gives an integrable tail independent of intensity. The code permits an additional positive tail allowance. For the low-intensity cluster extension, concavity of the physical receipt probability gives \(F(x)\ge (x/x_0)F(x_0)\) below \(x_0=1/16\). Above 64 its monotonicity suffices. Each middle interval uses the highest orbital upper response and lowest cluster lower response over that interval. [Exact endpoint and interval calculations](common_scales.py)

## Reproduction

Run these commands beside this file to reconstruct the orbit scores and exact bounds from the saved inputs. The orbital and rational arithmetic replay uses the Python standard library.

```sh
python3 -B replay.py --source leroy
python3 -B replay.py --source radio
python3 -B replay.py --check directions --source leroy
python3 -B replay.py --check directions --source radio
python3 -B replay.py --check joint
```

From the research repository root the following regenerates both numerical instruments, including the source geometry. The radio acquisition additionally uses Astropy. In the extracted finite archive, pass `--cache observations/THINGS` to reconstruct all ten annular gas profiles from the included checksum-pinned survey images. Outside that archive an empty cache downloads the published images. The programs compare against the saved numbers by default.

```sh
export PYTHONPATH=code:. OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
pkg=model.candidate_laws.interval_echo_published_records.spherical_dust.source_population.coverage.release.confirmed_visits.extended_sources.disk_gravity
.venv/bin/python -B -m "$pkg.controls"
.venv/bin/python -B -m "$pkg.radio" --cache /tmp/oph-things-fits
for source in leroy radio; do
  for level in standard refined; do
    .venv/bin/python -B -m "$pkg.forecast" --source "$source" --resolution "$level"
  done
done
```
