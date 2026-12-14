# Are two equal-count stations on one optical rim?

**The centre sees both returns after four counts. The crossing gives incidences of 60° at one end and 90° at the other under the local triangular convention.** This excludes a common spherical rim with those bearings, even if the clocks have different rates. A flat control at unequal radii fits the observations.

[Exact contrasts](rim_bearing.json) · [Replay](rim_bearing.py) · [Four-arm check](test_rim_bearing.py) · [Central reconstruction](front_ruler.md) · [Light survey of an annulus](../row_26/turning_light.md)

## 2a · Each station reads its own incoming signals

Repeat the [eight-station experiment](front_ruler.md) on the Level 3 chart, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. These are simulated follow-ups on archived contacts, with matter held. Keep the same free action, mirrors and supplied continuing records, one per field step. Observer 650's face 237 is the proposed centre.

Observers 676 and 697 send from faces 251 and 257. Each first uses a mirror at the centre, then a mirror at the other station on separate trials. For each setting compare the two signs of the .1 potential pulse with the mirror enabled and disabled. Take (on₊ − on₋ − off₊ + off₋)/.2. Include all outcomes on fresh terminal copies. Read the returning flux and the six oriented seam differences at the preceding count, neighbour potential minus local potential. Earlier contrasts vanish. Seam readers compare at the same release offset. In particular 699 reads the three edges between 236, 251 and 257, while 697 also has the edge between 232 and 257.

| Sender face | Mirror face | Nonzero first differences by neighbour | First flux | Count on sender |
|---|---|---|---:|---:|
| 251 | 237 | 236 gives 1/243 | 1/729 | 4 |
| 251 | 257 | 257 gives 1/3 | 1/9 | 2 |
| 257 | 237 | 236 and 232 each give 2/243 | 4/729 | 4 |
| 257 | 251 | 251 gives 1/3 | 1/9 | 2 |

The receipt lists each seam, both owners, adjacent face and orientation sign. Consecutive seams share an owner. At 251 the active openings toward 236 and 257 are adjacent. At 257 the consecutive openings toward 251, 236 and 232 put the crossing one and a half steps from the centre's bisector. Compare the radial and crossing bearings **within each aperture**. No azimuth zero is shared.

Place the six seams at equal turns of 60° as in the central calibration. The squared-amplitude direction and amplitude direction agree here because all active readings of any one front are equal. The crossing mirror changes potential on the receiving ring before the first on/off flux difference. A [free-step current](front_current.md) would need a separate mirror work calculation. Any identical positive weighting of equal inputs that gives zero weight to silent seams preserves these directions. This calibration is a hypothesis. In particular 251 has only five distinct neighbours, including two silent contacts with 248. The launch and receiver operations do not prove that a detector step subtends a physical 60°.

## 2b · An endpoint test before integrating rays

Try a transparent static spherical metric with lapse N and circumferential radius r. Require a reciprocal direct path for the two crossing trials, each centre signal to give its station's radial axis, and the detector angles to be full incidences in the ray plane. For a null ray with temporal constant E, angular momentum L and incidence θ from the inward radius, a stationary observer measures frequency E/N and transverse momentum |L|/r. Hence

    (r/N) sin θ = |L|/E.

A crossing which leaves a rim inward and next returns to it must have identical inward incidences when viewed from the two ends. This is required even before the [turning-ray inference](../row_26/turning_light.md). On the proposed calibration the ratio of **optical radii** (r/N)₂₅₇ / (r/N)₂₅₁ must be √3/2. Assigning equal radii fails. If the optical radius r/N has strictly positive outward derivative at the rim, a tangent there also cannot turn inside.

* A shared strictly increasing conversion of the two angular separations to physical incidences in [0°,90°] preserves their inequality. For a common step α the readings are α and 3α/2. The equality of sines at α = 72° uses a 108° direction, which points outside. Independent local scales can evade this test. For example 60° steps at 251 and 40° steps at 257 agree on the active sector if the other gaps may vary.
* At 10⁻⁸ absolute error per raw mean the contrast error δ is at most 2 × 10⁻⁷. For the amplitude direction the vector error is at most 6δ and the smallest resultant length is 1/243. For squared weights it is at most 2δ Σ|Xᵢ| + 6δ² for ideal readings Xᵢ. In both cases each direction errs by less than .000292 radians. Allow twice that for one incidence. The optical ratio lies between .8654 and .8667 under the fixed calibration. Restoring equality would need at least **14.96°** further error at one incidence. These are required resolutions, with no claim about sample size.

### A test without any step angle

Also place a mirror at face 255 of observer 689, which gives count four at the centre. At 251 both 257 and 255 return through the **same sole opening** toward 257. Their round trips take two and four records on that one clock. Give the nearer mirror gain 1/81 instead of one. Its entire six-component first contrast and subsequent first flux now equal the far mirror's, 1/243 through 257 and 1/729 on the home face. The return counts stay different.

If all three stations lie on one sphere, a fixed decoder of just these leading amplitudes assigns the same launch direction to both crossings. In a regular geometry the same starting event and null direction have one next intersection with that sphere. With prompt reciprocal reflection and unchanged sampling this would also give one return bin. **This fails even for a nonlinear decoder.** With unit gains alone the argument applies to a decoder of the normalized pattern. A wider waveform, a direction interval per opening, multiple paths, different launch points or unresolved delays can escape the test.

### Control at distinct radii

Place 237, 251, 257 and 255 at (0,0), (2,0), (1.5,√3/2) and (1,√3). Use .95 counts per unit length, prompt reciprocal mirrors and rounding only at final reception. All six pair bins fit. The crossing from 251 reaches its closest point at 257, reproducing the two angles. The path toward 255 goes straight through that point. The target station can change without changing the direction. This is a compatibility example for these four stations and their timing and bearing observations. It supplies no field amplitude law or fit to all eight stations.

The comparison leaves the radial placement, proper clocks, angular calibration and source dependence open. Equal first counts alone cannot supply the outer boundary, threshold sine or continuously sampled angle and time functions for an annular measurement.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.rim_bearing"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_rim_bearing"
~~~
