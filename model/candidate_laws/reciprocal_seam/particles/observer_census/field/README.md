# Which field signals can two listeners miss at Level 202?

Two pairs of neighbours on the released radius-3,000 chart report a change even though none of the four appears in that cut's formation or receiver index. At the first pair the reading first changes by −1/27 at sample 2. The second pair sees +1/243 at sample 3. The unit is e/3 and the peer reports the opposite change. We reproduced all 6,002 archived pairs of outward readings, including the opening sample. Their earliest changes both come from the contribution of [formation 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251) under this chart's field rule.

**Two possible field patterns are invisible at those receivers, even if they listen indefinitely.** In the Collider, two other pairs detected both in separate controlled trials. Neither invisible pattern occurs in the deposited opening. This finding concerns the reach of a detector. It gives no new spontaneous particle.

[Design and controls](DESIGN.md) · [Per-seam observations, controls and ranks](readings.json) · [Collider replay](replay.mjs) · [Independent recurrence and comparison](detector.py) · [Simultaneous readout](panel.py)

## What observers compare

Release `20261203-electric-seams-v1`, [level202-r3000](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json), manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. This separate instrument parks the primary sharp preparation, seed 2026120202, shot 0, and advances only the 27 intact enrolled hexagons on its radius-10 aperture. Exterior face currents are closed off. The initial magnetic field is zero. The opening electric values are the archived primary changes used as the initial field of this experiment. No absolute incoming field before formation is inferred.

Each name below is the native offset from the address base in the receipt. The first owner subtracts its preceding outward reading from its current one. The second owner uses the same sample numbers and reverses its own sign. Opposite readings of one seam are two views of a common record, so copying them adds no independent statistical trial. A field sample counts a comparison on this instrument. No conversion to observer 0's central journal or to elapsed physical time enters the test.

| Detector | First owner → peer | First change in parked run | Source of readings |
| --- | --- | --- | --- |
| Near | 1597173408 → 1597173411 | −1/27 at 2 | Recorded and replayed |
| Far | 1597173328 → 1597173456 | +1/243 at 3 | Recorded and replayed |
| Isolated | 1597173337 → 1597173339 | Remains constant | New Collider replay |
| Connected | 1597173384 → 1597173432 | +1/2187 at 4 | New Collider replay |

The Collider read both directions of every one of 193 seams at 164 owners for the opening and 52 steps. The labels Near and Far distinguish the two archived pairs by order of first arrival. An independently coded integer recurrence checked every increment in this replay and continued the two archived traces exactly through sample 3,000. We selected seams before joining the authenticated catalogue's station routes, detailed formation rows and additional stations. None of these four detector pairs has an endpoint in those indexes. The two additional pairs were chosen from the chart geometry for sensitivity.

## Count the signals separately from their sources

- 116 seams change. Each has changed by sample 6 in the replay. Of these, 112 are outside strict formation seams, 97 have no formed endpoint and 96 have no endpoint listed even as a booked receiver. All 96 are included in the 97.
- There are **65 different nonconstant increment histories up to overall sign** on this preparation. Two histories count together only when their increments agree at every comparison after one fixed sign choice. There is no normalization by amplitude or temporal shift. The count describes waveforms, with no species or mass assigned.
- Six strict seams are present. Two opened at zero transfer. One of those later changes. Four have nonzero opening values and all four match the strict catalogue. With no further source, linear superposition of the four values reproduces the whole changing record. Three contribute to the changing signals. The fourth has no active face in this aperture and makes only a static contribution.

The following decomposition uses one opening seam at a time in the linear equations. These are computed contributions to the same observed replay. Keeping just that seam is a mathematical decomposition with no claim of preparing an isolated material source.

| Footprint at radius 3,000 | First contribution to Near | First contribution to Far |
| --- | --- | --- |
| 30004791520145 | None | None |
| 30004791520251 | −1/27 at 2 | +1/243 at 3 |
| 30004791520387 | −1/2187 at 4 | +1/19683 at 5 |
| 30004791520424 | −2/4782969 at 8 | +2/43046721 at 9 |

The map from these four opening amplitudes to the archived increment traces has rank three. Attribution uses the restriction to these candidate opening seams plus the declared chart. Other initial preparations can share the same two traces. A missed receiver signal and an unlisted source are different claims.

## Finite test of completeness

Write C for the signed seam-by-face incidence matrix in the chart order and S = CᵀC. The [registered step](../../../SPEC.md#electric-seams) updates B by subtracting CᵀE/3 and then E by adding C times the new B divided by three. With qₙ = 9ⁿ Bₙ/3 the two equations give

```
9ⁿ(Eₙ − Eₙ₋₁) = C qₙ
q₁ = 9 q₀ − Cᵀ E₀
qₙ₊₁ = (18 I − S) qₙ − 81 qₙ₋₁ .
```

C has rank 27, checked by nonsingularity of S. Thus all q₁ are possible in the linear calibration class. When the opening B is zero, successive qₙ come from monic polynomials of degrees 0, 1, … in 18 I − S applied to q₁. The first 27 suffice for comparing any two seam histories up to a fixed sign. By Cayley–Hamilton all later polynomials lie in this span. This proves the all-sample grouping above. A seam that belongs to no enrolled face stays fixed. The six seams of isolated face 2 also stay fixed here because its starting circulation and magnetic reading vanish. All other seams were observed to change.

The two particular face vectors z below are exact eigenvectors of S, numbering from zero in the archived chart. Both rows of C at Near and Far annihilate both vectors. The recurrence therefore keeps their entire contribution invisible at Near and Far. The opening q₁ of the released preparation is orthogonal to both. The old readings alone could never have verified this absence.

| Added electric pattern | Eigenvalue | Replacement detector | First increment contrast for +Cz | For −Cz |
| --- | ---: | --- | ---: | ---: |
| z = face 2 | 6 | Isolated | −2/3 | +2/3 |
| z = face 3 − face 5 − face 8 + face 13 | 7 | Connected | +7/9 | −7/9 |

Each calibration adds a closed, divergence-free pattern to the opening electric field. Every owner's net change vanishes. The Collider returned the predicted sign and magnitude after subtracting the parked measurement. The other replacement and both original listeners gave exactly zero contrast at every measured step. The blank and frozen controls stayed constant, and a corrupted peer sign failed comparison. These controls change the preparation. The second pattern lies on the connected part of the chart and cancels by sign.

Stacking the predicted increment rows over comparison numbers gives the following **exact rational ranks**. The number of samples counts increments after opening.

| Allowed opening | Unknown dynamic coefficients | Simulated increment samples per seam | Near and Far | Isolated and Connected | Replacements one step earlier |
| --- | ---: | ---: | ---: | ---: | ---: |
| B fixed to zero | 27 | 26 | 25 | 27 | 26 |
| Arbitrary B | 54 | 52 | 50 | 54 | 53 |

The rank lower bounds and the two hidden vectors account for every lost direction. For arbitrary B either initial vector can contain them. The two replacement readings reconstruct q₀ and q₁ exactly on the replay. No single fixed seam can detect both hidden vectors because the supports of the two Cz are disjoint. These two listeners therefore suffice and are minimal for all **changing** electric histories on this fixed aperture in exact arithmetic.

An unknown static electric contribution requires additional opening readings. The kernel of Cᵀ has dimension 193 − 27 = 166. Such offsets persist unchanged. Any fixed set of individual seams needs at least 166 members to distinguish all of them. We selected 166 including the two replacements, leaving 27 omitted rows of C linearly independent. After recovering q₀ and q₁, the equation CᵀE₀ = 9q₀ − q₁ recovers the remaining 27 initial readings. All were checked against the opening. This larger calibration class allows arbitrary linear field preparations.

## A direct alternative with bounded error

An exact long-record inverse can be sensitive to rounding. A separate panel takes 27 simultaneous seam increments per appointment, selected by following faces from the closed exterior. Each new reading introduces one unknown face coefficient. The resulting integer submatrix has determinant ±1. Its inverse, multiplied by C, predicts all 193 increments directly. The largest absolute row sum is four. If every increment has absolute error at most ε, the reconstruction error anywhere is at most 4ε. If each raw electric reading has error ε, use 8ε instead. A worst-sign perturbation attains the first bound. The panel reproduced all 10,036 replay increments. This error estimate covers readout error on the specified chart. Exact resolution is assumed for the two-listener result.

## Reproduce

Use Node 22 or later, Python 3.11 or later with NumPy, SymPy and cryptography, and an adjacent [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/1c724992895ff8009c1926ba991090cf89e76334). Run from this directory with the release mounted as in the [run guide](../../../RUNS.md#local-data-and-collider).

```sh
python3 -B detector.py --verify
```

Use `--archive DIR` for a different observations directory and `--collider DIR` for a different checkout. The program checks the run, chart, index, trace, Collider module and signed catalogue before accepting the receipt. Edge indices and history groups in the receipt are local to this chart. Group zero means constant. A missing first change is recorded as null.

The bound applies to this specific parked field step. Opening the exterior, applying new source currents, changing the preparation or coupling the detector back to matter requires a separate claim. No count is extrapolated to the full Level 202 slice.
