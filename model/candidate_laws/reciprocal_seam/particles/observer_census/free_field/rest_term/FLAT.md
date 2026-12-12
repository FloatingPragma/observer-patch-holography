# A direct comparison with no spatial variation

**In 7,008 Collider launches on 2,336 distinct faces, every spatially flat comparison gave μ = 0.** The uniform pulse independently gave a = 1/9 and the held third preparation agreed on every face. The reader recovered μ = 1/9 on every planted alternative, each of which reproduces the frequency of the associated two-face projection. [Exact receipt and examples](flat.json)

At face 38077, offsets 1360103509, 1360103511, 1360103510, 1360103516, 1360103519 and 1360103517 report around the loop in that order. They compare the central sequence 0, 1, 2 with the middle readings on faces 38070, 38076 and 38078. Those neighbours report 13, 4 and 1 in thirds of e. Their areas are 13, 4 and 1 hexagon units. Division yields exactly one everywhere. The planted alternative instead returns 17/9 at the third central reading, enough to distinguish the two.

**Test fixed before reading the patches.** For each distinct face participating in the two-face catalogue, let its endpoint observers report their outward electric differences in a consistent orientation. Add them around each face to get its circulation t. Compare these at matched local record counts 0, 1, 2 (declared c3). The center f asks the neighbours on the other side of each enrolled seam for their middle readings. A delivery of all of these readings to observer 0 is a separate question.

For area A equal to native corners over six, compute the measured residuals

    D = 2 t₁(f) − t₀(f) − t₂(f)
    S = Σ_g w_fg [t₁(f)/A_f − t₁(g)/A_g]

where w counts shared nonbridge seams. Fit D = a S + μ t₁(f). We work on the declared area-weighted face step under [c2 and c3](../../../../SPEC.md#declared-construction). This is a simulation on copies of the archived chart, with commissioned pulses. The reported Level 202 archive supplies the opening and enrollment. It contains no subsequent field traces for this test.

## How to prepare a distinguishable reading

Use the center and its distinct neighbours as a set R. Let C be signed seam-by-face incidence, L = CᵀC and L_R the principal block on R, retaining the diagonal contributions of sides leaving R. For any vector x on R, the form xᵀL_R x is the sum of squared differences along internal seams plus xᵢ² for every seam from i to the exterior. The center connects every face in R. At least one seam leaves R, checked separately for every center. Hence the form is positive definite.

Start with E₀ = 0 in the difference and a magnetic pulse supported on R. The [Collider](https://github.com/muellerberndt/large-defect-collider/blob/3740a9aac914fe63e5957b1ce56148138596e45b/docs/LSS/sphere-field.js) gives t₁ = L B₀/3 at the first drift. Set p = B₀/3. Prepare three copies.

1. Solve L_R p = A 1 on R with rational arithmetic. Verify from each measured seam that t₁(g)/A_g = 1 throughout R. Thus S = 0 and μ = D/t₁(f) directly. Every separate directional difference vanishes.
2. Take p = 1 on R. The center has t₁(f) = 0 and each neighbour has t₁(g) equal to its number of sides leaving R. At least one is positive. Then S < 0 and a = D/S.
3. Withhold a unit p on f alone. Both terms can now contribute. Predict the third central reading with both coefficients fixed.

The center needs t₁ throughout R and t₂ only on f. Since E₀ vanishes and all initial B outside R vanish, the first t throughout R uses only the incident seams in the patch. The second central drift needs only the first t in R. We can therefore discard the exterior beyond the star and give every exiting seam a separate clamped outer end just for this calculation. No boundary condition is needed past the initial preparation. This two-step guarantee does not apply to arbitrary nonzero E₀ or later local readings.

## An alternative that a single pattern misses

For a pure projected oscillation with known spatial eigenvalue λ, time observations alone determine aλ + μ. The declared step has a = 1/9, μ = 0. The alternative a = (λ−1)/(9λ), μ = 1/9 has exactly the same combination, hence all the same recurrence values given the same first two readings. Each λ has its own alternative. One such alternative cannot match both λ = 6 and λ = 7 simultaneously.

On each local patch, exercise that alternative independently of the Collider. Set the scalar amplitudes at records zero and one to 0 and p, then take the record-two scalar as (2−μ)p − a A⁻¹ L p. Return electric readings by taking signed differences of these scalar amplitudes across each seam. Use exactly the same detector for both experiments. A positive planted term should shift the flat ratio t₂(f)/t₁(f) from 2 to 17/9. This is a controlled alternative, with no claim that the registered release generates it.

## What a calibration error would imitate

Keep a = 1/9 but compare raw circulations across faces as though each one had area one. On the flat preparation, the incorrectly inferred (D − a S_raw)/t₁(f) is **positive on all 2,336 faces**, ranging from 14/9 to 20. At face 38077, the misreading is 14/3. These residuals are artefacts of the comparison. They do not fit even the held center-only pulse. At that pulse the central turn is positive and every immediate neighbour turn is negative. Since all these areas are at least one, S_raw ≥ S, so adding a positive rest term would overpredict D.

## Domain and precision

The flat pulse can suppress the projected oscillation itself when both faces have equal area-normalized circulation. The test identifies the local equation from additional preparations on the same channel. It assumes the two coefficients apply to those preparations and the held comparison. A response depending on the preparation or on more distant histories can evade that model. A zero μ excludes a nonzero common linear term for these measured controls under those hypotheses. Neither the stationary energy of an excitation nor the mass of a source follows from that exclusion.

Here the instrument returns exact rationals. With a uniform bound ε on a signed seam reading, the uncertainty in the measured t₁(f) is at most d_f ε, where d counts the contributing nonbridge sides. The bounds for D and S are respectively 4 d_f ε and ε Σ_g w_fg (d_f/A_f + d_g/A_g). At finite precision, propagate those intervals through the two-row simultaneous equations, including any nonzero spatial remainder at the flat setting. Refuse a determinant interval containing zero. No bound for an instrument with uncalibrated directions, areas or synchronization follows from this test.

## Reproduce

Run `python3 -B flat.py --verify` in this directory with Python 3.11+ and Node 22+. The [reader](flat.py) takes the patches from [extract.py](extract.py), checks the catalogue and run manifest, and executes the registered field engine in an adjacent Collider checkout. Override with `--archive DIR` for another observations root and `--collider DIR` for another checkout. Omit `--verify` to rewrite the [receipt](flat.json).

Use `20261203-electric-seams-v1`, run `level202-r7904`, SHA-256 of the manifest `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The digest of the uncompressed patch file fixes the observer identities. Repeated support faces are compared for identical contacts before the measurement. The reader checks that the oriented sums close at every owner. In the examples each row of `taps` gives the owner offset, slot and port, followed by the corresponding three fields for its neighbour. Read each entry of `edges` as the left and right local indices into `ids`, with −1 outside R. Local index 0 marks f. At records 0 and 2 only the central seams are requested. At record 1 all listed seams are used. The reader keeps a digest of the three launches for every named face and a complete flat reading for each example.
