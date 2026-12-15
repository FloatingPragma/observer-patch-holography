# Does a common ordered price give reciprocal light transmission?

**Two preparations agree on every interior ordered-score histogram at release. A colour signal from 291 to 481 changes from below chance to above chance.** A comparison using eight directed signals rules out describing that change by reciprocal transmission and separate station gains, even with an arbitrary fixed correction for each direction.

[All contrasts](triangle_light.json) · [Calculation](triangle_light.py) · [Full colour replay](test_triangle_light.py) · [Two-contact detector](spatial_echo.md) · [Optical area test](six_beams.md)

## 2a · Holders, source and controls

Use the [six-holder chart](../row_26/six_radii.md) at Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number 288,291,290,481,483,480 from 0 through 5. Keep the charges positive and the exterior fixed. On fresh copies count local continuing writes including waits from the aligned release. B serves 01,23,45 and A serves 12,34, alternating. A turn is T=(I+i Swap)/(1+i) up to a common electric phase. The coherent preparations below are supplied for this follow-up.

Let u be a product of normalized alternating three-colour determinants on 024 and 135. At release on u, each adjacent pair has the uniform product distribution in every local basis. Put P=(I−Swap)/2. Group rows by holders 0,2,4 and columns by 1,3,5. Use the control

    D = [[ 1, 0,−1], [−1, 1, 0], [ 0,−1, 1]],
    w = Σ Dᵢⱼ P_(2i,2j+1) u,        input = (u+t w)/√(1+3t²).

Here w is orthogonal to u with squared norm 3. Compare t=0 and ±1/8. The signed combination describes the input only. There are no new long-range turns during release. These are comparisons at the launch cut, with no claim of stationarity under later visits.

On unprobed copies each interior holder can ask for the [ordered score](../row_26/exterior_balance.md) q=Pₐ+2Tₐ†P_b Tₐ on the triple centred there, where a is active first and b is the other incident link. On separate copies read adjacent odd rates p by common-basis matches. For either starting layer the readings are

| t | p₀₁, p₂₃, p₄₅ | p₁₂, p₃₄ | Mean q at each site 1 through 4 |
|---:|---:|---:|---:|
| 0 | 1/3 | 1/3 | 5/3 |
| −1/8 | 89/402 | 185/402 | 667/402 |
| +1/8 | 185/402 | 89/402 | 667/402 |

On real inputs the commutator part of q averages to zero, leaving the sum of the three pair odds. The full q **eigenvalue** histogram agrees between the two signs. The symmetric triple projector kills u since the two outer holders are antisymmetric. Its probability is therefore even in t. The two mixed eigenvalues have equal weights by complex conjugation. Normalization and the mean now fix the remaining alternating weight. The test compares all three nonconstant moments on the four eigenvalues. Individual pair prices, boundary scores and full joint records need not coincide.

## One direction reads the source with a second comparison

For each directed trial replace the sender's colour by a random one of the twelve rays in [four bases](../row_26/one_visit.py). Test the same ray at the receiver. For the blank use a uniform independent colour, averaging the detector as before. Let Cᵢⱼ = 3(tag pass − blank pass)/2. The blank pass is 1/3 and a negative C means a pass less frequent than chance. On the three sites 0,1,2 start each trial at the layer serving the first link towards the receiver. Use one write per link.

All four one-link contrasts are 1/2. For 0→2, B turns 23 while the tag crosses 01. For 2→0, A leaves 0 waiting. The [two-contact identity](spatial_echo.md#2a--a-travelling-tag-reads-the-ordered-score) gives

    C₀₂ = 1/8 + 3(⟨q₂⟩−p₂₃)/16,       C₂₀ = (1+3p₀₁)/8.

Thus the first signal plus a local price predicts the ordered mean. At t=0 the two contrasts are 3/8 and 1/4. The product C₀₁ C₁₂ C₂₀ divided by C₁₀ C₂₁ C₀₂ is 2/3 instead of the unit value of a reciprocal transfer with separate fixed transmitter and receiver gains. This triangle uses two different initial layers and needs gains independent of that choice. Its ratio changes from 223/423 to 319/375 between the signed preparations.

## 2b · A test with one common release and matched receiving clocks

Now launch **every** trial immediately before B. Use all directions between {0,1} and {2,3}. Read 1 and 2 at count two and 0 and 3 at count three, each independent of which opposite sender is used. These are the first eligible counts. Earlier tests on fresh copies give the blank rate. A sender may meet its other neighbour first. Keep that visit in the experiment.

| Directed contrast | −1/8 | 0 | +1/8 |
|---|---:|---:|---:|
| 1→3 | −81/17152 | 0 | 207/17152 |
| 3→1 | 423/1072 | 3/8 | 375/1072 |
| 2→0 | −343/4288 | −1/16 | −151/4288 |

The other five contrasts are positive throughout the table. Try Cᵢⱼ = sᵢ rⱼ dᵢⱼ Hᵢⱼ, with launch and receiver gains s,r allowed to vary across preparations, d an arbitrary fixed directed calibration and Hᵢⱼ=Hⱼᵢ a reciprocal transmission for that preparation. The ratio

    (C₀₂ C₁₃ C₃₀ C₂₁)/(C₂₀ C₃₁ C₀₃ C₁₂)

must stay constant. Each station enters once in each role on both sides and each unordered link occurs once on each side. The ratio is **positive at −1/8 and negative at +1/8**. Even signed gains cannot account for this. With absolute error .001 per raw pass including all calibration and preparation effects, each C error is at most .003. All eight signs on both arms are resolved since 81/17152 exceeds .003. This is a resolution requirement.

The receipt uses a single basis ray by common colour symmetry. It propagates the discarded sender answer as a spectator, with dyadic amplitudes before normalization. The independent test runs every ray, checks the ordered moments and verifies that a constructed reciprocal transfer with changing station gains passes. The experiment tests a proposed scalar transmission law on the matched reports. It leaves open path-dependent material interference, a time-dependent medium and an independent optical probe. It measures neither a frequency shift nor clock lapse, bearing change or bending by gravity.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.triangle_light"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_triangle_light"
~~~
