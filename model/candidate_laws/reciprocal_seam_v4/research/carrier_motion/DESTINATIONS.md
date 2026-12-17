# Can four ranges predict a fifth across an extended three-dimensional grid?

**[Free exchange after preparation](MEETINGS.md)** tests whether another pair can detect the position through an interaction. The comparison at write seven distinguishes two source distributions with the same mean centre and different mean extent.

**Yes, for two matched colour reports.** Four reference pairs locate 11,778 returning destinations on Level 202. A second observer uses the two final electric signs to check the predicted range to a fifth pair. The destinations include a complete 7 × 8 × 7 grid. The coordinate that extends beyond the two layers of individual holders measures the extent of the pair.

[Spacetime paper, N.10](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=128) · [Local identities](Destinations.lean) · [Sighting and electric reports](destinations.json.gz) · [Reconstruction](destinations.py) · [Results](destinations.json) · [Independent tests](test_destinations.py)

## 2a · Which observers write which records?

Use release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202 and manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [16,608-holder survey](slice.json) supplies the mutual contacts and local settings. The [calibration](ENDS.md) supplies each end's unit range from the rank-three slow band. This follow-up uses the [booked transfers](ALIGNED.md#2b--distances-directions-and-motion) on **fresh preparations**. Keep the free weak tags in the other experiment separate.

Launch identical colour singles at 1597152270 and 1597158414 with other sites vacant. Exchange both into vacant neighbours on disjoint links. Compare the signed responses of the ends in the polarization frame. Their scalar product is one on U,V and c = 1/√5 on W. Require that the two scalar products belong to the same class. The Collider uses .75 as the dividing value, over .24 from either class. This reproduces the earlier matching by averaged length. Matching individual lengths alone would accept every move since all three are one.

Each local observer writes once in a matched comparison under [c3 and c6](../../../reciprocal_seam/SPEC.md#declared-construction). Bookings and the correspondence between continuing records from launch are supplied. The clock reading counts those writes. This test uses no receipt index from observer 0 as an elapsed time, and assigns no duration in seconds.

* Observer 0 at 1597151118 reads the two presences at a stop. One local end of each comparison sets its directions.
* Observer 1597151106 uses the opposite end. It starts with the launch and updates the first and second moments from the signed electric differences against a parked copy before the face update. For any site reading f, the change of its mean over the pair is the sum of −ΔEᵢⱼ(fⱼ−fᵢ)/2 over the two transfers. The transverse standard deviation gives the half-separation. A second detector below needs only the final signed reports.

The [receipt](destinations.json.gz) retains one shortest sequence for each of 22,298 possible stops including launch. Row zero is home for this trial. Each following row contains the preceding row number, the two terminal sightings, and two reports giving the lower and higher offsets and their opposite electric changes. Reuse of a common trial prefix compresses the file. Rows need not be consecutive in any observer's history. Reversing the order of the disjoint operations gives identical reports. An independent enumeration using the [averaged ranges](aligned.py) recovers every destination and shortest count. No visited holder reaches the edge of the window by write 32.

## 2b · How many positions can they distinguish?

For one signal write i,j,k for the signed numbers of crossings in the three classes. A return to the initial type in at most 2s writes gives i+j+k = 0 and |i|+|j|+|k| ≤ 2s. Each count then lies between −s and s. At fixed i there are 2s+1−|i| choices for j. The third count is fixed. The [one-to-one addresses](ALIGNED.md) give at most 1+3s(s+1) sites, even with all available contacts. This bound assumes one position per site. It applies independently of the range detector.

| Matched writes at most | One signal, upper bound | Pairs reached | Largest pair range squared in units of b² |
|---:|---:|---:|---:|
| 8 | 61 | 73 | 44 |
| 16 | 217 | 947 | 200 |
| 24 | 469 | 4,324 | 470 |
| 32 | 817 | 11,778 | 784 |

The table counts returns to the starting type. Each paired write uses two transfers. The entries count alternative destinations from one launch. Simultaneous occupancy of the grid would be a much stronger claim. Its 392 entries use 196 different holders.

Set p = i+j, t = i−j, h = i+j+k and b = √((1+c)/2). In axes along U+V−2W, U−V, U+V+W, the separate ranges give one signal coordinates X = √3 b(p−2h/3), T = bt and N = Hh with H = √((1−2c)/3). The matching rule preserves equality of p,h between the two signals. Sort their transverse counts t₁ < t₂. Write y = (t₁+t₂)/2 and z = (t₂−t₁)/2. The pair comparison takes the smaller mean squared range over the two assignments. Pairing in sorted order minimizes it.

For arbitrary stops the four readings are (X,by,N,bz). The neighbour's frame reverses the first three and adds (−2b/√3,0,H,0). The common W step fixes the origin shift and the outward directions fix the signs. Positions, steps, and changes per matched write since launch agree to within 10⁻¹⁰. This includes the intervening odd stops where N changes. **Compare returning stops only** to get the three-dimensional squared range

    D² = b² [3(Δp)² + (Δy)² + (Δz)²].

At fixed p the changes in y,z have the same parity. The minimum separation is at least √2 b. All returning positions lie within 28b of launch. In a flat plane, disjoint disks of radius b/√2 around those positions would fit inside a disk of radius 28b+b/√2. Their number would be at most (1+28√2)² < 1,649. This excludes a plane with the same distances, even before using the individual directions.

The array (p,y,z) = 2(l,m,n) contains every integer triple with −1 ≤ l ≤ 5, −5 ≤ m ≤ 2 and 11 ≤ n ≤ 17. Each index therefore spans at least six steps. We selected these bounds and the references below after inspecting coverage. The [array of trial indices](destinations.json) is ordered by l, then m, then n.

## 2b · Prediction from four references

| Reference | Holder offsets | Grid indices |
|---|---|---|
| Launch | 1597152270 and 1597158414 | 0, 0, 16 |
| Axial | 1597152313 and 1597158457 | 1, 0, 16 |
| Transverse centre | 1597152268 and 1597158412 | 0, 1, 16 |
| Extent | 1597149446 and 1597158412 | 0, 0, 17 |
| Check | 1597150754 and 1597158445 | 2, 2, 13 |

The six inter-reference ranges of the first four give three perpendicular steps with lengths dⱼ = 2√3 b, 2b, 2b. With squared ranges R₀ and Rⱼ, the corresponding signed coordinate from launch is (R₀−Rⱼ+dⱼ²)/(2dⱼ). The calculation uses both assignments of the endpoint sightings. It recovers every returning position from the four columns alone to within 10⁻¹⁰. The distinct positions thus have a minimum separation much larger than the numerical error. These are computed, calibrated readings. No detector noise level is inferred for a laboratory.

Locate the check pair by the same four ranges. Predict its squared distance to every other returning stop. Observer 1597151106 independently reads the two arrivals from the positive ends of the last electric changes, compares both assignments with the fixed check pair and keeps the smaller mean square. Launch is known. The maximum discrepancy is below 4 × 10⁻¹¹. This is a retrospective consistency test with the fifth column excluded from reconstruction.

| Write six | Launch | Axial | Centre | Extent | Predicted and recorded check |
|---|---:|---:|---:|---:|---:|
| Report 42 at (−1,−1,17) | 20 | 56 | 32 | 16 | 208 |
| Report 34 at (−1,−1,15) | 20 | 56 | 32 | 32 | 160 |

These are squared distances divided by b². The first three columns alone give the same answer. Substituting the last electric increments of report 34 for those of report 42 changes the check to 160 with the sightings untouched. Flipping one arrival sign in the full trial also breaks agreement.

**Does the position localize a particle?** Reports 7530 and 7656 both take 24 writes and have squared range 200b². Holder 1597158414 reads a colour in the first and a vacancy in the second. Equal range from launch does not determine presence at a single launch holder. Two transverse locations Y−Z and Y+Z encode precisely the same information as centre Y and extent Z. The enlarged set of destinations makes a three-dimensional range description useful. A planar pair with an internal extent makes identical predictions for these tests. The unresolved comparison is a local interaction of independently prepared probes whose response follows their three-dimensional separation even when their individual supports differ.

## Replay

From the research repository root the first command checks the Collider receipt against the adjacent checkout. The other commands use the local deposit. Its uncompressed SHA-256 is `94416f5cc68c319487adf94c62b5aef9ae00681a1d0d31408e30fa0f15ccc48b`.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/destinations.py --verify
.venv/bin/python -B -m "$m.destinations"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_destinations"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/Destinations.lean)
```
