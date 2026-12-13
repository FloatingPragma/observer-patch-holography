# Can an independent observer locate the charge through the field?

**Yes in a sequential measurement.** On Level 1, observer 0 and its neighbour 3 can distinguish a lower at 11, 10 or 13 with one signed electric reading. In the ideal calculation the three differences are −2/29, 0 and +2/29. The receiving seam shares no endpoint with the three participating holders. They use one face step after a separately stopped release.

[Source-derived actions](ACTION.md) · [Protocol](PLAN.md) · [Detector](receiver.py) · [Joint distributions](receiver.json) · [Independent Collider replay](collider.py)

## Which contacts can drive this comparison?

Use the [103 earlier paths](../repair_geometry/spheres.json) on complete Levels 1–4. For each, first restore the full enrolled field chart of the central component. The strict opening and the adjacent vacancy contact give two choices of signed unit electric input. Compare the field step before and after the same sharp increment, with the matching endpoint charges. The free field predicts the electric difference −KJ. At fixed area weights the two corresponding columns are independent exactly when the two-by-two principal submatrix of K has positive determinant. Indeed K is the Gram matrix of the weighted face responses. The null vectors agree.

| Level | Paths | Rank one | Rank two |
|---|---:|---:|---:|
| 1 | 4 | 1 | 3 |
| 2 | 7 | 1 | 6 |
| 3 | 22 | 7 | 15 |
| 4 | 70 | 14 | 56 |
| All | 103 | 23 | 80 |

[Direct taps](joint.py) · [Every measured matrix](joint.json). In 99 paths both taps are visible, in two only the strict one, and in two only the other. On 1–3–0, equal unit increments at 1–3 and 0–3 cancel in the field response because their columns are opposites. Rank one can distinguish several discrete inputs. It cannot recover two freely variable strengths.

## Two stages, one electrical calibration

Take the first rank-two entry on the smallest level. The 11–10 strict service has priority 32 and 10–13 has priority 33. In a fresh preparation 10 starts with a double. The other two start vacant. The archived sharp comparison found the lower at 10. For the new coherent trial keep both weak alternatives and the electric write of that same registered service. Either collar gives the same result. Allow the registered exchange for the specified number of matched records, keeping the exterior fixed. In another control replace the neutral upper with a vacancy at unchanged charge.

1. At the stop read the two signed link changes relative to the input before the opening. The resulting pair in order 10–11, 10–13 can be (3,0), (0,0) or (0,3). Conservation on that path gives these changes for the lower at 11, 10 or 13 respectively. All other labels at release have charge zero. Use a common compensating exterior and difference against the same background. Each input change has exactly the corresponding endpoint charge difference.
2. Use just that electric pair on the complete field instrument. No location is supplied to the receiver. Set the initial face difference to zero. Apply the registered field step once, holding the changed charges fixed. The linear difference subtracts the common background. Compare the final reading against the matched control with no increment, using the final outward difference at the smaller address.

The [two-pattern calibration](WEIGHTS.md) predicts K. Among the 98 seams disjoint from the three holders, choose the largest minimum spacing of the three predictions, taking the first tie in seam order. This uses no arrival frequencies. The resulting seam 0–3 gives

    E′(0,3) − E′_control(0,3) = (2/87) [J(10,13) − J(10,11)].

Observer 3 reads the opposite. Absolute error in this difference below 1/29 resolves the three readings. Parking the field gives zero for all three. The [new computation](receiver.py) evolves the material input independently of the earlier path calculation, asks the face instrument for the signal and decodes using only the three calibrated answers. The [Collider](collider.py) reproduces the three readings from the signed changes alone.

| Four matched release counts, then one field step | −2/29 | 0 | +2/29 |
|---|---:|---:|---:|
| Coherent opening | .431603 | .168206 | .400191 |
| Sharp launch at 10 | .620126 | .317150 | .062724 |
| Coherent opening with the neutral upper erased | .186898 | .267016 | .546086 |

Every distribution at the eight sampled stops agrees with direct terminal readings to 2 × 10⁻¹². The first and third preparations give the same three probabilities through count two. By four the negative reading alone distinguishes them at absolute probability error below .122 per arm. Thus the remote observer is also sensitive to a neutral neighbour through its influence on charge motion. The receiver cannot in general distinguish all neutral backgrounds.

**Scope.** The arm zero is a real outcome. No failed trials are removed. The clock alignment, stop, sharp electric read, handoff and complete chart are supplied. No face step occurs during the coherent release. This experiment derives the two responses and their composition. A continuous coupled evolution would also have to preserve alternative flux histories until a physical measurement distinguishes them. This is an instrument comparison on the archived wiring, with fresh material and field trials. It gives no SI distance, signal speed, binding threshold or intrinsic running of a coupling.

[Release, hashes and replay](README.md#units-and-replay). Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.receiver --mounted` after the action and weight checks.
