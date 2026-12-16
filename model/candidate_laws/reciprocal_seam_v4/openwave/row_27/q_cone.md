# Can the Q field be both local and the whole source?

**Under point localization and one common light cone, the signed field response supplies at most .146522 nats per unit change in p.** The proposed first entropy has slope ln 2. This second test uses reciprocal signals instead of identifying a scalar optical metric. It does not determine whether the phase controls are local in the reconstructed spacetime.

[Pulse table](q_cone.json) · [Calculation](q_cone.py) · [Independent incidence and path checks](test_q_cone.py) · [Source](../row_26/q_profile.md) · [First law test](../row_26/q_radius.md)

## 2a · Which observers can signal to each other?

Use the [Q preparation](../row_26/q_release.md) and [phase control](../row_26/q_action.md) on Level 202 r3000, release `20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These follow-ups use the declared quantum brackets and displaced field means with matching covariances.

The nine faces with a nonzero energy slope have 40 distinct rim links. Each ordered pair of holders in the receipt identifies one station. On matched copies it applies exp(−isE) at its own release mark with s = ±1/6. Other stations compare signed electric means at the first continuing field record. Each comparison uses fresh copies. Deliver no information about the chosen sign to the readers until their readings have been recorded.

The response difference is twice the corresponding entry of CᵀA⁻¹C, where C is oriented face incidence and A is the diagonal face weight. It is independent of the initial displacements. We checked the first field write directly and reconstructed the table separately from incidence. Among pairs with **no common endpoint**, 111 have a response in both directions and 605 give zero. The smallest absolute nonzero difference is 2/5. Absolute mean error below 1/10 per sign separates the two groups with a 1/5 threshold. This is a design tolerance. A nonzero reply proves sensitivity in the specified experiment. A zero reply sets no lower distance bound.

## 2b · Bound ranges without synchronizing stations

Suppose those choices and readings are physically local to stationary stations with maximum footprint radius a. Assume one static distance with signal speed at most c over each comparison. Choose a common comparison frame in which τᵢ is the interval from station i's release to its readout. It can be inferred from local durations only with a clock transfer. Write tᵢ for the release event's coordinate time. On reciprocal trials the relative release offsets must be reproducible. For any responding pair,

    dᵢⱼ ≤ c(tⱼ + τⱼ − tᵢ) + 2a,
    dᵢⱼ ≤ c(tᵢ + τᵢ − tⱼ) + 2a.

The sum removes the unknown offset. Thus dᵢⱼ ≤ c max τ + 2a. Neither the record order nor this algebra determines max τ. If an electric phase addresses an extended bulk operation, or if the two experiments change the offsets, the point interpretation fails. This test assumes a common causal bound in the same distance used for the modular weight. In a curved chart an optical travel time need not bound proper distance this way without lapse bounds.

## What follows for a spherical region?

Use units cN throughout, where N is the duration used to convert field action to the proposed energy. Let t = max τ/N and now express a in these length units. The measured pairs connect every two stations within four steps. The bound on a path of k steps is k(t+2a). This is a triangle inequality on fixed distances. No observer is asked to relay four signals in one tick.

Test the same signed source as in the [radius calculation](../row_26/q_radius.md). Place each face's nonnegative normalized energy profile within distance b of its own rim sites. On a flat slice the same bound applies to their convex hulls, since distances between two convex combinations are bounded by the largest cross distance. Take a single sign per face for the derivative of energy with respect to p. Negative totals 32 and 34 in units 1/8748 balance positive total 66. The receipt pairs each gain to losses and lists maximum path lengths between the corresponding rims.

| Gaining face | Amount paired with face 0 | With face 1 | Longest paths from 0 and 1 |
| --- | ---: | ---: | --- |
| 2 | 2 | 0 | 3, 4 |
| 3 | 30 | 22 | 3, 3 |
| 6 | 0 | 2 | 4, 4 |
| 10 | 0 | 2 | 4, 4 |
| 12 | 0 | 4 | 3, 3 |
| 13 | 0 | 2 | 4, 4 |
| 14 | 0 | 2 | 4, 3 |

Sum the 1-Lipschitz weight differences over those pairs. Total path cost is 204. With the same transfer Z the necessary condition is

    965.060115… ≤ Z [204 (t + 2a) + 132 b].

At Z = 1 and a = b = 0 the permitted slope for t = 1 is 2π·204/8748. Matching ln 2 would require t ≥ 4.73068. At unit duration and a = 0 the sources would need b ≥ 5.76560. If both radii are equal, they would have to be at least 1.40937. None of those required extensions is a measurement of physical size. Independently localize the phase operation and the energy, or change the proposed source and predict the responses again. The calculation gives no absolute gravitational strength, lensing angle or clock shift.

Replay with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.q_cone` from the repository root.
