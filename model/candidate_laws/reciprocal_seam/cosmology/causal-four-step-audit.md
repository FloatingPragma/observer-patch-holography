# What the 19-event interval can tell us

The central observer’s preparation and its fourth productive commit enclose **19 events at nine stations**. The audit reconstructs the interval from both latest-flux Level 202 apertures at radii 3,000 and 7,904. The complete event set and all 38 direct comparisons match the earlier short-prefix export and the restriction of the larger causal-order export. The apertures contain the same preparation and are a boundary check, not independent trials.

The version counts are **1, 4, 9, 4, 1**. There are 81 comparable and 90 incomparable pairs when the endpoints are included. For an ordering-fraction comparison, exclude the endpoints, since those two events are comparable to everything by construction. The result is **46 of 136 pairs, or 33.82%**. There are **33 of 680** interior three-event chains and no four-event chain. Nine events on version two form an exact maximum antichain. Each half-diamond split at the central version-two event contains six events, including its tips. These are finite-order properties. Nothing establishes that these events uniformly sample physical spacetime volume.

## What happens if we change which comparisons count?

Recording every enrolled consultation produces the same interval and same 171 pair decisions here. So does retaining every supplier that could contribute a fresh report. Reversing which supplier gets exclusive credit for a tied report gives exactly the same central source sets at each version, but the interval loses three events and 17 comparable pairs. Even its open ordering fraction changes from 46/136 to 35/91. The released credit rule is unchanged. The alternate accounting makes clear why an event nominated by a provenance relation need not be a sample of physical causal volume.

## Which geometries fit?

If the observed comparisons are interpreted as the complete flat Lorentz order, the official 19-event relation cannot have just one spatial dimension. Four mutually incomparable version-one events are the witnesses. The three named later events each depend on a different pair comprising the centre and one neighbour. In flat 1+1 spacetime, along an antichain sorted by one light-cone coordinate, any event’s past cuts out a contiguous interval. No ordering of four events places the central event next to all three neighbours. The replay checks all 24 permutations. The reasoning concerns flat order representations of these comparisons, not general exclusion of a physical spacetime in which the detector missed some connections.

Flat 2+1 and genuinely nonplanar flat 3+1 both fit exactly. The audit checks the integer intervals for all 171 pairs in both placements. The placements give different physical predictions only after specifying how the chart’s directions, epoch and rulers could be recovered in an actual readout.

## A four-station measurement that could tell them apart

Take the centre and the three version-one neighbours on the **same calibrated spatial slice**. Obtain all six independent pair ranges on that slice, including the three neighbour-to-neighbour ranges. A trusted ranging protocol must distinguish immediate physical arrival from waiting and forwarding, and must be checked on held-out routes. No current journal justifies treating its version gaps as those ranges.

Denote these six distances by `d_ij`, with the centre indexed by zero. In a common flat Euclidean section the Gram matrix of the three centre-to-neighbour displacements is `G_ij = (d_0i² + d_0j² − d_ij²) / 2`. All measured pairs are required, so the test does not presuppose one neighbour’s elevation. A zero determinant is compatible with a plane. If the measured errors force a positive definite Gram matrix, a planar flat section cannot realize those six distances. That does not test general curved metrics without a model for curvature over the same region.

For the two supplied integer fixtures, the determinant is respectively **0** and **39,045,760,000** in assigned chart units to the sixth power. In the nonplanar fixture, exact principal minor bounds for `G − 479I` certify the smallest eigenvalue exceeds 479 squared chart units. Errors of magnitude at most ε in each squared range can change a diagonal entry by at most ε and an off-diagonal entry by at most 3ε/2. The maximum absolute row sum of the symmetric error matrix is therefore at most 4ε. A common absolute error below **119.75 squared chart units** is sufficient to retain a positive definite result in that fixture. This is an instrument-resolution target for the supplied placements, not a range or dimension detected in the current run. The order also allows arbitrarily small nonzero elevations. A result within a planar instrument’s error bars would bound nonplanarity, not establish that there is no third direction.

[Original coordinates and relative-motion controls](../observer_tests/causality/ORDER.md) · [Machine audit and manifest SHA-256 values](causal-four-step-audit.json)

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m model.candidate_laws.reciprocal_seam.cosmology.causal_four_step_audit "$archive" --verify
```
