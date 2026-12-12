# Can two neighbouring loops cancel the unknown charge reference?

**Retrospective design.** During an exploratory reading of the [Collider
catalogue](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/2493645-2493646/0)
we saw 21 balanced comparisons, the counts by sign and examples of the
seeded product assignments. The first exploration used initial charge
columns for orientation. A check with the independent material seed gave
the same selection. This plan precedes the standalone analysis and its
controls. Its held records test an inference on known data. They are no
blind trial.

## Inputs

Use [the published pair table](../../../particles/observer_census/free_field/README.md)
from RER `f1d24c87d955c58f1abef1008c2cb93e39fc4032`, present at design
head `38244f3ca15fb9abefd41613c73a701a5853f5c3`. It matches the Collider
`docs/LSS/data/observer-readings/pairs.json` at
`df6d13f075624d2c34acbf473c9d5d1cc1403059`. Use release
`20261203-electric-seams-v1`, run `level202-r7904`, seed 2026120202,
shot 0. Check these SHA-256 digests and the two producer pins in the run.

| File | SHA-256 |
| --- | --- |
| runs/manifest.json | `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a` |
| runs/level202-r7904/manifest.json | `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` |
| runs/level202-r7904/material/electric-summary.json | `90c8cb434081abdc54818e668dcb23976aabc9f082659ccf99202acd6d6f6e45` |
| particles/observer_census/free_field/spectrum.json | `d8097759aa1bf483fa4456f5a8fd7c0c9b46be77003e043309cfbe10d97dc6e4` |
| particles/observer_census/free_field/pairs.json | `125d56dee6c3216d0021f3caac308724f509a2ec427c44f0d078a1df7d0c994b` |

## Selection and comparison

Each observer has its signed primary opening on an enrolled seam. The
archive gives one orientation after the endpoint checks. Use every pair
in the one- and two-face support search. These are **face** IDs on the
named chart. A footprint ID labels a different entry. Compute an opening
score as the supplied integer-weighted sum of the actual seam changes.
No receipt says a field detector or observer 0 directly read this sum.

1. Sort by the two face IDs. Take only seam endpoints, material strict
   flags and geometry weights. Reproduce each strict initial load by the
   material generator and check a vacancy opposite a double. For the
   outward change at the former vacancy, multiply the listed coefficient
   by +1 when the listed first endpoint was empty and −1 otherwise. Select
   every nonempty strict support where those coefficients sum to zero.
   Verify that each has one +1 and one −1 and that no strict endpoints
   repeat across the selection. Do this before using any sharp outcome,
   electric change, replay witness or charge table.
2. Reproduce the product at each former vacancy by the separate electric
   ticket hash before charge lookup. Call the two real responses relative
   to a vacancy u and l for products 4 and 5. For each selected support
   compute the difference of product-5 indicators at the + and − terms.
   The score should equal this difference times the common gap l−u.
3. Calibrate that signed gap on the first unlike assignment in sorted
   order. Keep every other assignment out of calibration. Predict each
   other score including all zeros. Separately unmask just the former
   vacancy reading on the + side of the calibration pair to set the
   absolute reference. Predict both constituent readings of every held
   pair. Report the two tests separately. All assignments refer to one
   opening. No later comparison is required.
4. Enumerate all four product assignments per pair. Cross-check the
   table's local score witnesses from their own seeds. Those witnesses
   describe possible replays on each support separately. Do not pool
   them as additional archived draws.

## Failing and indistinguishable alternatives

Use the same assignments throughout. Equal shares and a half-sized gap
at fixed total should miss the nonzero scores. Reversing assignments
should reverse them. Adding half a raw gap in common to both responses
should preserve every score while changing both local readings. Compare
the cancellation with a sum on the same two contacts, which should move
under that shift. Test selection after masking the openings and test a
corrupted held reading. These are analytic controls on the inference.

**Scope.** Only a comparison that excludes separated halves relative to
the calibrated parent and explains why that response is selected can
finish OW-01. The sharp writer already contains an electric assignment.
No change to grade, forecast or filing follows from this check.
