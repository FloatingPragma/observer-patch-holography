# Which readings would challenge a receiver calibration?

## 2a · Observer measurements

Use the [plan](ENVELOPE_PLAN.md) and [booking](envelope_booking.json).
The [historical design](envelope_pilot.json) has SHA-256
`ac9f36d005e498e08489916e2dd6025a2072861ca99c2dd629a70dd32281be95`
for its design file. Conservative predicted margins for report and
home exceed 6.415 and 6.191 on Unison Spindle and 2.889 and 2.809
on Unison Loom. The preceding directions give less than 2.301 and
0.990, 0.946 and 0.345 respectively. Each qualifies on settings alone.
The final law has not been found.

Use implementation 61c168ac227067236aa657ad42e43158ef677d89 unchanged.
Fit each group from diagonal power with up to 48 Frank–Wolfe steps.
Search 128 equally spaced rates plus the fitted rate. Maximize the
other phase analytically and take the clipped least squares step.
Stop at residual norm at most 1e-12 or no positive step. With a
common forecast count, try one step and the common forecast atom,
keeping the closer fit. Store each fraction and both angles. Use
the whole joined residual, never a separate normalization per group.
Compare with the receiver projection at relative rank cutoff 1e-10.
A norm at most 1e-9 disables the direction.
Use 112-bit balls and eight initial cells, at most 4096 bisections
per group and direction. Target 0.00075 divided by group count
after normalization. Keep the whole interval at the limit.
Choose the higher lower predicted margin on each partition, projection
on ties. Keep all other scores descriptive. No tuning or replacement.

Use the ten conditional tests, threshold and numerical guard in the
plan. A reverse rejection suspends interpretation. The Collider uses
a separate generator for hand draws, with fixed reset on both answers
and repair independent of those draws. Interpret risk under independent
uniform draws as in the binary instrument model. The fixed pseudorandom
bookings give reproducible examples. They cannot establish independence.
Keep both panels disjoint and report missing or failed runs.

## 2b · Shared records

Generate both laws from the explicit list. Verify byte replay, both
seals and deliveries, common repair and field, and unique charged
appointments at homes 0 and 319. Rebuild both manifests separately
before analysis. Save all ten designs before scoring.

The first 48 candidates are unused in the search. No exclusions.
The scan covers upstream 948b64317, PR 1380 at fb21b5380, 97 retrieved
research tips, Collider manifests and prior accessible local bookings.
The sorted branch inventory has SHA-256
`37cbec0bc01ac36bef83077dadbaedca19bb3d8cd13fccd3b5f8b010800fb830`.
The candidates fit one unsigned 32-bit word and the CLI safe integer
domain. The 144 PCG64 state and increment pairs for seed, [seed,637]
and [seed,638] are distinct and disjoint from those for 3663 recorded
seed values in the scan. This check covers the searched material only.
Retain all attempts. Retry technical failures only at identical settings.
