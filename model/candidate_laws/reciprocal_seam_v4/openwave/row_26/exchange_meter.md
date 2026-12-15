# Four joint readings recover the earlier exchange action

**2a · What the six observers can infer.** After two uninterrupted sweeps,
four pairs compare how often both homes reported a lower (L). Those four
frequencies, relative to an intact control, recover the excess first-sweep
exchange action at **each of the five contacts** and their sum. Across
115,792 active groups in each of two calibrated fields, the largest
numerical error allowance is below **0.00226 radians** for each estimate
if every subtracted frequency is accurate to \(10^{-5}\).

[Calculation](exchange_meter.py) · [Coverage and input hashes](exchange_meter.json)
· [Three-home alternative](face_meter.md)

## Preparation and reading

Use the [registered trees](member_price.md) of Level 202 campaign
`20261213-v4-r13952-01`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The archive fixes homes, labels and contact priorities. The two sweeps
are simulated v4 follow-ups. Supply the incoming field \(f=0\) or \(-1\),
the same fixed exterior, and fresh copies with three L labels in their
registered positions. Replace one of the three neutral uppers by a vacancy,
allowing any coherent superposition or mixture of the three placements.
The intact control retains all three uppers.

1. Match local counts from release, including waits. Each sweep visits
   each contact once in its registered order. Leave no pointer at the
   sweep boundary. [Copying even just the L word there](test_member_reference.py)
   can erase the second-sweep signal.
2. At the second sweep's end, report the L bits on all attempts.
   For each selected pair take its joint LL frequency minus the corresponding
   intact frequency at the **same field**. These four pairs can share homes.
3. From the repository root, obtain the calibration with
   `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.exchange_meter --group 4076866754 --field -1`.
   The indices in `readers.short` select pairs from the 15 lexicographically
   ordered combinations of offsets 0 through 5 into `homes`. Multiply the
   four differences by `contacts.short.weights` for the actions in
   `order`, or by `readers.short.weights` for the separately calibrated sum.

For that group and field, the launch \((1+2i,-1,i)/\sqrt7\) in
`neutral_homes` order gives differences about
\((.005828,-.015859,.011050,.039747)\) on 04, 12, 35, 45.
The inferred excesses on 23, 45, 14, 01, 24 are
\((0,0,.112192,0,.252423)\) radians. [Independent native releases](test_face_meter.py)
use distinct intact and vacancy sectors on three groups in both fields.
The recovered actions agree with the direct exchange readings within
\(10^{-9}\) radians on these numerical probes.

## Why it works and where it stops

Immediately before contact \(j\) the exchange term is
\((\pi/4)(I-S_j)\) for swap \(S_j\). Retain electric evolution throughout.
Pull this term and each final detector effect back to the three launch
columns and subtract its intact mean times the identity. The uniform
vacancy superposition reproduces the intact baseline because every swap
permutes the three possible marks on the neutral labels, with unchanged
electric phase. The contrasts annihilate that uniform direction. A
Hermitian response on its two-dimensional complement has four real
components. [PriceReadout.lean](PriceReadout.lean) proves the corresponding
scalar reconstruction given a null uniform vector. Which four terminal
reports actually suffice is a separate numerical check.

For each ordered pattern and field, pivoted QR selects four detector
columns without the prices. Real least squares retains singular values
above \(10^{-9}\). For contact or sum \(K\), detector effects \(F_i\) and
weights \(w_i\), the bound for any allowed launch is
\(\|K-\sum_i w_i F_i\|_F+10^{-5}\sum_i|w_i|\).
This uses the full complex responses and an exact apparatus model.
Include uncertainty in both frequencies in the subtraction budget.

| Terminal comparisons | Active groups with total error bound below 0.01 rad in both fields |
|---|---:|
| Six individual L frequencies | 89,152 |
| Zero and two L counts per strict pair | 70,234 |
| Six second moments of the three signed within-pair differences | 115,285 |
| All 20 placements of the three L labels | 115,792 |
| Four selected placements | 115,792 |
| All 15 joint LL frequencies | 115,792 |
| Four selected joint LL frequencies | 115,792 |

The last four readers also pass for all five contacts individually.
The survey covers 1,040 ordered patterns across 115,986 closed six-home
trees. In the remaining 194 groups each quiet bridge sees L–L before
either incident strict exchange. The first-sweep excess vanishes even
though later charge reports can differ. The coverage uses a separate
calibration per field. It establishes neither a universal choice of four
pairs nor an absolute energy zero, rest mass or gravitational coupling.
