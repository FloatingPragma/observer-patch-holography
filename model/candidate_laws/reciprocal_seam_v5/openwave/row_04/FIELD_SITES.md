# Twelve paths with separately resolved positions

**OW-04 · 2b.** In each of four Holographic world charts, the seven
receivers can locate all 38 active homes and 40 exterior barriers
without merging any of their positions. **2a.** Separate terminal
load and electric reports identify one distinct charge on each complete
path. These are starting conditions for a release test. The archive
by itself gives no later survival frequency.

[Records](field_sites.json) · [Reader](field_sites.py) ·
[Checks](test_field_sites.py) · [World reconstruction](../world/README.md) ·
[Collider method](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v5/WORLD.md#2a-and-2b--spatially-isolated-responses)

## What the holders know

Take case 0. At observer 0 the three origins 1512738930, 1512738942
and 1512738943 arrive at local counts 8008, 8007 and 8006. Their
original projected positions are (−9407, −4284, −4284),
(−9407, −4283, −4283) and (−9405, −4282, −4282).
All three give a single and unchanged charge through their three
primary services. The first has charge +1 in thirds. The others
are neutral. The internal links read zero. The middle holder sees
8943 before 8930, with service ranks 19 and 22. The five enrolled
exits end at doubles. Thus the entire connected component after
excluding residual doubles is available under the
[finite release rule](../../SPEC.md#release-and-detection).
No enrolled exit to a vacancy or single is omitted.

The other cases use the same checks of the final reports. Eleven
paths have three positions, case 2 has five. A neutral background
fixes stock 4, a negative one stock 5. The positive tag can have any
of three colours. With only one positive its colour need never be read.

| Tag, background in thirds | Zero-based cases |
|---|---|
| +1, 0 | 0, 2, 3, 4, 5, 6, 9 |
| +1, −3 | 1, 7, 8 |
| −3, 0 | 10 |
| 0, −3 | 11 |

Each internal link has zero signed change from the opening electric
reference. On exterior services check opposite currents and reversed
load pairs at the same service. A continuing trial must still activate
the tree and hold its exterior. Its clock counts matched further
visits, including waits. Opening counts locate the reports. Neither
opening counts nor service ranks time the later motion.

## Selection and limits

The retrospective screen used the Collider team's compact two-ring
extract around 896,813 spatially isolated three-service matches.
It retained components whose entire active membership was covered by
the 2,573,478 homes with neighbour lists in that extract. It required
a terminal single tag on identical neutral or negative singles, at
least three positions, every enrolled exit a witnessed double and
unique positions for the whole component **including** those doubles.
No subsequent release readings entered this selection. The deposited
records test these twelve cases individually. They do not measure
abundance or establish exhaustion of the full survey.

In each chart seven paths span a plane, five a line. Even pooling
their displacements gives rank two. In the chart order of the
[reader](../world/frames.py), ΔY equals ΔZ on the ordinary axes
and twice ΔZ on the doubled axes. Switching receiver translates the
coordinates. This is movement that can be distinguished in a
three-coordinate reconstruction, with no test here of motion along
a third independent direction, physical length or proper time.

## Verification

Use Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [seven-receiver join](../../research/holography/receivers/stream.py)
and the independent sorted isolation index have digests in the extract.
`ids`, `matched` and `isolated_idx` are zero-based material, join
and isolation offsets. `opening` contains the packed receiver record,
`t` the seven first counts, `xyz` four projections at observer 0.
`material` holds all three raw neighbour names and the first 14 row
bytes. The zero peer at 1514104172 marks an unenrolled slot. The
electric sentinel −128 denotes an unserved contact. The `ext` records
cover the boundary, without following the other links of the doubles.

The mounted check compared these 78 indexed rows, neighbours, electric
bytes and joined openings against the pinned run. It verified membership
in the supplied intersection of 2,486,794 four-chart singletons from
152,773,440 shared openings. An independent full pass counted every
selected triple against the hashed join without consulting the index.
All 78 positions occurred exactly once in each chart. A second name at
the same position fails this test. The checkout alone verifies the 78
records against each other. The full pass needs the matched file.

From the repository root, the first two commands use the checkout alone.
The third uses an adjacent Collider checkout and its
[World reader](../world/verify_ldc.mjs). It verified 2,184 inversions
and 15,288 counts, with no selected names in the sparse display sample.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.field_sites"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_field_sites"
python -B -m "$p.field_sites" --ldc | node model/candidate_laws/reciprocal_seam_v5/openwave/world/verify_ldc.mjs
~~~

Optional larger inputs can be supplied independently.

~~~sh
python -B -m "$p.field_sites" --archive "$LEVEL202_FOLDER" --join "$MATCHED"
python -B -m "$p.field_sites" --isolated "$ISOLATED_NPY"
python -B -m "$p.field_sites" --full --join "$MATCHED"
~~~
