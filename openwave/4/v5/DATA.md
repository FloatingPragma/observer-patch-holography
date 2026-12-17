# One isolated detector and a locally identified partner

[Offline check](CHECKS.md) · [Research version](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/PAIR_SITES.md) · [Draft](PR.md)

**OW-04 · 2b.** Every first home of the 352 [Collider pairs](https://github.com/muellerberndt/large-defect-collider/blob/225859f/science/reciprocal_seam_v5/WORLD.md#2a-and-2b--paired-spectra-in-the-field-archive)
has a unique position among all 152,773,440 shared openings in each of
the four World charts. The second home has this property in only 156 pairs.
The experiment can use just the first detector. Its three enrolled
neighbours report **one single and two doubles** at the end of the pass.
Follow the single's gateway. At that partner the only enrolled neighbour
without a terminal double is the first home. Thus these two homes constitute
one complete component of the [release rule](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/SPEC.md#release-and-detection).
This selector needs the local terminal load reports in addition to the
[seven opening journals](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/world/README.md).

**2a.** Both ends are terminal singles. Their electric readings agree
with opposite orientations and the internal link is zero. The two
charges differ by 1, 3 or 4 thirds in respectively 146, 60 or 146
pairs. The first home can detect reversal from its own charge or
the corresponding change on the identified link. Vacancy counts
alone cannot distinguish the arrangements. The archive establishes
the starting conditions. Activation, holding the exterior fixed and
fresh matched continuations are supplied. One further contact adds one
visit on each of the two home clocks. The opening counts, priority and
charge table do not determine a duration in seconds or a persistence rate.

## A failed alternative

Among the local neighbours of the 352 first homes, **115** partners
coincide spatially with a double in all 28 views. For 69 even the
opening load and all seven counts and ports agree. For 28 of those the
terminal charges also agree, and for 19 the first home saw the same
incoming load pair on both links. For example, home 1511052293 had
zero current on both links to 1511052301 and 1511052295. Both peers
finished with charge −3 in thirds. The former was single, the latter
double. [Controls](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/test_pair_sites.py) reject both a swapped choice
and a missing double. The two gateway slots and appointments remain
distinct throughout. No private name is needed to choose the eligible
partner. This gives no general licence to assign the second detector's
answer to an entire spatial bin.

## Verification

[Extract](data/pair_sites.json) · [Reader](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/pair_sites.py) · [Tests](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/row_04/test_pair_sites.py).
Level 202 job 20261216-v5-r13952-02, seed 2026120202, shot 0,
[manifest](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The extract holds the Collider's ordered home pairs and indexed inputs
for 704 ends and 1,019 distinct double barriers. Two barriers occur twice.
It contains no continuation measurements. The first 14 material bytes,
three neighbour indices, three signed currents (−128 for no service),
initial and terminal charges and packed seven-receiver openings were
checked against the mounted files. Each terminal charge agrees with
the initial charge plus the three served currents, ignoring abstentions.

The [World reader](https://github.com/FloatingPragma/observer-patch-holography/blob/0499dbd8718a269f3dd5be2ab4c5ea8c370d62e6/model/candidate_laws/reciprocal_seam_v5/openwave/world/verify_ldc.mjs) checked 48,244 inversions
and 337,708 opening counts. The receivers are 1597151118 (observer 0),
1597151106, 1597151119, 1597151113, 1565594273, 1565594284 and
1565594275. Changing receiver translates each chart. A full independent
count in the hashed joined stream confirmed all 352 first sites and
the same 156 second sites as the supplied isolation index. The most
crowded selected bin contains 17 shared openings. Thirteen partners
also pass the first-end three-service screen. The comparison verifies
the supplied registrations, without claiming completeness of the
original search or independent sampling of the pairs.

From the repository root, the first two commands need only the checkout.
The optional checks compare the Collider registration fields, use its
World implementation, compare indexed material rows and recompute global
multiplicities. The checkout alone checks separation among the selected
ends and replays the deposited index flags.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.pair_sites"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_sites"
python -B -m "$p.pair_sites" --bank "$LDC/docs/LSS/data/reciprocal_seam_v5/world/mass-pairs.json" --ldc | node model/candidate_laws/reciprocal_seam_v5/openwave/world/verify_ldc.mjs "$LDC"
python -B -m "$p.pair_sites" --archive "$LEVEL202_FOLDER" --join "$MATCHED" --isolated "$ISOLATED_NPY" --full
~~~
