# Candidate, instruments and source

| Construction | Revision and role |
| --- | --- |
| Official M10 pin | [Interval Echo at `09f062f77f7f540f2783f128ae6314c5d8b818ea`](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin). Its reported all-time home-cell bound of 0.99477 has an official partial mark. |
| Archived material packet | [Reciprocal Seam at `97abf81d868bea3e3a4753302094804e4798afdd`](https://github.com/FloatingPragma/observer-patch-holography/tree/97abf81d868bea3e3a4753302094804e4798afdd/model/candidate_laws/reciprocal_seam). The panel uses the earlier `20261201-versioned-v3` material release at radius 3,000, seed 2026120202. The [sharp-source counts](data/core-meter.json) and [material singlet certificate](data/release-certificate.json) match the files at that revision. |
| Electric candidate proposal | The [re-pin draft](../PR_Repin_Reciprocal_Seam/PR.md) nominates [`161baf823dbdb809627b254cf5c2020964460dc2`](https://github.com/FloatingPragma/observer-patch-holography/tree/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam). The endpoints record opposite electric currents. A coherent comparison acts jointly on the weak endpoints and the compensating field. |
| Deposited electric measurements | The [row-4 evidence at `58938d213ebdfa533d3df4dcd6ec959c0272ae9f`](https://github.com/FloatingPragma/observer-patch-holography/tree/58938d213ebdfa533d3df4dcd6ec959c0272ae9f/model/candidate_laws/reciprocal_seam/openwave/row_04) includes all three omitted-register controls. The executable Python electric rule has the same Git blob `e7ba562b293bd05eec9168439e969152af2a19e7` at the proposed pin and this replay revision. The later production archive uses a flux-aware terminal detector. The [production wiring audit](../../model/candidate_laws/reciprocal_seam/coupled/ELECTRIC_READERS.md) explains its sharp readout and the separately commissioned joint apparatus. |

## Electric archive custody

The central camera and the six catalogue bookings use release `20261203-electric-seams-v1`. The run manifests below bind its native preparations and original arrays. The [bounded replay manifest](ELECTRIC_SHA256SUMS) binds the release verification record containing the three manifest digests, the camera deposits, catalogue inputs and five saved results. The [archive guide](../../model/candidate_laws/reciprocal_seam/RUNS.md#local-data-and-collider) gives the public downloads and the mounted data location.

| Settlement radius | Manifest SHA-256 |
| ---: | --- |
| [2,582](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r2582/manifest.json) | `51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1` |
| [3,000](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) | `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` |
| [7,904](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/manifest.json) | `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` |

On 4 December the historic CDN bulk-row URL returned HTTP 403. A local copy matched all five material input digests in the pinned receipt. The packet now includes the bounded [native port records](data/material-camera.json.gz) and [independent cohort reader](material_camera.py).

The earlier radius-3,000 material receipt and the current radius-3,000 electric manifest identify different releases. Each replay uses the inputs listed for its own instrument.
