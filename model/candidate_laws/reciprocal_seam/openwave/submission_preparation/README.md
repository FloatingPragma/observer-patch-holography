# Historical OpenWave packages

[The submission index](../../../../../openwave/README.md) lists the eligible
packages and their filing status. The material below records other candidates,
superseded comparisons and a draft pin proposal. Read the [row review](../ROW_REVIEW.md)
for the assessment of Reciprocal Seam. Historical verdicts apply to their own
preparations and dates.

The [path and digest inventory](ARCHIVE.json) binds 348 files in 17 directories
to [the original tree](https://github.com/FloatingPragma/observer-patch-holography/tree/0ad6dc968e7ac3d6b3dc486d33a6a3fa159b1dd5/openwave).
Each entry gives the original path, the research path, SHA-256 and byte length.
Both paths start at the repository root. The files retain their original bytes,
including historical relative links and replay commands. Use the linked tree
for commands that depend on those locations.

| Candidate and comparison | Historical material |
| --- | --- |
| Reciprocal Seam, charged stock | [4](../row_04/submission_preparation/charged_stock/) |
| Reciprocal Seam, contrast generator | [13](../row_13/submission_preparation/contrast_exchange/) |
| Reciprocal Seam, other particle comparisons | [1](../row_01/submission_preparation/archived_packet/) · [8](../row_08/submission_preparation/archived_packet/) · [9](../row_09/submission_preparation/archived_packet/) · [12](../row_12/submission_preparation/archived_packet/) · [14](../row_14/submission_preparation/archived_packet/) · [19](../row_19/submission_preparation/archived_packet/) |
| Reciprocal Seam, interactions and propagation | [20](../row_20/submission_preparation/archived_packet/) · [21](../row_21/submission_preparation/archived_packet/) · [22](../row_22/submission_preparation/archived_packet/) · [23](../row_23/submission_preparation/archived_packet/) · [29](../row_29/submission_preparation/archived_packet/) · [30](../row_30/submission_preparation/archived_packet/) |
| Published Interval Echo records, gravity and optics | [26](../../../interval_echo_published_records/openwave/row_26/submission_preparation/archived_packet/) · [27](../../../interval_echo_published_records/openwave/row_27/submission_preparation/archived_packet/) |
| Reciprocal Seam, draft pin proposal | [Repin](repin/PR.md) |

On row 4 the inventory maps `PR-20261208.md` and `README-20261208.md`
to the charged-stock folder under their original names `PR.md` and
`README.md`. For that packet's internal checks use the
[charged-stock tree](https://github.com/FloatingPragma/observer-patch-holography/tree/e8ec9fe51ffcbcddf082ac12dc8128b13e9aa693/openwave/4).
The [radiative packet](../../../../../openwave/4/README.md) uses a separate
source and detector. On row 13 the [separation packet](../../../../../openwave/13/README.md)
tests the work required to preserve the measured exchange signal and
reports the sharp separation controls.

On row 12 the [design packet](../row_12/submission_preparation/SHA256SUMS)
and [character check](../row_12/unified_character_check/MANIFEST.sha256)
also seal their own Markdown. Follow the relative links in those files
at [their original revision](https://github.com/FloatingPragma/observer-patch-holography/tree/0ad6dc968e7ac3d6b3dc486d33a6a3fa159b1dd5/model/candidate_laws/reciprocal_seam/openwave/row_12).
Their references to the pin proposal, row packet and independent audit
correspond to the [draft](repin/PR.md),
[packet](../row_12/submission_preparation/archived_packet/README.md)
and [audit](../row_12/submission_preparation/archived_packet/AUDIT.md)
in this archive.

## Verify the archive

Run the [verifier](verify_archive.py) from the repository root with Python 3.
The first command checks the inventory digest, paths, file counts, lengths and
file digests offline. It ignores Python bytecode caches. The second also checks
the original list and every byte against the pinned local Git objects. It needs
a checkout that contains the source revision. Neither command modifies a file.

```sh
d=model/candidate_laws/reciprocal_seam/openwave/submission_preparation
python3 -I -B "$d/verify_archive.py"
python3 -I -B "$d/verify_archive.py" --source
```
