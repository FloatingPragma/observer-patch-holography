# Replay without the slice

With standard Python 3.10 or later, start in `openwave/4/v5/`.

~~~sh
python3 -I -B verify_manifest.py
python3 -I -B headline.py
python3 -I -B test_headline.py
~~~

The first command verifies the [inventory](MANIFEST.sha256) in place.
Only maintainers intentionally renewing a draft use `--write`.
The [headline](headline.py) makes no writes. It reads the two bounded
extracts, uses the supplied isolation index, follows the unique eligible
neighbour, checks the reverse registration and computes the two-order
predictions from the first two counts. No large data, downloads or Lean
installation are needed.

Expect 352 pairs and 704 successful comparisons. All 352 once-copied
controls miss the free prediction at 257. [Recorded output](RECEIPT.json)
includes the largest error and allowance. An input digest failure, lost
exit barrier, wrong charge or incompatible reading must stop verification.
[Six tests](test_headline.py) exercise the replay and counterexamples on
separate copies, including deterministic exchanges and substituted counts.

[Source](PIN.md) · [Run the full registration checks](DATA.md#verification)
· [Check the formal inequalities](METHOD_NOTE.md) · [Selection audit](REVIEW.md).
The research commands run at the pinned repository root. Rerunning
the excluded-start census requires the external two-ring extract.
An offline pass confirms the retained components. The independent
selection check supplies the claim about completeness of that screen.

## Longer paths

Run the [additional replay](PATHS.md#reproduce) separately. Expect
38 readers, 688 remote frequencies, 296 resolved positions including
207 away, eight abstentions and seven passing controls.
