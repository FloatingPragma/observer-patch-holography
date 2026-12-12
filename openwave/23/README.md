# Internal OW-23 review archive · HOLD

[Verdict and readings](PR.md) · [Method](METHOD_NOTE.md) · [Controls](CONTROLS.md) · [Review](REVIEW.md) · [Checklist](CHECKLIST.md)

## Read-only replay

From `openwave/23` in this repository, use Python 3.10 or later with NumPy. The tested versions and time are in [RECEIPT.json](RECEIPT.json). The input is three small JSON files, with no downloads, Collider checkout, release mount or other experiment required. The script imports hashlib, itertools, json, pathlib and numpy. It uses no acquisition code. The tests import unittest and the local replay.

```sh
export OPENBLAS_NUM_THREADS=1
LC_ALL=C shasum -a 256 -c MANIFEST.sha256
python3 -B headline.py
python3 -B headline.py | diff - EXPECTED.json
python3 -B test_headline.py -v
```

The headline exits nonzero on a failing test, including when Python assertions are disabled. It never records over the data. [Expected output](EXPECTED.json) lists the results with compensator work removed (`elastic`) and retained (`returns`). Within each list the low addresses precede the high ones. `ordinary_blank` divides the sum in the blank channel by inclusive work. `power` divides squared mean work by the geometric point reference. `other_returns` counts the nonmonotone and the never-below-half hypothetical circuits, in that order. The recorded repeat is byte-identical. Compare across numerical libraries with the rounding budget in [the method](METHOD_NOTE.md).

## Scope of the inputs

[Source mapping](SOURCE_INPUTS.json) records hashes for the studies and maps each copied receipt to its original path. [Signed readings](data/records.json) contain the graph, endpoint weights and all sharp, omitted and untagged comparisons. [Centred returns](data/elastic.json) and [balanced returns](data/returns.json) contain every joint setting. Only the three receipts and the mapping enter the calculation. The replay starts at these records. It checks no earlier measurement or generation of the release. The upstream reference is a local copy used for assessment only.

The [formal identities](PREMISES.md), [source choice](PIN.md) and [original design history](DESIGN.md) define the limits of this check. There is no outgoing change, request for a mark or authorization to file.
