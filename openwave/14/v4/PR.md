# OW-14 · Which parts of the neutral charge pattern persist?

**HOLD · Reciprocal Seam v4 · Local Partial · Expected ⚠️ for the measured profile only.** The mass comparison is unresolved. This is a local draft. No pin or mark is requested.

[Illustrated comparison](https://floatingpragma.ai/experiments/reciprocal-seam-v4-openwave-14.html) · [Method](METHOD_NOTE.md) · [Decision](REVIEW.md) · [Rule and source](PIN.md)

Nine occupied places share ten seats. Observers count from the left, take the fifth occupied seat as the centre and compare the electric readings on either side of each seat. They add the charges found at the same distance from the centre. Every release counts. A parked eleventh holder balances the charge.

On the prepared neutral family the mean centre exceeds +.081 e and the shell two links away lies below −.291 e. The same shell exceeds −.030 e on the positive family. This holds on the two supplied repeating patterns of each family, their coherent combinations and mixtures, at all matched stopping counts on fresh releases. The same neutral inventory mixed uniformly has mean zero at every radius. In a [changed rule](CONTROLS.md) that copies charge and occupancy after each visit, the first readings agree. The neutral centre turns negative by count 40 even though nobody reads the copies.

The [complete profile](data/mobile_charge.json) shows two limitations. The neutral rim is positive, and including the nearest neighbours in the core can reverse its sign. A four-visit cost is lower on the selected mobile neutral patterns than on the positive ones. A separate [held comparison](data/nine_meter.json) reverses the order. No absolute rest energy or physical neutron radius is inferred.

## Recompute the result

From this repository with Python 3.10 or later, the three commands below verify the offline arithmetic, its controls and the file list.

~~~sh
python3 -I -B openwave/14/v4/verify_manifest.py
python3 -I -B openwave/14/v4/headline.py
python3 -I -B openwave/14/v4/test_headline.py
~~~

The [full calculation](METHOD_NOTE.md) additionally checks the release gates, clocks, preparation and the finite implication from two columns to arbitrary stopping counts. The illustrated page reads stored probabilities. These are simulated follow-ups on the Level 202 radius 7,904 wiring.

[Clauses](CLAUSES.md) · [Design](DESIGN.md) · [Assumptions](PREMISES.md) · [Controls](CONTROLS.md) · [Proposed cell](CELL.md) · [Checklist](CHECKLIST.md) · [Receipt](RECEIPT.json) · [Hashes](MANIFEST.sha256)
