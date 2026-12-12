# The helper next to each pair

The two partners and a third owner can verify the helper locally. The lower partner names its neighbour and port. The neighbour returns the reciprocal slot, the quiet receipt, its settled load and its charge. Both helpers have zero charge at shot zero. The load distinguishes their identities.

| Faces | Upper partner | Lower partner | Helper | Lower slot → return slot | Helper load | Stock index |
|---|---:|---:|---:|---|---:|---:|
| 38077–38078 | 1360103518 | 1360103513 | 1360103515 | 1 → 0 | 1 | 4, upper single |
| 77348–77458 | 1360241572 | 1360241575 | 1360241573 | 0 → 1 | 0 | 0, vacancy |

The [checker](stock.py) compares both directions of each strict and quiet seam with the [pair catalogue](../../../../particles/observer_census/free_field/pairs.json), then replays the sharp partner and single draws from the [released kernel](../../../../coupled/electric_run.cpp). A zero transfer on a quiet seam alone would also allow a charged neighbour. The check reads the helper's own signed charge and all three primary entries. The [tests](test_stock.py) reject an altered charge and a broken reciprocal connection. Only these six local records are used. The archived outcomes identify the stocks for the commissioned [follow-up](NOTE.md). They establish no coherence or field preparation for that operation.

## Replay

The [sample](stock.json) uses release 20261203-electric-seams-v1, run level202-r7904, shot 0, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. File positions are zero-based. Within each file the six entries are upper, lower and helper in table order. In total the sample holds 492 bytes from the six arrays. Its digest covers those bytes in the file order given by FORMATS in the checker.

From RER with the mounted archive run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast
python3 -B -W error -m "$p.stock" --verify --full
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m pytest -q -p no:cacheprovider "$d/test_stock.py"
~~~

Omit the full flag to verify the committed sample and catalogue offline. The mounted check additionally verifies the manifest, calibration summary and kernel digests, checks the array sizes and rereads the selected bytes. The archive manifest supplies whole-file digests. This bounded replay checks a separately pinned sample digest and does not rehash the complete arrays.
