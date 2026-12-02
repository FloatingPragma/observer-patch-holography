# Public Reciprocal Seam v3 observer API

Each GET response identifies an observer, the measured instrument and the extent of the deposited history. The material endpoints return a decoded row at a chosen native cut. The journal endpoints return the actual first sharp readings added at one version, with the native origin, receiving slot, immediate supplying observer and supplying version. [API run directory](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3) · [Download catalogue](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/catalogue.json)

| Run ID | Material available through API | Journals available through API |
|---|---|---|
| `level1` to `level4` | All native observers, cuts 0 to 2 | All versions of every observer through its seal |
| `level8` | Material coverage described in its receipt | Complete journal of observer 0 |
| `level10` | All native observers, cuts 0 to 2 | Complete journal of observer 0 |
| `level15-patch` | All 901 certified reporting observers, cuts 0 to 2 | Central observer 8,021,184,097 through version 24 |
| `level202-r2582` | Material coverage described in its receipt | All versions of the central observer's certified prefix through 2,582 |
| `level202-r3000` | All 13,504,501 certified reporting observers, cuts 0 to 2 | All versions of the central observer's certified prefix through 3,000 |
| `level13` | Preparation provenance and whole-sphere counts in its manifest | Its downloadable journal contains every recorded origin at observer 0. On release the API initially serves direct versions 1 and 2 and the certified seal. The run metadata advertises all-version pagination once the streaming index passes the publication checks. |

### Material

`/v3/{run}/observers/{native_address}?round=2` identifies the native owner. `/v3/{run}/rows/{ordinal}?round=2` uses a zero-based index within the archive’s reporting observers in native address order. On a slice, buffer-only observers have no public material row on this interface. Cut 0 reads the preparation, cut 1 reads the agreed primary seam comparisons and cut 2 adds the available native terminal detector and comparison receipts. [Level 10 observer 0 at cut 2](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level10/rows/0?round=2) · [First reporting ordinal in the larger deep slice](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level202-r3000/rows/0?round=2)

### Versioned records

`/v3/{run}/journal/{version}` reads the designated receiver for that run. On the four small spheres this shortcut selects observer 0. `/v3/{run}/observers/{native_address}/journal/{version}` names the observer explicitly. Optional `offset` and `limit` address the ordered list of arrivals within that version. The page limit ranges from 1 to 128. Each response returns the exact total, the next offset and the last certified version. A recorded closure commit has zero new readings. Asking for a later version returns HTTP 404. An unsupported material or journal instrument returns HTTP 422. [Seven arrivals for observer 13 at version 3](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level2/observers/13/journal/3) · [Farthest arrival at Level 10](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level10/journal/6143) · [Page from the larger central prefix](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level202-r3000/journal/3000?offset=42&limit=1)

The query indexes are reversible projections of the deposited measurements. Input archive SHA-256 digests, per-origin ordering, exact version counts and individual raw readout checks precede publication. Each Level 1–4 address has an independent full first-receipt row; the large selected streams group original archived entries by arrival version. The reader fetches the relevant public byte ranges. [Verified index file digests](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-versioned-v3/observations/api/index.json) · [Index construction](reader_index.py) · [Reader implementation](reader.py)

The Level 13 converter streams the authenticated NPZ in batches of 4,194,304 origins and losslessly compresses blocks containing at most 8,192 ordered origin readings. Its independent Level 10 control matched all 6,144 initial and productive version counts and 1,005 paginated queries against the original Level 10 query index, including the farthest reading and seal. The Level 13 release verifies the published source manifest, checks each stored band by SHA-256 and queries the live initial, peak, final productive and closure versions. [Streaming index](reader_bands.py) · [Level 13 publisher and live data checks](reader_sphere.py)
