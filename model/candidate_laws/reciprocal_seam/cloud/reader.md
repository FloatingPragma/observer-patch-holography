# Public Reciprocal Seam observer API

The journal field `observed_sharp_load` carries the origin’s initial sharp load. The version dates its first arrival on the receiving observer’s own journal. For example, observer 0 receives an origin’s initial double while the corresponding completed material cut records a single. Use a material row at a specified cut to compare the outcomes of repair. [Two-observer replay and held controls](../openwave/experiments/native_record_provenance/README.md)

Each GET response identifies an observer, the measured instrument and the extent of the deposited history. The material endpoints return a decoded row at a chosen native cut. The journal endpoints return the actual first sharp readings added at one version, with the native origin, receiving slot, immediate supplying observer and supplying version. [API run directory](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3) · [Download catalogue](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/catalogue.json)

| Run ID | Material available through API | Journals available through API |
|---|---|---|
| `level1` to `level4` | All native observers, cuts 0 to 2 | All versions of every observer through its seal |
| `level8` | All reporting observers, cuts 0 to 2 | Complete journal of observer 0 |
| `level10` | All native observers, cuts 0 to 2 | Complete journal of observer 0 |
| `level15-patch` | All 901 certified reporting observers, cuts 0 to 2 | Central observer 8,021,184,097 through version 24 |
| `level202-r2582` | All reporting observers, cuts 0 to 2 | All versions of the central observer's certified prefix through 2,582 |
| `level202-r3000` | All 13,504,501 certified reporting observers, cuts 0 to 2 | All versions of the central observer's certified prefix through 3,000 |
| `level202-r7904` | Every certified reporting observer at cuts 0–2 | Selected central observer through its certified slice prefix |
| `level13` | All 1,342,177,280 native observers at cuts 0 to 2 | All versions of the selected history through seal |

### Material

`/v3/{run}/observers/{native_address}?round=2` identifies the native owner. `/v3/{run}/rows/{ordinal}?round=2` uses a zero-based index within the archive’s reporting observers in native address order. On a slice, buffer-only observers have no public material row on this interface. Cut 0 reads the preparation, cut 1 reads the agreed primary seam comparisons and cut 2 adds the available native terminal detector and comparison receipts. [Level 10 observer 0 at cut 2](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level10/rows/0?round=2) · [First reporting ordinal in the larger deep slice](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level202-r3000/rows/0?round=2)

### Versioned records

`/v3/{run}/journal/{version}` reads the designated receiver for that run. On the four small spheres this shortcut selects observer 0. `/v3/{run}/observers/{native_address}/journal/{version}` names the observer explicitly. Optional `offset` and `limit` address the ordered list of arrivals within that version. The page limit ranges from 1 to 128. Each response returns the exact total, the next offset and the last certified version. A recorded closure commit has zero new readings. Asking for a later version returns HTTP 404. An unsupported material or journal instrument returns HTTP 422. [Seven arrivals for observer 13 at version 3](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level2/observers/13/journal/3) · [Farthest arrival at Level 10](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level10/journal/6143) · [Page from the larger central prefix](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level202-r3000/journal/3000?offset=42&limit=1)

The query indexes are reversible projections of the deposited measurements. Input archive SHA-256 digests, per-origin ordering, exact version counts and individual raw readout checks precede publication. Each Level 1–4 address has an independent full first-receipt row; the large selected streams group original archived entries by arrival version. The reader fetches the relevant public byte ranges. [Verified index file digests](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/catalogue.json) · [Index construction](reader_index.py) · [Reader implementation](reader.py)

The Level 13 converter streams the authenticated NPZ in batches of 4,194,304 origins and losslessly compresses blocks containing at most 8,192 ordered origin readings. Its independent Level 10 control matched all 6,144 initial and productive version counts and 1,005 paginated queries against the original Level 10 query index, including the farthest reading and seal. The Level 13 release verifies the published source manifest, checks each stored band by SHA-256 and queries the live initial, peak, final productive and closure versions. [Streaming index](reader_bands.py) · [Verified electric publication](electric_publish.py) · [Anonymous live data checks](verify_live_release.py)

### Electric field

The material response includes a separately prepared sharp electric comparison in thirds of the elementary charge. Cut 0 gives the initial charge. Cut 1 supplies the settled charge and the primary outward change at each completed seam. Cut 2 adds any admitted idle exchange, including the returned flux. The absolute Gauss reading requires a balanced starting reference. At `/v3/level202-r3000/face-field/{tick}`, the field step has its own clock and the response gives both readings of each registered receiver seam as exact signed integers over the common denominator. [Level 202 chart](https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3/level202-r3000/face-field/1)

### Whole-sphere downloads

The Level 13 material file contains 64,424,509,440 bytes. Its exact CloudFront path streams the complete file from S3 and accepts bounded byte ranges for individual observers. The public release path exposes the range headers to browser readers. To resume an interrupted download, use `curl --fail --location --continue-at - --output rows.u8` with the material URL from the Level 13 manifest. Verify the completed file against the manifest's SHA-256. [Level 13 manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level13/manifest.json) · [CloudFront full and ranged downloads](https://docs.aws.amazon.com/AmazonCloudFront/latest/DeveloperGuide/RangeGETs.html)
