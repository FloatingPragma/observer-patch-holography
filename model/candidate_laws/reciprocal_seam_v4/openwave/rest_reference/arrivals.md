# Which of the three reports reached observer 0?

Observer 0, at offset 1,597,151,118 on the [radius 13,952 run](../slice202/receipts/level202-r13952/level202-central.json), records initial loads from elsewhere as well as its own. Its first home report is tick zero. Each productive update brings a batch of reports. Observer 0 has no closure seal in this prefix.

[Coverage](arrivals.json) · [Join](arrivals.py) · [Boundary controls](arrivals_test.py) · [Local selection](eligible.md) · [Player](https://ldc.floatingpragma.ai/?law=reciprocal_seam_v4)

The selection uses local comparisons made by A, its original partner H and a third receiver B. Each local triple is eligible before consulting observer 0. Across all 164,592 triples these are 493,776 distinct homes. Observer 0 received **481,663** of their initial reports through its 13,952nd productive update.

| Reports in the prefix per triple | Triples |
|---:|---:|
| Three | 160,542 |
| Two | 13 |
| One | 11 |
| None | 4,026 |

Of the fully heard triples, 51,479 arrived entirely by update 7,904, 109,039 entirely later and 24 straddled that division. This partitions one receiver's history on the same cut. A missing entry says only that the report has yet to arrive within this prefix. In particular it gives no evidence of an empty home.

## Cross-checks

The [manifest](../slice202/receipts/level202-r13952/manifest.json) has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Verify the archive, receiver and issuer directory, decode the full [journal](../slice202/census.py), compare the initial loads with the source records and join on native offsets. All 39 [previously recorded triples](../slice202/long_13952.json) agree entry for entry. The arrival counts at adjacent A and H, or A and B, differ by at most one. If one endpoint alone has arrived it must be at the last recorded update. An earlier missing neighbour fails the test.

The [arrival directory](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/arrivals.bin) follows [issuer order](eligible.json). Each row holds three little-endian signed 32-bit words in A, H, B order. Each word is 16 times the receiver update plus 4 times the incoming slot plus initial load, or −1 for an absent entry. File digests are in the [receipt](arrivals.json). To replay from RER after [preparing the issuer index](eligible.md#replay), set WORK to that directory and SOURCE to the authenticated run directory.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.arrivals" "$WORK" "$SOURCE/level202-central-journal.npz"
~~~

Observer 0 can compare receipt times and loads. Neither a local service rank nor the tick on which the original load arrived dates a later exchange. The [twelve release histories](discrimination.md) require new preparations, supplied fields and their own aligned local counts. Their predictions remain conditional even for triples heard in full.
