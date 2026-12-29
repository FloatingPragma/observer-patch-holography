# Both observers receive the donor bit

Observers 0 and 3 can each tell which of them received an earlier one-unit grant by reading **one later payment on the door they share**. The sender is the donor. Each endpoint identifies the same sender, door, directed ordinal and payload in its own journal. This worked on all 64 enrolled preparations, including sixteen on opening 1502 where the shared door had been completely silent during the original source experiment.

## How the reporters work

The bounded Level 202 openings were 1500, 1502, 1507 and 1508. Each donor was tried with every subset of three other possible grants at 9, 4 and 6. After the ordinary clearing, each home retained a prefix of paid entries since its own opening mark. At 0 and 3 separately, ask whether any prefix has more outgoing payments than receipts. Starting from one resident unit, a positive answer requires local funding. On a completed clearing a funded home must have spent its extra unit. The [previous local detector](../INTERIOR.md) establishes this implication.

On independent copies of the resulting bank the apparatus gave both 0 and 3 the same three-unit reporting budget. Either home with a positive answer spent one complete turn, paying each of its three neighbours once. All other service was held. The callback reads the home’s stored pages only. A later report receipt cannot activate it. The payment payload was already 31. Direction carries the report.

| Receipt test | Trials | What both endpoints read |
|---|---:|---|
| Reporting enabled, actual donor 0 or 3 | 64 | One shared ticket, correctly identifying the donor |
| Reporting enabled, source at 5 or blank | 8 | No shared ticket |
| Both reporters disabled, all preparations | 72 | No shared ticket |
| Both reporters always enabled, all preparations | 72 | Both directions, no unique answer from direction |

With conditional reporting, a funded turn at the true reporter puts one additional unit at the other home. That home still retains its three reporting units. Each person may identify the sender as soon as the positive ticket is written. A blank is read only at the end of the specified laboratory window.

On opening 1502 with bystanders 9 and 6 the two outcomes were:

| Earlier donor | Ticket (payer, door, ordinal, payload) | 0's local page / credit | 3's local page / credit |
|---|---|---|---|
| 0 | (0, 0, 642, 31) | 3843 / 1919 | 3872 / 1935 |
| 3 | (3, 2, 647, 31) | 3844 / 1921 | 3874 / 1934 |

The corresponding pages and credits belong to different observers. Matching the ticket requires no clock alignment.

## Which fact was already shared?

For opening 1502, all sixteen original 0–3 direction and payload transcripts were empty. The armed turn supplies an actual later delivery to both. On each of 1500, 1507 and 1508 the original transcripts for the two donors were already disjoint across the tested bystander settings at fixed opening. This latter finding is a lookup on those finite records. The new direction-only decoder was enrolled before the report windows and works across all four openings.

This establishes shared access to the donor identity inside the three tested balls when the reporters are armed. It dates that access after the original clearing and supplies the source-reading rule, three units per reporter, and the restricted service. Propagation to an exterior observer and the identification of donor entropy with physical entropy or gravitational source remain independent questions.

Run `python3 -ISB read.py` for the independent decoding of both ends and `python3 -IB acquire.py` with NumPy to reproduce all 216 native reporting windows. Both accept `--area` pointing to the enclosing `annular_balance` directory. [Plan](PLAN.md) · [Paid books and balances](books.json.gz) · [Decoded local dates](readings.json.gz)
