# How much can P’s receiving order change the measured trip?

**2a and 2b · [The same 64 free releases](TRAVEL.md).** Change only P’s local priority. Let P read H last among incoming payments, preserving the relative order of A and B. The same returning message now takes more of P’s receipts in **320 of 1,024** comparisons. All original launch credits, reported outer dates and return groups agree.

| P receipts from launch to H, original order | P receipts with H last | Matched reports |
|---:|---:|---:|
| 4 | 5 | 224 |
| 4 | 6 | 24 |
| 5 | 5 | 704 |
| 5 | 6 | 72 |

A second clock comparison removes this difference. Let P finish reading its intake and report its credit **just before the next issue**. This is an event in P’s own book. With either priority the count to this event agrees on all 1,024 comparisons. It is five on 928 and six on 96.

## What P can predict

P receives one direct payment from H in each group, plus the possible A and B replies. In the original order A precedes H on Level 2, while H comes first on the bounded patch. Moving H last adds exactly the replies that would have followed it in that intake. Use P’s earlier A and B patterns from groups 165–172 to predict each such change. The [reader](intake.py) applies the original phase calculation to the changed books and forecasts all 1,024 new durations before consulting the corresponding outer reports.

The [native check](last.py) changes no source, branch, hand, mask, funding or other priority. Both service traversals reproduce the changed words, and every station except P keeps its entire ordinary word through settlement. P retains the same direct H credits and separate branch counts through exchange 320. The replay checks the two outer registrations, including the original launch and the outer mark on each return. It also checks P’s credit at its next issue against the changed receipt date.

This separates an arrival-order effect from changes along the route. Replacing every receipt date by the end of its intake would discard information P actually has. Use that later event only for questions about the completed intake. Neither comparison divides the measured interval into physical travel and handling times at the intermediate stations.

[Priority records](last.json.gz) · [Original timing test](TRAVEL.md) · [A separate five-relay comparison](../../../../../../../../../../../../../../../../experiments/tidal_shape/loops/transfer/return/README.md)

Run `python3 -IBS intake.py` for the independent check and `python3 -IBu last.py` for native reproduction.
