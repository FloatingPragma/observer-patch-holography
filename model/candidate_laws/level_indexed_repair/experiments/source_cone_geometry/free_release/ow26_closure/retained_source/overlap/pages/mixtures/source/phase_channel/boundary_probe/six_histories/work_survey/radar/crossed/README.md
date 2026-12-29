# Can W tick while its query is away?

Yes. On the narrow collar, take W's 14th launch after Z records date 12. W issues the query to its second neighbour B at W[22]. Paid work at a second emitter can produce a fresh W receipt before the answer to that query. The two independent source histories with this date reproduce exactly the same signed books on these trials.

Prepay W and one emitter together at the settled cut, then let the native service run. Use the two other W neighbours A and C, plus Z, each at one or three grants. Run the query alone and the pilot alone on matched copies. Identify the same first W→B ticket in every joint run. Mark B’s first issue after accepting it. The answer is the first W receipt that causally descends from that issue. With two sources this definition establishes transmission of influence. It does not assign the identity of a single material unit after the paths meet.

| Pilot | W receipts with pilot alone | Independent W receipts inside the joint exchange | W date of first causal answer |
|---|---:|---:|---:|
| Query alone | — | 0 | 23 |
| A, one grant | 4 | 1 | 24 |
| A, three grants | 8 | 2 | 25 |
| C, one grant | 4 | 0 | 23 |
| C, three grants | 5 | 1 | 26 |
| Z, one grant | 3 | 0 | 23 |
| Z, three grants | 4 | 0 | 23 |

The [reader](read.py) orders local journal entries and pairs every bilateral ticket with its actual acceptance on that ordered link. It takes their transitive closure. A qualifying W mark must receive an issue descended from the pilot's opening event, with no dependence on W's query launch in those books. W must record the mark strictly after sending the query and strictly before the answer. In the three-grant A run, W[23] and W[24] meet those requirements before the answer at W[25].

All four qualifying marks are unordered with B’s actual query receipt and its first reply issue in the shared causal order. In the six joint runs, no W receipt at all is strictly bracketed by the issue and acceptance of an individual bilateral ticket. The comparisons establish elapsed clock readings during the exchange. They leave the allocation between transmission, service and waiting open. No scheduler index enters the clock reading.

Run `python3 -ISB read.py` for the [bilateral ticket audit](books.json.gz) and `python3 -IB acquire.py` in the simulator environment for native reacquisition.

A [five-payment outward signal](transit/README.md) contains an independent pilot mark. A later delivery contains a whole W clock interval after its payer has received both inputs.
