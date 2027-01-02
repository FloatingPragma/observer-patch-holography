# Who sets the answer at 6118?

**2a · OW-03.** In six tests the answer at 6118 switches when a neighbour changes its own next payment. For each test the three copies start with the same record at 6118. On seven other tests 6118 never makes the issue that would close a negative answer. The neighbour has a finite record in every case.

This is a control for a second instrument suggested by the [sector-zero question at 5170](BIT.md). The receivers and their return paths differ. [Signed trials](relay_control.json.gz) · [Reader and acquisition](relay_control.py)

## The experiment

Use the [same 520 single releases](../../../../../../../../openRSI/thermal/shells/COMMON_RATES.md) at opening 1477, bounded Level 202, placement zero, stock one. Clear 8,192 units each at 732 and 2124 together. Of the 89 arrivals at 6118 on fresh copies choose each one preceded by three or four new issues there. Count the initial release if 6118 itself started the chain. There are nine eligible arrivals after three issues and four after four issues.

When 6369 receives for the first time give it zero, one or two additional units, **before** it issues. Its next three doors lead to 6118, collection and collection. In all three treatments it pays 6118 once. Additional payments go straight to collection. Only 6118 can reach 6369 on these paths. The signed postings, payers, masks, reporter marks and all delivered page entries at 6118 still agree at the selected arrival.

At that arrival give 6118 one extra unit. It pays twice. Ask whether 6369 returns a payment before 6118 next issues.

| Extra units at 6369 | Its next issue on hearing from 6118 again | Yes at 6118 | No at 6118 | No local decision |
|---|---|---:|---:|---:|
| 0 | Collection | 0 | 6 | 7 |
| 1 | Collection | 0 | 6 | 7 |
| 2 | 6118 | 13 | 0 | 0 |

Each priority gives this table. The same six cases give no, no and yes. The remaining seven have no further issue at 6118 on the first two treatments. Clearance is known to the laboratory. An observer waiting for a local posting cannot count it as a reply.


## What the return tests

Count issues at 6118 from the release. Its doors cycle through 5873, 6369 and 5877. After three issues the two new payments go to 5873 and 6369. After four they go to 6369 and 5877. In either case 6369 has heard from 6118 exactly once before the question. The earlier grant advances its door by the number of extra units. Its next receipt therefore produces exactly the destination in the table.

The [local grant book](../../../../../../../../continuation.py) records the additional funding at 6369. The [delivery rule](../../../../../../../../service.c) passes no such funding mark to 6118. Acquisition checks the expanded journal at 6118 before the question, including its own grants, for equality across the three runs. The archive also lets a reader check the signed entries and incoming packet contents directly.

Thus any prediction of this bit from 6118's prior records alone fails on at least one of each of the six completed triples. A model can still predict it from the preparation of both observers. Keep the preparation of the relay fixed when interpreting the result as a reading of a clock. This control leaves the duration of a payment and the scale of any oscillation undetermined.

Run `python3 -IBS relay_control.py` here to read both books at both priorities. With the model dependencies `python3 -IB relay_control.py --native` repeats all 78 trials and checks the archive byte for byte. In the [5170 test](BIT.md), the reader also verifies a closing issue on every trial it scores.
