# A third observer prices the same replies on two clocks

At the 21st registered pilot reception on the bounded Level 202 fork, F (202) calls Y (199) and waits for each marked return before sending again. P (12) also receives Y's outgoing reply. P can count each reply against a different local receipt, the payment from donor 25. F and Y use their own final incoming doors as in the [precision experiment](../README.md). The ring and bypass are two guide preparations. In each, C's first paid local service independently costs two extra credits in the vacant preparation and one in the occupied preparation. [Registered comparison](PLAN.md)

## What P records

P receives all 1,025 replies in every exposure. These are P's donor-25 counts through the final reply. Each of the six core homes has the same grant, 3,090. The two interventions cost the same.

| Extra grant | Ring, vacant | Ring, occupied | First different reply | Bypass, vacant / occupied |
|---|---:|---:|---:|---:|
| None | 989 | 1,007 | 857 | 1,007 / 1,007 |
| Fund donor 25 | 1,025 | 1,025 | No difference | 1,025 / 1,025 |
| Fund donor 15 | 996 | 1,014 | 884 | 1,014 / 1,014 |

On the original ring, P's *elapsed* donor count between its first and last matched replies is 988 versus 1,006. A clock using that source reports a period ratio of 503/494, about 1.0182. The preregistered funded donor at P advances exactly once per tagged reply in all four preparations at 513 and 1,025 returns. Paying donor 25 erases the 18-count difference. Paying donor 15 leaves an 18-count difference on donor 25 while donor 15 itself marks every return. The bypass has a transient difference of up to one donor-25 payment on the unfunded door, with equal counts at the end. The shorter ring experiment also ends with identical counts on door 25 before funding it.

C independently charges one extra credit in both preparations at the last return in both experiments. For an intermediate comparison, follow Y's reply to O and O's next payment to C, matching both signatures. C's paid opening price and subsequent debit and credit receipts reconstruct its local balance. Immediately after each of the first 1,024 such relay arrivals, C records at least two credits in every long exposure. The last relay is beyond the returned books. These preparations perturb C at the opening. The results quantify how the initial difference affects subsequent readings and how paying the clock donor changes them. Funding also changes traffic. A redshift attributed to a maintained source would require an independently measured source contrast throughout the observation.

## What can the two endpoint clocks resolve?

Put successive final-door receptions at F one F period apart. Y's own clock marks each tagged query once. For each holding the full signed partial order puts the j-th Y mark strictly between F marks j−1 and j, for j=2,…,1,025. The first Y mark precedes F's first recorded mark. Y's span from mark 2 to mark 1,025 therefore lasts strictly between 1,022 and 1,024 F periods. Dividing by Y's 1,023 intervals gives its mean period in local F units. Across two holdings the ratio of these means lies strictly between 511/512 and 512/511, when the same F standard is used. Radar midpoint dates agree exactly with the elapsed Y counts on both holdings. These operational comparisons measure a rate; assigning F a regular duration between marks is the extra step in its continuous interpretation.

The bracket on the 1,023-interval mean is sharp with arbitrary Y intervals. The complete causal graph gives exactly the two adjacent F anchors for every Y mark from mark 2 onward. Place each Y mark anywhere in its open interval, preserving their order. These chosen dates and F's anchors respect every comparison among pinned events. The remaining finite ordered events can be inserted strictly between their dated bounds. Taking the second and last Y marks arbitrarily close to opposite edges approaches both limits. If all Y intervals are additionally required equal, using Y's first mark improves the lower bound on that common period to 1,023/1,024.

We also tested a more restrictive account. Give F mark j the date j, Y mark j the date j−½, and **every paired transfer between enrolled homes the same reciprocal positive duration d**, in F periods. The permitted interval is exactly **0 < d < ½**, for each of the four complete original books and all twelve nine-home controls. The date reader constructs weakly ordered assignments at both endpoints, and a strictly ordered one at d=¼. Convex interpolation with the strict assignment supplies strict dates throughout the open interval. A round trip fits strictly inside one F period and rules out d≥½. Thus any occupied-minus-vacant transfer difference strictly between −½ and +½ is compatible with the data in this restrictive account; equal duration in both preparations is one explicit solution. No shared clock or pre-existing geometry enters the date test. A funded clock validates a prediction for P's actual receipts, while a source-dependent change in one-way propagation remains unidentified.

## Replay

Run the two readers with Python's standard library. The first verifies source bids, verifies signed two-ended transfers, checks the shorter books against long prefixes, and compares the original six-home books byte for byte. The second verifies strict and limiting date assignments across all enrolled observer words. For a native replay use the reference-law Python environment with NumPy and Numba.

```sh
python3 -IBS read.py
python3 -IBS dates.py
python -IB acquire.py 513
python -IB acquire.py 1025
```

[513-return books](side-513.json.gz) · [1,025-return books](side-1025.json.gz) · [Original six-home books](../echo-202-1025.json.gz)
