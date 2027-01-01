# Seven entries after a reply from D

**2a and 2b · [Native records](tour.json.gz) · [Finite check](seven.py) · [Which weights the reports select](SELECTION.md)**

Start W’s new book at a supplied clearance on U–B–W–D with E at either end. The workers have one resident unit each and no messages in transit. Allow any earlier purchases since [priming](README.md#what-did-the-readers-compare). Grant W **27** units together, with no other new funding.

1. Keep every issue by W and every receipt from D. Ignore receipts from B and erase the door numbers on issues.
2. At each of the first three receipts from D, look seven retained entries ahead. If this entry is another receipt from D, report **E at D** immediately.
3. If all three checks give issues, report **E at U**.

The decision uses an actual entry by count 37 on this reduced book. It needs no announcement of the end, knowledge of earlier grants, or assumption that a particular outgoing payment produced a particular reply.

## Why change the experiment?

The [earlier first-receipt test](HIDDEN.md) specifies a family of possible funding splits. Outside it, the following pairs defeat that test. The two columns give grants in order U,D.

| W | E at D | E at U | W’s grant on first receipt |
|---|---:|---:|---:|
| 5 | 18, 16 | 15, 19 | 20 |
| 76 | 16, 13 | 13, 16 | 10 |

On both inlet priorities, B and W have identical complete ordinary entries between the two openings both with and without the stated first-receipt grant. U still has two versus three receipts among its first twelve entries. These four counterexamples are [deductions from the service rule](seven.py) on the original primed charts. The new experiment isolates W’s purchase by admitting it at an agreed clearance. Recognizing such a cut without help remains open.

## Finite proof and direct checks

At a cleared start, the last issued doors fix the next doors. There are [144 possibilities](SELECTION.md#why-the-two-tests-suffice). Every worker issues at most three times per service, using the next doors in order. With W as the only buyer an opposite initial lane adds just an idle half. A change of inlet priority only permutes receipts within an intake. There is at most one receipt from D in an intake. Erasing B receipts removes the order choice, and the counts that fund future issues are unchanged.

There are two choices of endpoint for E. For each, the middle three workers of the five-site path have two possible cyclic orders each. At the two leaves the collector doors are interchangeable for this reading. Rotation of numbering is included by enumerating the last doors. The [reader](seven.py) checks all $2\cdot2^3\cdot144=2304$ cases directly. Every case reaches the correct decision on an entry. The bound 37 is attained.

On the six registered placements, each of the 24 openings and priorities has a far buyer visiting every pattern. The near buyer visits 48. The [native trials](tour.py) retain complete books on copies of all 4,608 positions and compare both traversal orders. W gives the right answer at every start, including 644 decisions on entry 37. On the two openings the independent U,B count response is respectively $7/16$ with E at D and $1/2$ with E at U on either tour. The [joint report frequency](SELECTION.md#a-prediction-at-fixed-u-and-b) also depends on the sampling rule.

## Why 27?

For a decision from W’s fresh ordinary entries alone, with one fixed integer batch at clearance, 27 is the smallest price that works uniformly. Even if W keeps all door numbers and B receipts, for each positive price below 27 the reader finds two reachable starts at W = 5 with one complete word a prefix of the opposite one. Zero produces no entries. A decision on the shorter word must give the same answer at that point on the other one.

As a direct control, take the two openings at U,B,W,D = 3,0,5,12. After 34 cleared grants by the far buyer in each, admit 26 at W. Under both inlet priorities W’s whole record with E at U is a prefix of its record with E at D. Waiting for silence would require an additional clock or an end signal. The lower bound allows hidden starting doors and excludes an earlier book, an external deadline or a different intervention.

Run `python3 -IBS seven.py`. The [joint replay instructions](SELECTION.md#reproduce-the-comparison) include the original survey and the controlled copies.
