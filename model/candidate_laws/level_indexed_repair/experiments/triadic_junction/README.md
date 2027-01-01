# What does it cost to share one bit?

**Level-indexed repair v0.1 · complete Level 0 · 1 January 2027.** Observer 3 has a private bit. Observers 7 and 19 must each read it from their first receipt. The shortest tree costs six payments. With both grants at opening and ordinary service, the cheapest successful delivery costs **eight**. For 0 writing to 2 and 24 the corresponding costs are **seven and seven**. Controlling when the second unit arrives reverses which group is cheaper.

| Writer → receivers | Three pair distances | Half-perimeter | Minimum with a second admission | Minimum with both grants at opening |
| --- | --- | --- | --- | --- |
| 3 → 7, 19 | 4, 4, 4 | 6 | 6 | **8** |
| 0 → 2, 24 | 4, 4, 4 | 6 | 7 | **7** |
| 2 → 6, 18 | 4, 4, 4 | 6 | 6 | **7** |
| 1 → 3, 25 | 4, 4, 4 | 6 | 7 | **8** |

The last two trials change all three terminals to the other register lane of the same homes. Every distance counts measured working contacts. Each price counts individual issues through clearance, including blank issues and repeated crossings. All four use the same budget of two units above the preparation. [Plan](PLAN.md) · [Local entries](books.json.gz) · [Decoded results](readings.json) · [Finite argument](PROOF.md)

## 2a and 2b · What changes at the first receipt?

Use the [earlier contact survey](../../openwave/confinement/junction/README.md). The old test brought three deposits to 5 and counted withdrawals. Here only the writer starts with an optional mark. The two recipients start empty and the other 36 working stations each have one resident. Run both messages, absent and present, with the same ready doors, grants and permissions. Each reader sees the incoming mark at credit one. Each can compare that reading with the writer through the matching payments. The experiment provides no return acknowledgment that the other reader knows it.

With one extra unit each at 3 and 5, observer 5 records the following order.

| Entry at 5 | Credit at 5 after entry | Payload when 3 starts marked |
| --- | --- | --- |
| Pay 16 | 0 | Blank |
| Receive from 0 | 1 | Mark |
| Pay 8 | 1 | Mark |

The first arm goes through 16 to 19. The other goes through 8 to 7. Only 7 can distinguish the messages. Give 3 its unit first, let that release settle and then fund 5. Now 5 learns the mark before both issues. Both readers succeed on **exactly the same six directed payments**. The laboratory supplies the admission order. Each release runs freely. Lane order determines who can pay first and supplies no elapsed duration.

There are two ways to succeed in eight payments without later funding. Give 3 both units and use two disjoint four-contact arms. Or give one to 3 and one to 27. The payments 27 → 16 → 5 bring the second unit to 5 in time to carry the mark on both branches. Moving this unit one step closer to 16 at opening makes it arrive too early. For writer 0 on the other triple, 5 receives directly from 0 before its first issue and the seven-payment tree already works.

## 2a · The price of a correct report

**[Follow-up at the same work capacity](return_work/README.md).** The one-grant difference below disappears when the two laboratories also have to agree on all future payment directions. Both spend two grants. On the very same opening two grants at 16 buy 54 payments and different reports at 19 depending on when the second unit arrives.

After each release, test the two readers separately. At clearance neither can pay. One fresh grant at either reader buys a payment to its fixed working neighbour, whether or not the reader got the bit. For the early and late trials even the complete subsequent local door sequences match when the marks are hidden. Thus the price of an ordinary issue misses a difference in information that a receiver can demonstrate.

**Ask 19 for the bit at credit two instead.** Start again with the failed six-payment release from 3 and 5. Leave every unused hand at its first working door, except for the stated setting at 27. The complete payment books of the first release match entry for entry across these settings. Observer 27 had no entry in them. Release a grant at each possible working station on separate copies, with no further interventions through clearance.

| First door at 27 | Single grants that deliver the bit to 19 at credit two | Least new grants | Successful programme |
| --- | --- | --- | --- |
| Towards 16 | 1 of 38 | **1** | Fund 16 |
| Towards 36 | 0 of 38 | **2** | Fund 16, clear, then fund 16 again |

Both successes give 19 a second receipt from 16. Changing the private bit changes that receipt. In the second setting the first grant at 16 alone gives 19 no new receipt. Zero grants cannot move a settled bank. Testing every single grant and exhibiting the successful two-grant continuation proves the minima under this fixed preparation, ordinary service and bit-independent funding. The changed hand belongs to the apparatus. The common six-payment histories alone cannot predict the repair bill. [Continuation books](repair.json.gz) · [Reconstruction](repair.py)

## 1 and 2b · A comparison that cancels all pair terms

Choose one register from each pair (9,25), (11,13), (19,23). The middle one writes. A 0 selects the first option, a 1 the second. Repeat with every register changed to the other lane. All cross-pair distances are four. The placements were selected from the survey. The table includes the two exceptions where advancing the hand at a relay misses the desired door.

| Choices | 000 | 001 | 010 | 011 | 100 | 101 | 110 | 111 | Even minus odd mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Delayed second grant, either lane assignment | 7 | 6 | 6 | 7 | 6 | 7 | 7 | 6 | +1 |
| Free from opening, original | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 0 |
| Free from opening, lanes exchanged | 7 | 7 | 8 | 7 | 7 | 7 | 7 | 8 | −1/2 |

Even and odd refer to the number of ones. Any term depending on at most two choices appears equally often on each side. This includes arbitrary pair prices, even without symmetry. Any sum of such terms must therefore miss at least one delayed reading by at least half a payment. The constant 6.5 attains that error. Selecting a junction jointly from all three choices already explains the delayed result using ordinary routes. No additional three-body interaction is necessary.

## Scope and replay

The shared-index question comes from [Arithmetic tensor geometry, §1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf). Its planar asymptotic bound and our finite comparison have different hypotheses. The [graph proof](PROOF.md) derives the common half-perimeter bound directly. The new readings establish a price for delivering or correcting one classical report. We supplied the message, doors, vacancies and funding. An inference to binding needs identified constituents, an independent physical ruler and a signed energy comparison that accounts for preparation and returned work. [Static work test](../../openwave/confinement/STATIC_WORK.md)

From this directory run the two archive checks with Python 3.10 or later. They use the committed contact survey and require no native kernel. The second pair of commands reacquires all books with NumPy and a C11 compiler.

```sh
python3 -IBS read.py
python3 -IBS repair.py
python3 -IB acquire.py
python3 -IB repair.py --native
```

The main replay checks 36 directed pair calibrations and 91 three-terminal preparations, each with both bits, both intake priorities and both independent traversal orders. These 1,016 openings include repeated controls. Each three-terminal opening has two separately funded probes. The follow-up checks both messages and both service reversals at each setting of 27. The [reader](read.py) replays the local rules and rejects an altered receipt. The [independent search](bound.py) checks the minimum over all two-grant placements and reachable choices of the doors. No change to the [reference law](../../SPEC.md) or its physical grades.
