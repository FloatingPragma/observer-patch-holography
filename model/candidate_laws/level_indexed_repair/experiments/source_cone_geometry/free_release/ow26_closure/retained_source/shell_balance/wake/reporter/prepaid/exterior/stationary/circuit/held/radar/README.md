# Observer 20 takes a radar reading at the source detector

Observer 20 receives the original science signal from 23, seals its own outgoing pulse, and listens for an echo. A named neighbour adds a second seal only after receiving that pulse directly from 20. The receipt reader requires a direct return from the same neighbour carrying both seals. Replays without either seal reproduce every local issue and receipt.

**The original B-source reading already launches an echo.** On B3, 20's first science issue sends its pulse to 23 after receipt 2 on its own cumulative clock. The second 23→20 science payment returns both seals on receipt 3. This takes no radar grant. The echo arrives before the first later receipt that fills C. On C3 and the blank, the identifying issue points to 115. There is no direct echo in the original exposure. Giving 115 one grant at the marked arrival still produces no direct return. Two grants produce an echo on 20's receipt 2 after release at receipt count 1. The opening source prices survive the return.

### Hold the reflector fixed

Enroll 23 before either source is chosen. At the marked arrival, 23 admits two grants. If 20's first issue misses the enrolled reflector, 20 admits two grants just after that issue. If it hits, 20 waits for the direct echo before admitting the two grants. Every row spends the same six science grants and four apparatus grants.

| Source preparation | B and C work prices at return | Outward and return tickets | Receipt count at issue → receipt at return on 20 |
|---|---|---|---|
| Three grants to the B donor | 1, 2 | First 20→23, second 23→20 | 2 → 3 |
| Three grants to the C donor | 2, 1 | First 20→23, second 23→20 | 1 → 2 |
| Blank | 2, 2 | First 20→23, second 23→20 | 1 → 2 |

23 records zero further incoming payments between receiving the pulse and sending this return. The readings give one receipt tick at 20 for the same target and route on both source placements.

**The guide changes the turnaround.** On B3, the [early and delayed grants at 113](../../priority/README.md) both reproduce the original identifying issue and its one-tick echo. A matched grant at 23 when 113 first receives a payment gives the same returned ticket and the same reading at 20. With the grant at 23, its own receipt from 18 comes *after* it sends the echo. In the original and 113 controls that receipt comes *before* the echo. One tick at 20 therefore covers different turnaround records at 23.

### A second reflector tests the reading

On C3, enroll 115. Its local sequence through the return is exactly the same on two copies. It receives 20's pulse, pays 124, pays 118, then pays 20. Its own count of intervening receipts is zero. Both copies admit two grants at 115 at the marked arrival, and two at 20.

| When 20 admits its grants | 20's count at the first 20→115 issue | 20's receipt at the first 115→20 return | What arrives between them |
|---|---:|---:|---|
| After the return | 1 | 2 | No incoming payment |
| At detection, before emission | 1 | 3 | First 27→20 payment |

Both returns precede the first later receipt into vacant B. The blank gives the same change while both landmarks are still vacant. This identifies the additional event behind the apparent doubling of the radar reading.

**What does that say about range?** Suppose each of 20's receipt intervals lasts the same proper duration *P* in both copies, and successive local entries are strictly separated. In the first copy, emission falls between receipts 1 and 2 and the echo arrives on receipt 2. Elapsed proper time lies strictly between zero and *P*. In the second copy emission still falls between receipts 1 and 2 but the echo arrives on receipt 3. Elapsed proper time lies strictly between *P* and 2*P*. Thus a uniform local period and a fixed total echo latency cannot both explain the two records, even allowing an unknown emission phase. There is no positive lower bound on the difference between the durations. Allowing coincident local entries permits the two bounds to meet at *P*.

Adopting units with light speed one, half the elapsed proper time would be the radar distance assigned to a prompt reflection. Here the turnaround has an unresolved proper duration and can include outgoing jobs. Neither that duration nor *P* is calibrated. The experiment therefore bounds the complete echo conditionally and establishes no numerical change in physical separation. The blank, the preserved source reversal, and the identified intervening payment isolate a timing effect of the apparatus itself.

The independent [reader](read.py) verifies matching payloads at both ends and orders separate issues and receipts. Initial and final work bids are checked on independent copies. For every reported source-preserving echo, its receipt at 20 precedes the first later payment to each initially vacant landmark, or that landmark receives nothing. An occupied payer retains its last unit. The programmed grants use only local journal events. Source formation, guide settings and apparatus budgets are supplied. No scheduler duration enters the comparison.

Run `python3 -ISB read.py` here. With the reference simulator environment, `python3 -IB acquire.py` reproduces the [complete archive](books.json.gz) on Level 202 collars of widths 14 and 18. Each of the 48 programmes runs with both marked and unmarked journals.
