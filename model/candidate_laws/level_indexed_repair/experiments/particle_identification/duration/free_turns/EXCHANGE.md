# A return through sixteen payments

**Did news of observer 0's fourth receipt reach 11 and come back before 0 finished its fifth receipt?** Yes on one whole Level 0 sphere, no on another. Changing the first door at 26 changes the answer. The entire signed book at 0 agrees, including every incoming mask, page and pair of clock marks. Comparing the two observers' books decides the question. One additional bit with each clock mark would also let 0 decide locally.

We used level-indexed repair v0.1. The final law remains open. The count below uses news that the law already delivers. The extra bit is a proposed change to the report, tested on replays. An exchange may include many transfers and waits. Its count measures causal returns. A calibration to elapsed proper time remains open.

## 2a · What the two observers can distinguish

Start the ordinary five labels on placement one. Give 0 and 11 three units each and side zero. Other working registers have one unit. Use hand seed 267. Compare the original with side 2 at 26 in place of side 1, then separately with side 2 at 37 in place of side 0. Each release settles. These are selected examples from a search. The [plan](EXCHANGE_PLAN.md) records what was known before inspecting the packets.

Each entry below is the newest mark of the other observer known at the indicated receipt. Zero denotes no news.

| Book | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0, all three releases | 1 | 1 | 1 | 4 | 5 | 5 | 7 |
| 11, original | 0 | 0 | 0 | 3 | **4** | 6 | 6 |
| 11, changed 26 | 0 | 0 | 0 | 3 | **3** | 3 | 6 |
| 11, changed 37 | 0 | 0 | 0 | 3 | **3** | 4 | 6 |

On the original, follow the next payment along each contact after 0's fourth receipt. Match sender to recipient by ordinal. At 11 the path reaches receipt five. Follow the payments back from there.

    0 → 5 → 8 → 25 → 32 → 21 → 22 → 13 → 14 → 11
    11 → 14 → 13 → 2 → 7 → 8 → 5 → 0

The final payment reaches 0 at receipt five. On all three releases that packet from 5 carries the two marks **(4, 5)**. In the changed cases 11 knew only mark 3 at its fifth receipt. A relay can combine news from separate paths. The two maxima in a packet lose the information about whether 11 had heard mark 4 when it wrote mark 5.

The [reader](exchange_read.py) checks the issue and receipt words, clock marks and pair pages before the receiver merges them. At 0 even the direct contact reports and final confirmation fields agree. A reader confined to these local records must give the same answer on the three releases. It cannot always be right. Comparing the native books supplies the missing relation.

### Can a different choice of five labels fix it?

Placement two uses 10, 2, 26, 8 and 16. In the three examples, 0 can now tell locally. At its fifth receipt it checks the pair for 26 and 8. The two changed releases carry a page from 25 at credit three. The original has no such page. We [fixed this prediction](PLACEMENT_PLAN.md) and varied any one or two of the other 36 working hands, keeping the directions of 0 and 11 fixed.

Of the 2,593 settings, 734 match the original signed prefix and peer marks through receipt five. The page gave **717 correct calls, six errors and eleven abstentions** on those settings, including the three discovery examples. The other 1,859 settings lie outside the detector rule. Even comparing every incoming packet, two of the 38 distinct matching packet histories each admit both counts.

**No fixed placement among the 19 working lane-zero sites resolves the entire panel at receipt five.** Keep collector 19 fixed. Choose any five different sites. There is a pair of settings in this panel with the same observations at 0 through that receipt and different counts there. The pair may depend on the placement. This does not exclude using later records, a different collector or extra signalling.

The [finite check](placement_read.py) gives ten pairs covering all 11,628 choices. In the order listed they cover 9,169, 2,255, 120, 33, 19, 15, 6, 6, 3 and 2 previously uncovered placements. The payment rule never consults a label. Follow every possible origin through the actual signed transfers. Restrict its union to the five selected origins. When that union grows to exactly two, seal the page before copying the remaining pages. This reproduces the label and page rule by induction. Naming each bit by its origin accounts for every permutation of the five names. The receiving word, marks, direct reports, incoming labels and offered pages agree on each witness pair. In particular no local rule can recover the count there by changing the interpretation of the original pages.

We also [ran both openings of every witness](placement_native.py) with their actual five labels in both worker orders. All 11,628 comparisons gave identical inputs at 0 and counts two and three on the two books. For the original panel run `python -IB placement.py` and `python -IBS placement_read.py`. The [panel archive](placement.json.gz) has SHA-256 `0031a42e17193f5f5de7d9f34634540096f44b2abd34bac803eb90893172e82b`. The further native check runs with `python -IB placement_native.py`.

## 2b · A clock built from the two reports

Call 0 A and its partner B. Count reports from B that reach A, requiring news of the intervening receipt at A to get back to B before its next counted report. The first report establishes the first mark. A reading of four therefore includes three further returns. Counting the first mark separately matters when comparing to a clock started on that receipt.

For A's receipt i let f(i) be the latest B credit it knows. For B's receipt j let g(j) be the corresponding A credit. Let a be the number of counted reports at A and b the count already confirmed at B. Both start at zero. Then

    a(i) = 0 if f(i) = 0, otherwise 1 + b(f(i))
    b(j) = a(g(j))

These are the longest alternating chains ending at each observer, counted in reports delivered to A. Any last B report must come from a credit at most f(i). Taking the latest attains the largest possible earlier count because credits preserve prior news. The same argument applies at B. A strict chain reaching the other observer and returning must start earlier in the local book. Thus g(f(i)) < i when f(i) is positive, with the corresponding inequality at B. The recursion terminates and a single receipt advances either count by at most one.

At 0 the original gives **1, 1, 1, 2, 3, 3, 4**. Both changes give **1, 1, 1, 2, 2, 2, 3**. On a direct payment the recipient learns the issuer's current credit. A payment from A therefore predicts the same count at B. A payment from B after B's first receipt predicts one more at A. The first payment from B before B has any receipts would report zero.

### A one-bit reporting rule

Attach the parity of the writer's count to each existing credit mark. Forward that bit with the mark, preserving the writer. On seeing a strictly newer mark, B expects its count to have the reported parity. A expects the opposite parity. Keep the current count if its parity agrees and advance by one otherwise. The bound just proved leaves no third choice. Older or repeated marks do nothing. An observer needs a local count as well as the existing latest-credit register. The tie proves that zero extra information cannot always suffice for the isolated reader. The one-bit bound concerns extra information **per reported credit**, with the original contact and credit protocol fixed.

### Independent checks

On eight fresh complete Level 1 openings, stock four and hand seeds 9001 through 9008, we matched every working payment by ordinal. At each entry take the longest chains in the previous local book and the incoming causal past, then extend the chain from the opposite observer on a receipt at A or B. This calculation uses no credit marks as input. The two native reports and the proposed one-bit replay agreed with it on **9,205 receipts**. All **3,084 direct predictions** from the sending count agreed on arrival.

On the [combined-loss panel](VACANCY.md) we have the full endpoint books. We checked the one-bit calculation on those reported credits and the direct forecasts against matched payments. These are checks on retained reports, separate from the full causal reconstruction on Level 1.

| Level | Receipts at both readers | Direct predictions checked | Reports lost by counting only direct exchanges at 0, per release |
| --- | ---: | ---: | ---: |
| 2 | 78,586 | 26,222 | 9–21 |
| 3 | 52,176 | 17,420 | 7–20 |
| 4 | 108,070 | 36,048 | 1–18 |

For the last column retain a peer mark only on a payment from that peer and hold it between direct payments. This loses returns on all 48 settings. The counts apply to the stated openings. They give no fixed conversion of relay waits to flight time.

Run `python -IBS exchange_read.py` here for the checks and `python -IB exchange.py` in the native environment for the [acquisition](exchange.py) in both worker orders. The [archive](exchange.json.gz) has SHA-256 `c81682e323fded66f3d58ca2477448988e693b0f48d47f367998d895cb072a3d`.
