# Two observers time the same free payment in opposite directions

On bounded Level 202 opening 1503, one payment followed the path **11 → 2 → 9 → 2 → 11 → 22 → 39 → 20 → 9**. Observer 11 sent it at credit 1988 and received it back at 1989 after four transfers. Observer 9 sent it at 1963 and received it back at 1964 after six transfers. The two round trips share the same 9→2→11 tickets. This was grant 40 from 47 on placement 1. All eleven shortest echoes at 11 on this opening overlap a shortest echo at 9 within the same grant. [Bilateral tickets, local dates and control openings](readings.json)

| Opening | Returns to 9 after visiting 11 | Returns to 11 after visiting 9 | Four-transfer returns from 11 | Overlap a six-transfer return from 9 |
|---|---:|---:|---:|---:|
| 1499 | 133 | 206 | 15 | 0 |
| 1500 | 145 | 199 | 45 | 15 |
| 1501 | 176 | 210 | 14 | 4 |
| 1502 | 110 | 167 | 17 | 9 |
| 1503 | 162 | 184 | 11 | 11 |

Each row covers sixteen source placements, with 64 successive ordinary grants from observer 47 per placement. The only moving surplus follows the outgoing ticket of each working holder until it reaches an outlet. The reader enrols an excursion from either apex until its next receipt in that grant. It counts the excursion if the opposite apex received and forwarded that unit. Every counted excursion advances its caller by exactly one receipt. The preparations, source funding and the grant boundaries come from the [original acquisition](../../../../README.md). Opening 1503 belonged to its held archive. The detailed route and sign comparisons here use the existing books retrospectively.

## Why six transfers in one direction and four in the other?

The occupants of 9 and 11 each have three working doors. Their journalled contacts have one common neighbour, 2. The journalled neighbours of 9 have no door to a neighbour of 11, so no path between the apices has exactly three transfers. The only possible four-transfer round trip uses 2 on both legs. At 2 the next outgoing doors cycle through 9, 11 and 1. The sequence “pay 9, then pay 11” is possible on successive issues, so 11 can get a four-transfer echo from 9. The sequence “pay 11, then pay 9” requires an intervening issue to 1. This excludes a four-transfer echo from 9. A five-transfer tour would require a three-transfer leg. The measured shortest tours, six from 9 and four from 11, attain both lower bounds on every pooled opening. All three possible cyclic orientations at 2 occur among its three neighbours and every reversed orientation is absent.

Two checks establish signal identity. A full reader walks each unique surplus and matches every issue to its receipt. A separate local reader numbers tickets on each directed channel within the enrolled grant. For a proposed four-transfer echo it uses only the caller, responder and relay journals. It checks the relay's four consecutive entries, the responder's receipt and immediate issue, and the caller's issue and next receipt. Both counts agree grant by grant. The local reader uses the shared grant enrollment and the single-surplus preparation. An independently funded clock would require an additional carrier-identity test. [Exact reader and controls](read.py)

The measured asymmetric transfer count follows from local service. If one scale converted both minimum counts to the same reciprocal proper distance to relative tolerance ε, the intervals would need to overlap, requiring 6(1−ε) ≤ 4(1+ε), hence **ε ≥ 1/5**. The two one-credit durations still allow different path lengths and service times in the observers' physical reconstruction. A comparison of local receipt units, an identified path and independently bounded travel and service are needed to infer a change in proper range from these instruments. The [active apex calls](../README.md) use separately funded reference donors and answer a different reading.

## Can the four-transfer count read the signed source?

Each of the sixteen equally weighted placements has four earlier donor choices. Their local payment books determine the parity of the four choices. Let C be the total number of four-transfer echoes from 11 in the 64-grant exposure at one placement. For **any** fixed scoring rule f(C), the difference in mean score between the eight odd and eight even placements is:

| Opening | Odd mean minus even mean |
|---|---|
| 1499 | [f(1) − f(2)] / 8 |
| 1501 | 0 |
| 1502 and 1503 | [f(2) − f(1)] / 8 |

On 1500 the difference is [−f(1) + 3f(2) − f(3) − 2f(4) + f(5)]/8. The frequencies for every placement are in the deposited [record](readings.json). No single conversion of this count yields a strictly positive area contrast on all five openings. On opening 1503 even placement 10 and odd placement 11 give zero four-transfer echoes each. The six-response area reader distinguishes just this paired source switch. The [mean-volume implication](../mean_volume/README.md) still requires an independently measured physical area, normal height and volume on the same prepared face. Other counts and the observers’ earlier books can distinguish further preparations.

Run `python3 -ISB read.py` to check the deposited results against the original 5,120 free grants.
