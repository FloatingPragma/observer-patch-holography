# A single deposit separates the two timings

**2a and 2b · Bounded Level 202, seed 1486.** On each of the [ten matching openings](README.md) a relay can distinguish which of two neighbours held the original unit. Give the relay one deposit. Each side then pays on four of nine intakes with exactly the same distribution of timed words across local visits. Together they pay on four intakes for the first single and two for the second. This uses one continuing run per preparation. It removes the [choice and weighting of two grant splits](SPLIT.md) for the visit comparison.

## How to read one release

Use the same two sponsors with 600 units each, starting in the specified order. For 21/38 use relay 23 and read its side payers 38 and 10, in that order. For 10/3 use 8 with side payers 3 and 21. An intake is a group of receipts containing one from the relay’s sponsor. Wait for the first intake numbered at least 25 with both sides present. After the **next** intake, before the relay issues, grant 120 units once. Call this intake one in the table. The late control waits one more intake before paying.

| Start | Single | First side | Other side | Coincidences per nine | Home misses two consecutive turns |
|---|---|---|---|---:|---|
| Ordinary | First | 001010101 | 001010101 | 4 | No |
| Ordinary | Second | 010100101 | 001010101 | 2 | No |
| Late | First | 001010101 | 001010101 | 4 | No |
| Late | Second | 010101001 | 001010101 | 1 | Yes |

The ordinary deposit and an alternative that tops up each job both give the first two rows. We used the top-up for the late 120-unit control. Each word repeats twelve times from intake one without dropping a transient. At home read returns on sponsor turns 61–114. All cases give five returns per nine turns. Only the last row has two adjacent misses. No common time origin is needed.

**Why the comparison works.** The first side is a rotation of the other by zero, five or three slots. Each of the 99 consecutive starting intakes 1–99 supplies an actual timed word of any fixed length 1–10. Every slot occurs eleven times. Thus each side separately yields identical word counts for both singles, while coincidences number 44 versus 22 or 44 versus 11. There is no random sample and no chosen distribution over preparations. Conditional on the absolute start, the first side already distinguishes the singles at intake two. The equality is for frequencies over visits. The observed frequencies do not establish a quantum probability law.

### Why nine is the shortest possible repeat

In the top-up experiment the six workers return to the same balances and next doors after nine intakes. The replay checks this recurrence, with both sponsors still paying. For a whole recurrence of length $L$, each door of the funded relay is used $L$ times. Write $a$ for the uses per door at the opposite relay. On one connecting arm write $b,c$ for the uses per door at the two workers, starting from the opposite relay. Write $b',c'$ on the other arm. Their net receipts and issues must balance,

$$
3a=L+b+b',\qquad 3b=a+c,\qquad 3c=b+L
$$

and likewise for $b',c'$. Thus $b=b'=L/3$, $c=c'=4L/9$ and $a=5L/9$. In particular nine divides $L$. The opposite sponsor must receive $5L/9$ returns. The required top-ups total $3L-L-2c=10L/9$. This proves the minimum period for the complete working configuration and the return count on a recurrence. The joint order still comes from the payment records. With a single deposit the remaining budget falls, while the payments repeat for the measured window.

## A second reading from the same records

The relay starts each fully funded job with a resident unit plus any remaining budget. It receives one sponsor payment and the two side bits $x,y$. The three issues therefore cost $2-x-y$ from that budget. A complete nine-intake block costs ten units in every row. As a control, supply only the shortfall after each intake until the total paid reaches 120. This yields the same eight signed books and both lists of reports as the ordinary one-time deposit, with different grant histories. The relay can record its cost without asking which side paid it.

A smaller one-time deposit predicts the first job that lacks three issues. Divide the budget by ten, count nine intakes per whole block, then stop where the cumulative shortfall first exceeds the remainder. Up to that job the issued payments are identical because the service limit is three. The budget never affects the earlier incoming payments. The independent calculation below preceded the short native tests.

| Deposit | Ordinary first | Ordinary second | Late first | Late second |
|---|---:|---:|---:|---:|
| 33 | 29 | 30 | 29 | 30 |
| 37 | 33 | 33 | 33 | 34 |

All 160 short releases matched. These readings measure the exhaustion of a supplied working budget, leaving stored energy and proper time open.

[Replay](nine.py) the [280 releases](nine.json.gz) with `python3 -IBS nine.py`. Add `--native` with `python3 -IB` to rerun both service traversals. Each opening uses both priorities, both singles and seven funding protocols. The operation came from exploring local funding rules. The clock is the specified observer's intake or issue count throughout.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=nine-intakes)
