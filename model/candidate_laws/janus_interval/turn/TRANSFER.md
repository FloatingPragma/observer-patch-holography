# Can two observers transfer a rate through more than two common marks?

**Yes, and a single later change can break the transfer.** In three launches on eighty homes the angular readings at 43 and 45 agree with fixed ratios of one, two or three to one. In a fourth launch the first two marks give three to one and the third still fits. The fourth fails by four actions.

This is the [fixed-question contact variant](README.md) of Janus Interval. Janus is the reference candidate and the final law is open. The count measures the action of the specified contact rule. A physical duration, an independent comparison of ranges and a source of gravity are open.

[Plan](TRANSFER_PLAN.md) · [Reader](transfer.py) · [Counts and digests](transfer.json) · [Exhaustive calculation](test_transfer.py)

## 1 · When is the number of actions fixed?

Write $x$ for the opening product bits and $k=Lx$ for the sum modulo two of each bit and its three neighbours. Each bit of $k$ gives the parity of the first count. If every count stays fixed, the [product recurrence](../tail/README.md#1--what-is-carried-through-a-contact) takes the successive values $x,x+k,x+k,x$ and repeats through the available words. A contact never alternates twice in succession on this cycle. Thus the correction vanishes and it suffices to compare the ordinary disagreement counts on $x$ and $x+k$.

Equal counts require equal parities, hence $Lk=0$. Each home then has either zero or two neighbours with different $k$. When there are two, exactly those two contact decisions change on adding $k$. Their sum as ordinary integers stays fixed precisely when their opening disagreements are opposite. For the two neighbours $j,l$ this is the linear condition $x_j+x_l=1$ over the binary field. Conversely, if all these conditions hold, the counts match and the stated cycle obeys the actual rule from its repeated opening.

Enumerate the kernel first. For each member solve $Lx=k$ together with the extra equations, including every free bit. Count openings, including complements, rather than distinct action patterns.

| Homes | Fixed counts | All homes active | Only 1 | Both 1 and 2 | Both 1 and 3 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 128 | 64 | 12 | 0 | 52 |
| 80 | 8,252 | 4,156 | 12 | 60 | 4,084 |

The last three columns exhaust fixed counts that are positive everywhere. All three positive counts never occur together on a stationary chart of either size. At eighty homes a two-to-one experiment with every observer active therefore has only sixty openings to choose from in this class.

## 2a · What the detector reads

Use the four [reserved openings](TRANSFER_PLAN.md). At each home compare the previous two signed directions with the first signed reply. The [five possible turns](README.md#an-independent-response-at-fixed-request) are tested without the products. Require compatibility with every recorded verdict across the 72 repetitions of each setting. The measured alternatives are the constant counts still possible within each block. A mixture over repetitions would require a separate test.

For the first three preparations the readings at 43 retain only 1, 2 and 3 respectively in each block. Home 45 retains only 1. In the fourth preparation flip the opening product at 32 in the third launch. Home 43 now reads 3 for positions one through four, 3 for five through eight, 1 for nine and ten, then 3 at eleven. At nine, seven of the 72 replies exclude continuing at three. At ten, three exclude it. At eleven, nine exclude continuing at one. Independent reconstruction of the contributing contacts from the earlier direct reports agrees in every block. All four settings use the very same requests at each seed.

## 2b · Which events are shared?

Both readers receive the same twelve successive words sent by 42. A mark is the receipt of one of these words at each reader. On each book take the count through the receiving home's preceding reply, before the next action. Thus the opening receipt defines zero at each receiver. Receipt $j$ includes exactly the actions in local replies one through $j$. The last receipt is followed by no action. The planned comparison goes through mark ten and tests the action at eleven separately.

The following entries are accumulated actions in each reader's history. Each action has the same principal parameter under the conditional qubit convention. That common factor cancels.

| Preparation | At 45 on marks 0, 4, 8, 10 | At 43 on the same marks |
| --- | --- | --- |
| First | 0, 4, 8, 10 | 0, 4, 8, 10 |
| Second | 0, 4, 8, 10 | 0, 8, 16, 20 |
| Third | 0, 4, 8, 10 | 0, 12, 24, 30 |
| Change at 32 | 0, 4, 8, 10 | 0, 12, 24, 26 |

The [affine test](../../../../Lean/Time/ClockComparison.lean#L168) uses marks zero and four to set origin and slope. The readings at marks eight and ten are held back. They satisfy the transfer in all three stationary preparations. The fourth preparation refutes extending the initial transfer even though the next mark at eight agrees.

A local apparatus performing more turns on the same number of receipts already explains every reading here. Reassigning durations between the same actions has no effect on a reply. Neither a change in transport time nor a universal gravitational redshift has been identified.
