# Which receipt brings the exact reply?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Use the [no-pulse controls](README.md) with a different question. Relay 8 asks sponsor 40, or relay 23 asks sponsor 19. Both sponsor reserves still drive the apparatus. Move the opening single between the two source stations. On half the settings the reply switches arms and arrives one or two receipts later, even though both endpoints keep the same signed books.

[First onward payment](ORDERS.md) · [Replay](return_path.py) · [Signed books](pairs.json.gz) · [Work on copies](work.json.gz)

Each receipt advances its observer's credit. At each increase of the sponsor's report, call the relay credit it first names $k$ and the sponsor's own credit $j$. Find the first relay receipt $n$ reporting at least $j$. In all 760 completed comparisons the report is **exactly** $j$ in both placements. Twelve further paired questions have no return before the records end. Each of the 20 paired settings contributes 38 completed comparisons. These repeat related patterns.

| Relay and sponsor | Priority | Single at first station | Single at second station | Paired echoes |
|---|---|---|---|---:|
| 8 and 40 | Ordinary | 10 gives 4 ticks | 3 gives 6 ticks | 190 |
| 8 and 40 | Reversed | 10 gives 4 ticks | 3 gives 4 ticks | 190 |
| 23 and 19 | Ordinary | 21 gives 4 ticks | 38 gives 4 ticks | 190 |
| 23 and 19 | Reversed | 21 gives 5 ticks | 38 gives 6 ticks | 190 |

Ticks here count $n-k$ at the relay. On copies, buying the first station's three issues costs one grant when it holds the single and two otherwise. Both stations together cost six. The result is a retrospective check on this menu.

**Example.** Use ordinary priority, opening doors 00000121 and 19 starting. Count entries from one. At credit 9, observer 8 sends through 3, 10 and 23 on entry 18. Observer 40 receives on entry 28 at credit 4 and replies on entry 30. With the single at 10 the reply goes through 23, 10 and 3 and reaches 8 on entry 25 at credit 13. With the single at 3 it goes through 23, 38 and 21 and reaches 8 on entry 27 at credit 15.

**What is reconstructed?** Match each directed payment by ordinal. A sender carries the largest credit known at its last receipt. Backtrack every payment that could still carry the exact label, allowing waits and revisits. Each leg has a unique four-payment chain. The launch entry, $j$ and reply issue entry match across placements. The outbound chain always uses the source arm. The first placement returns on that arm only in the two rows with a change. All other replies use the opposite arm.

These endpoints share a lane. Their mutual reports are reconstructed from the signed records. The native check registers each payer at one endpoint with the other endpoint on separate copies and compares the running maxima at both receivers. Both traversals preserve all eight signed books. The relay's signed book alone does not identify the reply.

**What survives a clock change?** Assume the same strictly increasing dates for identical signed endpoint books across placements, up to local origins, in common comparison units. This is an assumption about clocks that ignore differences in carried reports. Subtract the sponsor's receipt-to-reply interval from the relay's launch-to-return interval. Across placements the sponsor term and launch date cancel. The excess is exactly the interval between two receipts at 8 (word 345) or 23 (word 45), with no issue between them. No equal issue spacing is needed.

The replay fits a common payment delay of 100 and again 200 comparison units. It holds both endpoint calendars fixed across delays and all six unchanged stations' dates fixed across placements at each delay. In each case eight transfers cost the same either way. Intermediate waits explain the entire excess. The sign under the stated conversion is established. Physical delay, bearing and a gravitational interpretation remain open.

Run `python3 -IBS return_path.py` here. With model dependencies, `python3 -IB return_path.py --native` repeats the payer registrations.
