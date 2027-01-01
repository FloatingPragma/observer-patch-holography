# What all four books determine without a survey

**2a and 2b · OPH-15 and OW-26.** On one balanced four-home circuit an issue by 33 can carry **three different registered prices with identical signed books at all four homes**. Even the local funding entries, the two earlier control bits at that mark and the independently calculated work volumes agree. The laboratory can distinguish the orders by its purchase boundaries or an ordered collector record. The passive observers 0, 7, 33 and 65 have neither.

[Eight native circuits](passive.json.gz) · [Path recovery, classification and controls](passive.py) · [Active comparison](LOCAL.md)

[Registered reports](MONITORS.md) give a sharp bracket on the credit clock of 0. [The signed payment paths](PATHS.md) support a different entropy comparison, measured by matching tickets with 0.

## The same payment on the same clock

Use the Level 2 aperture at seed 2026 with reversed priority. Clear each single grant before admitting the next. Use the [known warm-up](BLIND.md) followed by 864 science purchases. At balance each recurrent opening and buyer occurs four times. At science positions 6, 12 and 18 there begin five-purchase windows, each with next doors 1210 in order 0, 7, 33, 65. The three windows use the orders below in succession. For each window replace just that order by either of the other two, giving six controls.

| Order | Next doors at the marked issue | Last payee of 0 | 0 and 7 reference count per 36 | Last 0–7 contact |
|---|---|---|---:|---|
| 33,7,7,65,65 | 1220 | 33 | 7 | empty |
| 7,7,33,65,65 | 2220 | 7 | 3 | 0 paid 7 |
| 7,7,65,65,33 | 0220 | 65 | 2 | empty |

Observer 33 identifies its own issue on outlet 1. Including warm-up these are issues 8, 11 and 14 in the three windows, after 2, 3 and 4 receipts on its credit clock respectively. For example, **issue 8 after receipt 2** can occur in any of the three rows. It is the same signed issue in all the records. The movable grant at 33 goes straight to collection. The other four purchases in the window never visit 33. Moving the issue changes where the laboratory samples the other homes.

In every control all signed entries, the local positions of every grant and the collector total agree exactly. Among the archived fields only the cuts change. At every other issue marked by 33 the registered closing doors also agree. These predictions preceded the eight native runs, using the transition census to choose the orders. The [work volumes](BUDGETS.md) use the earlier matched survey copies. They agree at the three settings for budgets 1 through 18. The same cyclic permutation of the three leaves matches the six ranges and preserves the restoring increment, so the volume equality extends to every budget.

Both [internal-contact controls](INSIDE.md) agree. At this issue 33 starts the purchase, every leaf last paid a collector and 7 used the same numbered collector door as 33. Yet whether 0 last paid 7 changes. In a separate control swap 33,7 to 7,33 directly after warm-up at 0000. All passive books agree again. At issue 4 of 33 after receipt 1, the condition that all leaves last paid collectors changes from false to true.

## A sign the observers cannot infer

There are 144 marks at outlet 1. At balance the three displayed full-pair outcomes have counts 28, 12 and 8 respectively. Mix a fraction $t$ of one altered circuit into the balanced preparation. Take the derivative at zero.

* Replacing the first row by the second gives the [full-pair entropy](README.md) slope $\ln(7/3)/144$. Replacing the second by the first gives its negative.
* The selected stratum has 48 marks, of which 16 record 0 paying 7. The same two changes give [conditional contact entropy](INSIDE.md) slopes $\pm\ln 2/144$.

The probability law of the four passive books stays exactly fixed throughout these mixtures. Every statistic of those books therefore has derivative zero. This also holds for the entire common causal history reconstructed below. The successful [area calibration](THIRTY_EIGHT.md) uses a registered comparison on a more informative experiment. The proof here rules out inferring its varying entropy term solely from the passive records. It does not forbid observers from making the extra comparison.

## The complete passive comparison on this aperture

For a single science purchase a transition consists of the four next doors before admission and the buyer. Use a fixed, known opening and allow arbitrary finite lists of cleared single grants, with no hidden resets. Identify a marked terminal issue by its home and issue ordinal. Consider a function of **that transition alone**. It is recoverable from the four signed books for every admissible history **if and only if it is constant on transitions with the same ordered path of numbered payments**.

First recover the paths. There is only one travelling unit during a purchase. A receipt is followed by the issue that passes the unit on. An issue with no paired receipt starts a purchase. Match each nonterminal issue to its receipt by directed edge and ordinal, then follow the links until collection. The terminal issue has a unique path. The [reader](passive.py) performs this recovery before looking at the supplied purchase cuts.

Order paths by their order at every home they both visit and take the transitive closure. Any two possible schedules giving those books must respect that order. Conversely, incomparable paths visit disjoint working homes. Consecutive such paths can be swapped without changing a signed word, funding position or later door. Every linear extension is obtained by these swaps. To see this, move its first element left in the original order, crossing only incomparable elements, then repeat on the remainder. The collector acts only as a sink in this argument. Disclosing the ordered collector list or a timing channel between disjoint purchases changes the comparison.

For necessity, join two transitions whenever moving one disjoint purchase past the marked one changes the former transition into the latter. Each edge is witnessed by two equal-book experiments with the same marked issue. Every recurrent start is reachable after warm-up by a common prefix. Hence a universally recoverable function must be constant on each connected component. The exact census gives **51 components and 51 distinct numbered paths**. Each component contains just one path, proving the converse to recovery by path. This classification need not exhaust the information available in a particular longer book.

| Transitions per component | 1 | 2 | 3 | 6 | 12 | 21 |
|---|---:|---:|---:|---:|---:|---:|
| Components | 15 | 15 | 6 | 9 | 3 | 3 |

Of these 51 paths, 30 fix both partner prices, 18 permit two ordered pairs of prices and three permit six. The contact conditioning bit is fixed on 42 paths and varies on nine. An [active restoring survey](LOCAL.md) changes what 0 records and resolves the buyer and closing doors on every path. The physical question is which records the observers can actually compare in the proposed experiment.

Run `python3 -IBS passive.py` here, or `python3 -IB passive.py --acquire` to repeat the eight banks in the reference environment.
