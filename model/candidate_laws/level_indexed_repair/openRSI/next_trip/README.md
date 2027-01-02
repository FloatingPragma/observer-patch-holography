# Which observer needs to report before 226 sends?

**2a and 2b · Bounded Level 202, opening 1522 · OW-26 and OW-27 calibration.** On [640 preparations](../../experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/flight/README.md), the prior records of 145 interior observers give 590 distinct descriptions. **606** is the smallest refinement that preserves these descriptions and determines the next trip. It can be obtained by asking at most two yes-or-no questions. If several observers can be instructed to reply only on a specified receipt, **one positive reply** per ambiguous trial is enough. No decision needs to rely on a missing reply in this last comparison.

[Replay](reports.py) · [The fixed panel of three](../../experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/flight/README.md#why-three-additional-observers) · [Changing two exterior correlations](../../experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/flight/SEPARATION.md)

## Records and prediction

Take the same completed two adjustments and then the unmarked single release at 226. Keep both ordered lists of incoming payers, at 226 and 389, and the number of the first receipt at 226 following the first visit to 389, allowing absence. Count on the respective local books after release. The last number requires the matched passage traced through the other books. There is no claim about elapsed flight time.

Use the joint depth-eight record **before** release, including the earlier balances that distinguish the sixteen first preparations. The only extra readings below are first incoming payers on the second adjustment. A reader knows the catalogue. For a given interior record it forms the set of compatible trials and the list of distinct trip answers on those trials. A single answer needs no further report. Otherwise select questions by the **set** of possible second donors. The actual donor is withheld. This is an exact retrospective decoding result for the measured menu, with access to matched records. The catalogue provides the answer table.

| Preparations per interior class | Number of trip answers | Such classes | Preparations |
|---:|---:|---:|---:|
| Any with a unique answer | 1 | 580 | 596 |
| 3 | 2 | 2 | 6 |
| 5 | 2 | 4 | 20 |
| 3 | 3 | 2 | 6 |
| 6 | 4 | 2 | 12 |

Distinct answers inside one class must stay distinct. Counting one class for each such answer gives $580+6\times2+2\times3+2\times4=606$. In each protocol below the transcript within a prior class is identical exactly for identical answers. The fixed panel of three entire books makes 614 classes. The difference is eight unnecessary distinctions **for this prediction**. A further intervention or a new calibration may require them.

## One selected observer per question

Ask for the first payer, or for a binary function of that reading. Allow “none” after the adjustment clears.

| Possible second donors within an ambiguous class | Which reading to request |
|---|---|
| 45, 91, 159 | At 45, was 26 first? |
| 51, 103, 105, 113, 187 | At 191, was 226 first? |
| 51, 103, 105, 113, 195 | At 195, was 240 first? |
| 103, 185, 187 | Ask 191. It gives none, 236, 148 respectively. |
| 51, 103, 105, 185, 187, 195 | Ask 191. A first payer of 226 groups the first three, 148 identifies 187. After none, ask 195 whether 240 was first to separate 195 from 185. |

**Minimum of 48 local replies across the menu.** The last row needs more than one question in the worst case. The reader checks every single additional local signed book, including blanks. Each leaves at least two trials with different answers indistinguishable within each six-member class. A second question is therefore needed on at least two members per such class, giving at least $44+4$ replies. The table attains the bound. This cost counts one complete answer per address requested, with a common deterministic decoder.

**Binary replies only.** The three-answer classes take one bit for “none?” and, when needed, another for “236 first?”. In the six-member classes ask 191 whether anyone paid. If yes ask whether 226 was first, otherwise ask 195 whether 240 was first. This has depth two and costs 60 bits over all 640 cases. Four distinct answers require four depth-two leaves at this depth limit. Three answers on three trials require at least five bits in total. These lower bounds and one bit per remaining ambiguous trial give 60.

Allowing depth three reduces the total to 58. On the last row ask 191 first about 226, then if necessary about 148, and only then ask 195 about 240. Each such class has multiplicities 3, 1, 1, 1. After removing redundant decisions the binary tree has either four depth-two leaves or depths 1, 2, 3, 3. Assigning the shortest path to the triple costs 11 bits for the six trials. This is minimal even allowing a label to appear at several leaves, since retaining its shortest code can only lower cost. Counts assume one appearance per preparation, a known prior record and free selection of the next address. They exclude the cost of attaining that record.

## One positive receipt report

Allow several observers to inspect their own identified segment and report only if their **first** receipt satisfies a local predicate. Within each ambiguous class choose the following listeners. A report identifies its sender.

| Same five rows as above | Local trigger and reply |
|---|---|
| 1 | 45 reports its first payer. |
| 2 | 187 reports its first payer. |
| 3 | Either 107 or 195 reports having a first payer, without giving the name. |
| 4 | 140 reports its first payer. |
| 5 | 191 reports a first payer of 226 or 148, including the name. Observer 195 reports a first payer of 240. Observer 285 reports a first payer of 232. |

Exactly one trigger fires on each of the 44 trials. Its positive report suffices without waiting to declare any input absent. One such report per ambiguous trial is minimal when the decoder must decide from received reports alone without timing or an end marker. Sender identity and selection of the listeners carry information. There is no claim of one binary bit in this protocol.

All three costs refer to records made by the process. The comparison itself assumes the prior record and trial boundaries are available, and that reading the entries does not change the release. No extra message was purchased. A physical transmitter would have to retain the matched readings through delivery, with a control for perturbing the next trip. The quotient here covers this one instrument, with no extension to general field probabilities, geometry or arbitrary further experiments.

Run `python3 -IBS reports.py` here. It uses the [original archive loader and path matcher](../../experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/flight/read.py), checks both directions of the transcript equivalence and verifies the reply counts.
