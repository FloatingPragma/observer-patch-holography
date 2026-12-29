# Which unmarked observers can tell whose interval contained the other?

Two witnesses suffice when observers 0 and 1 both receive the unmarked pulse from another station. The witnesses ending **39576064** and **19788033** each keep their first journal entry after opening. If either issued a payment, 0's interval from receipt 1 to receipt 2 contained 1's. If both first received a payment, 1's contained 0's. Each answer is available on a positive local event. No launch name or packet label is read. These stations can recognize when they themselves issued the first payment.

The original one-grant flight ran freely to clearance. On the B3 preparation the separate job bids at B and C remained one and two. We repeated the readout with C3 and with the blank. The receiver's answer concerns the order of its [two passages](../README.md).

| Possible launch stations | Question | Minimum journals of the ten | Successful choices at the minimum |
|---|---|---:|---:|
| Four neighbours of 0 and 1 on the circuit | Which interval contained the other? | 2 | 2 pairs |
| All six, including 0 and 1 | Did 0's interval contain 1's, did 1's contain 0's, or did they cross? | 4 | 3 quartets |
| All six | In which of the four orders did their receipts occur, distinguishing the two ways they cross? | 4 | 2 quartets |

The enumeration uses each station's entire unmarked journal from opening through its second receipt. It gives each coalition the tuple of its members' journals, including all fields that could be read when those books were compared. In each source setting the stations that could never launch have identical individual prefixes across all eligible launches. The qualifying pairs for the four-neighbour question are the one named above and its complement among the four neighbours. Adding {0,1} gives three disjoint pairs. The union of any two pairs answers the three-class question. For the four exact orders, only {0,1} together with either neighbour pair succeeds. None of the ten singletons, 45 pairs or 120 triples resolves all four orders. When 0 or 1 launches, the four arrivals interleave. One containment bit alone would miss this outcome.

### A paid answer at 0

On a copy after clearance, the first witness sends one payment for a first receipt and two for a first issue. A four-link enrolled route carries the count to observer 0. The second witness incorporates its own decision along that route. On the six-launch instrument, observer 1 starts the report one link earlier. Three payments denote a first issue at 1. At 0 a first local issue also establishes crossing. All other cases use the two-witness count.

Each relay waits for an enrolled payment. Its first native issue closes its incoming frame, then an uninterrupted local burst supplies the required onward tickets. Observer 0 closes its own frame with a request to 7 and a direct reply from 7 on a different door. It records the announced answer after that positive acknowledgement. The external registration of the reporting stage, the grants, the relay permissions and the code are supplied. The original science pulse and every reporting ticket were unmarked. Neither B nor C paid or received in the reporting stage.

All twelve two-class and all eighteen three-class readings at 0 agreed with the order reconstructed independently from the original flights on each collar. With the same instrument, 0's first local entry also resolves which crossing occurred. If 0 first issued, the receipt order on a crossing is 1, 0, 1, 0. If 0 first received, it is 0, 1, 0, 1. The existing report and that local entry recovered the full four-pattern answer in all eighteen trials per collar. The binary instrument admits 42 grants and makes 11–23 actual transfers. The full instrument admits 70 and makes 13–43. Forty-two further report runs on the same copies invert a witness's decision and verify the resulting code, including cases where another witness settles the answer. These totals are per collar. The experiment conveys a causal comparison without establishing a duration in physical units.

Run `python3 -ISB read.py` to verify the [signed records](books.json.gz), including all subsets through the first qualifying size. In the reference environment `python3 -IB acquire.py` reproduces both bounded Level 202 collars.
