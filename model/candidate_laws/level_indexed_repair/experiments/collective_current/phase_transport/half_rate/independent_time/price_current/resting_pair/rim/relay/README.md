# Which receipt at U completes the return?

**2a and 2b · OW-03.** X can name the returning ticket and its intake at U from just two local receipts. On the new six-grant releases this worked on **120 of 120**. The [resting bill](../TIMING.md) gave the right intake on 112. The difference comes from which payment the relays forward next.

## The same book can contain both answers

Take the blank on opening 54, first Level 202 mounting and ordinary priority. Start with U’s next payment to C from intake 11 onward. At each relay follow the next payment to the named station after receipt, including issues on that intake. Use U → C → X → H → X → C → U. Number each directed contact from release. An intake groups receipts before a worker’s next issues.

| Blank | Six ticket numbers | Waits at H, then X | Which C payment completes the route? |
| --- | --- | --- | --- |
| Original | 6, 6, 6, 7, 8, 8 | 1, 1 | 8 at U’s intake 17 |
| Three extra grants at 64844, 65238 or 65256 | 6, 6, 6, 7, 7, 7 | 0, 0 | 7 at U’s intake 15 |

U (65180) records **both** payment 7 at intake 15 and payment 8 at intake 17 in every case. Its first 96 free entries agree. Entry 97 differs. The original route misses the earlier connection. No change in the travel time of one identified ticket has been measured. On the two other [price misses](../TIMING.md), either single capture with three extra grants at 63134, U’s first 40 entries agree with the corresponding control. X waits one more intake and the route takes payment 8 at intake 16.

## What X can predict

At X (65176) stop on the 19th receipt after release, even mid-intake. Take only payers 18 and 19. Write C for 65183, H for 65165 and J for 65155. The [rule](PLAN.md) was chosen after examining the three-grant trials. It uses the first mounting and ordinary receipt order. Its inputs contain no opening label, grant site, bill or U record.

| Payers at X | U departs | H waits | X waits on return | C → U ticket | U receives |
| --- | ---: | ---: | ---: | ---: | ---: |
| C,C or C,H or H,H | 11 | 0 | 0 | 7 | 15 |
| J,H | 12 | 0 | 0 | 8 | 16 |
| C,J | 11 | 0 | 1 | 8 | 16 |
| H,J | 11 | 1 | 1 | 8 | 17 |

C waits once on the return. All other waits are zero. Under the [six-control clock assumptions](../TIMING.md), the six passages together take three U intervals. Adding all waits gives the final intake. The prediction above is scored against the actual tickets before this separate duration check. The check can use later records. Individual flight times and an absolute second remain undetermined.

On all three panels X records payer 19 **before** issuing even X → C ticket 7. C receives that ticket before issuing C → U ticket 7. This establishes causal priority. It gives U no message containing the payer pair. At 65256 in the three-grant test, even tracing all matching ancestors within the four route books through U’s intake 14 yields identical prefixes on the two blanks, ending at entry 32 at X. X first distinguishes them at entry 37, its 19th receipt.

## Changing the release

Each panel uses four preparations at each of 30 rim workers. Only the extra grant amount changes. Joint success requires the departure, all five waits, the returning ticket and U’s intake. The [reader](read.py) checks the hashes and directed tickets for all 166 free books on every release.

| Extra grants | Design | X joint | Bill alone, intake | Intake changed from +3 |
| --- | --- | ---: | ---: | ---: |
| [3](../runs.json.gz) | Exploration | 120 | 115 | — |
| [1](one.json.gz) | [First test](PLAN.md) | 120 | 120 | 5 |
| [6](six.json.gz) | [Stress test](STRESS.md) | 120 | 112 | 3 |

All five exceptions disappeared at one grant and returned at six. The **three new changes** at six grants were blanks at 64842, 65198 and 65212. All moved from intake 17 to 15. In particular 65198 ties the blank control through entry 36 at X. The 117 repeated answers and the three changes use the same preparations. Every payer pair occurred in the exploratory panel.

**Clock check.** All 360 altered releases pass the separate return calculation with the [original calibration](../TIMING.md). Positive ordered dates fit the 31 books, and all 17 gaps through U’s intake 18 have the calibrated duration. Every route here has already returned by intake 17. We checked this shorter span after seeing the longer test fail.

The earlier **21-gap test** passes on all one- and three-grant releases but only **111 of 120** at six. Seven releases first receive P and S together at intake 21 (64170 all four, 65238 B and both, 65256 both). One does so at intake 19 (65244 both). One loses the required direct return across gap 18 (64842 both). The earlier routine stops when a required payer set changes. The [reader](read.py) checks the same contacts and duration equalities one gap at a time to keep the earlier results. No duration change is inferred from a missing calibration.

**Size of the reading.** On the three-grant panel, no single fixed payer among the first 19 at any of the four route stations distinguishes all dates. Even the full local prefix through receipt 19 leaves ties at each station other than X. If the bill is given, one bit suffices here. If payer 19 is J, predict 17 on the blank and 16 on a single. Otherwise predict 15 on those arms. Always predict 16 on the double.

**Transfer fails.** On the earlier unperturbed A and B preparations, first mounting and ordinary priority, all twelve releases on 54, 71 and 84 match jointly. The other twelve on 1, 12 and 3 all miss at least one target. On opening 3 with A alone, X predicts intake 15 correctly but names ticket 7 instead of 8. On opening 1 with A alone it predicts 16 instead of 17. On the earlier Y and H apparatus only 10 of 24 match even as grouped contacts. Those controls allow an initial extra payment at X and carry no timing claim here. This is a reading for a specified release and receipt order. It identifies no particle or universal clock rate.

Run `python3 -IBS read.py` here. With the native controller, `python3 -IB acquire.py one` and `python3 -IB acquire.py six` independently repeat the acquisitions and compare decompressed bytes. Grant changes enter the common release budget, leaving the initial holdings, paid preparation and resting probes unchanged.
