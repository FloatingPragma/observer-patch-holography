# Can both observers record which station was funded?

On opening 6000, observer 1's measurements left the same two possibilities, **16 and 19**, in two different trials. It sent the same message both times. Observer 0 combined that message with its own readings, replied **16** in the first trial and **19** in the second, and received a positive acknowledgment from 1 in both. The identification reached both local notebooks on the same continuing bank. [Native books](books.json.gz) · [Decoded readings and local clocks](readings.json)

## 2a · Seven measurements on two complete Level 0 openings

On opening 5007 the observers used [serial probes](../README.md). On opening 6000 they used [alternating probes](../../alternating/README.md). Each compared its paid directions and admission marks against its own dictionary of 38 possible donors and the blank. Observer 1 sent the smallest index in its remaining class. Observer 0 used that index to recover the class, intersected it with its own candidates, and sent its answer back. Observer 1 checked membership in its own class and acknowledged the result.

| Opening and launch | Candidates at 0 | Candidates at 1 | Class sent to 0 | Answer returned to 1 | Ack received at 0 |
| --- | --- | --- | ---: | --- | --- |
| 5007, station 28 | 28, 31 | 28 | 28 | 28 | Yes |
| 5007, station 31 | 28, 31 | 31 | 31 | 31 | Yes |
| 5007, blank | Blank | Blank | 38 | Blank | Yes |
| 5007, station 28, one bit flipped | 28, 31 | 28 | 29 | Inconclusive (63) | No |
| 5007, station 28, class 31 substituted | 28, 31 | 28 | 31 | 31 | No |
| 6000, station 16 | 1, 16, 33 | 16, 19 | 16 | 16 | Yes |
| 6000, station 19 | 19, 25, 29, 30, 32, 34 | 16, 19 | 16 | 19 | Yes |

## 2b · How the acknowledgment reaches observer 0

The receiver marks two exposures with its own local admissions. Each exposure it funds with 162 units yields 258 arrivals. A further 162 units at the sender gives 147 additional arrivals in the chosen exposure. Thus the receiver distinguishes **405 then 258** from **258 then 405**. Six such pairs communicate the class, six return the identification, and one conveys the acknowledgment. Each trial spends 6,804 reporting units, including the admissions that close the last exposures. The apparatus supplies the funding, clearance protocol and code. [Protocol](PLAN.md) · [Acquisition](acquire.py)

For both complementary trials, observer 0's acknowledgment marks were at credits **7,860, 8,118 and 8,523**. It counted 258 arrivals in the first exposure and 405 in the second. In the substituted-class control on 5007, observer 0 inferred 31 from the altered report and sent that answer to observer 1, which rejected it. Observer 0's acknowledgment marks were **8,080, 8,485 and 8,743**, giving 405 then 258. The last exchange makes that disagreement visible to 0. Agreement in these five honest trials concerns the identity of an enrolled funding preparation. The reliability of other reports and the physical calibration of electric charge remain open.

Run `python3 -IBS verify.py` to decode the seven archived cases from the receipts. Run `python3 -IB acquire.py` with the native dependencies to reproduce the banks.
