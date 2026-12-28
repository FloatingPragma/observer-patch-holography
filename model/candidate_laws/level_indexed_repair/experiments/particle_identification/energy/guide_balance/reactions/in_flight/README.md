# Two forks measure guide work during passage

Observers 2000 and 1896 can distinguish a joint release from either serial order by comparing which neighbours receive an extra paid task. On **all eight joint releases**, both tasks return to the forks' own inlet gates. On **all sixteen serial releases**, only the first-funded fork returns the task to its gate. The apparatus changes which grants can account for the ensuing arrivals at 1841. That matters for using it as a recoil detector. [Observer readings](readings.json) · [Bilateral books](books.json.gz)

A passive comparison at the same receiver identifies both marked donors in arrival order and measures the total captured work on the same preparation. When either funded probe enters the accounting, the passive decoder can name a donor that never fired. [Passive readout and disturbance control](donor_readout/README.md)

## 2a · What was paid

The two forks share bridge 1833 on the [original Level 202 guide](../../README.md). Each fork waits for its first receipt from its own inlet gate, then admits one local unit. In an otherwise identical run without that supplement, the fork makes one payment on its next service. With the supplement it makes the same payment and pays a second neighbour. That neighbour identifies the payer and ticket ordinal on its own clock. Both detectors can run in the same exposure.

| Release | Extra payee from 2000 | Extra payee from 1896 | Distinct preparations |
| --- | ---: | ---: | ---: |
| Both donors together | 2007 (own gate) | 1903 (own gate) | 8 |
| Inlet 0 donor first | 2007 (own gate) | 1833 (bridge) | 8 |
| Inlet 2 donor first | 2025 (ring) | 1903 (own gate) | 8 |

All 48 extra tasks are acknowledged on the payee's **second local credit**. To isolate the effect of a detector, leave the other one on and change only the target's dose. The complete books agree up to the target's triggering receipt in all 48 comparisons. The first payment agrees and the funded observer witnesses the added second task. “Extra” identifies a difference in work between trials. At a fork where two units are eligible, the receipts specify no preference for which unit pays which task.

The [protocol](PLAN.md) fixes the comparisons and direction rule ahead of the alternate donors and longer outlet lead. Twelve direct calibration trials cover all three sensing stations. Each receives a dose of one or two after zero or one prior witnessed payment. In the two blanks neither gate triggers. In eight single-donor standards only its own gate receives extra work from the two-fork instrument. In separate exposures bridge 1833, challenged on its first receipt from 2000, always pays observer 1838 on that neighbour's first credit. Its extra work is insensitive to joint versus serial release. Removing the three gate marks, or moving them to the preceding joins, preserves every physical payment and local clock. Switching the two probes on only after capture makes 2000 pay 2025 and 1896 pay 1833 in every pair.

## 2b · Which part of the flight survives

On the short guide, the joint donors 2027 and 1835 produce the two acknowledgements at 2007 and 1903 before 1841's second credit. “Before” here follows chains of matched tickets and local journal entries. All eight acknowledgements from the four short joint flights satisfy this comparison. On the longer guide, five of eight do. The other three acknowledgements and the second capture are unordered by those tickets. The serial programme admits the second donor when 1841 receives its first payment. The pair of work witnesses can pool their books after the run.

Adding the probes preserves 1841's two payers and their order in **all twelve short-guide trials**. It changes them in **all twelve long-guide trials**. In ten, observer 1841 receives from previously unused side 328. The other two reverse the ordinary payer order.

Even matching the receiver's two payers misses a disturbance. On the short joint flight from 2027 and 1835 the original record admits exactly one accounting of their grants at 1841, in the order **2027, 1835**. With the detectors on, the first receipt can draw on 1835 or the local supplement at 1896. The second can draw on 2027 or the supplement at 2000. All four combinations fit the actual tickets and local admissions. Across **all eight joint trials** the original ordered donor assignment is excluded. These statements follow by allowing each issue to spend any excess actually available there. No mark or rule for choosing among identical units enters this count. [Funding reconstruction](funding.py)

The guide thus has an independently calibrated, order-sensitive work measurement. The admitted supplements and the altered terminal funding keep its magnitude from fixing the undisturbed guide's impulse. For OW-02 and the energy–momentum comparison in OW-30, a recoil calibration must connect the response to momentum while preserving or independently reconstructing the original scientific assignments. The equal- and unequal-mass accounts in the [reaction comparison](../README.md) both remain possible.

Run `python3 -IBS check.py` to check the receipts and all compatible funding assignments. Run `python3 -IB acquire.py` to repeat the native exposures. The independent repeat with `--collar 5` reproduces the three-collar books byte for byte. The acquisition also checks all three physical neighbours and incoming priorities at every station that writes and checks that no payment reaches a truncated boundary.
