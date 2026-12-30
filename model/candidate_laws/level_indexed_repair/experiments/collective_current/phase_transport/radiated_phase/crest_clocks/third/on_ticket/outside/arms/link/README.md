# Two local readers predict a distant clock

[Two reports separated by 512 intervals](TRANSFER.md) reduce the uncertainty from unknown pilot phases. The calibration across preparations remains open.

**The same ten entries at 62737 can span two, three or four marks at 1945.** Observers 63154 and 62815 tell the three cases apart using one comparison each. They also tell them apart when both lines lose the second report. This measures a count on an installed clock. Its rate in proper time remains open.

These are bounded Level 202 preparations of level-indexed repair v0.1. The final law remains open. [First plan](PLAN.md) · [Three routes](ROUTES.md) · [Two lines](SECOND.md) · [Two order comparisons](ORDER.md)

## One receiver without a pilot

**One resident unit lets 1945 predict the guide count from a single book.** In a new set of 36 preparations, the native law settles the entire bounded patch without further grants, collection, holds or a pilot. The prepared routes and initial holdings are still supplied. [Empty receiver plan](PASSIVE.md) · [Resident plan](RESIDENT.md) · [Native run](passive.py) · [Reader](threshold.py)

A rotating junction at 63201 sends an opening payment to 63206 and gets it back. Together with the first report from 63112 this funds a payment back to 63112 and a first signal through 63152. The next report goes through 63206. Each intermediate station on both routes starts with a resident and points along the route, except for the first turn at 63206. The reader checks every forward payment. The first path ends at 1922 and the second at 1932. Both pay 1945.

With 395 stations on each path and an empty receiver, all three cases give the same book. Shortening the second path by six and then eight stations makes the **two** orders together distinguish the three cases across preparations.

With a resident, keep the difference at six. The second report reaches 1945 two transfers early, in the same intake or two transfers late. If only one arrives, the next opportunity forces an issue to 1950. If both arrive together, both receipts precede that issue. This follows from the one-unit reserve and ordinary service. Only the following entries are needed.

| First two receipts at 1945 | Position of the issue to 1950 | Predicted marks in the powered comparison |
| --- | --- | ---: |
| 1932 then 1922 | Between them | 2 |
| Either order | After both | 3 |
| 1922 then 1932 | Between them | 4 |

The prediction holds on all 18 resident trials, with lengths (395, 389), (397, 391) and (399, 393), either priority and all three source routes. Each is compared with both guides. The books at 62737, 62742 and 62832 agree with the corresponding powered trials and 63112 agrees through the two reports. The passive observer reads a threshold in a prepared race. Its own receipt count is two in all three cases. No conversion to proper time follows.

Run `python -IBS threshold.py`, then with native dependencies run `python -IB passive.py` and `python -IB passive.py --resident`. Both collars and opposite service enumeration must agree.

## 2a · What the clock reads

In a single run, 1950 launches a unit on a [returning guide](../../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/README.md). Observer 1945 pays the pilot marks that 1950 counts. It also receives two reports about another exchange. Count how often 1945 pays 1950 between those reports. No service dates, work prices or optical data enter the count.

At the other end F (62737) pays P (63112) then R (62742) in the same issuing visit. R pays F back. F pays B (62832). B can answer directly, exchange with 62793 first, or exchange with 62839 then 62793 first. The opening holdings and hands select the route. The next joint issues to P and R close the interval. Every F book reads `4501324501`. P responds to each payment from F by paying 63201. That station funds a return to P as well as sending the report onward.

| Exchanges at B | Signed steps from the first payment to R to the second | Uninterrupted marks at 1945 | 63154 | 62815 |
| --- | ---: | ---: | ---: | ---: |
| None | 4 | 2 | 0 | 0 |
| One | 6 | 3 | 1 | 0 |
| Two | 8 | 4 | 1 | 1 |

The columns at right use the last layout. On the direct route all four individual passage types, including intake order, outgoing order and selected slots, match the [two original train openings](../CONVERSION.md). Both P responses match as well. This is a new preparation. The former train did not carry the reporting lines.

**Guide check and correction.** The first plan mixed sectors and predicted 19 and 24. Both original layouts actually used sector 4 and gave **23 and 24**. The final layout used sector 2 and gave 19 and 20 as predicted separately. All 162 trials reproduce the corresponding original pilot and guide prefixes through the full 36-mark shot. The extended pilot supplies 216 marks. Paying for the original guide and sending the reports use separate budgets. The apparatus collects each incoming report at 1945 after recording it. In development, leaving both available bought two additional issues, which would have changed the pilot.

## 2b · What observers can agree on

Each repeater uses the nominated receipt plus two extra supplied units to pay all three neighbours. The apparatus collects unwanted payments after delivery. Spills stay in the receiving books. The reader matches every payment by direction and ordinal. Neither end receives a hidden clock.

* **One line, 24 trials.** The route through 1932 has 364 repeaters including 63201. An extra wait before the second report adds one pilot mark. Waiting on both restores the separation. Suppressing the second removes the reading. For each adjacent pair of source routes, delaying the shorter route's second report leaves the entire books at F, all 364 repeaters, 1945 and 1950 identical to those on the longer route.
* **Two lines, 66 trials.** After 63201 the branches have 363 and 395 separate stations and end at 1932 and 1922. A spill from the source at 62845 interfered with the first proposed second branch, so that route now bypasses 62845. The first direct report on the 1603 guide puts the second arrival 16 marks later. Subtract this offset, then take the earlier available reading for each report. If each report has at least one prompt copy and no copy arrives early, this recovers both prompt dates. All 48 trials with a single affected branch pass, including loss of its second report. A common delay of the second report defeats the rule. Losing both second reports leaves no interval.
* **Two order comparisons, 72 trials.** Rerouting the first line through 62812 makes the two branch lengths 365 and 395. The separately calibrated offset is 15. The other timing tests give the same conclusions. Now two readers upstream of both gates can detect even the common error.

At 63154 ask whether the first receipt from 63165 beats the second from 63159. At 62815 ask whether the first from 62812 beats the second from 62808. The answers are the last two columns. Two plus their sum gives the prompt pilot count on all **66 ordinary-priority trials** of this layout, including six with no second report on either line. In those six trials the count is a prediction for the uninterrupted line.

**Why the thresholds work.** A prompt repeater pays on the next eligible visit. Number the first stations after the split zero. A spill from position k reaches position j on the other line k + 1 − j transfers after the ordinary first input. Positions (5, 2) and (10, 5) give four and six. The second ordinary input comes after four, six or eight transfers. At equality the ordinary input is booked first. Reversing the local receipt order on six copies changes the answers to 10, 11 and 11. All other books agree after translating the slot charts. This explains the comparisons by the service rule without treating a service step as elapsed time.

## What this calibrates

On the direct route the **operational** reading for the opening is two guide marks. If those marks measure equal durations, the endpoints share the same pilot phase, passage times transfer across preparations and both reports experience equal delays, that would give T/G = 2. At that ratio the [exact optical price](../CONVERSION.md) cannot be a time floor for all four ordinary payments. Pricing only first deliveries changes the test.

The counts by themselves do not resolve a stretch to 2.016. The mark spacing could vary after the guide returns, and a count does not measure a fractional endpoint phase. These comparisons use a prepared source, paid relays, controlled collection and a continuously funded pilot. They establish neither an autonomous proper clock nor rest energy.

## Replay

Run `python -IBS read.py` for the [record checks](read.py). With native dependencies run `python -IB acquire.py` once without arguments, once with `--double` and once with `--bend`. The [acquisition](acquire.py) compares collars two and three with opposite service enumeration. A one-ring development collar changed one receipt slot at 62845. The decoder uses real incoming doors before missing ones, including at the two stations next to drains.

| Archive | SHA-256 |
| --- | --- |
| [One line](books.json.gz) | `400dcd2515c1aeb802b0924e5e976e45ae09d6e633247b9af6fae537ef161fe2` |
| [Two lines](second.json.gz) | `7590a7e558bc6613f7b585e2614379cdf1cbf6f95b2d7559c2284ab8a7a6fc6e` |
| [Order comparison](order.json.xz) | `bdbbaef7e7e39a7f1eacd1d527f25eef6976d2aa5039ae0b6bb01cb97bc32dc8` |
| [Empty receiver](passive.json.xz) | `92274bca002b5bc0d8132829d29706724034891e270fd9b0f163c8a8baee52e7` |
| [One resident](resident.json.xz) | `93282058758880577acc822c66e2fbd941b6689b2a95962169752fe918fdfa0c` |
