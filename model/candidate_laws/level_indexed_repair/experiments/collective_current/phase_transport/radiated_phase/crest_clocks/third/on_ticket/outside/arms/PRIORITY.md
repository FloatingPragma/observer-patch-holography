# Can the order of fresh receipts test a travel time?

**Yes. On one complete Level 0 ring, an increasing conversion of reciprocal work to mean travel duration puts the longer trips on the side the observers finish first.** This test removes the fixed handling time from the [paired-return calculation](CIRCUITS.md). It tests the time between the recorded issue and receipt. Unobserved waiting before a receipt changes the question.

Level-indexed repair v0.1. The final law remains open. [Plan](ORDER.md) · [Native runs](order_runs.py) · [First receipts](order.py) · [Outside-door plan](OTHER.md) · [Dose check](other.py)

## 2a · Who learned what?

On seed 31000 give each working register four units. Use the ring 11, 14, 29, 30, 37, 26, 17, 18, 11. Starting with minus, alternate minus and plus on the eight contacts. Supply independent bits 1, 2, 4 and 8 at 14, 30, 26 and 18. Supply the door orders. No one adds a message or funds a clock after the opening.

At 11 the first two receipts carry 8 from 18 and 1 from 14. It then sends both bits first to 14 and later to 18. Each learns the other's bit from 11. Around the ring every relay learns two new bits. Each source learns a different bit from each side. All sixteen directed payments give first deliveries. Over the sixteen source settings the reader checks 128 single-switch contrasts per mounting. At the receiver the entire earlier book agrees and the designated entry changes by precisely the selected bit. The native and scalar services agree through settlement.

| Mounting | Order of issues | Order of receipts | Consequence for plus less minus |
| --- | --- | --- | --- |
| Opposed | − then + | + then − | Nonpositive |
| Mixed | − then + | − then + | Unconstrained by this sign test |
| Reversed | + then − | − then + | Nonnegative |

## 2b · A test without synchronized starts

Ask whether one assignment of dates respects each observer's local order, allowing ties. Let A and S denote dates of the recorded receipt and issue respectively. At each station form

    (A_plus − A_minus) − (S_plus − S_minus).

On the opposed mounting every term is nonpositive. Add all eight. Each directed issue is subtracted from the matching receipt, so the sum is the total duration on plus contacts less the total on minus contacts, including both directions. No common start, reply delay or equal outward and return duration is assumed. The common date description itself is a hypothesis.

Buy the work ruler on separate settled copies of the fully labelled opening. The table gives plus less minus for the sum of the four lengths on each side.

| Mounting | 96 grants | 192 grants | 6480 grants |
| --- | ---: | ---: | ---: |
| Opposed | +0.002169 | +0.006496 | +0.007702 |
| Mixed | +0.002169 | +0.006496 | +0.007702 |
| Reversed | +0.015232 | +0.003267 | +0.007702 |

At all three doses on the opposed mounting, sorting the lengths puts every plus value at least as high as its minus partner, with at least one strict inequality. At 6480 every station finishes whole turns on every purchase. In units of 1/19440 the sorted squared readings are 12156, 12606, 12606, 12636 against 12156, 12366, 12606, 12636. No strictly increasing map to mean duration can give the required sign. Reversing priority alone changes the receipt order while retaining every measured work length. This is a reason to check whether processing order dates physical arrival.

### How much waiting would suffice?

Let g times length be the symmetric travel duration. Allow a nonnegative wait per delivery before its entry. Write D for the positive difference in the first row. The eight minus deliveries need at least 2gD more total waiting than the eight plus deliveries. At least one wait must reach gD/4. At 6480 grants this exceeds 0.0019256 g.

For the sixteen selected entries on the opposed mounting that bound is sharp if ties are allowed. Add gD/4 on each minus delivery. The adjusted durations now have zero alternating sum. Assign a common issue date at each source and a common receipt date at each relay. Starting with one arbitrary source date, alternately add and subtract the adjusted durations around the circuit. Zero sum closes it. Negate these dates for the reply, exchanging issue and receipt, then shift the reply far enough forward for every relay to answer after both inputs. This construction concerns the selected entries only. A receipt can be later than an unrecorded arrival. The books alone do not measure that delay.

### Could a different purchase size always work?

On the original opposed opening alone 24 doses below 1732 survive the sign test. For instance six grants give −0.034761. Change only the starting doors outside the ring using seeds 31001 through 31008. All nine openings preserve the first six entries at every ring station. Six grants at seed 31001 give +0.172581. Only **10 and 16 grants** survive on all nine. On the original reversed mounting those give −0.164964 and −0.037988, both forbidden there. Native purchases independently confirm these three decisive comparisons.

The [count proof](CIRCUITS.md) checks every dose below 1732. At 1732 the conservative lower bound on D from complete turns exceeds 0.000068 and only increases thereafter. Hence no fixed positive integer dose works on all these mountings, even allowing a different positive proportionality factor per opening. The calculation does not exclude choosing a different dose on each opening, a converter that changes with the contact, or a lower bound on travel rather than equality.

## Replay

Run `python -IBS order.py` and `python -IBS other.py`. With native dependencies run `python -IB order_runs.py` and `python -IB order_runs.py --other`. The latter also reruns the three decisive purchases. Each purchase stores six counts and a digest per working station. The native replay checks every internal mark and opposite enumeration. SHA-256 of the [three mountings](order.json.xz) is `f52dc4d996f32b1224c99ce3c92d956b9ebbced0d898c983a42104a0a4ebd686`. SHA-256 of the [outside changes](other.json.xz) is `7e34ccecd779004dccc9c3248ce0c2a5c92ea1e377fdd8e573398649a4a49355`.
