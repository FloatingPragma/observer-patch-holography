# Counting a transfer without a mark on the input

**Three neighbours can distinguish zero through four units without knowing which way the detector faces.** This is a count of the units that pay for repair on a prepared apparatus. It gives no conversion to energy or duration. Level-indexed repair v0.1. The final law remains open.

Use the [bounded Level 202 chart](../../../../../../../../../data/L202-321-equal-stock-original.npz), SHA-256 `e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a`, placement 1. Numbers are compact registers on that chart. Register 0 is observer 0. No result here uses a simulation of the entire sphere.

## 2a · Why two counters can agree and be wrong

In the [first experiment](BALANCE.md), put thirteen units at 3, 5 and 23 with bits 1, 2 and 4 respectively. Give 8 bit 16 and zero, one or two units. Give each other working station one unit. Fund either or both arms with one extra unmarked unit apiece. On the left this starts at 19 or at 34 which pays 19. On the right it starts at 21 or at 36 which pays 21. Both 19 and 21 pay 8 first when they can. Start 38 toward 61. Set 8 to pay 21, 3 and 19 in that order. After the opening the law settles on its own.

At 0, count payments from 5 as in the [pilot comparison](COUNTERS.md), from the intake learning bit 1 inclusive to the intake learning bit 16 exclusive. At 10 count payments from 23 by the same rule. Subtract the count from three. Each reader needs only its own book. With seeds 31000 and 31001 and opposite receipt priorities both readers correctly report zero, one or at least two in **54 of 54** settings.

* The target is the opening holding at 8 plus one per funded arm. In 60 of 72 funded arm deliveries into 8 the payment carries no bit. In the other twelve, 8 has two units and pays 21 before 21 pays back. Its mark travels with that return. The records identify a funded arm but cannot assign the outgoing unit to one of the funds that met there.
* Up to the first report of bit 16, five preparations give the same entries at 0 and 10 for each seed. They are one unit at 8 and the four single inputs. For seed 31001 even the two entire entry lists agree for 19 versus 34.
* Start an empty 8 toward 3 instead. For each seed **both counters now report one**. The entries through the report at both readers are identical to the five genuine cases. Thus even a different analysis of those two prefixes cannot separate the control.

The [finite calculation](balance.py) checks the first four intakes under every other starting hand and fixed priority by the same [enclosure](robust.py) as for the pilot comparison. For this test 8, 34 or 36 can already pay at the opening. All three are inside the seven-contact neighbourhood. Every omitted register at distance eight has one unit initially and cannot issue at the opening. A later departure there needs eight more transmissions to influence a reader. The [chart check](full_chart.py) therefore still covers these early reports for a complete sphere with the stated local preparation.

## 2b · A second comparison

The three neighbours of 8 are 3, 19 and 21. They can compare their receipts without the book of 8. We designed the [second reader](fan.py) using the 56 books of the first experiment, including the two false positives. We then [fixed the predictions](FAN.md) for a fresh test. Remove bit 16 entirely. Give 7 four units to fund one extra payment into 0. Test all three starts at 8 across all 27 mixtures.

1. Station 3 checks that its second payment to 8 carries at least one of the pilot bits, 2 or 4. Without it, refuse.
2. Each neighbour counts receipts from 8 **before** its first receipt from 8 carrying either pilot bit. If we only want zero, one or at least two, count neighbours with a positive count and stop at two.
3. For the full count, add all three counts. If 19 or 21 first heard from 8 without bit 1, that branch checks how many payments it issued in its first uninterrupted group. For one payment subtract one from the total. For two keep the total.

### Why the comparison works

Use the service order to prove what goes into the books. No reader consults a service date. Each station keeps one unit if possible and issues up to three excess units in cyclic order. Marks accumulate by union.

On the first opportunity 8 can issue only with two initial units. In that case it pays once, before learning bit 1. Far inputs at 34 and 36 pay their respective neighbours. Then 3 pays all its neighbours with bit 1. Each funded arm pays 8 once. If the opening payment from 8 went to an unfunded arm, this arm also pays 8 once. If it went to a funded arm, that arm has two payments to make and sends only the first to 8. In these two cases its first group of issues has length one and two respectively. The arm needs another receipt before it can issue again. Thus the deduction removes exactly the extra return caused by the instrument.

So far no pilot bit can reach 8. At its next opportunity 8 can issue its entire remaining excess, at most three units. The payment from 3 supplies the one unit that 8 must keep. Hence before the pilot reaches 8 the number of issues equals its initial holding plus the funded inputs plus any extra return. The first two issues use distinct doors, even if they occur on different turns. The extra return is possible only with two units already present. This proves the capped comparison as well.

Station 0 first receives from 3, 5 and 7. It must pay all three, sending bit 2 to 3. Thus 3 sends a pilot bit to 8 on its second payment there. From then on every payment from 8 carries a pilot bit. The thirteen units at 3 suffice to pay every neighbour four times. Even in the empty case this gives 8 at least three issues carrying a pilot bit, enough for every neighbour to see the end of the count. The proof leaves all other opening directions and receipt priorities free. On the original 56 preparations with no extra funding at 7, we check the prompt return directly before applying the second reader.

### Fresh results and control

The registered reader agreed on **81 of 81** settings. The counts zero through four occurred 3, 15, 27, 24 and 12 times respectively. These are counts of controlled settings, with no sampling estimate or extrapolation to ordinary traffic. In six cases the deduction mattered. For example, with two units initially at 8, no funded input and the first door toward 19, all three neighbours counted one. Station 19 received from 8 without bit 1 and paid back once. The result is two. Add a unit at 34 and the same three counts of one now accompany two issues at 19. The result is three.

For each start at 8 remove the extra funding at 7 on the empty preparation. Aim 0 at 5 and 10 at 23. Both miss 3 with their first two payments. The second payment from 3 to 8 lacks a pilot bit, so the reader refuses all three controls. Ignoring this check gives one instead of zero in each case.

This measures a total across distinct preparations, including units transported over one or two contacts. Equal totals need not come from the same route. A free particle, a signed electric response and an inertial calibration would each require further comparisons. Agreement of the two pilots measures pulse counts and leaves the duration between pulses undetermined.

### Replay

Run `python -IBS balance.py` and `python -IBS fan.py` here. With native dependencies run `python -IB balance_runs.py` and `python -IB fan_runs.py`. The latter uses seeds 33000 through 33080 in order of first door (3, 19, 21), holding (0, 1, 2), left input (none, 19, 34) and right input (none, 21, 36), with the right input varying fastest. Odd seeds reverse receipt priorities. Each late control uses the seed of its empty comparison. Both acquisitions check settlement, opposite enumeration and agreement with the scalar service. The readers verify the uncompressed bytes and match every payment between retained books.

| Stored archive | SHA-256 |
| --- | --- |
| [Two counters](balance.json.xz) | `82de57a0241b2e9695afd54c24b048a9b9875190aec88f9209c495ca1dd3c135` |
| [Three neighbours](fan.json.xz) | `d44b5b63ebcfaf3bbec730eb6906e41f0465fd8d25963db11589d24ef8e524bb` |
