# A switched reflector changes the spacing of echoes on the same running clock

E sends a tagged request to C every **15 marks of E’s own clock**. When C begins holding one unit, E hears the next two replies **9 marks apart**. When C becomes vacant again, E hears two replies **21 marks apart**. The following interval returns to 15. Reversing the order of the source changes reverses the two measured spacings. Both observers keep their clocks running through all 21 requests. [Forecast](PLAN.md) · [Recorded exchanges](books.json.gz)

| C during the three seven-request stretches | E marks between requests | E marks between the replies at the first / second switch | C marks between issuing those same replies |
|---|---:|---:|---:|
| Vacant → occupied → vacant | 15 | 9 / 21 | 9 / 21 |
| Occupied → vacant → occupied | 15 | 21 / 9 | 21 / 9 |
| Unit stays at an idle station | 15 | 15 / 15 | 15 / 15 |

**What changes at C.** On a vacancy, C needs a second funding ticket to reply. E issues that ticket six marks after each first request. On an occupied C, the first request suffices. The first requests reach C 15 of C's own marks apart across every switch. The next reply takes one mark on C’s clock from that first receipt when occupied and seven when vacant. After each completed echo the detector restores the resident and its measured next-payment price. A switch withdraws one resting unit from one station and supplies an equal unit at the other between completed echoes. The operation leaves the lengths of the E and C journals unchanged at the switch itself. Only the later signed measurements distinguish its effect. All early prefixes through the first switch trigger match.

If E compared only the spacing of the returns with its emission cadence, its two-pulse period ratio would be **9/15 = 0.6** on one transition and **21/15 = 1.4** on the other. Those correspond to fractional spacing shifts of **−0.4 and +0.4** on the same clock. The full record also tells E what happened at the other end. Equal clock periods with one-eighth of a period per science transfer fit every signed event on all three histories. The shift is a measured change in a reflector's response time. A gravitational redshift requires a separate source-distance prediction for a clock or a propagating signal.

**What transfers between the clocks.** Between C’s first and seventh reply issues on each stretch, C counts exactly 90 motor receipts. E can count 89, 90 or 91 marks **between those same C events**, whatever the variation in tick durations. Across the shortening and lengthening transitions, the corresponding sharp E ranges are 8–10 and 20–22 while C counts 9 and 21. E counts the exact 9 and 21 in the table between its own receipts, which have different endpoints. The reader pairs every request, second coupon, reply and retired instrument payment, and constructs compatible orderings of the complete books at the extrema and middle of each range. Both Level 202 collar widths agree. [Causal order check](read.py) · [Clock transfer between exchanges](../transfer/README.md)

**Control for handling the resident.** On a supplemental copy C stays vacant. The apparatus withdraws and returns the idle site's unit before each switching deadline. The two crossover arms and this control each use three admissions and two withdrawals of the preparation unit. The sham has one intervening mark with the unit withdrawn before each replacement. Its complete issued and received words, instrument retirements and all 21 science exchanges reproduce the undisturbed parked control. Neither change in pulse spacing occurs. [Handling control](reparked.json.gz)

Run `python -IBS read.py` to verify the clock comparisons. In the reference simulator environment run `python -IB acquire.py` and `python -IB acquire.py --repark` to reproduce both archives.

A [direct beacon at C](../one_way/README.md) measures the outgoing cadence without waiting for E's request. [Exact travel-time bounds](transit/README.md) give the full set of constant directional travel times compatible with the original signed echoes.
