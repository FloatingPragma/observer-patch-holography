# One pulse, two listeners and opposite changes of interval

**2a and 2b · OW-26 and OW-27.** One extra unit at 4650 changes the first-to-second interval at 4224 from **4 to 5** pilot payments and at 4228 from **9 to 4**. Neither observer needs the other's start, unit or calibration curve. If the listeners retain their calibrations across the two trials, no change of a common emission interval alone can give the two orders through fixed nondecreasing responses. The relay records give a competing account.

[Earlier sixteen turns](TWIN_RETURN_PLAN.md) · [Forecast for the extension](LISTENER_PLAN.md) · [Acquisition](acquire_listener.py) · [Signed words](listener.json.bz2) · [Payment and identity check](listener.py)

## What was measured

Use Level 202 bounded, seed 1477, placement 474962, stock one except the 265 vacancies. Reproduce the low purchases and the twenty common units of the [pilot experiment](PILOT_REPORT.md). Load any subset of three remaining vacancies, A at 4230, B at 4646, C at 4650. Each takes one unit without an issue. Only 4025 receives the launch grant. No further grants occur. Keep the first twenty complete turns at 4025.

The two listeners count payments from 4025. At 4224 select the first receipt from 4433 carrying bit 8 and the first from 4433 carrying bit 16. At 4228 use 4437. Each selected intake before a following issue contains exactly one payment from 4025. Record its ordinal. The two bits start at 5084 and 5088. Other neighbours can deliver them sooner. The comparison specifies the incoming contact.

| Loaded | At 4224 from 4433 | At 4228 from 4437 |
|---|---|---|
| None | 10, 14 | 9, 18 |
| A | 10, 14 | 11, 14 |
| C or A and C | 9, 14 | 10, 14 |
| B | 11, 11 | 11, 11 |
| B and A or B and C | 11, 11 | 14, 14 |
| All three | 11, 11 | 13, 13 |

The first sixteen turns on the eight loads at one priority informed the design. **Tick 18 on blank was forecast beyond that window.** From the outstanding payment at 4437 after turn 16 its next door serves 4650. The next payment from 4228 lets it serve 4228 on the following visit. The replay gives 18. At both priorities the second issue to 4228 from 4437 already carries the first label on blank. On A that issue precedes the first incoming label there. A later issue carries it. With B both labels arrive together on the same selected payment at each listener. The individual simultaneous dates with B are descriptive.

Budgets 60 and 72, both intake priorities, both service traversals and the muted second label give 128 native trials. The smaller budget pays for twenty full turns even without any return, so the two budgets agree through this window. Muting removes only bit 16. All operation sequences and the first dates agree. With B absent, tracing **all** marked predecessor payments at each selected send back to the source gives a single originating issue per label, the first issue of its home to 4865. Each passed through 4865 to 4646.

That last fact does not make the paths unique. On blank 4437 receives bit 16 from 4646 before it receives the bit from 4228. Both receipts precede its selected send back to 4228. The marked past of the former contains no transmission of the bit from 4025, while the latter includes one. The 18th mark can therefore involve feedback. Its date is a local reading. It cannot by itself measure the propagation time of a direct ray.

## A consequence independent of the two clock units

Write $f$ and $g$ for any strictly increasing readings assigned to the pilots at 4224 and 4228. Allow different choices between listeners. Keep the same functions on blank and C, allowing arbitrary additive origins per trial. The intervals satisfy

$$
 f(14)-f(10)<f(14)-f(9),\qquad
 g(18)-g(9)>g(14)-g(10).
$$

Suppose all that changed was one common emission gap. Each listener could have its own fixed nondecreasing function taking that gap to its recorded interval, including a reproducible response of its apparatus. The first inequality would require the emission gap to increase. The second requires it to decrease. This is a finite exclusion for that hypothesis. Even censoring the right second return as later than tick 16 would suffice, provided the return exists.

On affine pilot scales with independent absolute dating errors of at most $e$ ticks per endpoint, the two gap differences can move by at most $4e$ each. The contradiction survives $e<1/4$. At $1/4$ the smaller difference can vanish and a flat segment of a response is allowed. Arbitrary changes within unresolved blocks need not respect the strict inequalities. A load-dependent clock, routing delay or interaction with the pilot remains possible.

## The same cost and a different order

Compare A alone with C alone. On both trials 4433's fifth and eleventh issues are the selected payments to 4224. They are postings 10 and 22. The **multiset of signed bytes** between these departures, counting the first and excluding the second, agrees including labels and directions. Under ordinary priority the entire words through posting 22 differ only by interchanging postings 12 and 13. On A a receipt from 4642 precedes an issue to 4642. On C that issue comes first. The same comparison of those two events works at reversed priority. Adding A to C preserves the C answer.

Thus one order comparison at 4433 predicts whether 4224 dates the two receipts four or five pilot payments apart on this panel. The reader checks the exact directed ordinal of each arrival. The intervention changed an upstream loading. It did not physically swap the two postings in isolation.

A clock that adds a fixed price for each signed byte assigns the same elapsed reading between these two issues. A fixed conversion from that amount to the receiving interval fails, even if the prices include the marker bits. A memory updated by commuting maps on the bytes and read from the same prefix also cannot answer this question with certainty. A classical record of the order suffices. No quantum interference, freely calibrated proper period, source mass or gravitational deflection follows from this comparison.

Run **python3 -IBS listener.py** here. With the model dependencies **python3 -IB acquire_listener.py** also repeats both native traversals and compares the complete records.
