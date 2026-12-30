# Do two incoming shortages give a joint response?

**1 · Substrate.** In a search for the first two
short turns meeting at one station, we found the
following openings at seed 32001. These are selected
cases. We inspected the ordinary openings and a
calculation with the receiver's reserve removed.
Use [level-indexed repair v0.1](../../../../SPEC.md).
The final law remains open.

| Junction | Input X | Input Y | Reader W | Far reader F | Credit C |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5374 | 5371 | 5373 | 5369 | 5356 | 90 |
| 1070 | 1067 | 1069 | 1065 | 1128 | 87 |

All three neighbours of the junction use door 1 to
pay it. Its own doors 0, 1, 2 lead to X, Y, W in order.
Each input should first fall to two jobs in the response
to the same three offers. With first door 2 an input
omits the junction. Both alternative doors restore the
payment there. Test all three doors at both inputs and
the junction, and initial stocks 1, 2 and 4 at W.
Keep four units elsewhere and grant nothing later.

**2a · Observer measurements.** Each reader pays all
three neighbours before the test, W after credit C
and F also after credit C on its own local count.
Count receipts up to the next issue. Forecast whether
W counts two instead of three.

| First door at the junction | Two at W exactly when |
| ---: | --- |
| 1, as found | Both inputs omit the junction |
| 0 | At least one input omits it |
| 2 | Never |

Forecast two at F exactly when W counts two and has
initial stock one. Otherwise predict three. With stock
two or four we expect a lost spare at W to absorb
the difference. Check whether each reader has an
identical earlier local book across the nine inputs
at fixed apparatus. Inspect both alternatives even
when they give the same reading.

**2b · Shared events.** Date the junction's three offers
at its own credit C minus three. Match the return groups
at all three observers to actual outward payments and
answering jobs. Check especially the case where the
junction hears from W alone. The observer uses that
positive payment and the following issue, never an
assumed duration of silence.

Use the same 4096-home cut as in the [route tests](README.md).
Test both receiver orders and replay with reversed independent
work. Enclose exterior payments up to the measured prefixes
with first doors fixed within twelve working contacts of the
junction, both inputs, both readers and the readers' neighbours.
Report any missing bound or failed prediction.

On the complete Level 6 sphere, keep those local directions
at the first junction with seed 92180 elsewhere. Test the four
combinations of input doors 0 and 2 at junction door 1 with
stock one at W. For both inputs on door 2 also test stock
four. Keep the ordinary source marks, receiving priority and
all other stations. Replay with reversed work and check the
predictions from the selected books alone.
