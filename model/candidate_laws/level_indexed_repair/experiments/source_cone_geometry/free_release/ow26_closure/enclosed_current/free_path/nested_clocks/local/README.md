# What can one clock tell from the marks it receives?

**Both clocks independently read the same order of the four events on all 43 releases with two complete intervals.** The marks locate the events relative to one another. The gap between them has no calibrated duration yet.

These are new instrumented copies of the [151 bounded Level 202 releases](../README.md) on level-indexed repair v0.1, seed 2026, following 96 grants at 3. The final law remains open. The routes and enrollment were known when we [registered the instrument](PLAN.md). The new test concerns delivery and what a single book can tell its reader.

## 2a · A message with no choice of content

On its first new receipt, observer 10 switches on a mark regardless of the payer. On the 28 previously enrolled releases, 23 can commit its answer on receipt one. If it sees the mark, 3 encloses 23 (24 cases). Otherwise 23 encloses 3 (4 cases) and the mark first arrives on receipt three. Observer 3 always receives the mark on receipt one. Silencing 10 makes the rule miss 24 of 28. The mark conveys information through its arrival relative to a local event.

The enrollment requires a later comparison of the two cleared books. Of the 15 further releases with both intervals complete, twelve give the right enclosing observer, two give the wrong one and one has crossing intervals. In the 108 remaining releases at least one third receipt is missing. A silent first receipt alone never establishes eligibility.

## 2b · A separate comparison at each end

On a second copy, 3 and 23 each switch on separate marks just after their first and third receipts. A single mobile grant moves through the prepared stations. Once a mark is set it travels with every later payment along that route. This follows by induction from the outgoing union of the local marks and the incoming ones. With only one mobile grant there is no competing payment between a receipt and the next issue. This argument would need another test with concurrent traffic.

At each endpoint count the other observer's marks received so far. If those counts are i and j, place i of the other endpoints before the local interval, j − i inside it and 2 − j after it. This last inference uses confirmation that the other interval is complete. It uses no remote dates. Both observers recover each of the following orders from their separate records.

| Order of the four receipts | Releases |
| --- | ---: |
| 3, 23, 23, 3 | 37 |
| 23, 3, 3, 23 | 5 |
| 23, 3, 23, 3 | 1 |

Every order agrees with the unmarked payment chain. Adding 10's mark leaves the other marks intact. Stripping the marks restores every original contact word at every active address. Across the 28 enrolled exposures the complete unmarked journals at 3 and 23, including their common preparation, repeat exactly at 357 and 177 entries respectively. The same results hold under reversed service enumeration. These are exact checks of a finite menu, with no sampling estimate for other openings.

Run `python -IBS read.py` for the [local readers](read.py) and the [settled records](books.json.gz). Run `python -IB acquire.py` in the native environment to reproduce the three exposures in both service orders. Archive SHA-256 `78266d004c0b2c143b8230c935479e1c1d86db2300922ef179f43585092a6fd7`.
