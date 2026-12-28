# At two paid doors, the source owners tell observer 0 what they counted

Observer 0 asked homes 4 and 6 whether each had received a source grant.
Both replied with a positive paid symbol for **zero** or **one**. At the
same stop, 0's 160th local query entry, the two answers identified all
four placements on each of three bounded Level 202 openings. This uses
the ordinary 32-unit query at home 0. The sender reads a balance identity;
the receiver uses the same four numeric symbols on all three openings.
[Registered experiment](PLAN.md) · [Receipts and paid paths](receipts.json)

**2a · When does a source owner count?** Reserve all five payload bits
for this instrument. The question mark Q is absent during cold settlement
and the four-source preparation. Home 0 sets Q when its own 32-unit batch
is admitted. Every other home holds one unit at that point and receives
no more grants. To issue a payment it must first receive a unit. Induction
along transfers shows that every query issue carries Q. When 4 or 6 first
receives Q, no earlier entry in that home’s book could have belonged to the
query. Each stops its count immediately **before that receipt**, even when
several receipts arrive in one service visit. [Finite proof](SourceBalance.lean)

Let D and C be that home's issues and receipts from its cold opening
through this prefix. Its starting stock was four and it held one unit
immediately before the question arrived. Local balance gives
**grants = D − C − 3**. Equivalently, if counting from the earlier
stock-one settlement, the answer is issues minus receipts. The actual
detector reads the whole cold book. It needs no annotated source closing
entry, opening-specific table, or funding record at 4 or 6. For example,
on placement 4, seed 1501, home 4 reads 1,898 issues and 1,895 receipts,
so its answer is zero. Home 6 reads 1,917 and 1,913, so its answer is one.
Their first questions arrive respectively at their own credits 1896
and 1914.

**2b · How the central observer hears both answers.** Home 4 marks
symbol 2 for zero or 4 for one. Home 6 uses 8 for zero or 16 for one.
Ordinary native payments carry the marks onward. The instrument first
polls the complete books when 0 opens its own query; earlier words
throughout both source and cold histories carry no Q, so polling those
same prefixes continuously gives the identical result. A reporter arms
at the end of the first service visit containing a marked receipt and
before it can issue its next payment. It neither receives a closure
announcement nor consults the other reporter's count. At 0 only positive
incoming answers within the first 160 query entries are decoded.

| Known switch alternatives | Number reported by 4 | Number reported by 6 | Where 0 locates the two grants |
|---|---:|---:|---|
| Placement 0 | 1 | 1 | Homes 4 and 6 |
| Placement 4 | 0 | 1 | Homes 13 and 6 |
| Placement 8 | 1 | 0 | Homes 4 and 1 |
| Placement 12 | 0 | 0 | Homes 13 and 1 |

The inference of the *alternative* homes uses the supplied two-switch
preparation. The counts at 4 and 6 themselves follow from their records.
Opening 1501 was the earlier query's calibration opening. The same
detector and code were used on 1499 and 1500. The table below shows when
the later of the two positive answers first reached 0, as a local query
entry count. The registered decision always waited for entry 160.

| Opening | Placement 0 | Placement 4 | Placement 8 | Placement 12 |
|---|---:|---:|---:|---:|
| 1499 | 111 | 86 | 113 | 113 |
| 1500 | 119 | 119 | 117 | 117 |
| 1501 | 107 | 87 | 87 | 87 |

With Q muted, neither reporter answered on any of the four 1501
placements. Muting just one reply on placement 4 left the other
positive answer intact and prevented the full inference. Inverting
both reporters' numeric codes inverted both answers on every 1501
placement. Every local payment and receipt, its door and its observer
clock sequence agree with the original mechanical query in all 22
trials. The readback checks every working ticket at its two endpoints,
verifies that every query payment carries Q when enabled, and traces
each positive answer to an issue by its counted source home.
[Native continuations](native.json.gz) · [Independent readback](read.py)

This removes an opening-specific calibration for reading these two
ordinary source counts. The preparation still supplies the grants, the
working reserve, the cleared opening and the reporting channels.
Independently matched outer motion readings would test whether moving a
grant preserves its active gravitational mass. Under the stated
ordinary-shell calibration that premise predicts a definite sign when
two apertures measure shear together. [Mass comparison and optical sign](OPTICS.md) ·
[Source-profile reading](../profile_reading/README.md)

Run `python3 -I -S -B read.py` to check the archived records. With NumPy
and a C compiler, `python3 -I -B measure.py` regenerates the 22 native
trials. [Native instrument](measure.py)

In a [two-gate work test](held_work/README.md), 0 receives both source answers on every delayed-mount preparation before the gates spend their receipts. On opening 1499 the subsequent price of a payment to 22 also distinguishes one source setting in a separate one-unit test at 11.
