# Two local prefixes tell observer 5 which regional record occurred

Home 19 reads its first payment entry. Home 1079 reads its first three.
On opening 1501 these four entries distinguish all eight funding
patterns using only the local doors and the order of issues and
receipts. Neither reporter needs the list of tickets in the pulse
interval. Both sent their readings in ordinary paid messages, and home
5 received the complete answer at **its own credit 1905, entry 3812**,
on all eight preparations. The closing pulse was already in the causal
past of that receipt. [Regional classes](../README.md) · [Receiver's dated receipts](receipts.json)

**2a · Local instruments.** Keep the eleven grants at 26 and ten at 144
on the original bounded opening. Count entries from the start of that
probe, erasing labels, absolute dates and ticket numbers. A reporter
must reach its prescribed positive entry count on every arm. It cannot
infer a value from another home staying silent. In the table, each digit
is an ordinary local opcode: 0–2 pay through the indicated door; 3–5
receive through the corresponding incoming door. Each row was read
from local books. The class lookup is supplied using the eight calibration
preparations. [Prefix search](prefixes.py)

| Funding mask | First entry at 19 | First three at 1079 | Original regional class |
|---|---:|---|---|
| 2 | 5 | 4, 5, 2 | 2 or 3 |
| 3 | 5 | 4, 2, 3 | 2 or 3 |
| 6 | 5 | 5, 2, 4 | 6 |
| 7 | 5 | 5, 2, 3 | 7 |
| 10 | 3 | 4, 5, 2 | 10 |
| 11 | 4 | 4, 2, 3 | 11 |
| 14 | 3 | 5, 2, 4 | 14 |
| 15 | 3 | 4, 2, 3 | 15 |

No single home can classify all eight preparations into their seven
regional classes under this fixed-prefix rule. For each local prefix
the search lists which pairs of different classes it distinguishes.
Combining reporters takes the union of their distinctions. Exhausting
these finite unions gives a minimum of two reporters and four total
entries. Homes 1 and 82 also suffice using 3 and 24 entries. On
opening 1500, 19 and 1079 read 3 and (4,2,5) on *every* arm. The
1501 lookup has no entry for that pair. [Complete search and opening control](prefixes.json)

**2b · A paid report reaches a third observer.** The original probe's
five payload bits were uniformly set on all paid words. Clear that
label channel in a replay, assign two bits to 19 and three to 1079,
and let each station set a positive code for its own prefix. The native
instrument arms at the first completed service visit containing the
threshold entry. It reads only the designated prefix even if the same
visit adds one more entry. Those marks travel by the existing paid
transfers. Every local sequence of paying and receiving doors at every
home agrees with its original archive. Dropping the report bits and
restoring the original constant label recovers the original probe words.
The original seven classes are the target. The reporters' additional
information distinguishes 2 from 3.

Home 5 needs a positive incoming code from both reporters. On mask 10
it hears 19's answer at credit 1896 on ticket (0,1,641), then 1079's
answer at credit 1905 on (0,1,644). Disabling either reporter removes
its component and prevents this decoding on the same preparation.
No extra grant was used. The same complete two-code reading reaches
1,255 nonreporting homes on every arm; 5 is the lowest outside the
funding homes. The original clock pair 45 and 66 get both codes on
six arms. On 2 and 10 neither gets 1079's code: its fourth entry,
a payment, was already committed when the reporter armed. No complete
two-code receipt on either arm lies strictly before 66's closing
pulse receipt in the paid action order. **Both reporters' input entries
do lie strictly before that closing receipt on all eight arms.** On
placements 3 and 11, 205 nonreporting homes per arm hear both answers
before closure; on 6, 7, 14 and 15, 131 do. None receives both before
45 issues the opening pulse. The distributed information is available
before closure on every arm, while the time of delivery depends on
which observer compares the reports.
[Paid transmission replay](receiver.py) · [Native marked books](signals.json.gz)

Home 5 can recover the earlier source setting as well as its associated
regional class on this finite menu. This establishes a delivered
record of a correlation in a calibrated preparation. It does not pick
out a proper spatial region, a local volume, or the matter entropy
that would enter an area equation. The original interval merged 2 and 3
even though reporter 1079's ordinary local prefix distinguished them.

Run `python3 -I -S -B prefixes.py` and `python3 -I -S -B receiver.py`
here to reproduce the results. With NumPy and a C compiler,
`python3 -I -B measure.py` repeats all ten native preparations.
[Plan](PLAN.md) · [Native instrument](measure.py)
