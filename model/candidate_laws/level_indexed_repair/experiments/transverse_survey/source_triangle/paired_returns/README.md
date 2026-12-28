# Two replies arrive in one observer’s book

Observer 95 sends two payments at the same credit. One travels through 66 to 43, the other through 126, 93 and 64 to the same receiver. **Observer 43 hears the reply through 66 first in every enabled trial.** Once the source has been recorded, marking the next eligible return from 64 instead of the first increases 43’s interval from **two to four of its own credits** on every preparation. Every unlabelled payment remains the same under that marker switch. [Pulse-8 enrollment](PLAN.md) · [Pulse-9 recovery enrollment](pulse9-plan.md)

### Pulse 8 alters the intended source reading

The existing unperturbed detector at 45 distinguishes placement 11 on opening 1500 when 26 pays it at both credits 1933 and 1935. Starting the funded survey on the eighth fresh 45→66 receipt interrupts that preparation. Observer 45 receives from 26 and 66 on **both** placements 10 and 11; on opening 1501 it receives from 66 twice on both placements. No positive local source survives in these four surveys. [Original detector](../../../cut_variance/entropy_volume/clock_decision/README.md)

On all four, the prompt marked short and long receipts reach 43 at credits 1968 and 1970. Observer 43 issues an intervening payment, so the ordering surpasses a tie within a single intake batch. Waiting for one additional receipt at 64 changes neither eligible terminal ticket nor the order. Its trigger from 93 and the additional receipt from 43 are successive entries at credits 1972 and 1973, before the first eligible payment to 43 at 1973. The silent control suppresses the long mark on all four. [Pulse-8 books](books.json.gz) · [Matched hops](readings.json)

### Pulse 9 preserves the source and tests a real change of return ticket

Wait for the ninth fresh 45→66 receipt. On 45’s own journal both diagnostic entries precede its issue of that ninth ticket. Three funded local payments at 95 include the short and long departures in the same credit without an intervening receipt. Observer 64 marks its first eligible 43 ticket in the prompt arm. In the skip arm it deliberately leaves that ticket unmarked and marks the next eligible one. All three policies, including silent, admit the same extra grant after the first addressed issue. [Pulse-9 native books](pulse9-books.json.gz) · [Both endpoints of every hop](pulse9-readings.json)

| Opening and placement | Payers at 45, credits 1933 and 1935 | Departure credit at 95 | Receipts at 43, short then long, prompt | Receipts at 43, short then long, skip | 64's trigger-to-issue waits, prompt / skip |
|---|---|---:|---|---|---|
| 1500 / 10 | 26, 66 | 1982 | 1971, 1973 | 1971, 1975 | 1 / 2 |
| 1500 / 11 | 26, **26** | 1981 | 1969, 1971 | 1969, 1973 | 0 / 3 |
| 1501 / 10 | 68, 26 | 1984 | 1971, 1973 | 1971, 1975 | 1 / 2 |
| 1501 / 11 | 68, 26 | 1984 | 1971, 1973 | 1971, 1975 | 1 / 2 |

On all four preparations, each launch and every other appointed relay issues its enrolled ticket before its next receipt. In each skip arm the certified 64→43 terminal ordinal increases by one. For instance, on 1500/11 ticket 659 leaves 64 at credit 1973 and reaches 43 at 1971. Ticket 660 leaves at 1976 and reaches 43 at 1973. The same ticket 660 has those dates on placement 10, where it is the prompt reply. A silent 64 again removes the long certificate. The short reply still reaches 43 in every silent control.

**What the source comparison decides.** On opening 1500, 45’s positive reading now survives, and 43 dates both arrivals two credits earlier on placement 11 than on placement 10. The interval *between* arrivals is the same at each fixed marker policy. Observer 95’s launch credit and 64’s handling wait differ between the two placements. On held opening 1501 the waits and launch dates match, and the source detector is negative on both placements. Thus the enrolled runs contain no pair that differs at the source detector while matching all launch dates and relay waits. The causal effect of changing the selected return ticket is established within each preparation. Treating either recorded interval as a travel time or geometric focusing needs a separate calibration. The comparison uses 43’s own arrival order without fitting a clock ratio.

**Complete accounting.** There are four preparations and three marker policies at each of two pulses. All 16 enabled paired returns close with co-dated 95 launches; all eight silent controls retain their short chain and suppress the long certificate. No unexpected copied mark or unfinished path enters the paired sample. The native replay compares the entire mechanical suffix at every active home and the admitted funding for all three policies. The independent reader checks each local trigger, source payer, outgoing side, ordinal, payload, matched receipt, and the intervening issues at 43. The trigger and the second grant at 64 differ between the two pulse protocols, so their contrast does not isolate a pulse-number effect. [Acquisition](measure.py) · [Reader](check.py)

From this directory run `python3 -I -S -B check.py` and `python3 -I -S -B check.py --pulse 9` to reproduce the comparisons. Run `python3 -I -B measure.py` and `python3 -I -B measure.py --pulse 9` to repeat the native settlements.
