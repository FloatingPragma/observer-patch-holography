# Can observer 23 separate transfer time from waiting?

**2b · Bounded Level 202, seed 1486.** On all 40 [registered](../registered.json.gz) settings with word 4222, a comparison at 23 could settle which of two journeys takes longer including relay service. Even knowing every date at both endpoints would leave the ordering of time spent *in transfer* open.

Use [the original preparation](../README.md) and [dispatch matches](../dispatch.py). Observer 19 launches a report to 40 and receives the reply. The two trials within each book have four and six completed turns from launch to return. Both have a unique working dispatch on each leg. Add the intervals from each dispatch to receipt, excluding the turnaround at 40. Call the sum $L$. Assume regular working issues at 19 and 40, with periods 1 and $g$ in 19's units and arbitrary relative origin. These are trial calibrations. No simulation step dates an event.

## A sufficient measurement at 23

The paired books give an early chain from issue $s-3$ at 19 to issue $s$ at 40 and a late chain from issue $r$ at 40 to issue $r+2$ at 19, with $r-s\ge438$. Local order and matched payments imply $(r-s)g < r-s+5$.

Write $a_i,b_i$ for the arrival fractions of a turn at 19 and 40 respectively. The [dispatch comparison](../../../../../../../../../../../../openRSI/switch/transit/intake/dial/radar/inquiry/DISPATCHES.md) gives

$$
L_6-L_4 = (1-g)+a_6+g b_6+(1-a_4)+g(1-b_4).
$$

Thus a tie or reversal requires $a_6+g b_6 < 5/438$. In the six-turn trial, *both* fractions contain a complete local exchange from the immediately preceding working issue. At 19 the payment goes through 8 and back. At 40 it goes through 23 and back. At 23 the receipt from 40 precedes the issue returning the report by two or three signed entries. If the elapsed time **at 23 alone** between those events is at least $5/438$ of a 19 turn, then $L_6>L_4$. A floor of $1/128$ per intervening gap at 23 would suffice. Observer 23 can instead compare two intervals **on its own clock**, provided its elapsed durations translate by a constant rate within this book. Take the mean signed-entry gap from its first issue received at 40 to its receipt of 40's working issue 448. The former precedes issue 3 at 40. The latter follows issue 448. At most 1,354 gaps therefore span more than $445g$ in 19's units. A tie or reversal requires $g>1$. In that case even **one twenty-eighth of this local mean gap** exceeds $5/438$, since $445\cdot438>28\cdot1354\cdot5$. A duration at 23 at least that long between the two specified events suffices. Neither local regularity nor the duration ratio follows from entry counts.

## Why the sign of flight alone is still open

The [reader](read.py) constructs exact time assignments for every signed entry. Give issue $r$ at 19 date $r$, issue $s$ at 40 date $s-1/2$, and the four target receipts their local mid-turn dates. Every matched payment can then take exactly $1/8$ turn. It suffices to solve local inequalities after replacing each receipt date by its issue date plus $1/8$. The reader checks the resulting dates directly. The two leg sums are 4 and 6. All routes between the identified events give ten transfers per round trip. Each therefore spends $5/4$ turns in transfer. The entire two-turn excess is relay residence.

Move **only** the final 8-to-19 issue of the six-turn comparison earlier or later by $1/128$. Every local order, every other date including its receipt, and a minimum spacing of $1/128$ at 8 and 23 survive. Summing issue-to-receipt durations over every possible causal path gives a flight difference of $+1/128$, zero or $-1/128$. The reader propagates sets of sums, so either arm and any allowable detours are covered. Observer 8's last issue date distinguishes these witnesses. The assignments prove compatibility with the records. They supply no measured travel speed.

Run `python3 -IBS read.py` here to verify both priorities.
