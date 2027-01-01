# Can two short intervals at F share P's clock?

**2a and 2b · A test against the slow branch.** On the original
[two-frequency releases](../TWO_RETURNS.md), suppose the word 452
takes the same time at both F readers. Then the time Y takes to
answer on the second placement plus F's next gap must equal the
inferred response time at S on the first. If that F gap also has
P's duration for 3→4, the smallest common grid for P and H increases
from **17 to 19 positions**. Neither transfer is established by these
records.

## Which records to compare

Use the two bounded Level 202 placements of level-indexed repair v0.1,
the reference law under test. Keep [equal delivery](../EQUAL.md)
of duration $d$ on every matched link. P and H have common period $T$,
phases $0,a,a+b,r,s,t$ and successive gaps $a,b,c,k,b,f$ including
the wrap. Keep the proposed date $(q-3)T+s$ for the leaf receipt
first reported to H on contact $q$, relative to P's first issue.
This date is a calibration assumption. H records the mark and contact.

The following examples come from the two free releases. Numbers
after observer letters count operations from one. Parentheses in the
equations below give the inclusive code word of a local span.

| Placement | Matched events | Local words |
|---|---|---|
| A, P 662994 | P141 → S61 < S62 → P142 | P 23, S 40 |
| A, H report 30 | Y41 < Y42 → F125 < F126 ← P144, then F128 → P148 | Y 32, F 3452 |
| B, P 1728332, H report 27 | Y37 < Y38 → F113 < F115 ← P128, then F116 → P131 | Y 30, F 3452 |

On A, P pays F on 0 and records its reply on 5 in the same
turn. F receives P on 4. On B, P pays on 0 and records on 3.
F receives P on 5. The three relations follow by removing
the two deliveries from each elapsed span.

$$
\begin{aligned}
S_A(40)&=c-2d=f-k,\\
F_A(452)&=t-2d,\\
Y_B(30)+F_B(3452)&=T+r-s-2d.
\end{aligned}
$$

The first line uses $2d=c+k-f$ from the direct P and H exchanges.
In the last line Y37 has date $24T+s$ and P131 has date $25T+r$.
Subtracting the second line from the third gives

$$
Y_B(30)+F_B(34)+[F_B(452)-F_A(452)]=S_A(40).
$$

This is a retrospective check related to the [issue-gap test][gaps].
It uses the original six releases without borrowing payments from
the one-grant experiment. One could measure the difference in brackets
and the 3→4 gap independently and reserve the Y response as the test.

## What the two transfers would require

Set the bracket to zero and $F_B(34)=k$. Then $Y_B(30)=f-2k>0$.
The [opening at 1 and 2][opening] separately gives $c>T/2$ if the
same phase proportions describe their occupied turns without extra
turns. Equal delivery on the original books requires $b>a$.
With positive integer phase gaps the five gaps outside $c$ therefore
sum to $a+2b+k+f\ge9$. Hence $c\ge10$. Only P and H have to use
integer positions. Other operations may lie between them.

| Period | Six phases | Flight | S 40 | Required Y on B | Releases admitting both transfers |
|---|---|---|---|---|---|
| 17 | 0,1,3,12,13,15 | 4 | 1 | 0 | 3 of 6, only A |
| 19 | 0,1,3,13,14,16 | 4 | 2 | 1 | 6 of 6 |

The [reader](read.py) places both F intervals at all 96 marked Y
returns, including the 3→4 gap on A. It verifies strict order
through settlement on the passing assignments. Both grids work
before imposing the transfers. At 17, halving F's 3→4 duration
restores every release. So does shortening B's 452 by half a slot
while keeping 3→4 fixed. These controls leave the period unresolved.

Run `python3 -IBS read.py` here. It checks the opening and its control,
then returns the 115,971 deliveries, 96 Y marks and fit counts (3, 6).

[opening]: ../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/opening/README.md
[gaps]: ../../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/TIMING.md
