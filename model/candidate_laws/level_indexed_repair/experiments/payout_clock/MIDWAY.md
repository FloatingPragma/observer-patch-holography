# A third payment can change the return it measures

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
On one release, 4448 reads the order of two signals partway
round a trip. At the sender, 4468, the added signal changes
18 of the 135 return comparisons. A prediction accounting for
the two payments at the relay works on all 135. A separate
procedure at 4452 recovers three settings without changing
the endpoint answer on the copies it uses. Physical durations
and the final law remain open.

[Plan](MIDWAY_PLAN.md) · [Books](midway.json.gz)
· [Acquisition](acquire_midway.py) · [Independent replay](midway.py)

## What the receivers compare

Use seed 1477, placement 7110. Give 4468 three units for the
control, four for the probe. Every other worker has one. On
its first visit 4468 pays a reference through 4427 and the
test route through 4471. With the extra unit it also pays a
probe through 4475. No controller acts after opening.

The test visits 4452, takes trip X, then goes through 4455
to 4448 on trip Y. The probe approaches 4448 from 4401.
Look at the first two postings at 4448. Two receipts mean
one intake. A receipt and an issue name the earlier payer.
At 4468 do the same after the initial issues, comparing the
reference from 4427 with the return from 4471.

| First at 4448 | Settings | Changed answer at 4468 |
|---|---:|---:|
| Test from 4455 | 45 | 0 |
| Both in one intake | 45 | 0 |
| Probe from 4401 | 45 | 18 |

With probe setting $t=0$ the three answers distinguish the
three settings of X in a single release, across all 15 choices
of Y and the reference. An early probe can change the path to
the sender. It can even cause the payment **from 4455 to 4448**
that the detector compares with the probe. The payer name alone
does not identify the source of the unit.

## Why the advance stops at one step

The following counts are a calculation on the law to predict
local entries. Each live unit advances on alternating lanes.
Number the first payments one for this calculation. No observer
receives a service date.

Without interference the test reaches 4448 at $n=14+2i$, the
probe at $d=14+2t$. Their paths are separate up to the link
between 4455 and 4448. Register 4455 pays first to 4448, next
to 4450. Register 4448 pays first to 4455, next to 4361 on
a route to collection.

* The first receipt at 4448 is at $\min(n,d)$. If the probe
  comes first, its own return through 4455 cannot beat it.
* The two inputs at 4455 are the payment from 4452 at $n-1$
  and the payment back from 4448 at $\min(n,d)+1$. For
  $n=d+2$ they share an intake. For $n=d+4$ the relay has
  already paid back to 4448 before receiving from 4452.
* The second issue from 4455, towards 4450, must wait for
  both. It occurs at
  $\max(n-1,\min(n,d)+1)+1$. This equals $n+2$ for a late
  or balanced probe and $n$ for every early probe in the menu.

The reference takes $26+2k$ payments. The control route takes
$26+2(i+j)$. Let $b=1$ when 4448 reports a strictly earlier probe and
$b=0$ otherwise. Predict $\operatorname{sgn}(k-i-j+b)$ at 4468
for the reference minus the test. The variable i can
be read from the midpoint comparison itself at $t=0$. For
arbitrary t, the formula uses the known preparation as well
as the local report. No claim is made that 4468 learns all
the other settings.

Ignoring the probe misses the 18 changes. Simply replacing i
by $\min(i,t)$ misses six readings. For example, take
$(i,j,k,t)=(1,0,0,-1)$. The control reference returns earlier.
The instrument gives a balance. Replacing i by −1 predicts the
test would return earlier.

## What 4452 learns on its own

The probe picks up label five at 4458. A strict early arrival
or a balance at 4448 puts that bit on the first payment back
to 4455. A late arrival misses that payment. Thus the bit on
the third receipt at **4452**, from 4455, reports $i\ge t$.
It is present 90 times. At 4468 the return from 4471 is in
the first intake on 90 settings. Its bit agrees with 4452 on
57 positives and 33 negatives. The remaining 45 settings give
no such comparison by that cut. The two bits share a source.

**Retrospective test with copies.** As in the separate
[return experiment at 4720](../../openRSI/thermal/shells/PAID_RETURN.md),
the laboratory can repeat a preparation. Here keep i, j and k
fixed and hide i. Try $t=1$. If marked, report 1. Otherwise
try $t=0$ on a fresh copy. A mark gives 0 and absence gives −1.
Every query has $i\le t$, so none advances the return. This
uses 75 of the archived queries to recover i on all 45
combinations of i, j and k. The first five
postings at 4452 have only two possible words, differing in
one bit. One such window cannot identify all three i values.

The upper bound on i matters. At $t=0$ the two books at 4452
and 4468 through the archive cut are identical for $i=0$
and $i=1$ at every one of the 15 choices of j and k.
The same happens at $t=-1$ with $i=-1$ and $i=0$. One is
a balance at 4448, the other a strictly early probe. The
endpoint books alone cannot certify which happened.

On all 90 late or balanced probes the replay removes the probe
route and the disposal route and ignores the mask. The remaining
directed postings through the first intake at 4468 exactly match
the control. This scope matters. The extra issue turns 4468's
hand, so the very next issue goes through 4427 in place of 4475. Muting
the label removes the mark but preserves every contact within
the recorded windows, including all 18 changes.

Both priorities and both traversal orders ran to settlement.
The archive keeps the books through the later of 4452's third
receipt and the two postings after 4468's initial issues. The
laboratory supplies the routes, repeatability and shared launch.
The comparison cannot separate travel from handling or determine
proper time from the order of payments.

Run `python -IBS midway.py`. Repeat with `python -IB acquire_midway.py`.
The decompressed SHA-256 is
`a24d9544de00696bb3efdecffbcdf9c872f73dab41955a63d72ae89bf25b41e3`.
