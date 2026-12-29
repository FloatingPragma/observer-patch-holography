# Can two short delays replace one long delay?

**Yes, in all the tested comparisons.** Two units start at 10.
Observer 11 detects which arrives first or whether they arrive in
one intake. Observer 0 recovers the answer on its first receipt.
The order alone on the [single-switch arms](README.md) allowed
arbitrary spacing. Putting switches in series now fixes a common
step within the class of additive delays.

This is level-indexed repair v0.1 on complete Level 0. No fitted
metric or simulator dates enter. The result is a relative delay
standard for these paths. Physical proper time, a free signal speed
and the final law remain open.

## 1 · What changed

Give every working station one resident and give 10 two extra units.
The first two payments of 10 go to 1 and 15. Use the [registered
routes](SERIES_PLAN.md) to 11. Each arm has two switches with settings
0, 1, 2. At zero the switch pays onward directly. At one it first pays
a neighbour who pays it back. At two that neighbour visits a further
station before paying back. The next door on each return leads onward.
The two arms have no common stations between launch and detection.

The preparation changes only initial doors. The two sides enter 11
from 14 and 18. Their final contacts stay fixed across all settings.
Station 11 pays 0 on its first issue. No other payment can reach 0
earlier. [Full books](series.json.gz) · [Native acquisition](series_run.py)

## 2a · What the receivers read

At 11, two receipts before the first payment identify one intake.
Otherwise the first payer gives the order. The first grant reaching
0 carries 11's credit and the ordinary source mask. Bit 16 entered
on the left at 14. It is absent from the right until the arms meet.

| On the first 11 to 0 ticket | Reading |
|---|---|
| Credit 1, bit 16 | Left earlier |
| Credit 1, no bit 16 | Right earlier |
| Credit 2 | Same intake |

Muting all marks keeps the tie test and the local order at 11 in
every one of 243 controls. Now both strict orders give the same
report to 0. The setting on an unused side cannot label a delay
through 16, since the mark at 14 is present on every marked left arm.

## 2b · Extracting a step without assuming a rate for a contact

Write ij/kl for the two settings on the left and the two on the right.
Suppose the left delay relative to the right has the form

\[
 D_{ij,kl}=z+A_i+B_j-C_k-D_l,
 \qquad A_0=B_0=C_0=D_0=0.
\]

Here z includes any constant launch or readout difference. The
subscripted D with one index is the fourth switch's contribution.
Each switch can have its own two unknown increments. Assume that
a tie reads zero and that the observed order reads the sign. No
duration per payment or equality of switch responses is specified.

| Ties used | What follows |
|---|---|
| 00/00 | z = 0 |
| 10/10, 01/10, 10/01 | All four first increments equal a |
| 20/11, 02/11 | Both left second settings contribute 2a |
| 11/20, 11/02 | Both right second settings contribute 2a |

At 10/00 the right signal arrives earlier, so a is positive.
These nine readings leave one unit free. They predict the sign
of \(i+j-k-l\) at each of the other 72 settings. At seed 1477,
at the same seed with reversed receiving priority and at seed
31091, all 61 strict orders and 11 ties per menu agree with both
readers. The 216 checks share apparatus and include repeated
paths. They test consequences of the calibration on withheld
settings. The apparatus was designed with these delays in mind.

## Resolution and the remaining freedom

Let a tie mean an absolute delay difference at most e in a threshold
model. Put \(a=A_1\) and denote the eight calibration differences
in table order by \(z,p,q,r,s,t,u,v\). Then

\[
 C_1=z+a-p,\quad D_1=z+a-r,\quad B_1=C_1+q-z,
\]
\[
 A_2=C_1+D_1-z+s,\quad B_2=C_1+D_1-z+t,\quad
 C_2=z+a+B_1-u,\quad D_2=z+a+B_1-v.
\]

These identities bound each setting contribution within 4e of its
ideal value. Each contrast differs from \(a(i+j-k-l)\) by at most
9e. On unequal sums the error plus e is at most
\(8e\,|i+j-k-l|\). The [checker](series.py) verifies the last
two bounds at all 256 corners of the error box. Every contrast error
is linear there, so the bounds apply throughout. Thus \(a>8e\)
suffices to preserve every strict order. The observed one-step order
alone does not establish that margin. A measured tie tolerance is
needed to apply the bound in physical units.

Even exact ties allow a nonadditive alternative. Give each arm a
total delay \(1+(i+j)^2\) in its own two settings. It gives the same
table, while changing one switch depends on the other. The
comparisons establish that independent additive contributions work
and fix their ratios within that class. Testing physical time requires
a separate instrument that is sensitive to such a change of spacing.

Run `python3 -IBS series.py` here. With NumPy and a C11 compiler on
Linux, `python3 -IB series_run.py` replays all 486 settlements in
both traversals and checks the independent scalar implementation.
